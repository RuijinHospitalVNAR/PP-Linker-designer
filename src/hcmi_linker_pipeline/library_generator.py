"""Linker 建库：curated 模板展开、随机生成、自定义导入与过滤。"""

from __future__ import annotations

import hashlib
import itertools
import re
import random
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import yaml


# 疏水氨基酸（连续段检测，不含 Pro 以符合常见定义）
HYDROPHOBIC = set("AVLIMFYW")
# 带正电
POSITIVE = set("KRH")
# 20 种标准氨基酸（X/B/J/O/U/Z 等非标准字符不允许入库）
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def is_standard_sequence(seq: str) -> bool:
    """仅允许 20 种标准氨基酸的单字母序列。"""
    return bool(seq) and set(seq) <= STANDARD_AA


def expand_template(pattern: str, params: Dict[str, Any]) -> List[str]:
    """展开一条模板：pattern 中 (XXX){n} 表示 XXX 重复 n 次，n 来自 params。

    无占位符的固定 pattern 也需通过标准氨基酸校验。
    """
    placeholders = re.findall(r"\{(\w+)\}", pattern)
    if not placeholders:
        return [pattern] if is_standard_sequence(pattern) else []

    param_lists = {}
    for p in placeholders:
        if p not in params:
            return []
        v = params[p]
        param_lists[p] = v if isinstance(v, list) else [v]

    unique_vars = list(dict.fromkeys(placeholders))
    value_lists = [param_lists[v] for v in unique_vars]
    sequences = []
    for combo in itertools.product(*value_lists):
        subs = dict(zip(unique_vars, combo))
        s = pattern
        for var, n in subs.items():
            s = re.sub(
                r"\(([^)]+)\)\{" + re.escape(var) + r"\}",
                lambda m, num=n: m.group(1) * int(num),
                s,
            )
        if "{" in s or not is_standard_sequence(s):
            continue
        sequences.append(s)
    return list(dict.fromkeys(sequences))


class CuratedGenerator:
    """从 YAML 模板库生成 linker 序列。"""

    def __init__(self, templates_path: str | Path) -> None:
        self.templates_path = Path(templates_path)
        self._data: Dict[str, Any] = {}

    def load(self) -> None:
        with self.templates_path.open("r", encoding="utf-8") as f:
            self._data = yaml.safe_load(f) or {}

    def generate(self) -> List[Tuple[str, str, str]]:
        """返回 [(sequence, class, template_name), ...]"""
        if not self._data:
            self.load()
        out = []
        for cls in ("flexible", "rigid", "mixed"):
            entries = self._data.get(cls, [])
            if not isinstance(entries, list):
                continue
            for entry in entries:
                name = entry.get("name", "unknown")
                pattern = entry.get("pattern", "")
                params = entry.get("params") or {}
                if not pattern:
                    continue
                seqs = expand_template(pattern, params)
                for seq in seqs:
                    if seq and is_standard_sequence(seq):
                        out.append((seq, cls, name))
        return out


class StochasticGenerator:
    """按长度与氨基酸频率随机生成 linker，种子可控。"""

    def __init__(
        self,
        lengths: List[int],
        aa_frequencies: Dict[str, float],
        max_candidates: int,
        random_seed: int,
    ) -> None:
        self.lengths = lengths
        self.aa_frequencies = aa_frequencies
        self.max_candidates = max_candidates
        self.random_seed = random_seed

    def generate(self) -> List[Tuple[str, str, str]]:
        """返回 [(sequence, 'stochastic', 'stochastic'), ...]"""
        rng = random.Random(self.random_seed)
        letters = list(self.aa_frequencies.keys())
        weights = [self.aa_frequencies[a] for a in letters]
        out = []
        seen: Set[str] = set()
        target = self.max_candidates
        per_length = max(1, target // len(self.lengths))
        for L in self.lengths:
            for _ in range(per_length):
                seq = "".join(rng.choices(letters, weights=weights, k=L))
                if seq not in seen:
                    seen.add(seq)
                    out.append((seq, "stochastic", "stochastic"))
                if len(out) >= target:
                    return out
        return out


class CustomImporter:
    """从 CSV 导入用户自定义 linker。CSV 需有 sequence 列，可选 class、template_name。"""

    def __init__(self, csv_path: str | Path) -> None:
        self.csv_path = Path(csv_path)

    def load(self) -> List[Tuple[str, str, str]]:
        """返回 [(sequence, class, template_name), ...]"""
        import csv

        if not self.csv_path.exists():
            return []
        out = []
        with self.csv_path.open("r", encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                seq = (row.get("sequence") or "").strip().upper()
                if not seq or not is_standard_sequence(seq):
                    continue
                cls = (row.get("class") or row.get("class_type") or "custom").strip()
                name = (row.get("template_name") or "custom").strip()
                out.append((seq, cls, name))
        return out


class FilterAndAnnotator:
    """去重、过滤不合规序列并标注 linker_id, length, class, template_name。"""

    def __init__(self, constraints: Dict[str, Any]) -> None:
        self.constraints = constraints
        self.max_hydrophobic_run = int(constraints.get("max_hydrophobic_run", 4))
        self.disallow_cys = constraints.get("disallow_cys", True)
        self.max_cys = int(constraints.get("max_cys", 1))
        self.max_positive_fraction = float(constraints.get("max_positive_fraction", 0.25))
        self.forbid_motifs = constraints.get("forbid_motifs") or []

    def _hydrophobic_run_ok(self, seq: str) -> bool:
        run = 0
        for a in seq:
            if a in HYDROPHOBIC:
                run += 1
                if run > self.max_hydrophobic_run:
                    return False
            else:
                run = 0
        return True

    def _cys_ok(self, seq: str) -> bool:
        c = seq.count("C")
        if self.disallow_cys:
            return c == 0
        return c <= self.max_cys

    def _positive_ok(self, seq: str) -> bool:
        if not seq:
            return True
        pos_count = sum(1 for a in seq if a in POSITIVE)
        return pos_count / len(seq) <= self.max_positive_fraction

    def _motifs_ok(self, seq: str) -> bool:
        for motif in self.forbid_motifs:
            try:
                if re.search(motif, seq):
                    return False
            except re.error:
                continue
        return True

    def filter_and_annotate(
        self, rows: List[Tuple[str, str, str]]
    ) -> List[Dict[str, Any]]:
        """输入 (sequence, class, template_name)，输出去重且通过规则的记录列表。"""
        seen_seqs: Set[str] = set()
        result = []
        for seq, cls, template_name in rows:
            if seq in seen_seqs:
                continue
            if not self._hydrophobic_run_ok(seq):
                continue
            if not self._cys_ok(seq):
                continue
            if not self._positive_ok(seq):
                continue
            if not self._motifs_ok(seq):
                continue
            seen_seqs.add(seq)
            linker_id = hashlib.sha1(seq.encode()).hexdigest()[:12]
            result.append(
                {
                    "linker_id": linker_id,
                    "sequence": seq,
                    "length": len(seq),
                    "class": cls,
                    "template_name": template_name,
                }
            )
        return result


def build_library(
    config: Dict[str, Any],
    custom_csv_path: Optional[str | Path] = None,
    templates_path: Optional[str | Path] = None,
) -> List[Dict[str, Any]]:
    """根据 config 与可选 custom/templates 路径，生成并过滤 linker 库。"""
    lib_cfg = config.get("linker_library", {})
    run_cfg = config.get("run", {})
    seed = int(run_cfg.get("random_seed", 12345))
    constraints = lib_cfg.get("constraints") or {}

    all_rows: List[Tuple[str, str, str]] = []

    if lib_cfg.get("enable_curated", True):
        tp = templates_path or lib_cfg.get("templates_file") or "library/linker_templates.yaml"
        gen = CuratedGenerator(tp)
        all_rows.extend(gen.generate())

    if lib_cfg.get("enable_stochastic", True):
        stoch = lib_cfg.get("stochastic") or {}
        lengths = stoch.get("lengths", [10, 15, 20])
        aa_freq = stoch.get("aa_frequencies") or {"G": 0.4, "S": 0.3, "A": 0.1, "T": 0.1, "P": 0.1}
        max_cand = stoch.get("max_candidates", 5000)
        sg = StochasticGenerator(lengths, aa_freq, max_cand, seed)
        all_rows.extend(sg.generate())

    if lib_cfg.get("enable_custom", True) and custom_csv_path:
        ci = CustomImporter(custom_csv_path)
        all_rows.extend(ci.load())

    filterer = FilterAndAnnotator(constraints)
    records = filterer.filter_and_annotate(all_rows)

    # run.max_linkers：全库（curated+stochastic+custom 去重过滤后）截断上限
    max_linkers = int(run_cfg.get("max_linkers", 0) or 0)
    if max_linkers > 0 and len(records) > max_linkers:
        records = records[:max_linkers]
    return records


def write_library_csv(records: List[Dict[str, Any]], out_path: str | Path) -> None:
    """将 linker 库写入 CSV，列：linker_id, sequence, length, class, template_name。"""
    import csv

    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not records:
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["linker_id", "sequence", "length", "class", "template_name"])
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["linker_id", "sequence", "length", "class", "template_name"],
        )
        w.writeheader()
        w.writerows(records)
