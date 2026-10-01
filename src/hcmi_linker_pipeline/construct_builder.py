"""基于 linker 库与输入序列，拼接 cleaved（HBc–IL1Ra 融合链 × IL1R1）与 dimer（融合链 ×2）构建。

术语约定：HBc 指载体蛋白（Hepatitis B core antigen 衍生支架）；
HCMI 仅作为本 pipeline/融合体系的代号出现在报告标题中。
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

from .ids import compute_candidate_id


def read_fasta_single(path: Path) -> str:
    """读取单条序列的 FASTA，取第一条序列的序列部分（去空白、换行）。"""
    seq = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if seq:
                    return "".join(seq).replace(" ", "")
                continue
            seq.append(line)
    return "".join(seq).replace(" ", "")


def get_config_subset_for_id(raw_config: Dict[str, Any]) -> Dict[str, Any]:
    """用于 candidate_id 的配置子集，保证同一 config 下相同 linker 得到相同 ID。"""
    return {
        "filters": raw_config.get("filters", {}),
        "weights": raw_config.get("weights", {}),
        "run": raw_config.get("run", {}),
    }


def build_cleaved_sequence(
    partial_hbc: str,
    linker: str,
    il1ra: str,
) -> str:
    """Cleaved 构建：partial_HBc + linker + IL1Ra（单链），与 IL1R1 形成复合物。"""
    return partial_hbc + linker + il1ra


def build_dimer_sequences(
    partial_hbc: str,
    linker: str,
    il1ra: str,
) -> List[str]:
    """Dimer 构建：两条相同的链，每链为 partial_HBc + linker + IL1Ra。"""
    chain = partial_hbc + linker + il1ra
    return [chain, chain]


class ConstructBuilder:
    """根据 linker 库与输入 FASTA 批量生成 cleaved / dimer 序列并写入 FASTA。"""

    def __init__(
        self,
        input_dir: Path,
        constructs_dir: Path,
        config_subset: Dict[str, Any],
        *,
        partial_hbc_fasta: str = "HBc.fasta",
        il1ra_fasta: str = "IL1Ra.fasta",
        il1r1_fasta: str = "IL1R1.fasta",
    ) -> None:
        self.input_dir = Path(input_dir)
        self.constructs_dir = Path(constructs_dir)
        self.config_subset = config_subset
        self.partial_hbc_fasta = partial_hbc_fasta
        self.il1ra_fasta = il1ra_fasta
        self.il1r1_fasta = il1r1_fasta

        self._partial_hbc: Optional[str] = None
        self._il1ra: Optional[str] = None
        self._il1r1: Optional[str] = None

    def load_sequences(self) -> None:
        self._partial_hbc = read_fasta_single(self.input_dir / self.partial_hbc_fasta)
        self._il1ra = read_fasta_single(self.input_dir / self.il1ra_fasta)
        self._il1r1 = read_fasta_single(self.input_dir / self.il1r1_fasta)
        if not self._partial_hbc or not self._il1ra:
            raise FileNotFoundError(
                f"需要在 {self.input_dir} 下提供 {self.partial_hbc_fasta} 与 {self.il1ra_fasta}"
            )

    def candidate_id_for_linker(self, linker_sequence: str) -> str:
        return compute_candidate_id(linker_sequence, self.config_subset)

    def write_cleaved_fasta(
        self,
        candidate_id: str,
        chain_a: str,
        chain_b: str,
        *,
        chain_a_name: str = "HBc_IL1Ra",
        chain_b_name: str = "IL1R1",
    ) -> Path:
        """写入 cleaved 复合物两条链的 FASTA（AF3 多链输入格式：多段用 > 分隔）。"""
        out_dir = self.constructs_dir / candidate_id
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / "cleaved.fasta"
        with out_path.open("w", encoding="utf-8") as f:
            f.write(f">{chain_a_name}\n{chain_a}\n")
            f.write(f">{chain_b_name}\n{chain_b}\n")
        return out_path

    def write_dimer_fasta(
        self,
        candidate_id: str,
        chains: List[str],
        *,
        chain_name: str = "HBc_IL1Ra",
    ) -> Path:
        """写入 dimer 两条链的 FASTA。"""
        out_dir = self.constructs_dir / candidate_id
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / "dimer.fasta"
        with out_path.open("w", encoding="utf-8") as f:
            for i, chain in enumerate(chains, 1):
                f.write(f">{chain_name}_chain{i}\n{chain}\n")
        return out_path

    def build_one(self, linker_sequence: str) -> str:
        """为一条 linker 生成 cleaved 与 dimer FASTA，返回 candidate_id。"""
        if self._partial_hbc is None or self._il1ra is None or self._il1r1 is None:
            self.load_sequences()
        cid = self.candidate_id_for_linker(linker_sequence)
        chain_a = build_cleaved_sequence(
            self._partial_hbc,
            linker_sequence,
            self._il1ra,
        )
        chain_b = self._il1r1
        self.write_cleaved_fasta(cid, chain_a, chain_b)

        chains = build_dimer_sequences(
            self._partial_hbc,
            linker_sequence,
            self._il1ra,
        )
        self.write_dimer_fasta(cid, chains)
        return cid

    def build_all(self, linker_records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """linker_records 每项含 sequence（及可选 linker_id）。返回带 candidate_id 的记录。"""
        if not linker_records:
            return []
        self.load_sequences()
        out = []
        for rec in linker_records:
            seq = rec.get("sequence", "").strip()
            if not seq:
                continue
            cid = self.build_one(seq)
            out.append({**rec, "candidate_id": cid})
        return out
