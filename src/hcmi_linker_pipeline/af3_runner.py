"""AF3 预测命令行封装、输出结构发现与指标汇总。

真实运行需本地安装 AF3 并在 config.yaml 配置：
- 简单调用：``paths.af3_executable``（脚本会收到 --fasta_path/--output_dir）
- 复杂参数（db 路径、模型参数等）：``paths.af3_command_template``，
  支持 ``{fasta}`` / ``{output_dir}`` 占位符，例如::

      af3_command_template: "run_alphafold.sh --db_dir=/data/af3_dbs --fasta_path={fasta} --output_dir={output_dir}"

输出格式兼容：
- AF2 风格：``ranked_0.pdb`` + ``scores.json`` / ``ranking_debug.json``
- AF3 风格：``ranked_0.cif`` + ``summary_confidences.json`` + ``scores/*.json``
  （mmCIF 自动转换为同名 PDB，供 Rosetta / GROMACS / MDTraj 使用）
"""

from __future__ import annotations

import shlex
import subprocess
from pathlib import Path
from typing import Any, Dict, Optional

from .af3_metrics import parse_af3_metrics


class _SafeFormatDict(dict):
    """str.format_map 时未知占位符保持原样，不抛 KeyError。"""

    def __missing__(self, key: str) -> str:
        return "{" + key + "}"


def run_af3_single(
    fasta_path: Path,
    output_dir: Path,
    *,
    af3_executable: Optional[str] = None,
    af3_command_template: Optional[str] = None,
) -> bool:
    """
    对单个 FASTA 运行 AF3 预测，结果写入 output_dir。
    若未配置可执行路径/模板或不可用，仅创建占位目录并返回 False（用于断点续跑检测）。
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if af3_command_template:
        cmd = [
            tok.format_map(_SafeFormatDict(fasta=str(fasta_path), output_dir=str(output_dir)))
            for tok in shlex.split(af3_command_template)
        ]
    elif af3_executable and af3_executable not in ("", "/path/to/af3", "null"):
        # 最小调用；AF3 官方 run_alphafold.sh 通常还需 db/模型路径等参数，
        # 复杂场景请使用 af3_command_template。
        cmd = [
            af3_executable,
            f"--fasta_path={fasta_path}",
            f"--output_dir={output_dir}",
        ]
    else:
        # 占位：不执行真实预测
        (output_dir / "placeholder.txt").write_text(
            "AF3 not configured. Set paths.af3_executable or paths.af3_command_template "
            "in config.yaml and re-run."
        )
        return False

    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=3600)
        return True
    except (subprocess.CalledProcessError, FileNotFoundError, subprocess.TimeoutExpired):
        return False


def cif_to_pdb(cif_path: Path) -> Optional[Path]:
    """把 mmCIF 转换为同名 PDB（缓存复用），失败返回 None。"""
    cif_path = Path(cif_path)
    pdb_path = cif_path.with_suffix(".pdb")
    if pdb_path.exists():
        return pdb_path
    try:
        import MDAnalysis as mda

        u = mda.Universe(str(cif_path))
        u.atoms.write(str(pdb_path))
        return pdb_path
    except Exception:
        return None


def find_af3_structure(result_dir: Path) -> Optional[Path]:
    """
    在 AF3 结果目录中查找模型结构文件。

    查找顺序：ranked_0.pdb > ranked_*.pdb > *.pdb > ranked_0.cif > ranked_*.cif > *.cif。
    mmCIF 会被转换为同名 PDB（Rosetta/GROMACS/MDTraj 需要 PDB 输入）；
    若 CIF 无 PDB 四列坐标（如纯置信度文件）转换失败则返回 None。
    """
    result_dir = Path(result_dir)
    if not result_dir.exists():
        return None
    for pattern in ("ranked_0.pdb", "ranked_*.pdb", "*.pdb"):
        hits = sorted(result_dir.glob(pattern))
        if hits:
            return hits[0]
    for pattern in ("ranked_0.cif", "ranked_*.cif", "*.cif"):
        hits = sorted(result_dir.glob(pattern))
        if hits:
            return cif_to_pdb(hits[0])
    return None


def run_af3_for_candidate(
    candidate_id: str,
    constructs_dir: Path,
    af3_base_dir: Path,
    config: Dict[str, Any],
    *,
    task: str = "cleaved",
) -> Path:
    """
    为单个 candidate 运行 AF3（cleaved 或 dimer），返回结果目录。
    task: "cleaved" | "dimer"
    """
    fasta_name = "cleaved.fasta" if task == "cleaved" else "dimer.fasta"
    fasta_path = Path(constructs_dir) / candidate_id / fasta_name
    out_dir = Path(af3_base_dir) / candidate_id / task
    paths_cfg = config.get("paths", {})
    run_af3_single(
        fasta_path,
        out_dir,
        af3_executable=paths_cfg.get("af3_executable"),
        af3_command_template=paths_cfg.get("af3_command_template"),
    )
    return out_dir


def collect_af3_metrics_for_candidate(
    candidate_id: str,
    af3_base_dir: Path,
    hbc_length: int,
    linker_length: int,
    chain_a_total_length: int,
    chain_b_length: int,
) -> Dict[str, float]:
    """
    汇总该 candidate 的 cleaved 预测的置信度指标。

    chain A = HBc + linker + IL1Ra（长度 hbc_length + linker_length + len(IL1Ra)），
    chain B = IL1R1。AF3 的 pLDDT/PAE 均为按链顺序拼接的全局索引：
    - linker 在 chain A 内占据 [hbc_length, hbc_length + linker_length)
    - 接口 = chain A 的 IL1Ra 段 [hbc_length + linker_length, chain_a_total_length)
      与 chain B 全部残基 [chain_a_total_length, chain_a_total_length + chain_b_length)
    """
    base = Path(af3_base_dir) / candidate_id / "cleaved"
    linker_start = hbc_length
    linker_end = hbc_length + linker_length

    list_a = list(range(linker_end, chain_a_total_length))
    list_b = list(range(chain_a_total_length, chain_a_total_length + chain_b_length))

    return parse_af3_metrics(
        base,
        linker_start=linker_start,
        linker_end=linker_end,
        interface_chain_a_residues=list_a,
        interface_chain_b_residues=list_b,
    )
