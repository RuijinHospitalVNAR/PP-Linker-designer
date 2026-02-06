"""AF3 预测命令行封装与批处理调度占位。实际运行需本地安装 AF3 并配置路径。"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any, Dict, List, Optional

from .af3_metrics import parse_af3_metrics


def run_af3_single(
    fasta_path: Path,
    output_dir: Path,
    *,
    af3_executable: Optional[str] = None,
    model_preset: str = "multimer",
    use_gpu: bool = True,
) -> bool:
    """
    对单个 FASTA 运行 AF3 预测，结果写入 output_dir。
    若未配置可执行路径或不可用，仅创建占位目录并返回 False（用于断点续跑检测）。
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    if not af3_executable or af3_executable == "/path/to/af3":
        # 占位：不执行真实预测
        (output_dir / "placeholder.txt").write_text(
            "AF3 not configured. Set paths.af3_executable in config.yaml and re-run."
        )
        return False

    cmd = [
        af3_executable,
        f"--fasta_path={fasta_path}",
        f"--output_dir={output_dir}",
        f"--model_preset={model_preset}",
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=3600)
        return True
    except (subprocess.CalledProcessError, FileNotFoundError, subprocess.TimeoutExpired):
        return False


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
        use_gpu=True,
    )
    return out_dir


def collect_af3_metrics_for_candidate(
    candidate_id: str,
    af3_base_dir: Path,
    linker_length: int,
    chain_a_total_length: int,
    chain_b_length: int,
    *,
    interface_a_start: Optional[int] = None,
    interface_a_end: Optional[int] = None,
    interface_b_start: Optional[int] = None,
    interface_b_end: Optional[int] = None,
) -> Dict[str, float]:
    """
    汇总该 candidate 的 cleaved 预测的置信度指标。
    linker 在 chain_a 中的位置假定为 [chain_a_total_length - chain_b_length - linker_length, chain_a_total_length - chain_b_length)。
    """
    base = Path(af3_base_dir) / candidate_id / "cleaved"
    linker_start = max(0, chain_a_total_length - chain_b_length - linker_length)
    linker_end = chain_a_total_length - chain_b_length

    list_a = list(range(interface_a_start, interface_a_end)) if interface_a_start is not None and interface_a_end is not None else []
    list_b = list(range(interface_b_start, interface_b_end)) if interface_b_start is not None and interface_b_end is not None else []
    # 若未指定接口残基，用链尾若干残基作为占位
    if not list_a and chain_a_total_length:
        list_a = list(range(max(0, chain_a_total_length - 50), chain_a_total_length))
    if not list_b and chain_b_length:
        list_b = list(range(max(0, chain_b_length - 50), chain_b_length))

    return parse_af3_metrics(
        base,
        linker_start=linker_start,
        linker_end=linker_end,
        interface_chain_a_residues=list_a,
        interface_chain_b_residues=list_b,
    )
