"""DockQ / iRMSD / FNAT / IL1Ra backbone RMSD 计算封装。依赖外部 DockQ 脚本或等价实现。"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np


def run_dockq(
    model_pdb: Path,
    reference_pdb: Path,
    output_dir: Path,
    dockq_script: Optional[str] = None,
) -> Dict[str, float]:
    """
    运行 DockQ 得到 DockQ, iRMSD, FNAT 等。
    若未配置脚本，返回占位 nan。
    """
    out = {"DockQ": float("nan"), "iRMSD": float("nan"), "FNAT": float("nan"), "IL1Ra_backbone_RMSD": float("nan")}
    if model_pdb is None or not Path(model_pdb).exists():
        return out
    if not dockq_script or not Path(dockq_script).exists():
        return out
    try:
        result = subprocess.run(
            [dockq_script, str(model_pdb), str(reference_pdb)],
            cwd=str(output_dir),
            capture_output=True,
            text=True,
            timeout=60,
        )
        if result.returncode != 0:
            return out
        for line in result.stdout.splitlines():
            if "DockQ" in line:
                try:
                    out["DockQ"] = float(line.split()[-1])
                except (ValueError, IndexError):
                    pass
            if "iRMS" in line or "iRMSD" in line:
                try:
                    out["iRMSD"] = float(line.split()[-1])
                except (ValueError, IndexError):
                    pass
            if "Fnat" in line or "FNAT" in line:
                try:
                    out["FNAT"] = float(line.split()[-1])
                except (ValueError, IndexError):
                    pass
    except (FileNotFoundError, subprocess.TimeoutExpired):
        pass
    return out


def backbone_rmsd(
    coords1: np.ndarray,
    coords2: np.ndarray,
) -> float:
    """计算对齐后的 backbone RMSD。coords: (N, 3)。"""
    if coords1.shape != coords2.shape or coords1.size == 0:
        return float("nan")
    # 简单质心对齐
    c1 = coords1 - coords1.mean(axis=0)
    c2 = coords2 - coords2.mean(axis=0)
    H = c1.T @ c2
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1
        R = Vt.T @ U.T
    aligned = (R @ c1.T).T
    diff = aligned - c2
    return float(np.sqrt((diff ** 2).sum() / len(diff)))


def compute_hbc_core_rmsd(
    model_pdb: Path,
    reference_pdb: Path,
    residue_range: Optional[Tuple[int, int]] = None,
    *,
    model_chain: int = 0,
    ref_chain: int = 0,
) -> float:
    """
    计算 model 中 HBc core 区相对 reference 的 CA 原子 RMSD（Kabsch 对齐）。

    residue_range: (start, end) 为 HBc core 在两条链中的 0-based 残基区间
    （模型链为 HBc+linker+cargo 融合链，HBc 段占据前 hbc_len 个残基；
    参考链取其前 hbc_len 个残基）。若为 None，取两条链 CA 数的较小值作为区间。
    """
    try:
        import mdtraj as md
    except ImportError:
        return float("nan")

    try:
        t_ref = md.load(str(reference_pdb))
        t_mod = md.load(str(model_pdb))
    except Exception:
        return float("nan")

    try:
        ref_ca = t_ref.topology.select(f"chainid {ref_chain} and name CA")
        mod_ca = t_mod.topology.select(f"chainid {model_chain} and name CA")
        if residue_range is None:
            n = min(len(ref_ca), len(mod_ca))
            if n == 0:
                return float("nan")
            residue_range = (0, n)
        start, end = int(residue_range[0]), int(residue_range[1])
        # residue 索引为全局顺序索引；用切片取 [start, end) 内该链的 CA
        ref_res_ids = [r.index for r in t_ref.topology.chain(ref_chain).residues]
        mod_res_ids = [r.index for r in t_mod.topology.chain(model_chain).residues]
        ref_sel = [a for a in ref_ca if a in set(ref_res_ids[start:end])]
        mod_sel = [a for a in mod_ca if a in set(mod_res_ids[start:end])]
        if not ref_sel or len(ref_sel) != len(mod_sel):
            return float("nan")
        return backbone_rmsd(t_ref.xyz[0][ref_sel], t_mod.xyz[0][mod_sel])
    except Exception:
        return float("nan")
