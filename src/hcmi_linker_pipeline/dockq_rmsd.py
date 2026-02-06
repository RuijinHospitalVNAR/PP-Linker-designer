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
    chain_id: str = "A",
    residue_range: Optional[Tuple[int, int]] = None,
) -> float:
    """
    计算 model 中 HBc core 区 backbone 相对 reference 的 RMSD。
    若无 PDB 解析库则返回 nan；可后续用 MDTraj 等实现。
    """
    try:
        import mdtraj as md
    except ImportError:
        return float("nan")
    t_ref = md.load(str(reference_pdb))
    t_mod = md.load(str(model_pdb))
    sel = "chainid 0 and backbone"  # 简化：第一条链 backbone
    try:
        ref_atoms = t_ref.topology.select(sel)
        mod_atoms = t_mod.topology.select(sel)
        if ref_atoms is None or mod_atoms is None or len(ref_atoms) != len(mod_atoms):
            return float("nan")
        r = backbone_rmsd(t_ref.xyz[0][ref_atoms], t_mod.xyz[0][mod_atoms])
        return r
    except Exception:
        return float("nan")
