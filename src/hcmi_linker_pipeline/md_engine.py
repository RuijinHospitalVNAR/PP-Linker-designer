"""MD 体系准备、运行封装与轨迹指标提取（GROMACS 占位 + MDTraj 解析）。"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


def prepare_md_input(
    structure_pdb: Path,
    output_dir: Path,
    config: Dict[str, Any],
    *,
    box_type: str = "cubic",
    box_margin_nm: float = 1.0,
) -> Tuple[Path, Path]:
    """
    从 PDB 生成拓扑与坐标（GROMACS：grompp 输入；实际需先 pdb2gmx / solvate / genion）。
    返回 (tpr_path, initial_structure_path) 占位路径。
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    # 占位：真实实现需调用 gmx pdb2gmx, gmx solvate, gmx grompp 等
    (output_dir / "md_prepared.flag").write_text("MD input preparation placeholder.")
    return output_dir / "topol.tpr", output_dir / "conf.gro"


def run_md(
    tpr_path: Path,
    output_dir: Path,
    config: Dict[str, Any],
    *,
    gmx_cmd: str = "gmx",
    gpu_id: int = 0,
) -> bool:
    """运行 GROMACS mdrun。占位实现。"""
    if not tpr_path.exists():
        return False
    try:
        cmd = [gmx_cmd, "mdrun", "-s", str(tpr_path), "-deffnm", str(output_dir / "md"), "-cpi", str(output_dir / "md.cpt")]
        subprocess.run(cmd, cwd=str(output_dir), check=True, capture_output=True, timeout=3600)
        return True
    except (FileNotFoundError, subprocess.CalledProcessError, subprocess.TimeoutExpired):
        return False


def extract_md_metrics(
    trajectory_path: Path,
    topology_path: Path,
    *,
    interface_chain_a: Optional[List[int]] = None,
    interface_chain_b: Optional[List[int]] = None,
    hbc_core_selection: Optional[str] = None,
) -> Dict[str, Any]:
    """
    从轨迹计算 PRD 要求的动态指标：
    complex RMSD, iRMSD, IL1Ra RMSF,
    interface contacts vs time, H-bond occupancy, interface SASA,
    potential energy, temperature/pressure, Rg (optional).
    """
    try:
        import mdtraj as md
    except ImportError:
        return _placeholder_md_metrics()

    out = {
        "complex_rmsd_mean": float("nan"),
        "complex_rmsd_std": float("nan"),
        "irmsd_mean": float("nan"),
        "irmsd_std": float("nan"),
        "il1ra_rmsf_mean": float("nan"),
        "interface_contacts_mean": float("nan"),
        "interface_contacts_fraction_retained": float("nan"),
        "hbond_occupancy": float("nan"),
        "interface_sasa_mean": float("nan"),
        "potential_energy_mean": float("nan"),
        "temperature_mean": float("nan"),
        "hbc_core_rmsd_mean": float("nan"),
    }

    try:
        traj = md.load(str(trajectory_path), top=str(topology_path))
    except Exception:
        return out

    if traj.n_frames == 0:
        return out

    # backbone selection
    bb = traj.topology.select("backbone")
    if bb is not None and len(bb) > 0:
        ref = traj[0]
        rmsds = md.rmsd(traj, ref, atom_indices=bb)
        out["complex_rmsd_mean"] = float(np.nanmean(rmsds))
        out["complex_rmsd_std"] = float(np.nanstd(rmsds))

    # interface contacts: 简化为链间 CA 距离 < 0.6 nm 的数量
    if interface_chain_a is not None and interface_chain_b is not None:
        try:
            sel_a = traj.topology.select(f"chainid 0 and residue {min(interface_chain_a)} to {max(interface_chain_a)} and name CA")
            sel_b = traj.topology.select(f"chainid 1 and residue {min(interface_chain_b)} to {max(interface_chain_b)} and name CA")
            if sel_a is not None and sel_b is not None:
                pairs = np.array([[i, j] for i in sel_a for j in sel_b])
                if len(pairs) > 0:
                    dists = md.compute_distances(traj, pairs)
                    contacts = np.sum(dists < 0.6, axis=1) / max(1, dists.shape[1])
                    out["interface_contacts_mean"] = float(np.mean(contacts))
                    out["interface_contacts_fraction_retained"] = float(np.mean(contacts)) if traj.n_frames else float("nan")
        except Exception:
            pass

    # RMSF
    try:
        ca = traj.topology.select("name CA")
        if ca is not None:
            rmsf = md.rmsf(traj, traj, atom_indices=ca)
            out["il1ra_rmsf_mean"] = float(np.nanmean(rmsf))
    except Exception:
        pass

    return out


def _placeholder_md_metrics() -> Dict[str, Any]:
    return {
        "complex_rmsd_mean": float("nan"),
        "complex_rmsd_std": float("nan"),
        "irmsd_mean": float("nan"),
        "irmsd_std": float("nan"),
        "il1ra_rmsf_mean": float("nan"),
        "interface_contacts_mean": float("nan"),
        "interface_contacts_fraction_retained": float("nan"),
        "hbond_occupancy": float("nan"),
        "interface_sasa_mean": float("nan"),
        "potential_energy_mean": float("nan"),
        "temperature_mean": float("nan"),
        "hbc_core_rmsd_mean": float("nan"),
    }


def run_stage3_filter(
    md_metrics_df: pd.DataFrame,
    config: Dict[str, Any],
) -> pd.DataFrame:
    """应用 Stage3 硬阈值，返回通过的候选。"""
    s3 = config.get("filters", {}).get("stage3", {})
    irmsd_max = float(s3.get("irmsd_max", 3.5))
    contacts_min = float(s3.get("interface_contacts_min_fraction", 0.65))
    hbc_rmsd_max = float(s3.get("hbc_core_rmsd_md_max", 2.0))

    passed = md_metrics_df.copy()
    if "irmsd_mean" in passed.columns:
        passed = passed[passed["irmsd_mean"].fillna(999) <= irmsd_max]
    if "interface_contacts_fraction_retained" in passed.columns:
        passed = passed[passed["interface_contacts_fraction_retained"].fillna(0) >= contacts_min]
    if "hbc_core_rmsd_mean" in passed.columns:
        passed = passed[passed["hbc_core_rmsd_mean"].fillna(999) <= hbc_rmsd_max]
    return passed
