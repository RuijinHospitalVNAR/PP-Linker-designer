"""MD 体系准备、运行封装与轨迹指标提取（GROMACS 占位 + MDTraj 解析）。"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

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
    """运行 GROMACS mdrun。占位实现（真实流程需 pdb2gmx/solvate/genion 产出的 tpr）。"""
    engine = (config.get("md", {}) or {}).get("engine", "gromacs")
    if engine != "gromacs":
        raise NotImplementedError(
            f"MD engine '{engine}' 尚未支持，当前仅支持 'gromacs'。"
        )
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
    interface_residue_range_a: Optional[Tuple[int, int]] = None,
    interface_residue_range_b: Optional[Tuple[int, int]] = None,
    hbc_core_residue_range: Optional[Tuple[int, int]] = None,
    il1ra_residue_range: Optional[Tuple[int, int]] = None,
    contact_cutoff_nm: float = 0.6,
    expensive_stride: int = 10,
) -> Dict[str, Any]:
    """
    从轨迹计算动态指标。

    所有残基区间均为 0-based 全局残基索引（mdtraj 顺序编号，链内残基连续编号）：
    - interface_residue_range_a: chain 0 中的接口段（cleaved 构建中为 IL1Ra 段）
    - interface_residue_range_b: chain 1 接口段（IL1R1 全链，全局索引需加 chain 0 长度）
    - hbc_core_residue_range: chain 0 的 HBc 段（构建起点，即 [0, hbc_len)）
    - il1ra_residue_range: chain 0 的 IL1Ra 段

    指标：
    - complex_rmsd / irmsd：相对首帧的 backbone / 接口 CA RMSD（均值与标准差）
    - interface_contacts_mean：每帧接口 CA-CA < cutoff 的对数均值
    - interface_contacts_fraction_retained：每帧 contacts_t/contacts_t0 的均值（相对首帧保留率）
    - hbond_occupancy：接口间氢键数相对首帧的保留率（wernet_nilsson，按 stride 抽帧）
    - interface_sasa_mean：接口残基原子 SASA 之和的均值（shrake_rupley，按 stride 抽帧）
    - hbc_core_rmsd_mean：HBc 段 CA RMSD（相对首帧）均值
    - il1ra_rmsf_mean：IL1Ra 段 CA RMSF 均值
    - potential_energy / temperature：需要 GROMACS 能量文件（.edr），xtc/gro 无法获得，保持 NaN
    """
    try:
        import mdtraj as md
    except ImportError:
        return _placeholder_md_metrics()

    out = _placeholder_md_metrics()

    try:
        traj = md.load(str(trajectory_path), top=str(topology_path))
    except Exception:
        return out

    if traj.n_frames == 0:
        return out

    # backbone selection
    bb = traj.topology.select("backbone")
    if bb is not None and len(bb) > 0:
        rmsds = md.rmsd(traj, traj, frame=0, atom_indices=bb)
        out["complex_rmsd_mean"] = float(np.nanmean(rmsds))
        out["complex_rmsd_std"] = float(np.nanstd(rmsds))

    def _ca_in_range(rng: Optional[Tuple[int, int]]) -> np.ndarray:
        """选残基全局索引 [start, end) 内的 CA 原子。

        注意：不能用 mdtraj DSL 的 "residue N to M"——其匹配的是 PDB resSeq
        （链内编号，链 B 会重新从 1 编号），而非全局残基索引，跨链区间会错选。
        """
        if rng is None:
            return np.array([], dtype=int)
        start, end = int(rng[0]), int(rng[1])
        sel = [
            a.index
            for r in traj.topology.residues
            if start <= r.index < end
            for a in r.atoms
            if a.name == "CA"
        ]
        return np.asarray(sel, dtype=int)

    ca_a = _ca_in_range(interface_residue_range_a)
    ca_b = _ca_in_range(interface_residue_range_b)
    ca_hbc = _ca_in_range(hbc_core_residue_range)
    ca_il1ra = _ca_in_range(il1ra_residue_range)

    def _atoms_in_range(rng: Tuple[int, int]) -> np.ndarray:
        start, end = int(rng[0]), int(rng[1])
        sel = [
            a.index for r in traj.topology.residues if start <= r.index < end for a in r.atoms
        ]
        return np.asarray(sel, dtype=int)

    # 接口 iRMSD（接口 CA 相对首帧）
    iface_ca = np.concatenate([ca_a, ca_b]).astype(int) if (len(ca_a) or len(ca_b)) else np.array([], dtype=int)
    if len(iface_ca) >= 2:
        irmsds = md.rmsd(traj, traj, frame=0, atom_indices=iface_ca)
        out["irmsd_mean"] = float(np.nanmean(irmsds))
        out["irmsd_std"] = float(np.nanstd(irmsds))

    # HBc core RMSD 均值
    if len(ca_hbc) >= 2:
        hbc_rmsds = md.rmsd(traj, traj, frame=0, atom_indices=ca_hbc)
        out["hbc_core_rmsd_mean"] = float(np.nanmean(hbc_rmsds))

    # 接口接触数与相对首帧的保留率（分块计算避免大矩阵）
    if len(ca_a) > 0 and len(ca_b) > 0:
        try:
            pairs = np.array(
                [[i, j] for i in ca_a for j in ca_b], dtype=np.int32
            )
            counts = np.empty(traj.n_frames, dtype=np.int64)
            chunk = 200
            for s in range(0, traj.n_frames, chunk):
                e = min(s + chunk, traj.n_frames)
                dists = md.compute_distances(traj[s:e], pairs)
                counts[s:e] = (dists < contact_cutoff_nm).sum(axis=1)
            out["interface_contacts_mean"] = float(np.mean(counts))
            base = max(1, int(counts[0]))
            out["interface_contacts_fraction_retained"] = float(np.mean(counts / base))
        except Exception:
            pass

    # 接口间氢键保留率（wernet_nilsson，抽帧）；需要拓扑含 bonds
    if interface_residue_range_a is not None and interface_residue_range_b is not None:
        try:
            if traj.topology.n_bonds == 0:
                traj.topology.create_standard_bonds()
            if traj.topology.n_bonds > 0:
                set_a = set(_atoms_in_range(interface_residue_range_a).tolist())
                set_b = set(_atoms_in_range(interface_residue_range_b).tolist())

                def _iface_hbond_count(frame_hbonds) -> int:
                    if frame_hbonds is None or len(frame_hbonds) == 0:
                        return 0
                    n = 0
                    for triple in frame_hbonds:
                        x, _, y = int(triple[0]), int(triple[1]), int(triple[2])
                        if (x in set_a and y in set_b) or (x in set_b and y in set_a):
                            n += 1
                    return n

                sub = traj[:: max(1, expensive_stride)]
                hb_per_frame = md.wernet_nilsson(sub)
                counts_hb = np.array([_iface_hbond_count(f) for f in hb_per_frame])
                base_hb = max(1, int(counts_hb[0])) if len(counts_hb) else 1
                out["hbond_occupancy"] = float(np.mean(counts_hb / base_hb))
            # 无 bonds（如裸 CA 模型/无 CONECT 的 PDB）时保持 NaN
        except Exception:
            pass

    # 接口区 SASA（抽帧）。注意：部分 mdtraj 版本的 shrake_rupley(atom_indices=...)
    # 存在 bug（返回负值），因此全原子计算后按列取子集。
    if interface_residue_range_a is not None and interface_residue_range_b is not None:
        try:
            iface_atoms = np.concatenate(
                [
                    _atoms_in_range(interface_residue_range_a),
                    _atoms_in_range(interface_residue_range_b),
                ]
            ).astype(int)
            if len(iface_atoms) > 0:
                sub = traj[:: max(1, expensive_stride)]
                sasa_all = md.shrake_rupley(sub, mode="atom")
                out["interface_sasa_mean"] = float(
                    np.mean(sasa_all[:, iface_atoms].sum(axis=1))
                )
        except Exception:
            pass

    # IL1Ra 段 CA RMSF（先对首帧对齐）；md.rmsf 签名为 (target, reference, frame=0, ...)
    if len(ca_il1ra) >= 2:
        try:
            ca_all = traj.topology.select("name CA")
            aligned = traj[:]
            aligned.superpose(aligned, frame=0, atom_indices=ca_all)
            rmsf = md.rmsf(aligned, aligned, frame=0, atom_indices=ca_il1ra)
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
