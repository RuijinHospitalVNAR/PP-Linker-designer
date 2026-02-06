"""从 AF3 输出解析 pLDDT、pTM、ipTM、PAE 及衍生指标。"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np


def load_af3_json(result_dir: Path) -> Optional[Dict[str, Any]]:
    """加载 AF3 结果目录下的 JSON（通常包含 plddt、pae 等）。"""
    for name in ("scores", "scores_model_1", "model_scores", "ranking_debug"):
        p = result_dir / f"{name}.json"
        if p.exists():
            with p.open("r", encoding="utf-8") as f:
                return json.load(f)
    for f in result_dir.glob("*.json"):
        with f.open("r", encoding="utf-8") as fp:
            data = json.load(fp)
        if isinstance(data, dict) and ("plddt" in data or "pTM" in data or "pae" in data.lower()):
            return data
    return None


def load_pae_matrix(result_dir: Path) -> Optional[np.ndarray]:
    """从 AF3 输出目录加载 PAE 矩阵（NxN）。可能来自 JSON 或 npz。"""
    j = load_af3_json(result_dir)
    if j is None:
        return None
    if "pae" in j:
        return np.asarray(j["pae"])
    if "predicted_aligned_error" in j:
        return np.asarray(j["predicted_aligned_error"])
    for key in j:
        if "pae" in key.lower() and isinstance(j[key], (list, np.ndarray)):
            return np.asarray(j[key])
    return None


def get_region_mask(length: int, exclude_start: int, exclude_end: int) -> np.ndarray:
    """生成结构化区域 mask：exclude_start 到 exclude_end 为 linker/尾部，不计入。"""
    mask = np.ones(length, dtype=bool)
    if exclude_start < length and exclude_end > 0:
        mask[exclude_start:exclude_end] = False
    return mask


def structured_region_plddt(
    plddt_per_residue: np.ndarray,
    linker_start: int,
    linker_end: int,
    tail_start: Optional[int] = None,
) -> float:
    """计算去除 linker 及无序尾部的 pLDDT 均值。"""
    mask = np.ones(len(plddt_per_residue), dtype=bool)
    mask[linker_start:linker_end] = False
    if tail_start is not None and tail_start < len(plddt_per_residue):
        mask[tail_start:] = False
    if not np.any(mask):
        return 0.0
    return float(np.mean(plddt_per_residue[mask]))


def pae_interface_mean(
    pae: np.ndarray,
    chain1_indices: List[int],
    chain2_indices: List[int],
) -> float:
    """PAE 接口均值：链1 对 链2 的残基对 PAE 均值。"""
    if pae is None or pae.size == 0 or not chain1_indices or not chain2_indices:
        return 0.0
    vals = []
    for i in chain1_indices:
        for j in chain2_indices:
            if i < pae.shape[0] and j < pae.shape[1]:
                vals.append(pae[i, j])
    return float(np.mean(vals)) if vals else 0.0


def parse_af3_metrics(
    result_dir: Path,
    *,
    linker_start: int = 0,
    linker_end: int = 0,
    chain_a_length: Optional[int] = None,
    chain_b_length: Optional[int] = None,
    interface_chain_a_residues: Optional[List[int]] = None,
    interface_chain_b_residues: Optional[List[int]] = None,
) -> Dict[str, float]:
    """
    从 AF3 结果目录解析指标。
    返回 dict: pLDDT_mean, pTM, ipTM, structured_region_pLDDT, PAE_interface_mean 等。
    """
    out = {
        "pLDDT_mean": float("nan"),
        "pTM": float("nan"),
        "ipTM": float("nan"),
        "structured_region_pLDDT": float("nan"),
        "PAE_interface_mean": float("nan"),
    }

    j = load_af3_json(result_dir)
    if j is None:
        return out

    if "plddt" in j:
        plddt = j["plddt"]
        if isinstance(plddt, list):
            plddt = np.array(plddt)
        else:
            plddt = np.asarray(plddt)
        out["pLDDT_mean"] = float(np.mean(plddt))
        if linker_end > linker_start and len(plddt) >= linker_end:
            out["structured_region_pLDDT"] = structured_region_plddt(
                plddt, linker_start, linker_end, tail_start=None
            )
        else:
            out["structured_region_pLDDT"] = out["pLDDT_mean"]
    elif "pLDDT" in j:
        plddt = np.asarray(j["pLDDT"])
        out["pLDDT_mean"] = float(np.mean(plddt))
        out["structured_region_pLDDT"] = out["pLDDT_mean"]

    for key in ("pTM", "ptm", "p_tm"):
        if key in j:
            out["pTM"] = float(j[key])
            break
    for key in ("ipTM", "iptm", "i_ptm"):
        if key in j:
            out["ipTM"] = float(j[key])
            break

    pae = load_pae_matrix(result_dir)
    if pae is not None and interface_chain_a_residues and interface_chain_b_residues:
        out["PAE_interface_mean"] = pae_interface_mean(
            pae, interface_chain_a_residues, interface_chain_b_residues
        )
    elif pae is not None and pae.size > 0:
        out["PAE_interface_mean"] = float(np.mean(pae))

    return out
