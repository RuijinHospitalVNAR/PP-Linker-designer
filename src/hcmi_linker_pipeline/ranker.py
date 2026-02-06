"""多参数综合排序：Hard filter + DockQ / Weighted score / Pareto front。"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


def normalize_minmax(series: pd.Series) -> pd.Series:
    """Min-max 归一化到 [0,1]。"""
    s = series.astype(float)
    mn, mx = s.min(), s.max()
    if mx == mn or pd.isna(mn):
        return pd.Series(0.5, index=series.index)
    return (s - mn) / (mx - mn)


def normalize_zscore(series: pd.Series) -> pd.Series:
    """Z-score 归一化（均值 0，标准差 1）。"""
    s = series.astype(float)
    m, std = s.mean(), s.std()
    if std == 0 or pd.isna(std):
        return pd.Series(0.0, index=series.index)
    return (s - m) / std


def rank_hard_filter_dockq(
    df: pd.DataFrame,
    filters_applied: bool = True,
) -> pd.DataFrame:
    """应用硬阈值后按 DockQ 降序排序。"""
    out = df.copy()
    if "DockQ" not in out.columns:
        out["rank_score"] = 0.0
        return out.sort_values("rank_score", ascending=False)
    out["rank_score"] = out["DockQ"].fillna(0)
    out["rank_mode"] = "hard+DockQ"
    return out.sort_values("rank_score", ascending=False)


def rank_weighted(
    df: pd.DataFrame,
    weights: Dict[str, float],
) -> pd.DataFrame:
    """
    Weighted score = sum_i w_i * normalized(metric_i)。
    正向指标（DockQ, packstat, md_contacts）：归一化后直接乘权重；
    负向指标（iRMSD, dG_per_area, hbc_core_rmsd）：归一化后取负再乘权重。
    """
    out = df.copy()
    score = np.zeros(len(out))
    forward = {"DockQ", "packstat", "interface_contacts_fraction_retained", "interface_contacts_mean"}
    backward = {"iRMSD", "irmsd_mean", "dG_per_area", "hbc_core_rmsd", "hbc_core_rmsd_mean"}

    for key, w in weights.items():
        if key == "mode" or w == 0:
            continue
        if key not in out.columns:
            continue
        s = out[key].astype(float)
        n = normalize_minmax(s)
        if key in backward:
            n = 1.0 - n  # 越小越好 -> 取反后越大越好
        score += w * n.fillna(0).values
    out["rank_score"] = score
    out["rank_mode"] = "weighted"
    return out.sort_values("rank_score", ascending=False)


def _pareto_dominates(a: np.ndarray, b: np.ndarray, maximize: List[bool]) -> bool:
    """a 是否支配 b（在所有维度上不差且至少一维更好）。"""
    assert len(a) == len(b) == len(maximize)
    better = False
    for i, (va, vb) in enumerate(zip(a, b)):
        if maximize[i]:
            if va < vb:
                return False
            if va > vb:
                better = True
        else:
            if va > vb:
                return False
            if va < vb:
                better = True
    return better


def rank_pareto(
    df: pd.DataFrame,
    objectives: List[Tuple[str, bool]],
) -> pd.DataFrame:
    """
    objectives: [(column_name, maximize), ...]，如 [("DockQ", True), ("dG_per_area", False)]。
    输出 pareto_rank（1 为前沿，2 为第二层…）。
    """
    out = df.copy()
    cols = [c for c, _ in objectives if c in out.columns]
    max_flags = [m for c, m in objectives if c in out.columns]
    if not cols:
        out["pareto_rank"] = 1
        out["rank_mode"] = "pareto"
        return out

    mat = out[cols].astype(float).fillna(0).values
    n = len(mat)
    dominated_count = [0] * n
    dominators = [[] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            if _pareto_dominates(mat[j], mat[i], max_flags):
                dominated_count[i] += 1
                dominators[i].append(j)

    rank = [0] * n
    front = 1
    remaining = set(range(n))
    while remaining:
        layer = [i for i in remaining if dominated_count[i] == 0]
        for i in layer:
            rank[i] = front
            remaining.discard(i)
        for i in layer:
            for j in remaining:
                if _pareto_dominates(mat[i], mat[j], max_flags):
                    dominated_count[j] -= 1
        front += 1
    out["pareto_rank"] = rank
    out["rank_score"] = -np.array(rank)  # 便于统一按 rank_score 降序
    out["rank_mode"] = "pareto"
    return out.sort_values("rank_score", ascending=False)


def run_ranker(
    master_df: pd.DataFrame,
    config: Dict[str, Any],
    *,
    md_df: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    """根据 config.weights.mode 选择排序方式并返回排序后的 DataFrame。"""
    merged = master_df.copy()
    if md_df is not None and not md_df.empty and "candidate_id" in md_df.columns:
        extra = [c for c in md_df.columns if c != "candidate_id"]
        merged = merged.merge(md_df[["candidate_id"] + extra], on="candidate_id", how="left")

    mode = config.get("weights", {}).get("mode", "weighted")
    if mode == "hard+DockQ" or mode == "hard filter + DockQ":
        return rank_hard_filter_dockq(merged)
    if mode == "pareto":
        objectives = [
            ("DockQ", True),
            ("dG_per_area", False),
            ("hbc_core_rmsd", False),
            ("interface_contacts_fraction_retained", True),
        ]
        return rank_pareto(merged, objectives)
    weights = config.get("weights", {})
    return rank_weighted(merged, weights)
