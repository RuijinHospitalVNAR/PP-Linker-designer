"""多参数综合排序：Hard filter + DockQ / Weighted score / Pareto front。"""

from __future__ import annotations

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


# config.weights 中的键 -> 数据帧中候选列名（按优先级取第一个存在的列）
WEIGHT_COLUMN_ALIASES: Dict[str, List[str]] = {
    "dockq": ["DockQ"],
    "irmsd": ["iRMSD", "irmsd_mean"],
    "dg_per_area": ["dG_per_area"],
    "packstat": ["packstat"],
    "hbc_core_rmsd": ["hbc_core_rmsd", "hbc_core_rmsd_mean"],
    "md_contacts_stability": ["interface_contacts_fraction_retained", "interface_contacts_mean"],
}

# 负向指标（越小越好），按数据列名判断；其余参与排序的列默认按正向处理
BACKWARD_COLUMNS = {"iRMSD", "irmsd_mean", "dG_per_area", "hbc_core_rmsd", "hbc_core_rmsd_mean"}


def rank_weighted(
    df: pd.DataFrame,
    weights: Dict[str, float],
) -> pd.DataFrame:
    """
    Weighted score = sum_i w_i * normalized(metric_i)。
    方向由权重符号编码：正向指标（DockQ, packstat, md contacts）正权重奖励高值；
    负向指标（iRMSD, dG_per_area, hbc_core_rmsd）建议用负权重（惩罚高值）。
    若负向指标配了正权重，则自动做 1-n 反转，使"值越小分越高"，
    避免"反转 + 负权重"双重取反导致排序颠倒。
    config 权重键（小写）通过 WEIGHT_COLUMN_ALIASES 映射到数据列名；
    缺失列跳过该权重；NaN 值以中性分 0.5 计入（不会因缺数据得分最高或最低）。
    """
    out = df.copy()
    score = np.zeros(len(out))

    for key, w in weights.items():
        if key == "mode" or w == 0:
            continue
        column = next(
            (c for c in WEIGHT_COLUMN_ALIASES.get(key, [key]) if c in out.columns),
            None,
        )
        if column is None:
            continue
        s = out[column].astype(float)
        n = normalize_minmax(s)
        if column in BACKWARD_COLUMNS and w > 0:
            n = 1.0 - n  # 负向指标配正权重时才反转，保证"越小越好"
        score += w * n.fillna(0.5).values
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
