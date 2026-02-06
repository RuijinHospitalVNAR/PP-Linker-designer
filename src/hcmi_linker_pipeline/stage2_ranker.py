"""Stage 2：合并 Rosetta/DockQ/HBc RMSD，应用 HBc 约束，排序并输出 top_for_md。"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Tuple

import pandas as pd


def apply_stage2_annotations(
    df: pd.DataFrame,
    filters: Dict[str, Any],
) -> pd.DataFrame:
    """
    为每条候选标注 HBc 通过等级：strict_pass (RMSD<1), loose_pass (1<=RMSD<2), fail。
    """
    s2 = filters.get("stage2", {})
    rmsd_strict = float(s2.get("hbc_core_rmsd_strict_max", 1.0))
    rmsd_loose = float(s2.get("hbc_core_rmsd_loose_max", 2.0))

    def level(rmsd):
        if pd.isna(rmsd):
            return "unknown"
        r = float(rmsd)
        if r < rmsd_strict:
            return "strict_pass"
        if r < rmsd_loose:
            return "loose_pass"
        return "fail"

    if "hbc_core_rmsd" not in df.columns:
        df["hbc_core_rmsd"] = float("nan")
    df["hbc_pass_level"] = df["hbc_core_rmsd"].map(level)
    return df


def select_top_for_md(
    stage2_ranked: pd.DataFrame,
    top_n: int = 100,
    prefer_strict: bool = True,
) -> pd.DataFrame:
    """从 stage2_ranked 中选 Top N，优先 strict_pass。"""
    if "hbc_pass_level" not in stage2_ranked.columns:
        stage2_ranked = apply_stage2_annotations(stage2_ranked, {"stage2": {}})
    df = stage2_ranked.copy()
    if "rank_score" in df.columns:
        df = df.sort_values("rank_score", ascending=False)
    elif "DockQ" in df.columns:
        df = df.sort_values("DockQ", ascending=False)
    if prefer_strict:
        strict = df[df["hbc_pass_level"] == "strict_pass"]
        loose = df[df["hbc_pass_level"] == "loose_pass"]
        rest = df[~df["hbc_pass_level"].isin(("strict_pass", "loose_pass"))]
        ordered = pd.concat([strict, loose, rest], ignore_index=True)
    else:
        ordered = df
    return ordered.head(top_n)


def merge_stage2_results(
    stage1_pass_df: pd.DataFrame,
    rosetta_metrics: List[Dict[str, Any]],
    dockq_metrics: List[Dict[str, Any]],
    hbc_rmsd_metrics: List[Dict[str, Any]],
) -> pd.DataFrame:
    """按 candidate_id 合并 Stage1 通过表与 Rosetta、DockQ、HBc RMSD 结果。"""
    base = stage1_pass_df.copy()
    rosetta_df = pd.DataFrame(rosetta_metrics) if rosetta_metrics else None
    dockq_df = pd.DataFrame(dockq_metrics) if dockq_metrics else None
    hbc_df = pd.DataFrame(hbc_rmsd_metrics) if hbc_rmsd_metrics else None
    for sub in (rosetta_df, dockq_df, hbc_df):
        if sub is None or "candidate_id" not in sub.columns:
            continue
        extra = [c for c in sub.columns if c != "candidate_id"]
        base = base.merge(sub[["candidate_id"] + extra], on="candidate_id", how="left")
    return base


def write_stage2_outputs(
    merged_df: pd.DataFrame,
    config: Dict[str, Any],
    results_dir: Path,
    top_n: int = 100,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """写入 stage2_ranked.csv 与 top_for_md.csv。"""
    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)

    ranked = apply_stage2_annotations(merged_df, config.get("filters", {}))
    ranked_path = results_dir / "stage2_ranked.csv"
    ranked.to_csv(ranked_path, index=False)

    top_df = select_top_for_md(ranked, top_n=top_n)
    top_path = results_dir / "top_for_md.csv"
    top_df.to_csv(top_path, index=False)

    return ranked, top_df
