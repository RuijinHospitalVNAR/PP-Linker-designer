"""Stage 2：合并 Rosetta/DockQ/HBc RMSD，应用 HBc/packstat 约束注解（排序与 top_for_md 由 run_stage2 脚本完成）。"""

from __future__ import annotations

from typing import Any, Dict, List

import pandas as pd


def apply_stage2_annotations(
    df: pd.DataFrame,
    filters: Dict[str, Any],
) -> pd.DataFrame:
    """
    为每条候选标注 HBc 通过等级与 packstat 通过等级，并汇总 stage2_fail_reason。

    - HBc 等级：strict_pass (RMSD<strict), loose_pass (strict<=RMSD<loose), fail (RMSD>=loose), unknown (NaN)。
    - packstat 等级：pass (>=packstat_min), fail (<packstat_min), unknown (NaN)。
    - stage2_fail_reason：测得不合格（HBc fail 或 packstat fail）即记录；
      unknown（对应外部工具/模板未配置）不淘汰，仅标注。
    """
    s2 = filters.get("stage2", {})
    rmsd_strict = float(s2.get("hbc_core_rmsd_strict_max", 1.0))
    rmsd_loose = float(s2.get("hbc_core_rmsd_loose_max", 2.0))
    packstat_min = s2.get("packstat_min")

    def level(rmsd):
        if pd.isna(rmsd):
            return "unknown"
        r = float(rmsd)
        if r < rmsd_strict:
            return "strict_pass"
        if r < rmsd_loose:
            return "loose_pass"
        return "fail"

    def packstat_level(v):
        if pd.isna(v):
            return "unknown"
        if packstat_min is None:
            return "not_configured"
        return "pass" if float(v) >= float(packstat_min) else "fail"

    if "hbc_core_rmsd" not in df.columns:
        df["hbc_core_rmsd"] = float("nan")
    if "packstat" not in df.columns:
        df["packstat"] = float("nan")
    df["hbc_pass_level"] = df["hbc_core_rmsd"].map(level)
    df["packstat_pass_level"] = df["packstat"].map(packstat_level)

    def fail_reason(row):
        reasons = []
        if row["hbc_pass_level"] == "fail":
            reasons.append(f"hbc_core_rmsd={row['hbc_core_rmsd']:.2f}>={rmsd_loose}")
        if row["packstat_pass_level"] == "fail":
            reasons.append(f"packstat={row['packstat']:.2f}<{packstat_min}")
        return "; ".join(reasons)

    df["stage2_fail_reason"] = df.apply(fail_reason, axis=1)
    return df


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
