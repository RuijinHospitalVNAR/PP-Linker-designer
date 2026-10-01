"""Stage 1：AF3 置信度硬阈值筛选，输出 stage1_pass / stage1_fail 及 fail_reason。

缺失/NaN 指标一律判 fail（AF3 是本阶段必选核心步骤，指标缺失说明预测未产出，
不能默认通过）。占位模式（未配置 AF3）下 stage1_pass 预期为空。
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd


def _as_float(value: Any) -> Optional[float]:
    """把指标值安全转为 float；缺失/不可解析/NaN 返回 None。"""
    if value is None:
        return None
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(f):
        return None
    return f


def apply_stage1_filters(
    row: Dict[str, Any],
    filters: Dict[str, Any],
) -> Tuple[bool, List[str]]:
    """
    对单条候选应用 Stage1 阈值。返回 (是否通过, fail_reasons 列表)。
    row 应包含: structured_region_pLDDT, pTM, ipTM, PAE_interface_mean 等。
    指标缺失（None/NaN）时记录 missing 原因并判 fail。
    """
    reasons = []
    s = filters.get("stage1", {})
    plddt_min = float(s.get("structured_plddt_min", 80.0))
    ptm_min = float(s.get("ptm_min", 0.45))
    iptm_min = float(s.get("iptm_min", 0.45))
    pae_max = float(s.get("pae_interface_max", 12.5))

    plddt = _as_float(row.get("structured_region_pLDDT"))
    if plddt is None:
        plddt = _as_float(row.get("pLDDT_mean"))
    if plddt is None:
        reasons.append("missing structured_region_pLDDT (AF3 metrics unavailable)")
    elif plddt < plddt_min:
        reasons.append(f"structured_pLDDT={plddt:.1f}<{plddt_min}")

    ptm = _as_float(row.get("pTM"))
    if ptm is None:
        reasons.append("missing pTM (AF3 metrics unavailable)")
    elif ptm < ptm_min:
        reasons.append(f"pTM={ptm:.3f}<{ptm_min}")

    iptm = _as_float(row.get("ipTM"))
    if iptm is None:
        reasons.append("missing ipTM (AF3 metrics unavailable)")
    elif iptm < iptm_min:
        reasons.append(f"ipTM={iptm:.3f}<{iptm_min}")

    pae = _as_float(row.get("PAE_interface_mean"))
    if pae is None:
        reasons.append("missing PAE_interface_mean (AF3 metrics unavailable)")
    elif pae > pae_max:
        reasons.append(f"PAE_interface_mean={pae:.1f}>{pae_max}")

    return (len(reasons) == 0, reasons)


def run_stage1_filter(
    af3_metrics_df: pd.DataFrame,
    config: Dict[str, Any],
    results_dir: Path,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    对 af3_metrics_df（含 candidate_id 与各 AF3 指标）做 Stage1 筛选，
    写出 stage1_pass.csv 与 stage1_fail.csv（含 fail_reason）。
    """
    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)

    filters = config.get("filters", {})
    pass_rows = []
    fail_rows = []

    for _, row in af3_metrics_df.iterrows():
        d = row.to_dict()
        ok, reasons = apply_stage1_filters(d, filters)
        d["fail_reason"] = "; ".join(reasons) if reasons else ""
        if ok:
            pass_rows.append(d)
        else:
            fail_rows.append(d)

    pass_df = pd.DataFrame(pass_rows)
    fail_df = pd.DataFrame(fail_rows)

    pass_path = results_dir / "stage1_pass.csv"
    fail_path = results_dir / "stage1_fail.csv"
    # 空表也要写出表头，避免下游 read_csv 报 EmptyDataError
    pass_cols = list(af3_metrics_df.columns) + ["fail_reason"]
    pass_df.reindex(columns=pass_cols).to_csv(pass_path, index=False)
    fail_df.reindex(columns=pass_cols).to_csv(fail_path, index=False)

    return pass_df, fail_df
