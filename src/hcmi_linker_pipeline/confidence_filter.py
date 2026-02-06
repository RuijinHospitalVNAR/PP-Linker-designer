"""Stage 1：AF3 置信度硬阈值筛选，输出 stage1_pass / stage1_fail 及 fail_reason。"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Tuple

import pandas as pd


def apply_stage1_filters(
    row: Dict[str, Any],
    filters: Dict[str, Any],
) -> Tuple[bool, List[str]]:
    """
    对单条候选应用 Stage1 阈值。返回 (是否通过, fail_reasons 列表)。
    row 应包含: structured_region_pLDDT, pTM, ipTM, PAE_interface_mean 等。
    """
    reasons = []
    s = filters.get("stage1", {})
    plddt_min = float(s.get("structured_plddt_min", 80.0))
    ptm_min = float(s.get("ptm_min", 0.45))
    iptm_min = float(s.get("iptm_min", 0.45))
    pae_max = float(s.get("pae_interface_max", 12.5))

    plddt = row.get("structured_region_pLDDT", row.get("pLDDT_mean")) or 0
    if plddt < plddt_min:
        reasons.append(f"structured_pLDDT={plddt:.1f}<{plddt_min}")
    ptm = row.get("pTM") or 0
    if ptm < ptm_min:
        reasons.append(f"pTM={ptm:.3f}<{ptm_min}")
    iptm = row.get("ipTM") or 0
    if iptm < iptm_min:
        reasons.append(f"ipTM={iptm:.3f}<{iptm_min}")
    pae = row.get("PAE_interface_mean")
    if pae is not None and pae > pae_max:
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
    if pass_rows:
        pass_df.to_csv(pass_path, index=False)
    else:
        pass_df.to_csv(pass_path, index=False)
    if fail_rows:
        fail_df.to_csv(fail_path, index=False)
    else:
        fail_df.to_csv(fail_path, index=False)

    return pass_df, fail_df
