"""Stage3：对 top_for_md 候选准备并运行 MD，提取动态指标，应用 Stage3 筛选，输出 final_top_linkers。"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Any, List

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.md_engine import (
    prepare_md_input,
    run_md,
    extract_md_metrics,
    run_stage3_filter,
    _placeholder_md_metrics,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--top-for-md", default=None, help="默认 results/top_for_md.csv")
    parser.add_argument("--skip-run", action="store_true", help="不运行 MD，仅用占位指标做筛选示例")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    cfg = load_config(root / args.config)
    raw = cfg.raw
    paths = raw.get("paths", {})

    results_dir = root / paths.get("results_dir", "results")
    af3_dir = root / paths.get("af3_dir", "af3")
    md_dir = root / paths.get("md_dir", "md")

    top_path = Path(args.top_for_md or str(results_dir / "top_for_md.csv"))
    if not top_path.exists():
        pd.DataFrame(columns=["candidate_id"]).to_csv(results_dir / "final_top_linkers.csv", index=False)
        print("top_for_md.csv not found; wrote empty final_top_linkers.csv")
        return
    top_df = pd.read_csv(top_path)
    md_rows = []

    for _, row in top_df.iterrows():
        cid = row.get("candidate_id")
        if not cid:
            continue
        complex_pdb = af3_dir / cid / "cleaved" / "ranked_0.pdb"
        if not complex_pdb.exists():
            for p in (af3_dir / cid / "cleaved").glob("*.pdb"):
                complex_pdb = p
                break
        out_md = md_dir / cid
        if not args.skip_run:
            prepare_md_input(complex_pdb, out_md, raw)
            run_md(out_md / "topol.tpr", out_md, raw)
            traj_path = out_md / "md.xtc"
            top_path_pdb = out_md / "conf.gro"
            if traj_path.exists() and top_path_pdb.exists():
                metrics = extract_md_metrics(traj_path, top_path_pdb)
            else:
                metrics = _placeholder_md_metrics()
        else:
            metrics = _placeholder_md_metrics()
        md_rows.append({"candidate_id": cid, **metrics})

    md_df = pd.DataFrame(md_rows)
    md_df.to_csv(results_dir / "md_metrics_all.csv", index=False)

    passed = run_stage3_filter(md_df, raw)
    final_path = results_dir / "final_top_linkers.csv"
    passed.to_csv(final_path, index=False)
    print(f"MD metrics -> {results_dir / 'md_metrics_all.csv'}")
    print(f"Stage3 passed: {len(passed)} -> {final_path}")


if __name__ == "__main__":
    main()
