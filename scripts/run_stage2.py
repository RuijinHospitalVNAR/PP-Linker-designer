"""Stage2：对 Stage1 通过候选运行 Rosetta 接口分析、DockQ、HBc RMSD，合并并排序，输出 top_for_md。"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Any, List

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.rosetta_interface import (
    run_rosetta_interface_analyzer,
    parse_rosetta_sc,
    extract_interface_metrics,
)
from src.hcmi_linker_pipeline.dockq_rmsd import run_dockq, compute_hbc_core_rmsd
from src.hcmi_linker_pipeline.stage2_ranker import (
    merge_stage2_results,
    write_stage2_outputs,
    apply_stage2_annotations,
)
from src.hcmi_linker_pipeline.ranker import run_ranker


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--stage1-pass", default=None, help="默认 results/stage1_pass.csv")
    parser.add_argument("--top-n", type=int, default=100)
    parser.add_argument("--dockq-script", default=None)
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    cfg = load_config(root / args.config)
    raw = cfg.raw
    paths = raw.get("paths", {})

    results_dir = root / paths.get("results_dir", "results")
    af3_dir = root / paths.get("af3_dir", "af3")
    rosetta_dir = root / paths.get("rosetta_dir", "rosetta")
    input_dir = root / paths.get("input_dir", "input")

    pass_path = args.stage1_pass or str(results_dir / "stage1_pass.csv")
    if not Path(pass_path).exists():
        pd.DataFrame(columns=["candidate_id"]).to_csv(pass_path, index=False)
    stage1_pass = pd.read_csv(pass_path)
    ref_complex = input_dir / "IL1Ra_IL1R1_reference.pdb"
    ref_dimer = input_dir / "HBc_dimer_template.pdb"  # 6txu

    rosetta_rows = []
    dockq_rows = []
    hbc_rows = []

    for _, row in stage1_pass.iterrows():
        cid = row.get("candidate_id")
        if not cid:
            continue
        complex_pdb = af3_dir / cid / "cleaved" / "ranked_0.pdb"
        if not complex_pdb.exists():
            for p in (af3_dir / cid / "cleaved").glob("*.pdb"):
                complex_pdb = p
                break
        dimer_pdb = af3_dir / cid / "dimer" / "ranked_0.pdb"
        if not dimer_pdb.exists():
            for p in (af3_dir / cid / "dimer").glob("*.pdb"):
                dimer_pdb = p
                break

        out_rosetta = Path(rosetta_dir) / cid
        run_rosetta_interface_analyzer(
            complex_pdb,
            out_rosetta,
            rosetta_bin=paths.get("rosetta_bin"),
        )
        sc_path = out_rosetta / "interface.sc"
        if not sc_path.exists():
            sc_path = out_rosetta / "rosetta.sc"
        metrics = extract_interface_metrics(parse_rosetta_sc(sc_path))
        rosetta_rows.append({"candidate_id": cid, **metrics})

        dq = run_dockq(complex_pdb, ref_complex, out_rosetta, args.dockq_script)
        dockq_rows.append({"candidate_id": cid, **dq})

        hbc_rmsd = float("nan")
        if dimer_pdb.exists() and ref_dimer.exists():
            hbc_rmsd = compute_hbc_core_rmsd(dimer_pdb, ref_dimer)
        hbc_rows.append({"candidate_id": cid, "hbc_core_rmsd": hbc_rmsd})

    merged = merge_stage2_results(stage1_pass, rosetta_rows, dockq_rows, hbc_rows)
    merged = apply_stage2_annotations(merged, raw.get("filters", {}))
    ranked = run_ranker(merged, raw)
    ranked.to_csv(results_dir / "stage2_ranked.csv", index=False)
    top_df = ranked.head(args.top_n)
    top_df.to_csv(results_dir / "top_for_md.csv", index=False)
    print(f"Stage2 ranked: {len(ranked)} -> {results_dir / 'stage2_ranked.csv'}")
    print(f"Top for MD: {len(top_df)} -> {results_dir / 'top_for_md.csv'}")


if __name__ == "__main__":
    main()
