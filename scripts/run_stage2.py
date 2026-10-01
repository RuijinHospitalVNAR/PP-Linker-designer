"""Stage2：对 Stage1 通过候选运行 Rosetta 接口分析、DockQ、HBc RMSD，合并并排序，输出 top_for_md。"""

from __future__ import annotations

import argparse
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.construct_builder import read_fasta_single
from src.hcmi_linker_pipeline.af3_runner import find_af3_structure
from src.hcmi_linker_pipeline.rosetta_interface import (
    run_rosetta_interface_analyzer,
    parse_rosetta_sc,
    extract_interface_metrics,
)
from src.hcmi_linker_pipeline.dockq_rmsd import run_dockq, compute_hbc_core_rmsd
from src.hcmi_linker_pipeline.stage2_ranker import (
    merge_stage2_results,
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
    # HBc core 长度：模型链 A 中 HBc 段占据前 hbc_len 个残基
    hbc_len = len(read_fasta_single(input_dir / "HBc.fasta"))

    rosetta_rows = []
    dockq_rows = []
    hbc_rows = []

    for _, row in stage1_pass.iterrows():
        cid = row.get("candidate_id")
        if not cid:
            continue
        # AF2/AF3 输出兼容查找（ranked_0.pdb 或 ranked_0.cif 自动转 PDB）
        complex_pdb = find_af3_structure(af3_dir / cid / "cleaved")
        dimer_pdb = find_af3_structure(af3_dir / cid / "dimer")

        out_rosetta = Path(rosetta_dir) / cid
        if complex_pdb is not None:
            run_rosetta_interface_analyzer(
                complex_pdb,
                out_rosetta,
                rosetta_bin=paths.get("rosetta_bin"),
            )
            sc_path = out_rosetta / "interface.sc"
            if not sc_path.exists():
                sc_path = out_rosetta / "rosetta.sc"
            metrics = extract_interface_metrics(parse_rosetta_sc(sc_path))
            dq = run_dockq(complex_pdb, ref_complex, out_rosetta, args.dockq_script)
        else:
            # AF3 结构缺失（未配置/预测失败）→ 指标 NaN，交由 Stage2 注解标 unknown
            metrics = extract_interface_metrics([])
            dq = run_dockq(None, ref_complex, out_rosetta, args.dockq_script)
        rosetta_rows.append({"candidate_id": cid, **metrics})
        dockq_rows.append({"candidate_id": cid, **dq})

        hbc_rmsd = float("nan")
        if dimer_pdb is not None and ref_dimer.exists():
            hbc_rmsd = compute_hbc_core_rmsd(
                dimer_pdb, ref_dimer, residue_range=(0, hbc_len)
            )
        hbc_rows.append({"candidate_id": cid, "hbc_core_rmsd": hbc_rmsd})

    merged = merge_stage2_results(stage1_pass, rosetta_rows, dockq_rows, hbc_rows)
    merged = apply_stage2_annotations(merged, raw.get("filters", {}))
    ranked = run_ranker(merged, raw)
    ranked.to_csv(results_dir / "stage2_ranked.csv", index=False)
    # top_for_md 只取未硬性失败的候选（stage2_fail_reason 为空）
    if "stage2_fail_reason" in ranked.columns:
        eligible = ranked[ranked["stage2_fail_reason"].fillna("") == ""]
    else:
        eligible = ranked
    top_df = eligible.head(args.top_n)
    top_df.to_csv(results_dir / "top_for_md.csv", index=False)
    print(f"Stage2 ranked: {len(ranked)} -> {results_dir / 'stage2_ranked.csv'}")
    print(f"Stage2 eligible (not hard-failed): {len(eligible)}")
    print(f"Top for MD: {len(top_df)} -> {results_dir / 'top_for_md.csv'}")


if __name__ == "__main__":
    main()
