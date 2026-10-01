"""Stage1：建库 → 构建 → AF3 预测 → 置信度解析 → Stage1 筛选。"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import List, Optional

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.construct_builder import (
    ConstructBuilder,
    get_config_subset_for_id,
    read_fasta_single,
)
from src.hcmi_linker_pipeline.library_generator import build_library, write_library_csv
from src.hcmi_linker_pipeline.af3_runner import (
    run_af3_for_candidate,
    collect_af3_metrics_for_candidate,
)
from src.hcmi_linker_pipeline.confidence_filter import run_stage1_filter


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--skip-library", action="store_true", help="跳过建库，使用已有 linker_library.csv")
    parser.add_argument("--skip-constructs", action="store_true", help="跳过构建")
    parser.add_argument("--skip-af3", action="store_true", help="跳过 AF3 调用（仅解析已有结果并筛选）")
    parser.add_argument("--candidates", default=None, help="仅处理该 CSV 中的 candidate_id 列表")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    cfg = load_config(root / args.config)
    raw = cfg.raw
    paths = raw.get("paths", {})

    input_dir = root / paths.get("input_dir", "input")
    library_dir = root / paths.get("library_dir", "library")
    constructs_dir = root / paths.get("constructs_dir", "constructs")
    af3_dir = root / paths.get("af3_dir", "af3")
    results_dir = root / paths.get("results_dir", "results")

    candidate_ids: Optional[List[str]] = None
    if args.candidates:
        df = pd.read_csv(args.candidates)
        if "candidate_id" in df.columns:
            candidate_ids = df["candidate_id"].astype(str).tolist()

    # 1) 建库
    if not args.skip_library:
        lib_path = library_dir / "linker_library.csv"
        templates_path = raw.get("linker_library", {}).get("templates_file")
        if templates_path:
            templates_path = root / templates_path
        else:
            templates_path = library_dir / "linker_templates.yaml"
        custom_path = input_dir / "custom_linkers.csv"
        records = build_library(raw, custom_csv_path=custom_path if custom_path.exists() else None, templates_path=templates_path)
        write_library_csv(records, lib_path)
        print(f"Library: {len(records)} linkers -> {lib_path}")
    else:
        with open(library_dir / "linker_library.csv", "r", encoding="utf-8") as f:
            records = list(csv.DictReader(f))

    # 2) 构建
    if not args.skip_constructs:
        config_subset = get_config_subset_for_id(raw)
        builder = ConstructBuilder(input_dir, constructs_dir, config_subset)
        built = builder.build_all(records)
        if candidate_ids:
            built = [r for r in built if r.get("candidate_id") in candidate_ids]
        print(f"Constructs: {len(built)} written under {constructs_dir}")
    else:
        built = records
        if "candidate_id" not in (built[0] if built else {}):
            config_subset = get_config_subset_for_id(raw)
            builder = ConstructBuilder(input_dir, constructs_dir, config_subset)
            built = builder.build_all(records)

    # 3) AF3（占位或真实）
    if not args.skip_af3:
        for rec in built:
            cid = rec.get("candidate_id")
            if not cid:
                continue
            if candidate_ids and cid not in candidate_ids:
                continue
            run_af3_for_candidate(cid, constructs_dir, af3_dir, raw, task="cleaved")
            run_af3_for_candidate(cid, constructs_dir, af3_dir, raw, task="dimer")

    # 4) 解析 AF3 指标 -> af3_metrics.csv
    # 读取真实链长：chain A = HBc + linker + IL1Ra，chain B = IL1R1
    hbc_len = len(read_fasta_single(input_dir / "HBc.fasta"))
    il1ra_len = len(read_fasta_single(input_dir / "IL1Ra.fasta"))
    il1r1_len = len(read_fasta_single(input_dir / "IL1R1.fasta"))

    rows = []
    for rec in built:
        cid = rec.get("candidate_id")
        if not cid:
            continue
        if candidate_ids and cid not in candidate_ids:
            continue
        linker_len = int(rec.get("length", 0))
        try:
            metrics = collect_af3_metrics_for_candidate(
                cid,
                af3_dir,
                hbc_length=hbc_len,
                linker_length=linker_len,
                chain_a_total_length=hbc_len + linker_len + il1ra_len,
                chain_b_length=il1r1_len,
            )
        except Exception:
            metrics = {}
        row = {"candidate_id": cid, **rec, **metrics}
        rows.append(row)

    af3_metrics_path = af3_dir / "af3_metrics.csv"
    if rows:
        pd.DataFrame(rows).to_csv(af3_metrics_path, index=False)
        print(f"AF3 metrics -> {af3_metrics_path}")

    # 5) Stage1 筛选
    if rows:
        af3_df = pd.DataFrame(rows)
        pass_df, fail_df = run_stage1_filter(af3_df, raw, results_dir)
        print(f"Stage1 pass: {len(pass_df)}, fail: {len(fail_df)} -> {results_dir}")


if __name__ == "__main__":
    main()
