"""根据 linker_library.csv 为每条 linker 生成 cleaved / dimer FASTA。"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.construct_builder import ConstructBuilder, get_config_subset_for_id


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    parser.add_argument("--library-csv", default=None, help="默认 library/linker_library.csv")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    cfg = load_config(root / args.config)
    raw = cfg.raw
    paths = raw.get("paths", {})

    input_dir = root / paths.get("input_dir", "input")
    constructs_dir = root / paths.get("constructs_dir", "constructs")
    lib_csv = args.library_csv or str(root / paths.get("library_dir", "library") / "linker_library.csv")

    with open(lib_csv, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        records = list(reader)

    config_subset = get_config_subset_for_id(raw)
    builder = ConstructBuilder(input_dir, constructs_dir, config_subset)
    out = builder.build_all(records)
    print(f"Built {len(out)} constructs under {constructs_dir}")


if __name__ == "__main__":
    main()
