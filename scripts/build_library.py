"""独立运行：根据 config 生成 linker_library.csv。"""

from __future__ import annotations

import argparse
from pathlib import Path

# 允许从项目根运行
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.library_generator import build_library, write_library_csv


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml", help="config.yaml 路径")
    parser.add_argument("--custom", default=None, help="可选 custom_linkers.csv 路径")
    parser.add_argument("--output", default=None, help="输出 CSV 路径，默认 library/linker_library.csv")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    cfg = load_config(root / args.config)
    raw = cfg.raw

    lib_dir = root / raw["paths"].get("library_dir", "library")
    templates_path = raw.get("linker_library", {}).get("templates_file")
    if templates_path:
        templates_path = root / templates_path
    else:
        templates_path = root / "library" / "linker_templates.yaml"

    custom_path = None
    if args.custom:
        custom_path = Path(args.custom)
    else:
        p = root / "input" / "custom_linkers.csv"
        if p.exists():
            custom_path = p

    records = build_library(raw, custom_csv_path=custom_path, templates_path=templates_path)
    out = args.output or str(lib_dir / "linker_library.csv")
    if not Path(out).is_absolute():
        out = str(root / out)
    write_library_csv(records, out)
    print(f"Written {len(records)} linkers to {out}")


if __name__ == "__main__":
    main()
