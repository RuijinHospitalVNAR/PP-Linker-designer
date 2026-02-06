"""单独运行报告生成：图表 + final_report.html。"""

from __future__ import annotations

import argparse
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.reporter import run_reporter


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    cfg = load_config(root / args.config)
    paths = cfg.raw.get("paths", {})
    results_dir = root / paths.get("results_dir", "results")
    reports_dir = root / paths.get("reports_dir", "reports")
    run_reporter(results_dir, reports_dir, cfg.raw)


if __name__ == "__main__":
    main()
