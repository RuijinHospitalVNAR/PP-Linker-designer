from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path
from typing import Iterable, List, Optional

from src.hcmi_linker_pipeline.config import load_config
from src.hcmi_linker_pipeline.logging_utils import setup_logger


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser("HCMI linker pipeline runner")
    parser.add_argument("--config", type=str, default="config.yaml", help="配置文件路径")
    parser.add_argument("--from-stage", type=int, default=1, help="起始阶段 (1/2/3)")
    parser.add_argument("--to-stage", type=int, default=3, help="结束阶段 (1/2/3)")
    parser.add_argument(
        "--candidates",
        type=str,
        default=None,
        help="可选：只对给定 candidate 列表运行 (csv 文件，需包含 candidate_id 列)",
    )
    parser.add_argument("--report", action="store_true", help="阶段结束后生成报告与图表")
    return parser.parse_args()


def load_candidate_ids(path: str | None) -> List[str] | None:
    if path is None:
        return None
    import pandas as pd

    df = pd.read_csv(path)
    if "candidate_id" not in df.columns:
        raise ValueError("candidate list csv 必须包含 candidate_id 列")
    return df["candidate_id"].astype(str).tolist()


def _run_script(script_name: str, root: Path, extra: Optional[List[str]] = None) -> bool:
    script = root / "scripts" / script_name
    if not script.exists():
        return False
    cmd = [sys.executable, str(script), "--config", str(root / "config.yaml")]
    if extra:
        cmd.extend(extra)
    ret = subprocess.run(cmd, cwd=str(root))
    return ret.returncode == 0


def stage1_library_and_af3(cfg, candidate_ids: Iterable[str] | None, logger) -> None:
    """Stage1：建库 → 构建 → AF3 → 置信度筛选。"""
    root = Path(__file__).resolve().parent
    extra = []
    if candidate_ids is not None:
        import pandas as pd
        cand_path = root / "results" / "_candidate_list.csv"
        cand_path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"candidate_id": list(candidate_ids)}).to_csv(cand_path, index=False)
        extra = ["--candidates", str(cand_path)]
    logger.info("[Stage1] 运行建库、构建、AF3 与置信度筛选")
    if not _run_script("run_stage1.py", root, extra):
        raise RuntimeError("[Stage1] run_stage1.py 执行失败（退出码非 0），详见日志")


def stage2_rosetta_and_rank(cfg, candidate_ids: Iterable[str] | None, logger) -> None:
    """Stage2：Rosetta 接口分析、DockQ、HBc RMSD、排序与 top_for_md。"""
    root = Path(__file__).resolve().parent
    logger.info("[Stage2] 运行 Rosetta / DockQ / 静态打分与排序")
    if not _run_script("run_stage2.py", root):
        raise RuntimeError("[Stage2] run_stage2.py 执行失败（退出码非 0），详见日志")
    # 写入 results_master（与 stage2_ranked 一致，供 Reporter 使用）
    import pandas as pd
    results_dir = root / cfg.raw.get("paths", {}).get("results_dir", "results")
    rank_path = results_dir / "stage2_ranked.csv"
    if rank_path.exists():
        df = pd.read_csv(rank_path)
        df.to_csv(results_dir / "results_master.csv", index=False)


def stage3_md_and_final_rank(cfg, candidate_ids: Iterable[str] | None, logger) -> None:
    """Stage3：MD 准备与运行、动态指标提取、Stage3 筛选、final_top_linkers。"""
    root = Path(__file__).resolve().parent
    logger.info("[Stage3] 运行 MD 与动态筛选")
    if not _run_script("run_stage3.py", root):
        raise RuntimeError("[Stage3] run_stage3.py 执行失败（退出码非 0），详见日志")


def run_report(cfg, logger) -> None:
    """生成图表与 final_report.html。"""
    from src.hcmi_linker_pipeline.reporter import run_reporter
    root = Path(__file__).resolve().parent
    paths = cfg.raw.get("paths", {})
    results_dir = root / paths.get("results_dir", "results")
    reports_dir = root / paths.get("reports_dir", "reports")
    run_reporter(results_dir, reports_dir, cfg.raw)
    logger.info("报告已写入 %s", reports_dir)


def main() -> None:
    args = parse_args()
    root = Path(__file__).resolve().parent
    config_path = root / args.config if not Path(args.config).is_absolute() else Path(args.config)
    cfg = load_config(config_path)

    root = Path(__file__).resolve().parent
    log_dir = root / "logs"
    logger = setup_logger("pipeline", log_dir)

    logger.info("加载配置：%s", config_path)
    logger.info("运行阶段：%s -> %s", args.from_stage, args.to_stage)

    candidate_ids = load_candidate_ids(args.candidates)

    try:
        for stage in range(args.from_stage, args.to_stage + 1):
            if stage == 1:
                stage1_library_and_af3(cfg, candidate_ids, logger)
            elif stage == 2:
                stage2_rosetta_and_rank(cfg, candidate_ids, logger)
            elif stage == 3:
                stage3_md_and_final_rank(cfg, candidate_ids, logger)
            else:
                raise ValueError(f"未知 stage: {stage}")

        if args.report:
            run_report(cfg, logger)
    except (RuntimeError, ValueError) as e:
        logger.error("流水线中止：%s", e)
        sys.exit(1)

    logger.info("流水线执行完成。")


if __name__ == "__main__":
    main()
