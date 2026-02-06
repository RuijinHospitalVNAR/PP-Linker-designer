from __future__ import annotations

import logging
from logging import Logger
from pathlib import Path


def setup_logger(name: str, log_dir: str | Path, level: int = logging.INFO) -> Logger:
    """创建带文件与控制台输出的 logger。

    - 日志文件路径：``{log_dir}/{name}.log``
    - 简单文本格式，方便 grep 与追踪单个 candidate。
    """

    log_dir = Path(log_dir)
    log_dir.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger(name)
    logger.setLevel(level)

    # 避免重复 handler
    if logger.handlers:
        return logger

    fmt = logging.Formatter(
        fmt="%(asctime)s [%(levelname)s] %(name)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    fh = logging.FileHandler(log_dir / f"{name}.log", encoding="utf-8")
    fh.setFormatter(fmt)
    logger.addHandler(fh)

    ch = logging.StreamHandler()
    ch.setFormatter(fmt)
    logger.addHandler(ch)

    return logger
