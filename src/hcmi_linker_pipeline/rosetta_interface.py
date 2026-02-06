"""Rosetta 接口打分封装：InterfaceAnalyzer 指标与 .sc 解析。"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd


def parse_rosetta_sc(sc_path: Path) -> List[Dict[str, Any]]:
    """解析 Rosetta .sc 文件，返回每行指标 dict。"""
    if not sc_path.exists():
        return []
    with sc_path.open("r", encoding="utf-8") as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    if not lines:
        return []
    header = lines[0].split()
    rows = []
    for line in lines[1:]:
        parts = line.split()
        if len(parts) >= len(header):
            rows.append(dict(zip(header, parts[: len(header)])))
    return rows


def extract_interface_metrics(sc_rows: List[Dict[str, Any]]) -> Dict[str, float]:
    """从 InterfaceAnalyzer 输出的 sc 行提取 PRD 要求指标。"""
    out = {
        "dG_separated": float("nan"),
        "dG_per_area": float("nan"),
        "interface_buried_sasa": float("nan"),
        "packstat": float("nan"),
        "hbonds_int": float("nan"),
        "shape_complementarity": float("nan"),
        "clashscore": float("nan"),
    }
    if not sc_rows:
        return out
    row = sc_rows[0]
    for key in ("dG_separated", "dG_sep", "interface_delta_X"):
        if key in row:
            try:
                out["dG_separated"] = float(row[key])
            except (ValueError, TypeError):
                pass
            break
    for key in ("dG_per_area", "dG_designed_per_A2"):
        if key in row:
            try:
                out["dG_per_area"] = float(row[key])
            except (ValueError, TypeError):
                pass
            break
    for key in ("interface_buried_sasa", "buried_sasa", "sc_value"):
        if key in row:
            try:
                out["interface_buried_sasa"] = float(row[key])
            except (ValueError, TypeError):
                pass
            break
    if "packstat" in row:
        try:
            out["packstat"] = float(row["packstat"])
        except (ValueError, TypeError):
            pass
    if "hbonds_int" in row or "interface_hbonds" in row:
        k = "hbonds_int" if "hbonds_int" in row else "interface_hbonds"
        try:
            out["hbonds_int"] = float(row[k])
        except (ValueError, TypeError):
            pass
    if "shape_complementarity" in row or "sc" in row:
        k = "shape_complementarity" if "shape_complementarity" in row else "sc"
        try:
            out["shape_complementarity"] = float(row[k])
        except (ValueError, TypeError):
            pass
    if "clashscore" in row:
        try:
            out["clashscore"] = float(row["clashscore"])
        except (ValueError, TypeError):
            pass
    return out


def run_rosetta_interface_analyzer(
    complex_pdb: Path,
    output_dir: Path,
    rosetta_bin: Optional[str] = None,
) -> bool:
    """调用 Rosetta InterfaceAnalyzer，结果写入 output_dir。占位实现。"""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    if not rosetta_bin or rosetta_bin == "/path/to/rosetta/bin":
        (output_dir / "rosetta_placeholder.txt").write_text(
            "Rosetta not configured. Set paths.rosetta_bin in config.yaml."
        )
        return False
    # 典型命令: InterfaceAnalyzer.static.linuxgccrelease -s complex.pdb -out:file:scorefile out.sc
    exe = Path(rosetta_bin) / "InterfaceAnalyzer.static.linuxgccrelease"
    if not exe.exists():
        exe = Path(rosetta_bin) / "InterfaceAnalyzer.macosclangrelease"
    if not exe.exists():
        return False
    try:
        subprocess.run(
            [str(exe), "-s", str(complex_pdb), "-out:file:scorefile", str(output_dir / "interface.sc")],
            check=True,
            capture_output=True,
            timeout=600,
        )
        return True
    except (subprocess.CalledProcessError, FileNotFoundError, subprocess.TimeoutExpired):
        return False
