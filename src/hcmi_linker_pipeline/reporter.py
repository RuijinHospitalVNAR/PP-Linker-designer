"""自动生成图表与 final_report 摘要报告。"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd


def plot_linker_length_vs_dockq(
    df: pd.DataFrame,
    out_path: Path,
) -> None:
    """linker length vs DockQ 散点图。"""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if "length" not in df.columns or "DockQ" not in df.columns:
        return
    df = df.dropna(subset=["length", "DockQ"])
    if df.empty:
        return
    plt.figure(figsize=(6, 4))
    plt.scatter(df["length"], df["DockQ"], alpha=0.6)
    plt.xlabel("Linker length (aa)")
    plt.ylabel("DockQ")
    plt.title("Linker length vs DockQ")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def plot_linker_length_vs_dg(
    df: pd.DataFrame,
    out_path: Path,
) -> None:
    """linker length vs dG_per_area。"""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if "length" not in df.columns or "dG_per_area" not in df.columns:
        return
    df = df.dropna(subset=["length", "dG_per_area"])
    if df.empty:
        return
    plt.figure(figsize=(6, 4))
    plt.scatter(df["length"], df["dG_per_area"], alpha=0.6)
    plt.xlabel("Linker length (aa)")
    plt.ylabel("dG_per_area")
    plt.title("Linker length vs dG_per_area")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def plot_dockq_vs_packstat(
    df: pd.DataFrame,
    out_path: Path,
) -> None:
    """DockQ vs packstat。"""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    if "DockQ" not in df.columns or "packstat" not in df.columns:
        return
    df = df.dropna(subset=["DockQ", "packstat"])
    if df.empty:
        return
    plt.figure(figsize=(6, 4))
    plt.scatter(df["DockQ"], df["packstat"], alpha=0.6)
    plt.xlabel("DockQ")
    plt.ylabel("packstat")
    plt.title("DockQ vs packstat")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def plot_md_contacts_top5(
    md_metrics_all_path: Path,
    top5_candidate_ids: List[str],
    out_path: Path,
) -> None:
    """Top 5 候选的 MD interface contacts vs time（若有时序数据）。"""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    # 若无时序 CSV，仅写占位
    (out_path.parent / (out_path.stem + "_placeholder.txt")).write_text(
        "MD contacts vs time requires per-frame contacts CSV per candidate."
    )


def render_final_report(
    results_dir: Path,
    reports_dir: Path,
    master_df: pd.DataFrame,
    final_top_path: Path,
    config: Dict[str, Any],
) -> Path:
    """生成 final_report.html：每条 Top linker 的序列、类型、通过阶段、选中原因、结构路径。"""
    reports_dir = Path(reports_dir)
    reports_dir.mkdir(parents=True, exist_ok=True)

    try:
        import jinja2
    except ImportError:
        html = _report_fallback(master_df, final_top_path, results_dir)
        out = reports_dir / "final_report.html"
        out.write_text(html, encoding="utf-8")
        return out

    template_str = """
<!DOCTYPE html>
<html>
<head><meta charset="utf-8"><title>HCMI Linker Screening Report</title></head>
<body>
<h1>HCMI Linker Design & Screening – Final Report</h1>
<p>Generated from {{ n_candidates }} top candidates.</p>
<table border="1">
<thead><tr>
<th>Rank</th><th>candidate_id</th><th>sequence</th><th>class</th><th>template_name</th>
<th>DockQ</th><th>dG_per_area</th><th>hbc_pass_level</th><th>Key reasons</th><th>Structures</th>
</tr></thead>
<tbody>
{% for r in rows %}
<tr>
<td>{{ r.rank }}</td>
<td>{{ r.candidate_id }}</td>
<td>{{ r.sequence }}</td>
<td>{{ r.get('class', '') }}</td>
<td>{{ r.get('template_name', '') }}</td>
<td>{{ r.get('DockQ', '') }}</td>
<td>{{ r.get('dG_per_area', '') }}</td>
<td>{{ r.get('hbc_pass_level', '') }}</td>
<td>{{ r.reasons }}</td>
<td>{{ r.structure_paths }}</td>
</tr>
{% endfor %}
</tbody>
</table>
</body>
</html>
"""
    try:
        final = pd.read_csv(final_top_path)
    except Exception:
        final = master_df.head(20)
    rows = []
    for i, (_, r) in enumerate(final.iterrows(), 1):
        reasons = []
        if r.get("DockQ", 0) > 0.5:
            reasons.append("DockQ high")
        if r.get("dG_per_area", 0) < 0:
            reasons.append("favorable dG")
        if r.get("hbc_pass_level") == "strict_pass":
            reasons.append("HBc core stable")
        reasons = "; ".join(reasons) or "—"
        cid = r.get("candidate_id", "")
        struct = f"constructs/{cid}/cleaved.fasta, af3/{cid}/cleaved/"
        row_dict = {**r.to_dict(), "rank": i, "reasons": reasons, "structure_paths": struct}
        rows.append(row_dict)
    env = jinja2.Environment()
    tpl = env.from_string(template_str)
    html = tpl.render(n_candidates=len(rows), rows=rows)
    out = reports_dir / "final_report.html"
    out.write_text(html, encoding="utf-8")
    return out


def _report_fallback(
    master_df: pd.DataFrame,
    final_top_path: Path,
    results_dir: Path,
) -> str:
    try:
        final = pd.read_csv(final_top_path)
    except Exception:
        final = master_df.head(20)
    lines = ["<html><head><meta charset='utf-8'></head><body>", "<h1>HCMI Linker Screening Report</h1>", "<table border='1'><tr><th>Rank</th><th>candidate_id</th><th>sequence</th><th>class</th><th>DockQ</th><th>dG_per_area</th></tr>"]
    for i, (_, r) in enumerate(final.iterrows(), 1):
        lines.append(
            f"<tr><td>{i}</td><td>{r.get('candidate_id','')}</td><td>{r.get('sequence','')}</td>"
            f"<td>{r.get('class','')}</td><td>{r.get('DockQ','')}</td><td>{r.get('dG_per_area','')}</td></tr>"
        )
    lines.append("</table></body></html>")
    return "\n".join(lines)


def run_reporter(
    results_dir: Path,
    reports_dir: Path,
    config: Dict[str, Any],
) -> None:
    """生成所有图表与 final_report.html。"""
    results_dir = Path(results_dir)
    reports_dir = Path(reports_dir)
    reports_dir.mkdir(parents=True, exist_ok=True)

    master_path = results_dir / "results_master.csv"
    if not master_path.exists():
        master_path = results_dir / "stage2_ranked.csv"
    if master_path.exists():
        master_df = pd.read_csv(master_path)
    else:
        master_df = pd.DataFrame()

    plot_linker_length_vs_dockq(master_df, reports_dir / "linker_length_vs_dockq.png")
    plot_linker_length_vs_dg(master_df, reports_dir / "linker_length_vs_dg.png")
    plot_dockq_vs_packstat(master_df, reports_dir / "dockq_vs_packstat.png")

    final_path = results_dir / "final_top_linkers.csv"
    if not final_path.exists():
        final_path = results_dir / "top_for_md.csv"
    render_final_report(results_dir, reports_dir, master_df, final_path, config)
    print(f"Reports written to {reports_dir}")
