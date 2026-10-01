"""端到端冒烟测试：把仓库复制到临时目录，以占位模式跑通 Stage1→3 + 报告。

不依赖外部软件（AF3/Rosetta/GROMACS 未配置）：
- 占位模式：stage1_pass 应为空（NaN 判 fail）
- 注入伪 AF3 结果（scores.json）：3 条候选应通过 Stage1 并走完 Stage2/3
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

mdtraj = pytest.importorskip("mdtraj")

from src.hcmi_linker_pipeline.construct_builder import read_fasta_single, get_config_subset_for_id
from src.hcmi_linker_pipeline.ids import compute_candidate_id


@pytest.fixture()
def workdir(tmp_path, repo_root):
    """复制仓库到临时目录并准备输入，返回 (root, config_path)。"""
    root = tmp_path / "repo"
    shutil.copytree(
        repo_root, root,
        ignore=shutil.ignore_patterns(".git", "__pycache__", "tests", "handoff.md",
                                      "input", "constructs", "af3", "rosetta", "md",
                                      "results", "reports", "logs"),
    )
    inp = root / "input"
    inp.mkdir()
    (inp / "HBc.fasta").write_text(">HBc\nMKTAAAATTTLLYWWGGGSGGGSSKKRRRR\n")  # 30 aa
    (inp / "IL1Ra.fasta").write_text(">IL1Ra\nGSRMALFSCGKNDTTWHLSGQALPGR\n")  # 27 aa
    (inp / "IL1R1.fasta").write_text(">IL1R1\nLEADKTTYYCSNDKAGSGGGSSGSG\n")    # 25 aa

    cfg_text = (root / "config.yaml").read_text()
    cfg_text = cfg_text.replace("max_candidates: 5000", "max_candidates: 4")
    cfg_text = cfg_text.replace("af3_executable: /path/to/af3", "af3_executable: null")
    cfg_path = tmp_path / "config_test.yaml"
    cfg_path.write_text(cfg_text)
    shutil.copy(cfg_path, root / "config.yaml")
    return root, root / "config.yaml"


def _run(root, *args):
    return subprocess.run(
        [sys.executable, *args], cwd=str(root), capture_output=True, text=True
    )


def _inject_fake_af3(root, cfg_raw, n=3):
    """为前 n 条候选写入伪 AF3 结果（链 A 低 linker pLDDT + 接口低 PAE）。"""
    lib = pd.read_csv(root / "library" / "linker_library.csv").head(n)
    subset = get_config_subset_for_id(cfg_raw)
    inp = root / "input"
    hl = len(read_fasta_single(inp / "HBc.fasta"))
    il = len(read_fasta_single(inp / "IL1Ra.fasta"))
    ir1 = len(read_fasta_single(inp / "IL1R1.fasta"))
    cids = []
    for seq in lib["sequence"]:
        cid = compute_candidate_id(seq, subset)
        L = len(seq)
        cA = hl + L + il
        tot = cA + ir1
        pl = [90.0] * tot
        for i in range(hl, hl + L):
            pl[i] = 45.0
        pae = np.full((tot, tot), 6.0)
        d = root / "af3" / cid / "cleaved"
        d.mkdir(parents=True, exist_ok=True)
        (d / "scores.json").write_text(json.dumps({"plddt": pl, "ptm": 0.7, "iptm": 0.66, "pae": pae.tolist()}))
        (root / "af3" / cid / "dimer").mkdir(parents=True, exist_ok=True)
        cids.append(cid)
    return cids


class TestE2E:
    def test_placeholder_mode_stage1_pass_empty(self, workdir):
        root, cfg = workdir
        r = _run(root, "scripts/run_stage1.py", "--config", str(cfg))
        assert r.returncode == 0, r.stderr[-500:]
        p1 = pd.read_csv(root / "results/stage1_pass.csv")
        f1 = pd.read_csv(root / "results/stage1_fail.csv")
        assert len(p1) == 0  # 占位模式：NaN 判 fail
        assert len(f1) > 0 and f1["fail_reason"].str.startswith("missing").all()

    def test_full_pipeline_with_fake_af3(self, workdir):
        root, cfg = workdir
        # 1) 占位建库+构建
        r = _run(root, "scripts/run_stage1.py", "--config", str(cfg))
        assert r.returncode == 0, r.stderr[-500:]
        # 2) 注入伪 AF3
        from src.hcmi_linker_pipeline.config import load_config
        cfg_raw = load_config(cfg).raw
        cids = _inject_fake_af3(root, cfg_raw)
        cand_csv = root / "results" / "_cands.csv"
        pd.DataFrame({"candidate_id": cids}).to_csv(cand_csv, index=False)
        r = _run(root, "scripts/run_stage1.py", "--config", str(cfg),
                 "--skip-library", "--skip-constructs", "--skip-af3", "--candidates", str(cand_csv))
        assert r.returncode == 0, r.stderr[-500:]
        p1 = pd.read_csv(root / "results/stage1_pass.csv")
        af3m = pd.read_csv(root / "af3" / "af3_metrics.csv")
        assert len(p1) == 3
        assert af3m["structured_region_pLDDT"].mean() == pytest.approx(90.0)

        # 3) Stage2
        r = _run(root, "scripts/run_stage2.py", "--config", str(cfg), "--top-n", "2")
        assert r.returncode == 0, r.stderr[-500:]
        s2 = pd.read_csv(root / "results/stage2_ranked.csv")
        t_md = pd.read_csv(root / "results/top_for_md.csv")
        assert {"packstat_pass_level", "stage2_fail_reason"}.issubset(s2.columns)
        assert 0 < len(t_md) <= 2
        assert (s2["stage2_fail_reason"].fillna("") == "").all()  # unknown 不淘汰

        # 4) Stage3（占位 MD）
        r = _run(root, "scripts/run_stage3.py", "--config", str(cfg), "--skip-run")
        assert r.returncode == 0, r.stderr[-500:]
        fin = pd.read_csv(root / "results/final_top_linkers.csv")
        assert len(fin) == 0  # 占位 MD 指标 NaN → 诚实为空

        # 5) 报告
        r = _run(root, "scripts/run_reporter.py", "--config", str(cfg))
        assert r.returncode == 0, r.stderr[-500:]
        assert (root / "reports" / "final_report.html").exists()

    def test_run_pipeline_wrapper_failure_exit_code(self, workdir):
        """run_pipeline 应传播阶段失败（非 0 退出码）。"""
        root, cfg = workdir
        # 用不存在的 config 使 stage1 失败
        bad_cfg = root / "config_bad.yaml"
        bad_cfg.write_text("paths:\n  input_dir: ./nope\n")
        shutil.copy(bad_cfg, root / "config.yaml")
        r = subprocess.run(
            [sys.executable, "run_pipeline.py", "--from-stage", "1", "--to-stage", "1"],
            cwd=str(root), capture_output=True, text=True,
        )
        assert r.returncode == 1
        combined = r.stdout + r.stderr
        assert "中止" in combined or "执行失败" in combined
