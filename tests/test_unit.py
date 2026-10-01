"""单元测试：筛选、指标解析、排序、建库与结构发现。"""

from __future__ import annotations

import json
import math

import numpy as np
import pandas as pd
import pytest

from src.hcmi_linker_pipeline.confidence_filter import apply_stage1_filters, run_stage1_filter
from src.hcmi_linker_pipeline.af3_metrics import load_af3_json, parse_af3_metrics
from src.hcmi_linker_pipeline.af3_runner import (
    find_af3_structure,
    collect_af3_metrics_for_candidate,
)
from src.hcmi_linker_pipeline.ranker import run_ranker, rank_weighted
from src.hcmi_linker_pipeline.stage2_ranker import apply_stage2_annotations
from src.hcmi_linker_pipeline.dockq_rmsd import compute_hbc_core_rmsd, run_dockq
from src.hcmi_linker_pipeline.md_engine import extract_md_metrics, run_stage3_filter, run_md
from src.hcmi_linker_pipeline.library_generator import (
    build_library,
    expand_template,
    is_standard_sequence,
    CuratedGenerator,
)

STAGE1_FILTERS = {
    "stage1": {
        "structured_plddt_min": 80.0,
        "ptm_min": 0.45,
        "iptm_min": 0.45,
        "pae_interface_max": 12.5,
    }
}


# ---------- Stage1 筛选 ----------

def _good_row():
    return {"structured_region_pLDDT": 88.0, "pTM": 0.6, "ipTM": 0.55, "PAE_interface_mean": 8.0}


class TestStage1Filter:
    def test_good_row_passes(self):
        ok, reasons = apply_stage1_filters(_good_row(), STAGE1_FILTERS)
        assert ok and not reasons

    def test_nan_row_fails_with_missing_reasons(self):
        nan = float("nan")
        ok, reasons = apply_stage1_filters(
            {"structured_region_pLDDT": nan, "pTM": nan, "ipTM": nan, "PAE_interface_mean": nan},
            STAGE1_FILTERS,
        )
        assert not ok
        assert sum(r.startswith("missing") for r in reasons) == 4

    def test_empty_row_fails(self):
        assert not apply_stage1_filters({}, STAGE1_FILTERS)[0]

    def test_bad_values_fail(self):
        row = _good_row()
        row.update({"structured_region_pLDDT": 70.0, "PAE_interface_mean": 20.0})
        ok, reasons = apply_stage1_filters(row, STAGE1_FILTERS)
        assert not ok
        assert any("structured_pLDDT" in r for r in reasons)
        assert any("PAE" in r for r in reasons)

    def test_empty_csv_has_header(self, tmp_path):
        df = pd.DataFrame(columns=["candidate_id", "pTM"])
        pass_df, fail_df = run_stage1_filter(df, {"stage1": {}}, tmp_path)
        assert list(pd.read_csv(tmp_path / "stage1_pass.csv").columns)[:2] == ["candidate_id", "pTM"]


# ---------- AF3 JSON 解析 ----------

class TestLoadAf3Json:
    def test_decoy_only_dir_returns_none(self, tmp_path):
        (tmp_path / "notes.json").write_text(json.dumps({"foo": 1}))
        assert load_af3_json(tmp_path) is None

    def test_af3_style_summary_plus_scores(self, tmp_path):
        # AF3: summary_confidences.json + scores/model_*.json（含 full_pae/full_plddt）
        (tmp_path / "summary_confidences.json").write_text(
            json.dumps({"ranking_score": 0.9, "ptm": 0.7, "iptm": 0.66})
        )
        scores = tmp_path / "scores"
        scores.mkdir()
        (scores / "model_1.json").write_text(
            json.dumps({"ranking_score": 0.9, "full_plddt": [80.0] * 4, "full_pae": [[1.0] * 4] * 4})
        )
        (scores / "model_2.json").write_text(
            json.dumps({"ranking_score": 0.5, "full_plddt": [10.0] * 4, "full_pae": [[50.0] * 4] * 4})
        )
        j = load_af3_json(tmp_path)
        assert j["ptm"] == 0.7
        assert j["full_plddt"] == [80.0] * 4  # 取 ranking_score 最高模型

    def test_af2_style_scores_json(self, tmp_path):
        (tmp_path / "scores.json").write_text(json.dumps({"plddt": [1.0], "ptm": 0.5}))
        assert load_af3_json(tmp_path)["ptm"] == 0.5

    def test_malformed_json_skipped(self, tmp_path):
        (tmp_path / "broken.json").write_text("{not valid")
        assert load_af3_json(tmp_path) is None


# ---------- structured pLDDT / PAE 接口 ----------

class TestAf3MetricsRegions:
    def _setup(self, tmp_path, cid="cand"):
        hbc_len, linker_len, il1ra_len, il1r1_len = 10, 5, 8, 6
        chain_a = hbc_len + linker_len + il1ra_len
        total = chain_a + il1r1_len
        plddt = [90.0] * total
        for i in range(hbc_len, hbc_len + linker_len):
            plddt[i] = 40.0
        pae = np.full((total, total), 20.0)
        pae[hbc_len + linker_len:chain_a, chain_a:total] = 5.0
        d = tmp_path / cid / "cleaved"
        d.mkdir(parents=True)
        (d / "scores.json").write_text(
            json.dumps({"plddt": plddt, "ptm": 0.7, "iptm": 0.65, "pae": pae.tolist()})
        )
        return d, hbc_len, linker_len, chain_a, il1r1_len

    def test_linker_excluded_and_pae_block(self, tmp_path):
        d, hbc_len, linker_len, chain_a, il1r1_len = self._setup(tmp_path)
        m = collect_af3_metrics_for_candidate(
            "cand", tmp_path, hbc_length=hbc_len, linker_length=linker_len,
            chain_a_total_length=chain_a, chain_b_length=il1r1_len)
        assert m["structured_region_pLDDT"] == pytest.approx(90.0)
        assert m["pLDDT_mean"] < 90.0
        assert m["PAE_interface_mean"] == pytest.approx(5.0)
        assert m["pTM"] == 0.7 and m["ipTM"] == 0.65

    def test_full_plddt_key_supported(self, tmp_path):
        d = tmp_path / "cand2" / "cleaved"
        d.mkdir(parents=True)
        pl = [90.0] * 20
        (d / "summary_confidences.json").write_text(json.dumps({"ptm": 0.6, "iptm": 0.55}))
        sd = d / "scores"
        sd.mkdir()
        (sd / "model_1.json").write_text(json.dumps({"ranking_score": 0.8, "full_plddt": pl}))
        out = parse_af3_metrics(d)
        assert out["pLDDT_mean"] == pytest.approx(90.0)
        assert out["pTM"] == 0.6


# ---------- 排序 ----------

class TestRanker:
    def test_alias_mapping_and_nan_neutral(self, config):
        df = pd.DataFrame({
            "candidate_id": ["best", "worst", "nan_row"],
            "DockQ": [0.9, 0.5, np.nan],
            "iRMSD": [1.0, 3.0, np.nan],
            "dG_per_area": [-0.10, -0.05, np.nan],
            "packstat": [0.75, 0.60, np.nan],
        })
        ranked = run_ranker(df, config)
        scores = dict(zip(ranked["candidate_id"], ranked["rank_score"]))
        assert ranked.iloc[0]["candidate_id"] == "best"
        assert scores["best"] - scores["worst"] > 1.0  # 5 个权重全部生效
        assert scores["worst"] < scores["nan_row"] < scores["best"]  # NaN 中性居中

    def test_negative_weight_on_backward_metric(self, config):
        df = pd.DataFrame({"candidate_id": ["low", "high"], "iRMSD": [1.0, 3.0]})
        scores = dict(zip(df["candidate_id"], run_ranker(df, config)["rank_score"]))
        assert scores["low"] > scores["high"]

    def test_positive_weight_auto_inverts_backward_metric(self):
        df = pd.DataFrame({"candidate_id": ["low", "high"], "iRMSD": [1.0, 3.0]})
        scores = dict(zip(df["candidate_id"], rank_weighted(df, {"irmsd": 1.0})["rank_score"]))
        assert scores["low"] > scores["high"]


# ---------- Stage2 注解（HBc + packstat） ----------

class TestStage2Annotations:
    def test_packstat_gate(self, config):
        df = pd.DataFrame({
            "candidate_id": ["c1", "c2", "c3", "c4"],
            "hbc_core_rmsd": [0.5, 2.5, np.nan, 1.5],
            "packstat": [0.70, 0.80, np.nan, 0.50],
        })
        out = apply_stage2_annotations(df, config.get("filters", {}))
        reasons = dict(zip(out["candidate_id"], out["stage2_fail_reason"]))
        levels = dict(zip(out["candidate_id"], out["packstat_pass_level"]))
        assert "packstat" in reasons["c4"]
        assert levels["c1"] == "pass"
        assert levels["c3"] == "unknown" and reasons["c3"] == ""
        assert "hbc" in reasons["c2"]


# ---------- HBc core RMSD ----------

class TestHbcCoreRmsd:
    def test_identical_translation_perturbed(self, tmp_path, ca_pdb_writer):
        ref = tmp_path / "ref.pdb"
        ref.write_text(ca_pdb_writer(10))
        same = tmp_path / "same.pdb"
        same.write_text(ca_pdb_writer(10) + ca_pdb_writer(20, start=11))
        shift = tmp_path / "shift.pdb"
        shift.write_text(ca_pdb_writer(10, x0=50.0) + ca_pdb_writer(20, start=11, x0=50.0))
        pert = tmp_path / "pert.pdb"
        pert.write_text(ca_pdb_writer(30, perturb_every=3, perturb_a=5.0))

        assert compute_hbc_core_rmsd(same, ref, residue_range=(0, 10)) < 0.01
        assert compute_hbc_core_rmsd(shift, ref, residue_range=(0, 10)) < 0.01
        assert compute_hbc_core_rmsd(pert, ref, residue_range=(0, 10)) > 0.2


# ---------- MD 指标 ----------

class TestMdMetrics:
    def _make_system(self, tmp_path):
        import mdtraj as md

        nA, nB = 23, 6
        lines = []
        ai = 0
        for i in range(nA):
            x, y = 10.0 + i * 3.8, (i % 2) * 1.0
            lines.append(f"ATOM  {ai*5+1:5d}  CA  ALA A{i+1:4d}    {x:8.3f}{y:8.3f}   0.000  1.00  0.00           C")
            ai += 1
        for j in range(nB):
            x, y = 10.0 + (16 + j) * 3.8, 3.5 + (j % 2) * 1.0
            lines.append(f"ATOM  {ai*5+1:5d}  CA  ALA B{j+1:4d}    {x:8.3f}{y:8.3f}   0.000  1.00  0.00           C")
            ai += 1
        top_pdb = tmp_path / "conf.pdb"
        top_pdb.write_text("\n".join(lines) + "\nEND\n")
        t0 = md.load(str(top_pdb))
        b_idx = t0.topology.select("chainid 1")
        frames = []
        for f in range(5):
            t = t0[:]
            if f >= 2:
                t.xyz[0][b_idx] += np.array([30.0, 0.0, 0.0])
            frames.append(t)
        traj = md.join(frames)
        xtc = tmp_path / "md.xtc"
        traj.save_xtc(str(xtc))
        return xtc, top_pdb

    def test_metrics_computed(self, tmp_path):
        xtc, top = self._make_system(tmp_path)
        m = extract_md_metrics(
            xtc, top,
            interface_residue_range_a=(15, 23), interface_residue_range_b=(23, 29),
            hbc_core_residue_range=(0, 10), il1ra_residue_range=(15, 23),
            expensive_stride=1,
        )
        assert math.isfinite(m["irmsd_mean"])
        assert math.isfinite(m["hbc_core_rmsd_mean"])
        assert m["interface_contacts_mean"] > 0
        assert 0 < m["interface_contacts_fraction_retained"] < 1.0  # 2/5 帧有接触
        assert math.isfinite(m["interface_sasa_mean"]) and m["interface_sasa_mean"] > 0
        assert math.isfinite(m["il1ra_rmsf_mean"])
        assert math.isnan(m["hbond_occupancy"])  # CA-only 无 bonds，诚实 NaN
        assert math.isnan(m["potential_energy_mean"])  # 需 .edr

    def test_stage3_filter(self, config):
        df = pd.DataFrame([{
            "candidate_id": "x", "irmsd_mean": 2.0,
            "interface_contacts_fraction_retained": 0.8, "hbc_core_rmsd_mean": 1.0,
        }])
        assert len(run_stage3_filter(df, config)) == 1

    def test_run_md_rejects_unsupported_engine(self, tmp_path):
        with pytest.raises(NotImplementedError):
            run_md(tmp_path / "nonexistent.tpr", tmp_path, {"md": {"engine": "amber"}})


# ---------- 建库 ----------

class TestLibrary:
    def test_nonstandard_aa_rejected(self):
        assert is_standard_sequence("GGGGS")
        assert not is_standard_sequence("GGXGS")
        assert not is_standard_sequence("")
        assert expand_template("PPXP", {}) == []
        assert expand_template("(GGGGS){n}", {"n": [1]}) == ["GGGGS"]

    def test_custom_csv_x_rejected(self, tmp_path):
        csv = tmp_path / "custom.csv"
        csv.write_text("sequence\nGGGGS\nGGXGS\n")
        gen = CuratedGenerator.__new__(CuratedGenerator)  # 不需要模板
        from src.hcmi_linker_pipeline.library_generator import CustomImporter
        rows = CustomImporter(csv).load()
        assert [seq for seq, _, _ in rows] == ["GGGGS"]

    def test_max_linkers_truncation(self, tmp_path, config):
        cfg = {
            "linker_library": {
                "enable_curated": False,
                "enable_stochastic": True,
                "enable_custom": False,
                "stochastic": {
                    "lengths": [10],
                    "aa_frequencies": {"G": 0.5, "S": 0.5},
                    "max_candidates": 50,
                },
            },
            "run": {"random_seed": 1, "max_linkers": 5},
        }
        records = build_library(cfg)
        assert len(records) == 5

    def test_templates_yaml_all_standard(self, repo_root):
        gen = CuratedGenerator(repo_root / "library" / "linker_templates.yaml")
        seqs = gen.generate()
        assert seqs, "curated 模板应至少展开出一条序列"
        assert all(is_standard_sequence(s) for s, _, _ in seqs)


# ---------- 结构发现 / DockQ 保护 ----------

class TestStructureDiscovery:
    def test_find_pdb(self, tmp_path):
        d = tmp_path / "cleaved"
        d.mkdir()
        (d / "ranked_0.pdb").write_text("REMARK x\n")
        assert find_af3_structure(d).name == "ranked_0.pdb"

    def test_missing_dir_returns_none(self, tmp_path):
        assert find_af3_structure(tmp_path / "nope") is None

    def test_empty_dir_returns_none(self, tmp_path):
        assert find_af3_structure(tmp_path) is None

    def test_run_dockq_none_guard(self, tmp_path):
        out = run_dockq(None, tmp_path / "ref.pdb", tmp_path, None)
        assert set(out) == {"DockQ", "iRMSD", "FNAT", "IL1Ra_backbone_RMSD"}
        assert all(math.isnan(v) for v in out.values())
