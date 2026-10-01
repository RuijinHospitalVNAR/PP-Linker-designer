# PP-Linker Designer — HCMI Linker Design & Screening Pipeline

**English** | [简体中文](README.md)

PP-Linker Designer is a computational pipeline for **designing and screening peptide/protein linkers** for the HBc–IL1Ra fusion system (Hepatitis B core antigen–interleukin-1 receptor antagonist, "HCMI"). It walks a candidate linker library through a three-stage funnel that combines **AI structure prediction (AlphaFold 3), interface scoring (Rosetta), and molecular dynamics (MD)**, and finally ranks candidates by multi-objective scoring to nominate linkers for experimental validation.

```
Linker Library → AF3 Prediction → Confidence Filter (Stage 1)
              → Rosetta Interface + DockQ + HBc-core RMSD (Stage 2)
              → MD Simulation + Dynamic Filter (Stage 3)
              → Final Ranking & Report
```

## Key Idea

For VLP-displayed fusion proteins, the linker governs how the cargo (here IL1Ra) is presented relative to the carrier (here an HBc-based scaffold) and therefore directly affects receptor engagement (IL1Ra–IL1R1), scaffold integrity (HBc dimer/core geometry), and overall stability. This pipeline evaluates each linker candidate in three complementary views:

1. **Fold & interface plausibility** — AF3 confidence metrics (pLDDT, pTM, ipTM, interface PAE).
2. **Interface quality & scaffold preservation** — Rosetta InterfaceAnalyzer (ΔG, dG/area, packstat, shape complementarity), DockQ / iRMSD / Fnat against a reference IL1Ra–IL1R1 complex, and backbone RMSD of the HBc core against a reference dimer (e.g., PDB 6TXU).
3. **Dynamic stability** — MD-derived interface contact retention, iRMSD over the trajectory, HBc-core RMSD fluctuation, RMSF, and related time-resolved metrics.

## Repository Layout

```
.
├── run_pipeline.py            # End-to-end runner (stage orchestration)
├── config.yaml                # Paths, library options, filters, weights, MD settings
├── requirements.txt
├── library/
│   └── linker_templates.yaml  # Curated flexible / rigid / mixed linker templates
├── examples/input/            # Placeholder example inputs (format demo only)
├── scripts/
│   ├── build_library.py       # Generate linker library (curated + stochastic + custom)
│   ├── build_constructs.py    # Build cleaved / dimer FASTA per candidate
│   ├── run_stage1.py          # Library → constructs → AF3 → Stage 1 filter
│   ├── run_stage2.py          # Rosetta + DockQ + HBc RMSD → ranking → top_for_md
│   ├── run_stage3.py          # MD preparation/run → dynamic metrics → final filter
│   └── run_reporter.py        # Plots + HTML report
├── src/hcmi_linker_pipeline/  # Core package (metrics, filters, rankers, engines)
└── tests/                     # pytest unit tests + end-to-end smoke tests
```

### Working directories (created at runtime)

| Directory | Contents |
|---|---|
| `input/` | `HBc.fasta`, `IL1Ra.fasta`, `IL1R1.fasta` (required); optional `IL1Ra_IL1R1_reference.pdb`, `HBc_dimer_template.pdb` (6TXU), `custom_linkers.csv` |
| `library/` | `linker_library.csv` (generated) |
| `constructs/<candidate_id>/` | `cleaved.fasta`, `dimer.fasta` |
| `af3/<candidate_id>/{cleaved,dimer}/` | AF3 predictions |
| `rosetta/<candidate_id>/` | InterfaceAnalyzer outputs |
| `md/<candidate_id>/` | MD inputs and trajectories |
| `results/` | `stage1_pass/fail.csv`, `stage2_ranked.csv`, `top_for_md.csv`, `md_metrics_all.csv`, `final_top_linkers.csv`, `results_master.csv` |
| `reports/` | Scatter plots and `final_report.html` |

## Quick Start

### 1. Requirements

- Python 3.8+
- Install Python dependencies:

```bash
pip install -r requirements.txt
```

- **External engines** (optional but required for real predictions/scoring):
  - **AlphaFold 3** (or a compatible local AF3 service)
  - **Rosetta** (`InterfaceAnalyzer` application)
  - **GROMACS** (the only supported MD engine)

> **Note on placeholders.** If `paths.af3_executable`, `paths.rosetta_bin`, or MD tooling are not configured in `config.yaml`, the corresponding steps run in *placeholder mode*: no real computation is executed, but intermediate CSVs and the report skeleton are still produced so you can smoke-test the full workflow end to end. In placeholder mode, Stage 1 yields an **empty** `stage1_pass.csv` by design — missing AF3 metrics are treated as failures (see below). Any stage script failure aborts `run_pipeline.py` with a non-zero exit code.

### 2. Prepare inputs

Place input sequences in `input/` (see `examples/input/` for placeholder examples — replace them with your real sequences):

```
input/
├── HBc.fasta        # HBc-derived scaffold (partial sequence used in the fusion)
├── IL1Ra.fasta      # IL-1 receptor antagonist (cargo)
├── IL1R1.fasta      # IL-1 receptor 1 (binding partner for the cleaved complex)
├── IL1Ra_IL1R1_reference.pdb   # optional, reference complex for DockQ/iRMSD
├── HBc_dimer_template.pdb      # optional, reference HBc dimer (e.g., 6TXU)
└── custom_linkers.csv          # optional, user-supplied linkers (needs a "sequence" column)
```

### 3. Configure

Edit `config.yaml`:

- `paths.*` — executables and output directories
  - Simple AF3 setups: `af3_executable` (receives `--fasta_path` / `--output_dir`)
  - Complex AF3 argument sets (database paths, model params, docker wrappers, …): `af3_command_template` with `{fasta}` / `{output_dir}` placeholders, e.g.
    `af3_command_template: "run_alphafold.sh --db_dir=/data/af3_dbs --fasta_path={fasta} --output_dir={output_dir}"`
- `linker_library.*` — curated/stochastic/custom generation and sequence constraints (standard amino acids only; hydrophobic runs, cysteine policy, charge fraction, forbidden motifs such as the N-linked glycosylation sequon; `run.max_linkers` caps the final library size)
- `filters.stage1/2/3` — hard thresholds for each stage
- `weights` — ranking mode (`weighted`, `hard+DockQ`, `pareto`) and metric weights
- `md` — engine (GROMACS only), simulation time, temperature, timestep, output interval

### 4. Run

```bash
# Full pipeline (Stages 1–3) with final report
python run_pipeline.py --from-stage 1 --to-stage 3 --report

# Stage 1 only
python run_pipeline.py --from-stage 1 --to-stage 1

# Restrict to a subset of candidates (CSV with a candidate_id column)
python run_pipeline.py --from-stage 1 --to-stage 1 --candidates subset.csv
```

Individual steps:

```bash
python scripts/build_library.py       # build the linker library only
python scripts/build_constructs.py    # build FASTA constructs only
python scripts/run_reporter.py        # regenerate plots + final_report.html
python scripts/run_stage1.py --skip-af3   # re-run Stage 1 filtering on existing AF3 outputs
python scripts/run_stage3.py --skip-run   # Stage 3 filtering without launching MD
```

### 5. Test

```bash
pip install pytest
python -m pytest tests/ -q
```

Unit tests cover the filtering logic, AF3 metric parsing, ranking, library constraints, and structure discovery; the end-to-end smoke test copies the repo to a temporary directory and runs Stages 1–3 plus reporting in placeholder mode.

## Pipeline Details

### Linker library

Three sources are merged, de-duplicated, and filtered against sequence constraints:

- **Curated templates** (`library/linker_templates.yaml`): classic `(GGGGS)n`, `(GGS)n`, `(GSG)n`, rigid `(EAAAK)n`, Pro-rich segments, and flexible–rigid–flexible composites, expanded over configured repeat counts.
- **Stochastic linkers**: random sequences drawn from a configurable amino-acid frequency profile (default G/S/A/T/P-rich) at configured lengths, with a fixed random seed for reproducibility.
- **Custom import**: user CSV with a `sequence` column (optional `class`, `template_name`).

Constraints (configurable): max hydrophobic run, cysteine policy, max positively charged fraction, forbidden motifs (e.g., `N[^P][ST]` N-glycosylation sequon).

### Constructs

For every linker, two constructs are generated:

- **cleaved**: single chain `HBc-partial + linker + IL1Ra` together with `IL1R1` as the second chain — models the fusion after release from the particle, binding its receptor.
- **dimer**: two identical `HBc-partial + linker + IL1Ra` chains — models scaffold dimer geometry for HBc-core RMSD checks.

Each candidate gets a stable SHA-1 `candidate_id` computed from the linker sequence plus the filter/weight/run configuration subset, so results are reproducible and resumable across runs with identical settings.

### Stage 1 — AF3 confidence filter

AF3 predictions are parsed for pLDDT, pTM, ipTM, and interface PAE. Hard thresholds (defaults: structured-region pLDDT ≥ 80, pTM ≥ 0.45, ipTM ≥ 0.45, interface PAE ≤ 12.5 Å) split candidates into `stage1_pass.csv` / `stage1_fail.csv` (with `fail_reason`). Missing/NaN metrics (prediction not produced) are treated as failures with an explicit `missing ...` reason. The linker region is excluded from the structured-region pLDDT, and interface PAE is averaged over the cargo (IL1Ra) × receptor (IL1R1) residue block.

### Stage 2 — interface scoring & ranking

For Stage-1 survivors: Rosetta InterfaceAnalyzer metrics (ΔG_separated, dG per area, buried SASA, packstat, interface H-bonds, shape complementarity), DockQ / iRMSD / Fnat against the reference complex, and HBc-core backbone RMSD against the reference dimer. The gate follows a *fail-on-measured-bad* principle: candidates with HBc-core RMSD ≥ the loose threshold or packstat below `packstat_min` are hard-failed (recorded in `stage2_fail_reason`); metrics that could not be measured (external tool / reference template not configured) are annotated `unknown` and not eliminated. Survivors are ranked (weighted score by default; DockQ-only or Pareto front modes available), and the top *N* eligible candidates are written to `top_for_md.csv`.

### Stage 3 — MD & final selection

Top candidates undergo MD (GROMACS; engine hooks provided). Trajectory metrics are computed directly from the trajectory with MDTraj: interface iRMSD, interface contact counts and contact retention relative to the first frame, interface H-bond occupancy, interface SASA, HBc-core RMSD, and cargo (IL1Ra) RMSF. Potential energy / temperature require GROMACS `.edr` files and remain NaN (they do not participate in filtering). Stage-3 thresholds (default: iRMSD ≤ 3.5 Å, contact retention ≥ 0.65, HBc-core RMSD ≤ 2.0 Å) are applied and survivors are written to `final_top_linkers.csv`.

### Reporting

`reports/` receives scatter plots (linker length vs DockQ, length vs dG/area, DockQ vs packstat) and `final_report.html` summarizing the final candidates (sequence, class, template, key metrics, selection reasons, structure paths).

## Outputs Cheat Sheet

| File | Meaning |
|---|---|
| `results/stage1_pass.csv` | Candidates passing AF3 confidence thresholds |
| `results/stage2_ranked.csv` | Stage-2 metrics + rank scores for all Stage-1 survivors |
| `results/top_for_md.csv` | Top-N candidates forwarded to MD |
| `results/md_metrics_all.csv` | Trajectory-derived metrics per candidate |
| `results/final_top_linkers.csv` | Final nominees passing Stage-3 |
| `reports/final_report.html` | Human-readable final report |

## Limitations & Notes

- **External tool integration is adapter-based.** AF3, Rosetta, and MD calls are thin wrappers. AF3 supports both a simple executable mode (`paths.af3_executable`) and a full command template (`paths.af3_command_template`); Rosetta expects `InterfaceAnalyzer.*` in `paths.rosetta_bin`; MD currently supports GROMACS only. Without them, the pipeline runs in placeholder mode and produces framework outputs only.
- **AF3 output conventions.** Both AF2-style (`ranked_0.pdb` + `scores.json` / `ranking_debug.json`) and AF3-style (`ranked_0.cif` + `summary_confidences.json` + `scores/*.json` with `full_plddt` / `full_pae`) outputs are supported; mmCIF structures are auto-converted to same-name PDB files for downstream Rosetta/GROMACS/MDTraj use.
- **MD input preparation and DockQ are placeholder-level.** `prepare_md_input` / `run_md` expect a real GROMACS workflow (pdb2gmx → solvate → genion → grompp → mdrun) to produce `topol.tpr` / `md.xtc`; DockQ requires `--dockq-script` pointing at a DockQ installation. Wire these in before trusting Stage-2/3 absolute values.
- Thresholds and weights in `config.yaml` are starting points, not universal defaults; recalibrate for your construct family.

## Citation

If this pipeline contributes to your research, please cite this repository (citation to be updated upon publication).

## License

Released under the [MIT License](LICENSE).
