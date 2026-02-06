# HCMI Linker Design & Screening Pipeline

基于 HBc–IL1Ra 融合体系的 linker 设计与筛选流水线，实现 **Library → AF3 → Rosetta → MD → Ranker** 全流程。

## 目录结构

- `input/`：HBc.fasta, IL1Ra.fasta, IL1R1.fasta；可选 IL1Ra_IL1R1_reference.pdb、HBc_dimer_template.pdb（6txu）、custom_linkers.csv
- `library/`：linker_templates.yaml、linker_library.csv
- `constructs/`：每条候选的 cleaved.fasta、dimer.fasta
- `af3/`：AF3 预测结果与 af3_metrics.csv
- `rosetta/`：Rosetta 打分结果
- `md/`：MD 输入与轨迹
- `results/`：stage1_pass/fail、stage2_ranked、top_for_md、md_metrics_all、final_top_linkers、results_master
- `reports/`：图表与 final_report.html

## 使用说明

1. 将输入序列放入 `input/`：`HBc.fasta`、`IL1Ra.fasta`、`IL1R1.fasta`（必选）；模板 PDB 与 `custom_linkers.csv` 可选。
2. 修改 `config.yaml` 中的路径（如 `paths.af3_executable`、`paths.rosetta_bin`）、阈值（`filters`）和权重（`weights`）。
3. 运行流水线：
   - 全流程：`python run_pipeline.py --from-stage 1 --to-stage 3 [--report]`
   - 仅 Stage1：`python run_pipeline.py --from-stage 1 --to-stage 1`
   - 单独建库：`python scripts/build_library.py`
   - 单独构建：`python scripts/build_constructs.py`
   - 报告：`python scripts/run_reporter.py`

## 依赖

- Python 3.8+
- 安装：`pip install -r requirements.txt`
- AF3、Rosetta、GROMACS/AMBER 需在本地安装并在 `config.yaml` 中配置可执行路径；未配置时对应步骤为占位运行，仍可生成中间 CSV 与报告框架。
