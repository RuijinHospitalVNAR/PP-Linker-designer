# HCMI Linker Design & Screening Pipeline

[English](README.en.md) | **简体中文**

基于 HBc–IL1Ra 融合体系的 linker 设计与筛选流水线，实现 **Library → AF3 → Rosetta → MD → Ranker** 全流程。

术语约定：**HBc** 指 Hepatitis B core antigen 衍生载体蛋白；**HCMI** 为本 pipeline / 融合体系代号（仅用于标题）。

## 目录结构

- `input/`：HBc.fasta, IL1Ra.fasta, IL1R1.fasta；可选 IL1Ra_IL1R1_reference.pdb、HBc_dimer_template.pdb（6txu）、custom_linkers.csv
- `examples/input/`：占位示例输入（仅演示格式，请替换为实际序列）
- `library/`：linker_templates.yaml、linker_library.csv
- `constructs/`：每条候选的 cleaved.fasta、dimer.fasta
- `af3/`：AF3 预测结果与 af3_metrics.csv
- `rosetta/`：Rosetta 打分结果
- `md/`：MD 输入与轨迹
- `results/`：stage1_pass/fail、stage2_ranked、top_for_md、md_metrics_all、final_top_linkers、results_master
- `reports/`：图表与 final_report.html
- `tests/`：pytest 单元测试与端到端冒烟测试

## 使用说明

1. 将输入序列放入 `input/`：`HBc.fasta`、`IL1Ra.fasta`、`IL1R1.fasta`（必选）；模板 PDB 与 `custom_linkers.csv` 可选。格式可参考 `examples/input/`。
2. 修改 `config.yaml` 中的路径（如 `paths.af3_executable` 或 `paths.af3_command_template`、`paths.rosetta_bin`）、阈值（`filters`）和权重（`weights`）。
3. 运行流水线（任一阶段失败会以非 0 退出码中止）：
   - 全流程：`python run_pipeline.py --from-stage 1 --to-stage 3 [--report]`
   - 仅 Stage1：`python run_pipeline.py --from-stage 1 --to-stage 1`
   - 单独建库：`python scripts/build_library.py`
   - 单独构建：`python scripts/build_constructs.py`
   - 报告：`python scripts/run_reporter.py`

### AF3 配置

- 简单场景：`paths.af3_executable` 指向可执行脚本（收到 `--fasta_path` / `--output_dir`）。
- 复杂参数（db/模型路径等）：配置 `paths.af3_command_template`，支持 `{fasta}` / `{output_dir}` 占位符，例如：

```yaml
af3_command_template: "run_alphafold.sh --db_dir=/data/af3_dbs --fasta_path={fasta} --output_dir={output_dir}"
```

输出格式兼容 AF2（`ranked_0.pdb` + `scores.json`）与 AF3（`ranked_0.cif` + `summary_confidences.json` + `scores/*.json`）；mmCIF 会自动转换为同名 PDB 供 Rosetta/GROMACS/MDTraj 使用。

## 依赖

- Python 3.8+
- 安装：`pip install -r requirements.txt`（含 pytest 之外的运行依赖；跑测试需 `pip install pytest`）
- AF3、Rosetta、GROMACS 需在本地安装并在 `config.yaml` 中配置可执行路径；未配置时对应步骤为占位运行，仍可生成中间 CSV 与报告框架。
- MD 引擎目前仅支持 GROMACS。

## 测试

```bash
python -m pytest tests/ -q
```

单元测试覆盖筛选逻辑、指标解析、排序、建库约束与结构发现；端到端冒烟测试在临时目录中以占位模式跑通 Stage1→3 与报告。

## 筛选判定原则

- **Stage1**：AF3 指标缺失（NaN，如 AF3 未配置/预测失败）一律判 fail 并注明 `missing ...` 原因；占位模式下 `stage1_pass.csv` 预期为空。
- **Stage2**：按"测得不合格才淘汰"执行——HBc core RMSD ≥ loose 阈值、packstat < `packstat_min` 判 fail（`stage2_fail_reason`）；因外部工具/参考模板未配置而未测得（NaN）标注为 `unknown`，不淘汰。`top_for_md.csv` 仅从未硬性失败的候选中选取。
- **Stage3**：MD 指标（iRMSD、接触保留率、HBc core RMSD、RMSF、界面 SASA 等）由轨迹真实计算（mdtraj）；势能/温度等需 GROMACS `.edr` 的指标保持 NaN，不参与判定。
- **建库约束**：仅接受 20 种标准氨基酸（X/B/J/O/U/Z 等会被过滤）；支持最大疏水连续段、Cys 策略、正电比例上限与禁用 motif（如 N-糖基化 sequon）；`run.max_linkers` 为全库截断上限。

## 许可证

MIT License（见 [LICENSE](LICENSE)）。
