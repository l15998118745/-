# RNA LLM · Cancer373 与 Gut 分析脚本

[双周进展与主要结果](../../project/records/2026-12-13_to_12-26_RNA-LLM.md) · [全部分析流程](../README.md)

这三个任务按原工程的相对层级和日期存放。建议按表中顺序阅读，后续任务会用到前一个任务的结果。

| 任务 | 入口与关键文件 | 主要输出（原工程内） |
| --- | --- | --- |
| [12.15 Cancer373 内部验证](comparisons/2026-12-15_cancer373_internal_validation_sequence_controls_TPM_v1/) | [命令记录](comparisons/2026-12-15_cancer373_internal_validation_sequence_controls_TPM_v1/provenance/commands.sh)、[特征构建](comparisons/2026-12-15_cancer373_internal_validation_sequence_controls_TPM_v1/scripts/features.py)、[配对比较](comparisons/2026-12-15_cancer373_internal_validation_sequence_controls_TPM_v1/scripts/compare.py) | `results/comparisons/` 下的二分类和五分类汇总、配对区间 |
| [12.15 Gut 外部验证](gut/2026-12-15_cancer373_to_gut_binary_external_validation_v1/) | [评分方案](gut/2026-12-15_cancer373_to_gut_binary_external_validation_v1/provenance/protocol.md)、[运行入口](gut/2026-12-15_cancer373_to_gut_binary_external_validation_v1/provenance/commands.sh)、[评估](gut/2026-12-15_cancer373_to_gut_binary_external_validation_v1/scripts/evaluate.py) | `results/gut_metrics.tsv`、`operating_points.tsv`、`centers.tsv` |
| [12.24 Gut 序列对照](comparisons/2026-12-24_cancer373_to_gut_sequence_controls_v1/) | [方案](comparisons/2026-12-24_cancer373_to_gut_sequence_controls_v1/provenance/protocol.md)、[对照构建](comparisons/2026-12-24_cancer373_to_gut_sequence_controls_v1/scripts/controls.py)、[评估](comparisons/2026-12-24_cancer373_to_gut_sequence_controls_v1/scripts/evaluate.py)、[核验](comparisons/2026-12-24_cancer373_to_gut_sequence_controls_v1/scripts/check.py) | `results/auroc.tsv`、`summary.tsv`、`individual.tsv` |

## 运行前准备

这是原工程的脚本快照。仓库没有分发受控输入、逐例预测、模型权重、外部推理代码或共享环境。仅克隆仓库无法从头运行。请向项目数据维护者申请相应访问权限，并在原工程的独立工作副本中按以下步骤准备。

1. 把本目录的 `comparisons/` 和 `gut/` 放到工程的 `analyses/` 下，保留任务名。工程根目录需有 `project_config.json`。每次进入一个全新的任务目录，执行 `mkdir -p inputs results figures logs/slurm provenance`，保留随附的协议文件。
2. 原分类环境为 Linux、Bash、Python 3.12、scikit-learn 1.9.1，另需 NumPy、pandas、SciPy、joblib、Matplotlib。模型反序列化须匹配原环境，仅加载可信来源的模型。激活相应 Conda 环境或将 `CFRNA_ENV` 指向该环境根目录。内部验证的推理另用原工程的 `env/`、`source/` 和 `models/codonbert/`。
3. 公开版将分类环境的绝对路径改为读取 `CFRNA_ENV` 或 `CONDA_PREFIX`，将集群分区改为读取 `SLURM_PARTITIONS`。使用内部任务的提交脚本前，将此变量设为有权限使用的 Slurm 分区名。Python 分析逻辑保持原样。

## 各任务的输入与顺序

### 1. Cancer373 内部验证

按 [paths.py](comparisons/2026-12-15_cancer373_internal_validation_sequence_controls_TPM_v1/scripts/paths.py) 核实 `shared/inputs/cancer373_exp.tsv`、`analyses/shared_sequence/` 下的 v27 注释、向量与推理脚本，以及 `analyses/TPM/` 下的基线预测、模型、折号和分类模块。沿用 5,301 个基因的原始索引顺序。

[commands.sh](comparisons/2026-12-15_cancer373_internal_validation_sequence_controls_TPM_v1/provenance/commands.sh) 记录了当时分阶段执行的命令，含抽查和异步作业。请逐步执行。先核对输入并构造打乱序列，再提交推理与基础特征任务。确认基础特征任务成功后提交拟合，最终汇总依赖拟合作业。以 `results/comparisons/COMPLETE` 标记判断汇总是否完成。

### 2. Gut 外部验证

在任务的 `inputs/` 下准备 `cancer373_exp.tsv`、`gut_exp.tsv`、`metadata_long.tsv`、`sample-info.txt`，以及指向原工程的 `expression_weighted_samples/`、`binary_L2/` 和指向任务 1 的 `results/binary/C1/` 的 `C1` 链接。核实基因与样本顺序后，在任务目录运行：

```bash
bash provenance/commands.sh
```

命令依次训练、锁定阈值、评估 Gut、质控并复核留中心结果。已有阈值文件时入口会停止。

### 3. Gut 补充序列对照

复用任务 2 的输入。在 `inputs/` 下另建两个相对链接，`internal` 指向任务 1 的 `results/`，`original` 指向任务 2 的 `results/`。在任务目录执行：

```bash
bash scripts/manifest.sh > logs/manifest.log 2>&1
bash scripts/analyze.sh scripts/controls.py > logs/fit.log 2>&1
bash scripts/analyze.sh scripts/evaluate.py > logs/eval.log 2>&1
TASK_PYTHON=/usr/bin/python3 bash run.sh scripts/check.py > logs/check.log 2>&1
```

C2、C4 和 C5a 分别用 11、23、37、53、71 五个种子，C7 用密码子频率。原模型的预测与阈值只用于复核和比较。运行生成的输入清单、路径、模型和逐样本结果应保留在授权工作区。
