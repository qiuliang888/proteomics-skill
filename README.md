# Proteomics Analysis Skill

一个面向定量蛋白组学矩阵的 Codex skill。它生成样本质控、两组差异蛋白、GO/KEGG/Reactome 富集、专题解读、候选验证优先级，以及自包含中文 `report.html`。

## 适用范围

- 已处理的蛋白水平定量矩阵：CSV、TSV、XLSX，或常见 Proteome Discoverer/MaxQuant 导出表。
- 一个独立的两组比较，每组至少 3 个生物学样本。
- 全蛋白组、组织、体液、细胞、分泌组、ECM/亚细胞富集层或蛋白水平 PTM 富集层。

不适用于仅含 `.raw`/`.mzML`/鉴定文件的项目；这类数据需要先独立完成质谱重处理。配对设计、批次、协变量、重复测量和多组主效应目前也不应使用本脚本的 Welch t 检验替代设计矩阵模型。

## 原始质谱数据：预检与重处理交接

对于 `.raw`、`.mzML`、`.mzXML`、`.mgf`、`.wiff` 或 `.d` 文件，先运行原始数据预检。它会生成文件清单与哈希、样本表模板、DDA/DIA 参数交接模板、阻断项清单和后续蛋白矩阵分析命令；**不会猜测参数或直接执行检索**。

```bash
python proteomics/scripts/plan_raw_reprocessing.py \
  --raw-dir raw_files \
  --out raw_preflight \
  --acquisition DIA \
  --sample-sheet samples.csv \
  --organism hsapiens \
  --fasta /path/to/reviewed_proteome.fasta \
  --spectral-library /path/to/library.tsv
```

DIA 默认路由至 DIA-NN，DDA 默认路由至 FragPipe/MSFragger。两者均需由研究者确认仪器容差、酶切、固定/可变修饰、FASTA 版本、FDR、定量方式和批次处理策略。完成检索与蛋白定量后，再将导出的蛋白矩阵交给本项目的主分析脚本。

## 安装

```bash
python -m venv .venv
.venv/bin/python -m pip install -r proteomics/requirements.txt
```

## 最小运行示例

```bash
.venv/bin/python proteomics/scripts/run_proteomics_matrix.py \
  --input protein_matrix.csv \
  --metadata sample_metadata.csv \
  --case-label Treatment \
  --control-label Control \
  --out results/treatment_vs_control \
  --organism hsapiens \
  --scientific-question "Treatment 与 Control 的蛋白组差异是什么？"
```

`sample_metadata.csv` 必须含有 `sample_id,group` 两列，且 `sample_id` 与矩阵列名完全一致。可选专题模块示例：`--data-module tissue --biology-module immune-inflammation --organ-module tumor --topic ecm`。

## 输出与统计原则

- 默认仅对两组内各至少 3 个观测值的蛋白进行 Welch t 检验；P 值使用 BH 方法校正。
- `all_tested_proteins.csv`：进入统计检验的全部蛋白。
- `fdr_significant_proteins.csv`：BH FDR < 0.05。
- `strict_differential_proteins.csv`：FDR < 0.05 且 `|log2FC| >= 1`。
- `report.html`、`figures/`、`tables/` 与 `figure_manifest.csv` 构成完整交付物。

GO、KEGG 与 Reactome ORA 使用 g:Profiler 公共 API；请确认所在机构允许把基因符号发送给该公共服务。默认同时保留严格层、FDR-only 探索层及 ranked-prefix 层，后两者不应被表述为严格差异通路证据。

## 可复现性与缓存

每次在线富集会在 `tables/enrichment_cache.json` 记录输入文件 SHA-256、比较参数、运行日期、数据库服务和来源。只有输入和统计参数完全一致时，才能使用：

```bash
... run_proteomics_matrix.py [原始参数] --reuse-enrichment
```

`--skip-enrichment` 不查询也不复用任何富集结果。详见 [可复现性说明](docs/REPRODUCIBILITY.md)。

## 开发与测试

```bash
.venv/bin/python -m unittest discover -s tests -v
```

测试使用仅供流程验证的合成小矩阵，不包含患者数据。数据集特异的脚本仅作为示例，位于 `examples/`，不属于通用分析核心。

## 局限与负责任使用

本工具报告的是蛋白丰度与分组的关联，不能据此证明因果、细胞比例变化、临床诊断价值或治疗效果。组织样本尤其应控制取材部位、坏死、血液污染、肿瘤与间质比例。候选蛋白必须在独立生物学队列或独立实验中验证。

## 许可与引用

本项目采用 [MIT License](LICENSE)。请按 [CITATION.cff](CITATION.cff) 引用软件；外部数据库的使用与引用要求以其各自条款为准。
