---
name: proteomics
description: Analyze quantitative proteomics matrices and generate a complete Chinese report with data audit, QC, limma, paired analysis, missingness sensitivity, candidate evidence grades, local preranked GSEA, WGCNA, independent cohort validation, evidence scoring, audit, STRING PPI, PubMed evidence, research gap review, interactive HTML, differential-protein tiers, GO/KEGG/Reactome enrichment, ranked pathway analysis, figures, and CSV tables. Use for two-group or multi-group global proteomics, tissue or biofluid proteomics, secretome, ECM-enriched proteomics, and protein-level PTM-enrichment projects when a protein abundance matrix and sample metadata are available. Select disease- or biology-specific modules only from the verified study context; never force a scar, ECM, tumor, immune, metabolic, or other topic module onto an unrelated project.
---

# 通用蛋白组学分析

## 开始入口

Before analysis, establish these items from the user or supplied metadata:

1. Confirm organism, tissue or biofluid, biological groups, sample counts, and the primary contrast.
2. Confirm whether the table represents global proteome, secretome, ECM-enriched proteome, subcellular fraction, or PTM-enriched material.
3. Confirm whether abundance values are raw intensity, normalized intensity, or already log2 transformed.
4. Ask for the main biological question and any explicitly requested pathway or candidate-protein list.
5. Use a “confirm only what changes the result” intake: when data type, groups, organism, and comparison are already unambiguous, begin the generic core analysis directly. Ask before applying a disease-specific interpretation, an optional external-database module, or a custom biological-process panel if the context is ambiguous.
6. For biological-process interpretation, offer a default panel (inflammation, ECM, metabolism, immunity, and cell cycle), a selectable standard panel, and user-defined categories. Do not force users to choose before the generic core can begin.

**Mandatory intake gate:** Before downloading data, running any differential test, or creating an interpretive report, ask the user for their main scientific question and any proteins/pathways they want prioritized. If the user chooses not to specify them, state the default question and default panel that will be used, then proceed. Do not silently substitute an automated enrichment list for the user's biological question. In the final report, place the declared question, selected topics, and requested proteins on the first page; show a pathway-to-protein evidence table for every selected topic and provide an explicit full-pathway table rather than only a Top-N plot.

**Mandatory report format:** Deliver one integrated Chinese `report.html`, not a terse technical report plus a separate interpretive supplement. Its first half must be a reader-friendly “question → answer → key proteins → pathway themes → pathway-to-protein evidence → validation” narrative, styled with a compact result-card summary and plain-language takeaways. Its second half must retain the complete technical appendix: design, filters, QC, all core figures, full result tiers, methods, limitations, and file guide. Keep every significant pathway in a searchable/scrollable table; explain database-term redundancy by grouping related entries into biological themes while retaining the individual source terms and their matched proteins.

**Report-language rule:** Write only study content, methods, results, interpretation, and limitations. Never include agent/process narration such as “以下逐条列出”, “不再只显示数量”, “先读这里”, “无需再阅读另一份报告”, “原始报告”, or “补充报告”. Use direct neutral headings such as “按生物学主题归类”, “专题通路”, “专题蛋白”, and “完整分析、图件与候选验证”.

Do not ask for a cell-marker panel by default. If the user supplies a custom gene or protein list, compare it with measured protein abundance and label the result as targeted protein-level inspection, not RNA expression or cell-fraction estimation.

## 数据可用性与设计检查

Require a protein-level quantitative matrix and sample metadata containing `sample_id` and `group`; accept optional `patient_id`, `batch`, `fraction`, `sex`, `site`, and `age`.

- Accept CSV, TSV, or XLSX matrices with stable protein identifiers and numeric sample columns. The bundled script supports Proteome Discoverer protein tables and standard MaxQuant `proteinGroups.txt` files (use `LFQ intensity` columns through sample metadata).
- Resolve sample IDs exactly and report unmatched records. Never silently drop samples.
- If only `.raw`, `.mzML`, `.mzXML`, `.mgf`, `.wiff`, or `.d` acquisition files are supplied, stop before differential analysis and run [scripts/plan_raw_reprocessing.py](scripts/plan_raw_reprocessing.py) to create a raw-file inventory, sample-sheet template, reviewed DDA/DIA parameter handoff, manifest, and downstream matrix-analysis command. Do not execute a search or infer DDA/DIA, instrument tolerances, FASTA release, enzyme specificity, modifications, spectral-library choice, or match-between-runs policy without verified study metadata and user approval.
- Treat technical fractions and enrichment layers separately. Never pool incompatible abundance scales.
- For a full v0.6.0 run with metadata use `--model limma` and [advanced design instructions](references/advanced-model.md). Select one prespecified contrast at a time. Pass verified factors and continuous covariates explicitly. Require `--paired` for matched pairs. The CLI retains Welch for legacy independent contrasts. Never silently fall back to Welch for a complex design.
- Include 50/70/90% filter sensitivity, low-tail substitution stress, leave-one-unit-out direction and A–D internal evidence grades. Show the reason for grade B before dropping an interesting candidate. Keep the primary analysis separate.
- Use paired models only when pairing is proven by `patient_id`; otherwise use an unpaired model and state the limitation.
- Stop a contrast when there are fewer than three biological samples per group, group and batch are perfectly confounded, or all retained proteins are missing in a group.

## 研究发现与交叉验证

For full v0.6.0 runs include the precision config in [statistical review](references/precision.md) before discovery. Check missingness, stability and available design, batch, clinical and replication evidence. Document skipped analyses.

For full v0.6.0, external replication, WGCNA, expanded literature, scoring or report auditing, follow [discovery workflow](references/discovery.md). Use [cohort search](scripts/cohort_search.py), [expanded PubMed](scripts/deep_literature.py) and [final integration](scripts/discovery.py) after the base limma analysis. Finish any optional STRING step first. Deliver linked discovery and statistics pages. Report sample-size skips, incomplete searches, contradictory evidence, coverage and audit failures. Do not score unmatched cohorts as independent replication. Keep the original outputs intact.

## 通用核心分析

1. Preserve the source file and audit identifiers, duplicate rows, numeric columns, zeros, negative values, missingness, and abundance scale.
2. Record every protein-exclusion reason. Collapse duplicate identifiers only with a declared rule; prefer the row with the highest median abundance when no better protein-inference rule is available.
3. Pass the verified scale explicitly. Use `--input-scale linear` for positive intensities with zeros as missing, or `--input-scale log2` for log2 abundances with real zeros and negative values. If zero encodes missingness on a log scale, first recode those placeholders as missing in a working copy. Never infer the scale solely from the range.
4. Default to at least 70% observed samples in each group for the tested contrast unless study-specific missingness requires a justified alternative. Round up separately per group. Document any fixed-count override via `--min-observed N`. Both groups with zero within-group variance exclude that protein from Welch testing.
5. Report sample QC: quantified-protein counts, missingness, abundance boxplots and densities, sample CV, correlation heatmap, PCA, and hierarchical clustering. Flag possible outliers but never delete them automatically.
6. Fit a model appropriate to the verified design. Report effect size, P value, BH FDR, observed sample counts, and standard error or confidence interval when available.
7. Use three reporting tiers:
   - `all_tested_proteins.csv`: every protein that passed quality and observation filters and entered statistical testing;
   - `fdr_significant_proteins.csv`: FDR < 0.05 without an effect-size cutoff;
   - `strict_differential_proteins.csv`: FDR < 0.05 and absolute log2 fold change >= 1 by default.
8. Retain `excluded_proteins_and_reasons.csv` so “not significant” can be distinguished from “not tested.” Allow the user to change thresholds while retaining the complete tested table.

## 功能与通路分析

Use all tested proteins with valid identifiers as the enrichment universe.

- Perform separate over-representation analysis for strict proteins higher and lower in the comparison using GO Biological Process, Molecular Function, Cellular Component, KEGG, and Reactome.
- Repeat over-representation analysis for the FDR-only higher and lower tiers as an explicitly labeled exploratory sensitivity layer. Never merge or describe these results as strict-tier evidence.
- Produce separate higher and lower enrichment plots, three database-specific bidirectional plots for GO, KEGG, and Reactome, and one combined bidirectional plot. Build every bidirectional plot from the two separate analyses; never merge higher and lower proteins into one directionless query. Encode direction by left/right position. In the combined plot, encode database by color, prefix every label with its source, and include a database legend.
- Perform ranked pathway analysis on the complete signed statistic when identifiers and ranking quality support it. The bundled script uses predeclared 10%, 20%, and 30% prefixes at both ranking directions and retains the best result per term. Label this as ranked-prefix enrichment, not classical GSEA. Use a true permutation-based GSEA engine only when its gene sets and permutation method are available and documented.
- Prefer an organism-matched local GMT with `--gmt` for fgseaMultilevel. Use `--skip-ora` to prevent external queries. Identify databases actually analyzed. Report ES, NES, nominal P value, multiple-testing FDR, leading-edge proteins, the permutation count and method. With small sample groups, use gene-set permutations for preranked GSEA and state that it is not phenotype-label permutation GSEA.
- For PPI, literature, novelty or the interactive research report follow [research evidence](references/research.md) after limma. Run [research.py](scripts/research.py) on the completed directory. Review abstracts per gene and PMID, record exclusions and rerender offline. Link research.html from the integrated report. Never treat missing searches as evidence of novelty.
- When the user authorizes STRING lookup, construct PPI from strict differential proteins. Save all returned edges; display a readable high-confidence subnetwork and clearly state that STRING associations do not demonstrate direct interaction in the current samples.
- Add a key pathway–protein map from GSEA leading-edge proteins. This map connects enriched pathways to measured proteins but does not establish causality.
- Save complete enrichment tables, empty-result tables, identifier mapping rates, database source, analysis date, and background definition.
- Treat enrichment as hypothesis-generating and do not infer mechanism from database membership alone.

## 三级专题模块路由

Always run the generic core. Route optional modules at three levels and allow multiple selections:

- Data type: global, tissue, biofluid, cell, secretome, extracellular vesicle, ECM, subcellular, PTM, or multi-layer.
- Biology: immune/inflammation, metabolism/mitochondria, cell cycle/proliferation, cell death, autophagy/lysosome, oxidative stress, ER stress/proteostasis, DNA damage/repair, fibrosis/wound healing, angiogenesis/hypoxia, adhesion/cytoskeleton, secretion/membrane traffic, complement/coagulation, protease balance, senescence/aging, infection/host response, or drug/toxicity.
- Organ or disease: tumor, cardiovascular, liver, kidney, lung, neurology, musculoskeletal, or skin/wound.
- Custom topic: use a user-supplied candidate or pathway list only as a targeted protein-level module.
- Biological-process explanation: by default summarize inflammation, ECM, metabolism, immunity, and cell cycle. Allow any subset of a standard panel (cell death, autophagy/lysosome, oxidative stress, ER stress/proteostasis, DNA damage/repair, angiogenesis/hypoxia, adhesion/cytoskeleton, secretion/membrane traffic, complement/coagulation, and senescence) or user-defined `name + keyword/term pattern` categories. For each category, report ORA/GSEA evidence, direction, representative terms and leading-edge proteins; say “not supported by the current analysis” rather than “absent” when no signal is found.

State the annotation source and version for every topic module. If the topic is unclear, deliver only the generic core and recommend options rather than choosing silently. Read [references/pxd015057.md](references/pxd015057.md) only when analyzing PXD015057 or its keloid ECM design.

## PTM 与多层数据

Analyze global proteome and PTM-enriched tables in separate output folders. A protein-level PTM-enrichment table supports only a protein-level enrichment-layer analysis. Require modified-peptide quantification, site localization confidence, and site-level statistics before claiming modification-site changes.

When both global and PTM-enriched layers are available, add matched-protein overlap, direction-concordance scatterplots, and intersection tables without combining their abundance matrices.

## 候选蛋白验证

Read [references/validation-prioritization.md](references/validation-prioritization.md) when the user asks which proteins to validate or when producing a validation section. This is a general selection framework, not a fixed disease-specific protein list.

Build the candidate panel from the current dataset and declared comparison. Combine statistical evidence, effect size, observation completeness, within-group consistency, leave-one-case-out direction stability, significant pathway or selected-topic coverage, assay feasibility, and sample-composition risk. Prefer strict-tier proteins, but label any exploratory candidate explicitly. Include both directions when supported, avoid selecting many interchangeable members of one protein family, and favor a small set that covers distinct biological questions. Produce a core panel and an expanded panel; for every candidate state the data-derived reason, orthogonal method, and major caveat.

Adapt validation advice to the actual material: address anatomy and cell composition for tissue; collection, depletion and hemolysis for biofluid; passage, confluence and treatment timing for cells; cell number, viability and isolation purity for secretome or extracellular vesicles; fraction purity for subcellular or ECM preparations; and modified-peptide, site-localization and global-protein normalization for PTM studies. Do not infer cell proportions, mechanism, diagnostic value, or causality from bulk abundance alone.

Use a documented dataset-specific example only when the user explicitly selects that profile or when dataset identity and comparison labels match it. Never activate a skin, scar, tumor, immune, or other disease-specific panel merely because a broad topic module was selected.

## 固定交付物

Create a self-contained output folder with CSV tables, PNG figures, a figure manifest, and a Chinese `report.html`.

Core figures:

1. quantified proteins per sample;
2. missingness and missingness pattern;
3. abundance boxplot and density;
4. sample CV distribution;
5. sample correlation heatmap;
6. PCA;
7. hierarchical sample clustering;
8. strict volcano plot;
9. MA plot;
10. strict higher/lower counts;
11. Top 50 differential-protein heatmap;
12. higher enrichment bubble plot;
13. lower enrichment bubble plot;
14. combined GO/KEGG/Reactome bidirectional enrichment plot with source labels and colors;
15. separate GO, KEGG, and Reactome bidirectional plots;
16. ranked pathway summary when available;
17. FDR-only exploratory higher, lower, and bidirectional enrichment figures;
18. topic-module figures only when selected.
19. permutation-based preranked GSEA curves when matching gene sets are available;
20. STRING PPI high-confidence network when externally authorized and interactions are returned;
21. biological-process evidence summary for default, selected, or custom categories;
22. candidate-protein group comparison display, preserving individual-sample values whenever the input matrix is retained;
23. key pathway–protein correspondence map based on GSEA leading-edge proteins.

Core tables:

- analysis and sample-QC summaries;
- all tested, FDR-significant, strict, strict-higher, strict-lower, and Top 50 proteins;
- excluded proteins with exclusion reasons;
- identifier mapping report;
- separate higher/lower GO-BP, GO-MF, GO-CC, KEGG, and Reactome results;
- ranked pathway results;
- candidate validation priorities with consistency metrics, rationale, suggested method, and caveats;
- topic-module and cross-layer tables only when applicable.
- GSEA result tables, cached gene sets, leading-edge proteins, and method/permutation metadata when GSEA runs;
- STRING raw response and PPI edge table when PPI runs;
- biological-process evidence summary and key pathway–protein mapping table when these modules run.

Use [scripts/run_proteomics_matrix.py](scripts/run_proteomics_matrix.py) as the executable core and extend it without removing complete result tiers. Install its Python dependencies from [requirements.txt](requirements.txt) in an isolated environment when they are unavailable. Inspect every rendered PNG before delivery. The report must state data scope, design, transformations, filters, model, thresholds, QC warnings, supported findings, unresolved findings, and limitations.

Write the Chinese report for a beginning student as well as an experienced analyst. Define protein abundance, log2 fold change, P value, BH FDR, strict versus exploratory tiers, PCA, correlation, CV, heatmap Z scores, GO-BP/MF/CC, KEGG, Reactome, ORA, ranked-prefix analysis, GSEA (ES/NES and leading edge), and PPI in plain language. For every figure, add “how to read,” “what it may indicate,” and the relevant evidence tier. Integrate the GSEA, PPI, biological-process summary, candidate-protein display, and pathway–protein correspondence into the same Chinese `report.html`, rather than requiring a separate report. Summarize sample-level QC, group separation, possible outliers, key higher and lower proteins, their fold changes and FDR values, key pathways and directions, selected topic modules, biological interpretation, and validation suggestions. Never turn an automated explanation into a causal or clinical claim.

Show at most Top 15 terms per direction in each database-specific plot and Top 10 per direction in a combined multi-database plot. Preserve all significant terms in CSV and state the display limit in the report and figure guide.

Use cautious language such as “提示相关” or “与……一致.” Do not claim causality, diagnostic value, therapeutic efficacy, cell-composition changes, or PTM-site changes without the required evidence.

## 联合分析输出接口 1.0

使用 --metadata 运行后，analysis_parameters.json 记录效应、标识、样本表指纹与相关矩阵尺度。tables/joint_samples.csv 保留筛选后的样本元数据，patient_id 映射为 donor_id。输入需保留经核实的去标识供者、样本条码、批次和临床分类字段。仅在 limma 输出完整对数矩阵、供者一对一且组间独立时启用 multiomics-joint 的 matched 模式。无配对依据时使用 effects_only。不要把组学间同供者误设为组间配对。
