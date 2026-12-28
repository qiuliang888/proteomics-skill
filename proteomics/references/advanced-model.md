# v0.3.0 · Design-aware analysis

Use Rscript with Bioconductor limma. Local GMT enrichment additionally requires fgsea, BiocParallel and ggplot2. Keep the R scripts beside the Python entry point. Derive the organism, log scale, paired status and contrast from study records.

```bash
python proteomics/scripts/run_proteomics_matrix.py \
  --input matrix.csv --metadata sample_sheet.csv --input-scale linear \
  --case-label Treatment --control-label Control --model limma \
  --scientific-question "Which proteins differ between the two groups?" \
  --skip-ora --gmt human_bp.gmt --organism hsapiens --out results/treated_vs_control
```

- Inputs must have at least three independent samples per group or three complete pairs. Each invocation selects one named contrast. For multiple groups predefine pairwise contrasts in distinct output directories. BH adjustment is within contrast. An omnibus test, repeated visits or interactions require separate modeling.
- Independent design uses an intercept and binary case indicator. Append repeatable `--factor batch` or `--numeric age` for verified additive covariates. No column is automatically adjusted. Inspect model_design.csv for rank, sample order and terms.
- Use `--paired` only for verified patient_id pairs with exactly one sample per arm. Fits an intercept to case minus control within patient. The filter applies to complete pairs. Pair order is in pair_order.csv. No additional covariates in paired mode. Reported group means are descriptive and can differ from the fitted contrast.
- Specify `--missing-token Filtered` only for a documented placeholder. Do not infer missingness mechanisms from the data alone. For each eligible protein, missingness.csv lists per-arm fractions and signed gap. Join id to protein_index.csv (zero-based input row). Proteins constant within both groups are excluded. limma uses available observations without substitution for inferential tests. Non-estimable rows are excluded. Empirical Bayes moderation yields the reported SE, t statistic and P value.
- sensitivity_summary.csv and sensitivity_proteins.csv refit each 50/70/90% threshold independently (round up, minimum two). stability.csv summarizes coefficient refits omitting each independent unit. Missing values are also replaced by the first percentile of each sample for a separate effect-direction stress test. This does not establish MNAR. Neither scenario contributes to primary FDR.
- candidate_evidence.csv grades every tested row. A requires strict significance with concordant sign at primary and all three filters, all leave-one-unit-out effects estimable and same sign, and unchanged low-tail stress direction. B covers remaining strict hits including those ineligible under stricter filters. C covers other FDR hits, D all remaining rows. These are internal robustness labels, not clinical evidence levels. The same data contribute to all tests.
- Provide a matching gene-symbol GMT with unique names and tab-separated name, description, symbols. Verify source, release and species. The rank uses moderated t, keeping the most abundant tested row per nonempty symbol. The script uses fgseaMultilevel with seed 301, nPermSimple 100000, eps 0 and overlap sizes 10 to min(500, N-1). These are gene-set permutations with adaptive estimation. Report missing estimates, ES, NES, BH padj, core genes, and leading-edge mappings. Multiple accessions can map to the same symbol.
- Use `--skip-ora` with local GMT for offline analysis. `--skip-enrichment` disables all enrichment. Inspect analysis_parameters.json, model_session.txt and gsea_session.txt. Output folders include sample-level data and must be kept private.
