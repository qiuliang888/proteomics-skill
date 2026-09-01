# Reproducibility

Archive the input matrix, sample metadata, requirements, exact command line, and full result directory for every analysis.

Online ORA calls the g:Profiler API. `tables/enrichment_cache.json` records input/parameter fingerprints, g:Profiler and Ensembl release metadata, GO/KEGG/Reactome versions, and the analysis date. `--reuse-enrichment` works only when those fingerprints match exactly. Because annotation databases change, retain the result CSV files and cache metadata for every study.

The core model is an independent-samples Welch t test. It does not adjust for batches, pairing, age, sex, covariates, site, or repeated measures. Use a design-matrix model before the interpretation layer for those studies.

Do not put identifiable participant information in sample names or reports. Confirm that sending gene symbols to public enrichment services complies with ethics approvals and data-use agreements.
