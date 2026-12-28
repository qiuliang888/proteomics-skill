# Changelog

## 0.6.0

Add missingness sensitivity, multi-group and repeated designs, batch review, clinical associations, bootstrap stability and independent replication with heterogeneity. Preserve Joint schema 1.0.

## 0.5.0

- Screen PRIDE and compare externally documented cohorts with eligibility and duplicate checks.
- Add signed WGCNA with small-sample safeguards, module enrichment and membership resampling.
- Expand human aliases and PubMed review categories, recording partial queries and contradictory evidence.
- Add configurable six-dimensional evidence scoring, coverage and weight sensitivity.
- Add an integrated discovery page and repeatable output audit.

## 0.4.0

- Add STRING functional association graphs with selectable score and experimental evidence filters.
- Add cached PubMed paired queries, metadata and PMID-level relevance review.
- Separate incomplete searches, false hits and research gaps in graded candidate assessment.
- Link the offline interactive Chinese explorer from the statistics report.

## 0.3.0

- Add limma empirical Bayes models for independent samples, adjusted contrasts and paired differences.
- Add local GMT fgseaMultilevel with leading-edge tables and curves.
- Refit across detection thresholds and quantify low-tail substitution sensitivity.
- Grade candidate stability across all leave-one-unit-out fits and sensitivity scenarios.

## 0.2.0

- Support log2 input across QC, testing and candidate summaries. Linear input remains the default.
- Default to 70% observed per group, rounded up. Use `--min-observed 3` to restore the previous count threshold.
- Reject duplicate samples, repeated patient IDs and complete group-batch confounding. Audit proteins with zero variance in both groups before BH correction.

## 0.1.0 — 2026-09-01

- First public beta release.
- Added explicit input-hash-validated enrichment cache reuse.
- Added release documentation, MIT license, citation metadata, synthetic test data, unit test, and GitHub Actions workflow.
- Documented the supported two-group independent-samples scope and analytical limitations.
