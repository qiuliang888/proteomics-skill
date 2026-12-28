# 0.6.0 statistical review

Follow [discovery](discovery.md) first. Use fresh output per design and a metadata-backed limma baseline. For a full review add a top-level precision object to the discovery JSON before running discovery.py. Paths resolve from the configuration directory. Keep the discovery and sample contracts intact. The primary analysis and Joint schema 1.0 stay unchanged. The statistical annex is in Chinese.

```json
{"precision":{"bootstrap":1000,"seed":602}}
```

Run `python scripts/discovery.py --config study.json --out OUT` then repeat with `--only-audit`. Inspect OUT/report.html and OUT/precision/summary.json. Missingness is tested before coverage filtering by Fisher or paired exact discordance tests with BH correction. Row median and sample low-tail fills are sensitivity fits only. Bootstrap resamples within arm or by pair. Intervals describe mean differences, not moderated model coefficients. Robust candidates must pass the primary strict criteria, leave-one-out direction, bootstrap validity and direction (at least 95% each), a percentile interval excluding zero and every applicable strict sensitivity refit with consistent sign. Effect threshold retention is reported separately. Small samples remain exploratory.

Optional fields inside precision follow. Omit unavailable evidence and document limitations.

- **multi** accepts an object such as `{"matrix":"log2.csv","samples":"design.csv","reference":"Control","subject":"patient_id","continuous":["age"]}`. First matrix column contains unique features. Remaining headers match sample_id in the design with group and complete covariates. Remove subject for independent samples. Repeated models need limma and statmod, at least four subjects and one observation per subject per observed group. Review duplicateCorrelation, rank and coverage. Nonconstant rows need 70% coverage per group. BH spans all feature by reference contrasts. This separate model does not change primary candidates.
- **batch** names a sample column. Review shared levels before interpreting refits. A fully confounded batch cannot support adjustment. Start batch and clinical analyses from an independent unadjusted primary fit.
- **continuous** lists numeric columns. Optionally supply **clinical_file** and **join_key** for exact identifier matching. **interaction** selects one listed variable for a group interaction. Compare the complete-case reference and adjusted model on the same samples. Review per-SD trends separately from group effects. Partial fits need inspection.
- **hgnc**, **platform**, **context** and **replication** support human replication. Provide a frozen HGNC table and a list of objects containing study, path to a second core output, platform, matching context, basis for independence and source. Verify enrollment and labels manually. Identifier checks cannot prove independence. Inspect replication.csv for mapping losses and directional, FDR and strict replication. pooled_effects.csv contains random-effects estimates and heterogeneity. Treat pooling across platforms and two-study heterogeneity as exploratory. Never pool selected literature hits.

Use research.py --network-limit to bound large STRING panels. Disclose the resulting selection when interpreting network degree.
