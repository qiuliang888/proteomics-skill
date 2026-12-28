# 0.5.0 · External evidence and quality checks

Start with a fresh output from run_proteomics_matrix.py using --model limma, verified metadata and optional local GMT. The expansion uses Python 3.11+, R WGCNA, org.Hs.eg.db, AnnotationDbi, and curl. Use separate directories per contrast. Run the optional 0.4 STRING panel before the final audit. The current expanded alias service supports human data only. Keep all matrices, caches, review files and identifiers private.

## 1. Screen public cohorts and retrieve literature

Online mode sends only search terms, public gene names and PMIDs to the services. It must be authorized. No flag means replay only using cached responses. Use a new directory to refresh searches.

```bash
python proteomics/scripts/cohort_search.py --out results/demo --term "melanoma metastasis" --online
python proteomics/scripts/deep_literature.py --out results/demo --disease 'melanoma[tiab] OR "Melanoma"[Mesh]' --focus 'metasta*[tiab]' --online
```

Inspect tables/cohort_candidates.csv (up to 150 PRIDE hits per query), published supplements, ProteomeXchange records and relevant public repositories. Confirm study origin, biological unit, tissue, species, assay, contrast, data scale and non-overlap from the study records. Reject reused cohorts even if the accessions differ. Track screening exclusions. Do not infer patient independence from distinct filenames. Use source study identifiers for units. Never silently pool selected hits or a different phenotype.

Review tables/literature_queries.csv (original query, translation, ignored terms, status and counts) and literature_records.csv. Gene names and aliases from org.Hs.eg.db are expanded, dropping aliases shorter than four characters and those shared among the panel. Always supply appropriate disease synonyms and MeSH. Read cached EFetch XML abstracts. Each search returns at most 10 relevance-ranked records. Counts by year refer only to retrieved records. Check false positives and retractions. Prepare UTF-8 review.csv with gene,pmid,level,reason, one row per gene–PMID pair. Omit gene only when the same judgment applies to every occurrence. Levels are protein (comparable protein result), transcript, model, genetic, related, review, contradiction (opposing comparable effect), exclude and pending. State the design and direction in the reason. Missing or partial queries cannot demonstrate novelty.

## 2. Configure external data

Example config.json (paths relative to config). Use an empty cohorts array when no comparator is available.

```json
{
  "study":"DiscoveryA", "title":"Treatment vs control", "organism":"hsapiens",
  "case":"Treatment", "control":"Control", "input":"matrix.csv", "metadata":"samples.csv",
  "review":"review.csv",
  "cohorts":[{"id":"StudyB","organism":"hsapiens","file":"effects.csv",
    "type":"summary","direction":1,"unit":"log2FC","scope":"selected",
    "independence":"separate_publication","basis":"Summarize provenance, overlap assessment and limitations here."}]
}
```

- For module enrichment add gmt with the original GMT path. Include input, metadata and gmt to enable hash checks.
- Matrix input is CSV with unique unit, arm (1 vs 0), then one numeric column per gene on a normalized additive scale. Independent samples only. Each arm needs ≥3 observations and ≥70% detected. Welch plus BH across included probes. For paired or adjusted data, fit the source cohort separately then supply summary CSV with gene,effect and optional se. Use direction -1 to reverse source contrast. Do not call normalized array differences log2FC without documentation.
- Allowed independence values are separate_repository, separate_publication, confirmed_disjoint. Use matched only for comparable independent, unselected cohorts with documented non-overlap. Other scopes are context or selected. Only matched + confirmed_disjoint + log2FC can contribute to the validation score. For two or more eligible external effects with SE, report DerSimonian–Laird random effects and I² with small-study caveats. Source hashes and unit checks cannot detect recoded or undisclosed participant reuse.
- Optional feasibility file has gene,value (0–1),reason. Require documented assay support. Optional weights object must specify all six nonnegative dimensions.

## 3. Final stage

```bash
python proteomics/scripts/discovery.py --out results/demo --config config.json
python proteomics/scripts/discovery.py --out results/demo --config config.json --only-audit
```

Report discovery.html, report.html, tables/scores.csv, tables/cross_cohort.csv and tables/audit.csv. Audit checks data and file consistency only. Treat failures as blockers and repair before final delivery. Review no-hit and partial statuses separately.

WGCNA runs only with ≥20 independent unadjusted samples and ≥60 variable proteins. Select up to 1200 by MAD after ≥85% overall detection, then median fill for network only. Use signed TOM, first power with fit ≥0.8, negative slope and mean connectivity >1 (fallback 12). Check tables/network_status.csv. Module-association BH tests are exploratory. For each fixed module recompute PC1 on 30 stratified 80% subsamples, sign-align it and measure the fraction of concordant membership correlations with absolute value ≥0.6. This does not test module preservation. If GMT supplied, use eligible unique symbols and BH over all module–term tests.

Scores are editable heuristics. Default weights are stat 20 (equal parts capped −log10 FDR/10 and absolute log2FC/3), robust 15 (direction retention, filter stability, low-tail consistency), external 25 (direction concordance), network 15 (absolute membership × resampling stability), literature 15 (best reviewed evidence, protein 1, model/transcript .5, genetic .35, related .25, review .15), feasibility 10. Missing dimensions stay missing, with weights renormalized and coverage reported. Only rank within identical evidence profiles. Contradictory matched results trigger a hold. Vary each weight ±50% to assess sensitivity. These scores are not probabilities, clinical evidence grades or measures of novelty.
