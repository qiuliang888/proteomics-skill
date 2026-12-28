# Proteomics Analysis Skill

A Codex skill for quantitative proteomics. It turns a protein-level abundance matrix into quality-control figures, two-group differential-abundance results, GO/KEGG/Reactome interpretation, candidate-validation priorities, and an HTML report with linked assets.

Public documentation and code are in English. The default HTML report is Chinese; use `--report-language en` for an English report.

## Scope

The workflow accepts CSV, TSV, XLSX, Proteome Discoverer and MaxQuant tables. Each run selects one contrast with at least three biological units per arm. The CLI defaults to Welch for compatibility. For limma, complete pairs, additive covariates, sensitivity tests, evidence grades and local GSEA see [v0.3.0 usage](proteomics/references/advanced-model.md).

## Discovery and validation

See [v0.6.0 statistical review](proteomics/references/precision.md) for sensitivity, design, clinical and independent replication analyses.

See [v0.5.0 instructions](proteomics/references/discovery.md) for independent cohort comparison, signed WGCNA, expanded human PubMed searches, weighted evidence profiles and automated audits.

## Interactive evidence report

See [v0.4.0 research workflow](proteomics/references/research.md) for STRING associations, PubMed records, reviewed research gaps and a local interactive report. This step can reuse completed v0.3.0 limma results.

## Installation

```bash
python -m venv .venv
.venv/bin/python -m pip install -r proteomics/requirements.txt
```

## Quantitative-matrix workflow

```bash
.venv/bin/python proteomics/scripts/run_proteomics_matrix.py \
  --input protein_matrix.csv --metadata sample_metadata.csv \
  --case-label Treatment --control-label Control \
  --out results/treatment_vs_control --organism hsapiens \
  --scientific-question "What distinguishes Treatment from Control?" \
  --report-language en
```

The sample metadata file must contain `sample_id` and `group`; each sample ID must exactly match a matrix column. Outputs include complete tested, FDR-significant, and strict differential-protein tables; figures; and `report.html`.

## Raw MS preflight

For `.raw`, `.mzML`, `.mzXML`, `.mgf`, `.wiff`, or `.d` data, first generate a reviewed reprocessing handoff:

```bash
python proteomics/scripts/plan_raw_reprocessing.py \
  --raw-dir raw_files --out raw_preflight --acquisition DIA \
  --sample-sheet samples.csv --organism hsapiens \
  --fasta /path/to/reviewed_proteome.fasta \
  --spectral-library /path/to/library.tsv
```

The preflight inventories raw files, checks sample metadata, creates DDA/DIA parameter templates and documents blocking items. It never guesses search settings or executes vendor/third-party software. DIA is routed to DIA-NN and DDA to FragPipe/MSFragger after scientific review.

## Reproducibility and development

Online enrichment records input hashes, parameters, database releases, and the run date in `tables/enrichment_cache.json`. Use `--reuse-enrichment` only for an exact cache match. See [Reproducibility](docs/REPRODUCIBILITY.md).

```bash
.venv/bin/python -m unittest discover -s tests -v
```

Tests contain only synthetic data. Dataset-specific helpers live in `examples/` and are not part of the generic core.

## Responsible use

The workflow reports protein-abundance associations, not causality, diagnostic utility, therapeutic efficacy, or cell-type composition. Validate candidates in independent biological material or experiments.

## License and citation

Released under the [MIT License](LICENSE). Cite with [CITATION.cff](CITATION.cff).
