# Proteomics Analysis Skill

A Codex skill for quantitative proteomics. It turns a protein-level abundance matrix into quality-control figures, two-group differential-abundance results, GO/KEGG/Reactome interpretation, candidate-validation priorities, and a self-contained HTML report.

Public documentation and code are in English. The default HTML report is Chinese; use `--report-language en` for an English report.

## Scope

Supported inputs include CSV, TSV, XLSX, common Proteome Discoverer exports, and MaxQuant `proteinGroups.txt` tables. The core model is for one independent two-group contrast with at least three biological samples per group. It is not a replacement for a design-matrix model when there is pairing, batch structure, covariates, repeated measurements, or a multi-group main effect.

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
