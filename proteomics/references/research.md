# v0.4.0 · Research evidence

Run on a completed graded limma directory. Use a copy when preserving old reports. First verify organism, primary comparison and research question. External access sends only symbols, taxonomy, search terms and PMIDs. Do not send private study names or participant identifiers. Retain the source directory privately, including cached article XML.

Example for human melanoma, with permission to query STRING and PubMed:

```bash
python proteomics/scripts/research.py --out results/comparison --taxon 9606 \
  --label "Study A" --disease 'melanoma[tiab]' \
  --focus 'metasta*[tiab] OR distant[tiab]' --online
```

Requires curl. Without --online, only cached requests are read. The cache is keyed by the full URL. Online mode fills missing entries. Use a fresh copy without evidence_cache to refresh all queries. Inspect research.json for URLs, dates and hashes. STRING requires 2–500 distinct supported symbols for edges. The script uses preferred-name equality after uppercasing and does not expand aliases. Above 500, stop and report the limit. Do not split the network into independent chunks, which would discard cross-chunk edges.

STRING functional edges start at 0.4, no added neighbors. Network degree in tables uses 0.7. Show experimental, database and text-mining scores separately. Treat connections as external associations. Missing edges cannot establish absence of interaction. A grade measures robustness within the dataset. Degree is sensitive to research coverage and the selected protein set.

## Literature review

1. Read tables/novelty.csv and tables/pubmed.csv. Query the validation shortlist, not all strict proteins. Searches use the literal gene symbol in title or abstract, disease context, then the narrower focus. Save errors as unknown. Fetch up to five relevance-ranked records for each query. Do not equate co-mentions with supporting evidence.
2. Read each candidate–PMID title and abstract in the cached EFetch XML. Check species, tissue, contrast, assay, retractions, aliases, negation and unrelated disease mentions. Do not infer support from a title alone. If uncertain, leave it pending. Save a UTF-8 CSV with columns gene,pmid,scope,reason and one row per reviewed pair. Use focus for subject-specific evidence, related for adjacent context, exclude for irrelevant hits. State what each paper actually addresses and whether the same protein-level contrast was evaluated.
3. Rerun the same command with --review review.csv and without --online. Duplicate or unrelated review keys fail validation. Verify the links and report any missing responses. Research.html is linked as lowercase research.html from report.html. Return both files and the CSVs.
4. Report a hypothesis for further checking, never a first-discovery claim. Failed, incomplete, empty or entirely irrelevant searches need additional review. A reviewed related paper and no focus paper can justify further investigation, particularly for grade A. Check alternative names and broader literature before interpreting scarcity. Do not convert novelty into a numerical probability or use network degree as proof.

References: [STRING API](https://string-db.org/help/api/), [PubMed E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25499/).
