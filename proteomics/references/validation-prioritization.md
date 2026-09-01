# Candidate validation prioritization

Use this reference when the user asks which proteins to validate or when writing the validation section of a report.

## General rules

Prioritize candidates by combining, rather than substituting, these factors:

1. Require the candidate to pass the declared differential-protein tier; distinguish strict and exploratory candidates.
2. Prefer complete or nearly complete observations, a large effect size, a low FDR, low within-group variability, and a direction that remains stable when any single case sample is omitted.
3. Cover more than one biological theme. Avoid selecting many proteins from the same redundant family merely because they dominate one pathway.
4. Prefer proteins connected to the selected topic or significant pathway, but include a contrasting direction when the biology indicates remodeling rather than uniform activation.
5. Consider assay feasibility, antibody quality, expected molecular weight, extracellular versus intracellular location, and whether IHC/IF, Western blot, or targeted MS is the more informative orthogonal method.
6. Treat tissue-composition, sampling-depth, epidermis/dermis ratio, blood contamination, and cell-type abundance as possible explanations. Do not infer cell proportions from bulk proteomics.
7. Export a candidate table with gene, accession, log2FC, case/control fold ratio, FDR, observation counts, group SD, leave-one-case-out log2FC range, rationale, suggested method, and caveat.

## Generic panel construction

- Core panel: normally 3–6 strict candidates that jointly represent the strongest reproducible effects, both supported directions, and distinct pathways or biological questions.
- Expanded panel: normally 2–4 additional proteins that add a new pathway, compartment, direction, or technically useful assay target. Do not add proteins solely to make the list longer.
- Redundancy control: when one family dominates, retain one or two representative members unless individual family members answer different anatomical or mechanistic questions.
- Exploratory candidates: a protein that misses the strict tier may be included only with an explicit exploratory label and a clear reason, such as prior evidence or central pathway position.
- Ranking is a prioritization aid, not proof that the highest-ranked protein is a driver, biomarker, or therapeutic target.

## Validation cautions by material

- Tissue: standardize anatomical region, sampling depth, diseased-cell content, stromal content, necrosis and blood contamination. Use IHC/IF when spatial location matters, with Western blot or PRM for abundance confirmation.
- Biofluid: control collection time, processing delay, storage, freeze-thaw cycles, hemolysis and high-abundance-protein depletion. Verify that a candidate is not mainly a contamination marker.
- Cultured cells: match passage, confluence, viability, treatment duration and harvest conditions. Validate across independent experiments, not only technical replicates.
- Secretome or extracellular vesicles: normalize cell number and viability; check serum carry-over and isolation purity. Intracellular proteins may indicate cell lysis.
- ECM or subcellular fractions: assess extraction or fraction purity and interpret apparent abundance together with recovery efficiency.
- PTM: require modified-peptide and site-level evidence, localization confidence, and normalization to the corresponding global protein before claiming regulation of a modification site.

Always recommend an independent biological cohort or experiment. Technical repetition of the discovery samples is not independent validation.

## PXD046800 scar/skin example

Use this example only for PXD046800 or an explicitly confirmed matching hypertrophic-scar-versus-adjacent-skin design. Do not activate it from a broad ECM or skin topic alone. When these proteins are present and remain strict, use this evidence-balanced panel:

- Core four: ASPN, COL14A1, KRT10, and JUP.
- Expanded six: add THY1 and either DSC1 or COL7A1. Use COL15A1 as an alternative ECM-down candidate.
- ECM-up candidates: ASPN, COL14A1, and THY1.
- ECM/basement-membrane-down candidates: COL7A1 and COL15A1.
- Keratinization/cornified-envelope representatives: KRT10 and KRT1; do not validate every keratin by default.
- Adhesion/cadherin representative: JUP or DSC1.

Explain that ASPN and COL14A1 cover ECM elevation, KRT10 covers keratinization reduction, and JUP/DSC1 covers cell-junction reduction. Recommend IHC/IF for spatial interpretation in tissue, especially for ECM, keratins, and junction proteins; add Western blot or PRM for orthogonal abundance confirmation. Standardize tissue depth and epidermis/dermis content. Do not interpret keratin or junction-protein reduction as pathway suppression until comparable anatomical regions are verified.

Use cautious wording: these are validation priorities supported by this dataset, not proven drivers, biomarkers, or therapeutic targets.
