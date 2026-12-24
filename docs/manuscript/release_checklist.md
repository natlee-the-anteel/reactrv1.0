# Research article and software release checklist

A checked item indicates that evidence exists or a project decision has been recorded. It does not imply independent or biological validation.

## Completed study evidence

- [x] Freeze and checksum the two NCBI assemblies (Arabidopsis base GCF_000001735.4; rice target GCF_001433935.1).
- [x] Complete the pinned two-species study run (#51241420309; 2,456/2,456 Snakemake steps).
- [x] Freeze the OrthoDB v11 pilot subset and preserve compact mapping/reference/query outputs, provenance and source hashes.
- [x] Complete OrthoDB pilot concordance evaluation with denominators, exclusions and mapping exceptions.
- [x] Complete CDS reconstruction, exact NCBI crosswalk and same-assembly comparison for both species; preserve mismatches and exceptions.
- [x] Complete corrected target-side gene-model QC; describe flags as heuristic diagnostics only.
- [x] Complete nine controlled 1/5/20-family benchmark replicates (three per workload; four cores); preserve raw records, logs, environment/cache metadata and generated summaries/plots in release `reactr-benchmarks-51492873066-1`.
- [x] Add the journal-neutral research-article draft, evidence status, claim/evidence matrix, software inventory and supplementary-data map.
- [x] Record the maintainer's decision not to commission an independent review. No independent audit/report exists; this is a limitation, not a completed review.
- [x] Retain DOI `10.5281/zenodo.18306541` in `CITATION.cff`; the maintainer confirms the DOI resolver works.

## Remaining before public software release

- [x] Verify all 61 frozen OrthoDB payloads against the provenance manifest and publish the permanent checksummed Release `reactr-orthodb-v11-raw-51658154662-1` (archive SHA-256 `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`).
- [ ] Build and smoke-test OCI/Apptainer images for the exact release commit; record immutable image digest(s).
- [ ] Inspect the live Zenodo record metadata and archive contents; identify whether the DOI is concept/version-specific and verify source revision, files, checksums and license before claiming it archives this exact release.
- [x] Explicitly qualify the NCBI Datasets CLI provenance discrepancy: the original full-study run manifest reports 18.30.1; the dataset specification and later reference downloader report 18.44.1. The manuscript/software inventory preserve all three records and do not claim a single version for all stages.
- [x] Explicitly qualify the MEME Suite version: 5.5.9 is declared in the annotation environment, but the historical full-study executable version was not captured; it is not presented as an observed runtime version.
- [ ] Complete component-level license/attribution review for the exact enabled tools and datasets.
- [x] Build the source-linked manuscript evidence inventory and reconcile manuscript claims/tables against committed OrthoDB, CDS and benchmark summaries. PR #127 re-hashed all nine original benchmark artifact ZIPs and embedded `benchmark-record.json` files (18/18 SHA-256 checks matched); the merged-commit quick-validation artifact was independently downloaded and checked (10/10 PASS, 0 FAIL/WARN/SKIP; artifact ZIP and embedded report hashes are recorded in `docs/manuscript/generated/`). The inventory preserves the separate source revision/artifact provenance for each evidence class rather than implying every analysis ran on the manuscript/release commit.
- [ ] Tag and publish the semantic software release only after source revision, image digest, archive/DOI mapping, license notices and reproducibility instructions are reconciled.

## Remaining before journal submission

- [ ] Author revision and approval of the draft, numerical claims, references, figures and tables.
- [ ] Complete funding, author contributions, competing interests, acknowledgements and other journal-required declarations.
- [ ] Select a target journal and verify its current scope, article type, length, formatting, figure, supplementary-data, reference and AI-disclosure requirements.
- [ ] Reformat the journal-neutral draft and export figures to accepted submission formats.
- [ ] Verify that manuscript, software citation, repository README, DOI metadata and release notes agree.

## Scientific wording guardrails

- Software tests and successful workflow completion establish tested execution behavior, not biological correctness.
- Same-assembly NCBI comparison establishes reconstruction consistency for the specified assemblies, not independent experimental validation.
- OrthoDB results are concordance with a small lexicographic pilot subset, not biological ground truth.
- Benchmark values are descriptive on heterogeneous GitHub-hosted runner hardware; they are not a hardware-controlled or universal scaling law.
- The project proceeded without an independent audit by maintainer decision; do not imply independent review.
- No wet-lab or experimental functional validation is claimed.
