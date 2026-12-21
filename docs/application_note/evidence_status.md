# Application-note evidence status

**Snapshot basis:** repository default branch `main` at merge commit `e8d26f5c1b47aac1b5932b9b2fa754c68038eb12` (the merge of PR #64). Re-run this audit on the final release candidate.

| Evidence area | Repository state | Publication treatment |
| --- | --- | --- |
| Offline software validation | Runner and deterministic fixtures exist; reports are generated per run. No report artifact is committed in the inspected tree. | Describe the method; insert a named archived run and its results before submission. |
| OrthoDB reference evaluation | OrthoDB v11.0, taxonomic contexts, license, DOI, and retrieval contract documented. Exact export is absent; manifest says `selection_documented_export_not_yet_frozen`. | No precision, recall, F1, recovery, or accuracy claim yet. |
| Sequence/annotation validation | Comparator and exception reporting exist. Documented public positive control is a partial Arabidopsis sequence excerpt; not a matched full genome/GFF3 case study. | Describe as a software check only; do not claim general reconstruction accuracy. |
| Performance/scaling | Runner exists; `benchmarks/workloads.json` marks all three workloads blocked. `benchmarks/benchmark-results.csv` contains only its header. | No measured runtime, CPU, RSS, disk, job-count, or scaling claims. |
| Containers | OCI and Apptainer recipes and smoke-test workflow exist. | Report exact immutable image digest only after successful build and archival. |
| Citation/archive | MIT license is present. `CITATION.cff` lists DOI `10.5281/zenodo.1830654`; repository release guide records a DOI discrepancy and says Zenodo records could not be independently resolved. | Do not state DOI or archived-source verification complete. Resolve concept and version DOI and check files/metadata. |
| Release | Existing GitHub releases include a draft `v2` and an earlier `v1.0.0`; no publication-ready release is established by this audit. | Create a tagged release tied to the exact manuscript/analysis commit. |
| Journal format | No target journal is specified. | Select a journal and check its live author instructions before formatting/submission. |

## Supported claims now

- REACTR is a modular Snakemake workflow for comparative gene-family exploration.
- The repository includes an offline validation runner with structured reports and deterministic fixtures.
- The repository includes utilities for independent sequence/annotation comparison and reference gene-family comparison, with explicit checksum and exception handling.
- A benchmark runner and a blocked small/medium/large workload manifest are present.
- The workflow includes provenance and container recipes.

## Claims not supported now

- A numerical biological accuracy, sensitivity, specificity, precision, recall, or F1 result.
- A claim that REACTR is biologically validated or experimentally validated.
- A measured speedup, runtime, CPU-hour, memory, disk, job-count, or scaling result.
- A claim that the full production pipeline has passed on the selected reference genomes.
- A claim that the source is archived in a verified Zenodo record or that the listed DOI identifies this source.
- A general claim that all optional analyses execute in every installation.

## Release gate checklist

- [ ] Freeze exact OrthoDB v11 export(s), source URL(s), retrieval date, taxon IDs, licensing attribution, sizes, and SHA-256 values; update the reference manifest.
- [ ] Approve explicit assembly/gene identifier crosswalks and record unresolved mappings.
- [ ] Run reference comparison and full sequence/annotation checks on complete version-matched inputs; preserve raw JSON and exception TSVs.
- [ ] Set workload manifest entries to ready only after all required inputs and hashes are present.
- [ ] Run at least three replicates for each workload with controlled configuration/cache protocol; preserve JSONL, CSV, stdout/stderr, and environment metadata.
- [ ] Generate all tables/figures from raw records and archive the generating scripts.
- [ ] Run the offline validation profile on the exact release commit and preserve its complete report directory.
- [ ] Build and smoke-test OCI/Apptainer images; record immutable image digest(s).
- [ ] Resolve Zenodo concept DOI and version DOI; verify archived repository source, metadata, license, and included artifacts.
- [ ] Select a target journal and verify its current application-note format, word/figure/table limits, data/software statements, and reference style.
- [ ] Re-run the evidence builder and review every manuscript claim against the generated evidence inventory.
