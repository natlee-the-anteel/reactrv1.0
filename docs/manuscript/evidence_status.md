# Evidence status and publication claims

**Snapshot:** This package is based on full-study run #51241420309 (source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`), the frozen OrthoDB v11 pilot and evaluations, the two-species CDS/NCBI comparison, corrected target-side gene-model QC, and controlled benchmark run #51492873066. It is a journal-neutral research-article draft; no venue has been selected.

## Evidence inventory

| Area | Verified state | Permitted interpretation |
| --- | --- | --- |
| Frozen study inputs | Arabidopsis base/reference GCF_000001735.4 and rice target GCF_001433935.1, with versioned package/checksum manifests. | Exact two-assembly case study; do not imply assembly-independent generality. |
| Full workflow execution | Run #51241420309 completed 2,456/2,456 Snakemake steps from source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`. | Successful execution on the pinned inputs, not biological correctness. |
| OrthoDB v11 pilot | 20 qualifying groups from 26 examined candidates; six exclusions; 8,533 of 8,559 candidates unexamined; 69/69 unique rice-side predictions mapped; TP=37, FP=32, FN=4; micro P=0.536, R=0.902, F1=0.673; macro F1=0.698; nine reference mapping exceptions. The provenance manifest records 61 raw API response payloads with individual byte counts/SHA-256; source artifact #17481835466 is retained from original freeze run #50894982008 (outer ZIP SHA-256 `5304f0268392705907b76d55ac88ec448140934ce64ad2a1b5a7a62a24830400`). Permanent raw-response Release `reactr-orthodb-v11-raw-51658154662-1` is published; workflow #51658154662 verified 61/61 exact payload matches. The `.tar.zst` SHA-256 is `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`. | Concordance with a deterministic lexicographic pilot subset, not exhaustive/random orthology evidence or biological ground truth. |
| CDS/NCBI consistency | 90,836/90,836 predictions mapped uniquely; 90,835/90,836 exact nucleotide matches (99.9989%); nine reference records unmatched; 275 crosswalk relationship exceptions. | Same-assembly reconstruction consistency, not independent experimental validation. Frame, internal-stop and translation flags are diagnostics and may overlap. |
| Gene-model QC | 466,897 GFF3 features, four exon-geometry flags, 42,575 CDS records; heuristic CDS flags/exclusions preserved with input/report hashes. | QC indicators for review, not confirmed biological errors or general annotation accuracy. |
| Controlled benchmark | Run #51492873066: 9/9 successful, three replicates each for 1/5/20 families, four cores, all scheduled steps complete. Median wall times 79.0/112.7/192.4 min; CPU 3.51/4.66/7.95 h; sampled peak RSS 7.66/8.33/8.59 GiB; output 0.147/0.270/0.519 GB. | Descriptive measurements on heterogeneous hosted runners. CPU models varied; external-assets cache missed for small jobs and hit for medium/large. No hardware-normalized or universal scaling claim. |
| Container build | Fast validation, Linux/macOS install and container smoke tests passed on PR revisions. | No immutable image digest has been recorded for the final release commit. |
| Software versions | Observed Python 3.12.10, Snakemake 8.25.5, HMMER 3.4 and DIAMOND 2.1.12.166. Original run manifest reports Datasets CLI 18.30.1; dataset specification and later reference downloader report 18.44.1. | Preserve the unresolved Datasets CLI provenance discrepancy; exact MEME Suite executable version was not captured. Do not infer unlogged versions from dependency pins. |
| Citation archive | `CITATION.cff` lists DOI `10.5281/zenodo.18306541`; the maintainer confirms the DOI resolver works. | DOI resolution is confirmed by the maintainer. Live metadata/source-version/files/license correspondence has not been inspected in this work. |
| Independent audit | No independent audit was performed or report produced. The maintainer has decided not to commission one. | This is a waived project gate, not a completed audit or independent verification. |
| Journal formatting | The manuscript is a journal-neutral research-article draft; no target journal has been selected. | Venue-specific length, format, references, figures, supplementary-data and AI disclosure requirements remain to be checked after a venue is chosen. |

## Supported claims

- REACTR is a modular Snakemake workflow for comparative gene-family analysis.
- The exact Arabidopsis-base / rice-target pilot executed successfully on frozen NCBI assemblies (2,456/2,456 workflow steps).
- The OrthoDB v11 pilot produced the reported rice-side TP/FP/FN and precision/recall/F1 values, with its 20/26 group-selection denominator, nine reference mapping exceptions and 8,533 unexamined candidates retained.
- The two-species CDS reconstruction comparison achieved 90,835/90,836 exact nucleotide matches among uniquely mapped predictions; mismatch and crosswalk exceptions are preserved.
- The corrected rice-side gene-model QC produced the documented heuristic flags and exclusions.
- The controlled 1/5/20-family benchmark completed all nine four-core replicates; raw records and generated summaries/plots are archived.

## Claims not supported

- Experimental or wet-lab validation, biological ground truth, or genome-wide annotation/orthology accuracy.
- A hardware-normalized, linear, portable scaling law or general resource guarantee.
- Independent review, audit, or external reproduction. None was performed; the maintainer elected to waive it.
- An immutable container digest for the final release commit.
- A fully reconciled NCBI Datasets CLI version for the original full-study run or an observed MEME Suite executable version.
- A claim that the Zenodo DOI has been inspected and matched to the exact release commit, contents, checksums and license.
- Compliance with a target journal's author instructions; no venue has been selected.

## Generated evidence inventory

A reproducible evidence inventory is committed in [docs/manuscript/generated/](generated/README.md). The source manifest maps all nine benchmark replicates to the original Actions artifact ZIPs and embedded record checksums, and ties the validation/OrthoDB/CDS inputs to their exact source workflows and committed summary files. The current quick-validation record is run [#51663515460](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51663515460) on merge commit `2eb28a3cc677c24bbe53ba35a2345305b9a63737` (10 PASS, 0 FAIL/WARN/SKIP; source artifact and SHA-256 checks are recorded in the inventory). The inventory also records nine of nine benchmark replicate records as successful and the two comparative analyses as separately scoped PASS results. These status labels describe completion of the named procedures, not independent biological validation.

## Durable evidence

- OrthoDB raw API archive: [Release `reactr-orthodb-v11-raw-51658154662-1`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1); [verification workflow #51658154662](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51658154662), 61/61 payloads matched; archive SHA-256 `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`.

- Full study: [run #51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and [durable study archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1).
- OrthoDB evaluation: [durable evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884), SHA-256 `61e13f8c61e0b183b29b451c80e872c68d3d2e7b479ff8271f485e8cd0292a6e`.
- CDS/NCBI evaluation: [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590).
- Controlled benchmark: [run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066) and [durable benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1), asset SHA-256 `fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d`.
- Compact committed evidence: `study/results/publication_evidence/run20/` and `study/results/benchmarks/run-51492873066/`.

No independent audit or independent recalculation report exists. The decision not to commission one must remain visible in the manuscript and release notes; do not imply that an external reviewer independently verified the study.
