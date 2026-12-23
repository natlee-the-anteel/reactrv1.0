# Application-note evidence status

**Snapshot basis:** full-study run #20 (2026-12-23), source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`, plus the successful OrthoDB extraction/evaluation run and current open PR workflows. Re-run this audit on the final release candidate.

| Evidence area | Verified repository / run state | Publication treatment |
| --- | --- | --- |
| Offline software validation | Pinned full-study runner passed its offline quick-validation stage; full two-species Snakemake run completed 2,456/2,456 steps. The full manifest, logs and work directory are in [run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and its [durable archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). | Report the named run, exact commit and environment. Do not equate pipeline completion with biological validation. |
| NCBI study inputs | Exact Arabidopsis GCF_000001735.4 and rice GCF_001433935.1 manifests and SHA-256 checks are committed. | Describe frozen assemblies and checksums; do not imply assembly-independent generality. |
| OrthoDB v11.0 reference evaluation | 20-group pilot frozen and evaluated from run #20. 20 groups; 69 unique rice-side predictions; 69/69 exact unique accession mappings; TP=37, FP=32, FN=4; micro precision=0.536, recall=0.902, F1=0.673; macro F1=0.698. Nine reference mapping exceptions retained. | Metrics can be reported as concordance with this deterministic pilot subset only. State that 26/8,559 candidates were examined; selection is lexicographic, not random or exhaustive; OrthoDB is not biological ground truth. |
| Sequence/annotation consistency | Exact NCBI crosswalk and CDS comparator tooling exists. PR #117 integrates reconstruction of both species from run #20 and checksum-verified retrieval of exact NCBI CDS/protein/RNA/GFF3 packages. Its archived analysis step is still running; no sequence-concordance metrics have been verified yet. | Keep exact-match, translation, mapping-coverage and aggregate rates out of the manuscript until the real analysis finishes and outputs/exceptions are reviewed. |
| Gene-model QC | PR #113 corrects a false-positive exon-overlap classification and recalculates QC against exact archived inputs. Its archive inspection passed. Corrected results are preliminary heuristic flags, not a validation of biological truth. | Can describe as QC methodology and report exact findings after PR #113 is merged and report details are reviewed. Do not infer transcript/CDS correctness from heuristic QC alone. |
| Performance/scaling | PR #116 corrects base/target roles and provides a controlled 1/5/20-family, three-replicate, four-core workflow. Latest quick validation and Linux setup pass; macOS/container checks are still running. No replicate benchmark measurements exist. | Do not report runtime, CPU, RSS, disk, job-count, or scaling values until nine actual replicates and generated summaries are available. |
| Containers | OCI/Apptainer recipes and CI exist. A current container smoke/build check is still pending on PR #116; an immutable image digest for the publication commit has not been selected or recorded. | Report an exact digest only after release-candidate image build, smoke test and archive. |
| Citation/archive | Run #20 has a durable GitHub Release archive. `CITATION.cff` contains a Zenodo DOI discrepancy that has not been independently resolved. | Do not cite the unverified DOI as the archived source. Verify DOI and archived contents before release. |
| Independent audit | No independent reviewer report exists. | A fresh reviewer who did not implement the workflow/evaluators must independently recalculate data and assess every manuscript claim. |
| Journal format | No target journal is selected. | Select a venue and check its live application-note instructions immediately before formatting/submission. |

## Supported claims now

- REACTR is a modular Snakemake workflow for comparative gene-family exploration.
- The exact Arabidopsis-base / rice-target pilot configuration and NCBI study inputs are frozen and checksummed.
- The pinned full two-species workflow completed a real study run (2,456/2,456 Snakemake steps).
- A 20-group OrthoDB v11 pilot comparison produced the reported TP/FP/FN and precision/recall/F1 results, with 69/69 exact unique prediction accession mappings and nine retained reference-side mapping exceptions.
- The result is concordance with a small, lexically selected OrthoDB pilot subset, not genome-wide biological accuracy or experimental validation.
- The repository includes offline validation, provenance, crosswalk/comparison, and controlled benchmark tooling.

## Claims not supported yet

- A complete two-species CDS/NCBI exact-sequence concordance rate, translation pass rate, or aggregate sequence-mapping coverage.
- A claim that REACTR is experimentally validated or that OrthoDB concordance is biological ground truth.
- Any measured runtime, CPU-hour, RSS, disk, job-count, or scaling result.
- A publication-ready immutable container digest for the final source commit.
- A verified Zenodo DOI for the exact source archive.
- Independent audit approval or compliance with a selected journal's current author instructions.

## Release gate checklist

- [x] Freeze exact NCBI assembly metadata/files and checksum manifest for the two primary assemblies.
- [x] Freeze a versioned OrthoDB v11 pilot subset with source/API provenance, license attribution and SHA-256 checksums.
- [x] Complete actual OrthoDB pilot recovery evaluation from full-study outputs; preserve denominators and mapping exceptions.
- [ ] Complete the automated CDS reconstruction/NCBI crosswalk/comparison for both species and review every exception.
- [ ] Merge and review the corrected run-20 gene-model QC calculation.
- [ ] Run at least three controlled four-core replicates for each 1/5/20-family workload; archive raw JSON/JSONL, CSV, logs and environment metadata.
- [ ] Generate figures and summary metrics only from raw benchmark records.
- [ ] Build and smoke-test OCI/Apptainer images for the exact release commit; record immutable image digest(s).
- [ ] Obtain a fresh independent audit with section-level and overall PASS/PARTIAL/FAIL findings and independent recalculations.
- [ ] Resolve Zenodo concept DOI and version DOI; verify archived source, metadata, license and artifacts.
- [ ] Select a target journal and verify current author instructions.
- [ ] Re-run the evidence builder and review every manuscript claim against the generated evidence inventory.
