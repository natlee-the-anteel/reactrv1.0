# Application-note evidence status

**Snapshot basis:** full-study run #20 (2026-12-23; source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`), completed OrthoDB and CDS evaluations, corrected run-20 gene-model QC, and controlled benchmark run #51492873066 (2026-12-24; benchmark commit `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`). Re-run this audit on the final release candidate.

| Evidence area | Verified repository / run state | Publication treatment |
| --- | --- | --- |
| Offline software validation | Pinned full-study runner passed its offline quick-validation stage; full two-species Snakemake run completed 2,456/2,456 steps. The full manifest, logs and work directory are in [run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and its [durable archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). | Report the named run, exact commit and environment. Do not equate pipeline completion with biological validation. |
| NCBI study inputs | Exact Arabidopsis GCF_000001735.4 and rice GCF_001433935.1 manifests and SHA-256 checks are committed. | Describe frozen assemblies and checksums; do not imply assembly-independent generality. |
| OrthoDB v11.0 reference evaluation | 20-group pilot frozen and evaluated from run #20. 20 groups; 69 unique rice-side predictions; 69/69 exact unique accession mappings; TP=37, FP=32, FN=4; micro precision=0.536, recall=0.902, F1=0.673; macro F1=0.698. Nine reference mapping exceptions retained. Derived predictions, HSP detail, per-group/aggregate metrics, exclusions, exceptions and provenance are preserved in the durable [evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884), SHA-256 `61e13f8c61e0b183b29b451c80e872c68d3d2e7b479ff8271f485e8cd0292a6e`. | Metrics can be reported as concordance with this deterministic pilot subset only. State that 26/8,559 candidates were examined; selection is lexicographic, not random or exhaustive; OrthoDB is not biological ground truth. PR #119 is merged; its post-merge raw-response archival workflow is running. |
| Sequence/annotation consistency | PR #117 completed the exact NCBI crosswalks and same-assembly comparisons from run #20. All 90,836 predicted CDS records mapped uniquely; 90,835/90,836 (99.9989%) matched nucleotide-for-nucleotide. Species: Arabidopsis 48,260/48,261; rice 42,575/42,575. Nine NCBI reference CDS records remained unmatched. Diagnostic flags: 42 non-triplet lengths; 152 internal-stop CDS records; 348 translation/protein mismatches. Crosswalk exceptions: 272 unresolved RNA FASTA links; two rice gene-parent relationships unresolved; one explicitly annotated Arabidopsis RNA-editing/trans-splicing interval. Outputs, per-record rows, exceptions and checksums are in [study-evaluation Release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590) and [workflow run #51473356590](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51473356590). | Report nucleotide concordance and coverage with denominators; distinguish the single sequence mismatch from overlapping translation/frame/internal-stop flags and crosswalk exceptions. State same-assembly consistency only, not experimental validation. |
| Gene-model QC | Corrected run-20 target QC: 466,897 GFF3 features; four exon/intron-consistency flags (exon features for one Parent span contigs or strands); 42,575 CDS records; four ambiguous-strand and one out-of-bounds exclusions; seven frame failures, 110 internal-stop records, 112 missing-ATG starts, and 49 missing terminal stops. Exact GFF3/CDS input hashes and the full-report hash/size are committed in the `main`-branch summary from merged PR #113; the full per-record JSON and hash are also preserved in the durable OrthoDB evaluation archive. | These are heuristic diagnostics, not biological validation; sequence-flag categories can overlap and must be interpreted with annotation/translation exceptions. |
| Performance/scaling | Controlled benchmark run [#51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066) completed 9/9 records, with 0 failures/incomplete records and all scheduled Snakemake steps completed. Median wall times (range) were 79.0 (67.6–79.1), 112.7 (112.0–164.0), and 192.4 (163.6–211.3) min for 1/5/20 families. Median CPU-hours were 3.506, 4.656, and 7.947; median sampled peak RSS was 7.7, 8.3, and 8.6 GiB. Per-replicate rows are in `benchmarks/benchmark-results.csv`; raw JSON, logs, environment snapshots, summary tables and SVG plots are in [benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1), asset SHA-256 `fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d`. | Report as descriptive observations for this run only. Disclose differing runner CPU models and the lack of an external-assets cache hit for small jobs; setup was outside the timed interval. Do not claim hardware-normalized scaling or general performance. |
| Containers | OCI/Apptainer recipes and CI exist. Container build and smoke test passed on the merged benchmark source revision; an immutable image digest for the final publication commit has not been selected or recorded. | Report an exact digest only after release-candidate image build, smoke test and archive. |
| Citation/archive | Run #20 has a durable GitHub Release archive. `CITATION.cff` contains a Zenodo DOI discrepancy that has not been independently resolved. | Do not cite the unverified DOI as the archived source. Verify DOI and archived contents before release. |
| Independent audit | No independent reviewer report exists. | A fresh reviewer who did not implement the workflow/evaluators must independently recalculate data and assess every manuscript claim. |
| Journal format | No target journal is selected. | Select a venue and check its live application-note instructions immediately before formatting/submission. |

## Supported claims now

- REACTR is a modular Snakemake workflow for comparative gene-family exploration.
- The exact Arabidopsis-base / rice-target pilot configuration and NCBI study inputs are frozen and checksummed.
- The pinned full two-species workflow completed a real study run (2,456/2,456 Snakemake steps).
- A 20-group OrthoDB v11 pilot comparison produced the reported TP/FP/FN and precision/recall/F1 results, with 69/69 exact unique prediction accession mappings and nine retained reference-side mapping exceptions.
- The OrthoDB result is concordance with a small, lexically selected pilot subset, not genome-wide biological accuracy or experimental validation.
- The completed CDS comparison found 90,835/90,836 exact nucleotide matches among uniquely mapped predictions (99.9989% aggregate), with 100% prediction-side mapping coverage and nine unmatched reference CDS records; the one nucleotide mismatch and all translation/frame/internal-stop/crosswalk exceptions are retained in the archive.
- Corrected target-side gene-model QC on run #20 recorded four GFF3 exon/intron-consistency flags and the specified CDS heuristic counts/exclusions, with exact input and full-report hashes. These are diagnostic flags only.
- The repository includes offline validation, provenance, crosswalk/comparison, and controlled benchmark tooling.
- The controlled 1/5/20-family benchmark completed all nine four-core replicates (571, 1,226, and 2,454 Snakemake steps per replicate); the observed median runtimes and resource measurements are archived and recorded in the manuscript and `benchmarks/benchmark-results.csv`.

## Claims not supported yet

- A hardware-normalized scaling law, performance guarantee, or general resource requirement derived from this heterogeneous hosted-runner matrix.
- A claim that heuristic GFF3/CDS QC flags establish biological gene-model errors or genome-wide annotation accuracy.
- A claim that REACTR is experimentally validated or that OrthoDB concordance is biological ground truth.
- A publication-ready immutable container digest for the final source commit.
- A verified Zenodo DOI for the exact source archive.
- Independent audit approval or compliance with a selected journal's current author instructions.

## Release gate checklist

- [x] Freeze exact NCBI assembly metadata/files and checksum manifest for the two primary assemblies.
- [x] Freeze a versioned OrthoDB v11 pilot subset with source/API provenance, license attribution and SHA-256 checksums.
- [x] Complete actual OrthoDB pilot recovery evaluation from full-study outputs; preserve denominators and mapping exceptions.
- [x] Complete the automated CDS reconstruction/NCBI crosswalk/comparison for both species; per-record comparison and crosswalk exceptions are preserved in the durable study-evaluation archive.
- [x] Merge PR #113 and commit the compact checksummed run-20 QC summary; the full per-record report and hash are preserved in the durable OrthoDB evaluation archive, with heuristic limitations documented.
- [x] Run three controlled four-core replicates for each 1/5/20-family workload; archive raw JSON/JSONL, CSV, logs and environment metadata in benchmark release `reactr-benchmarks-51492873066-1`.
- [x] Generate benchmark summary JSON/TSV and SVG figures from raw replicate records; retain them with the benchmark release.
- [ ] Build and smoke-test OCI/Apptainer images for the exact release commit; record immutable image digest(s).
- [ ] Obtain a fresh independent audit with section-level and overall PASS/PARTIAL/FAIL findings and independent recalculations.
- [ ] Resolve Zenodo concept DOI and version DOI; verify archived source, metadata, license and artifacts.
- [ ] Select a target journal and verify current author instructions.
- [ ] Re-run the evidence builder and review every manuscript claim against the generated evidence inventory.
