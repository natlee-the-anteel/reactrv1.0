# Application-note evidence status

**Snapshot basis:** full-study run #20 (2026-12-23), completed benchmark run #51492873066 (2026-12-24), source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`, successful OrthoDB extraction/evaluation, and the durable OrthoDB evaluation archive published 2026-12-24 UTC. Re-run this audit on the final release candidate.

| Evidence area | Verified repository / run state | Publication treatment |
| --- | --- | --- |
| Offline software validation | Pinned full-study runner passed its offline quick-validation stage; full two-species Snakemake run completed 2,456/2,456 steps. The full manifest, logs and work directory are in [run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and its [durable archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). | Report the named run, exact commit and environment. Do not equate pipeline completion with biological validation. |
| NCBI study inputs | Exact Arabidopsis GCF_000001735.4 and rice GCF_001433935.1 manifests and SHA-256 checks are committed. | Describe frozen assemblies and checksums; do not imply assembly-independent generality. |
| OrthoDB v11.0 reference evaluation | 20-group pilot frozen and evaluated from run #20. 20 groups; 69 unique rice-side predictions; 69/69 exact unique accession mappings; TP=37, FP=32, FN=4; micro precision=0.536, recall=0.902, F1=0.673; macro F1=0.698. Nine reference mapping exceptions retained. Derived predictions, HSP detail, per-group/aggregate metrics, exclusions, exceptions and provenance are preserved in the durable [evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884), SHA-256 `61e13f8c61e0b183b29b451c80e872c68d3d2e7b479ff8271f485e8cd0292a6e`. | Metrics can be reported as concordance with this deterministic pilot subset only. State that 26/8,559 candidates were examined; selection is lexicographic, not random or exhaustive; OrthoDB is not biological ground truth. PR #119 is merged; its post-merge raw-response archival workflow is running. |
| Sequence/annotation consistency | PR #117 completed the exact NCBI crosswalks and same-assembly comparisons from run #20. All 90,836 predicted CDS records mapped uniquely; 90,835/90,836 (99.9989%) matched nucleotide-for-nucleotide. Species: Arabidopsis 48,260/48,261; rice 42,575/42,575. Nine NCBI reference CDS records remained unmatched. Diagnostic flags: 42 non-triplet lengths; 152 internal-stop CDS records; 348 translation/protein mismatches. Crosswalk exceptions: 272 unresolved RNA FASTA links; two rice gene-parent relationships unresolved; one explicitly annotated Arabidopsis RNA-editing/trans-splicing interval. Outputs, per-record rows, exceptions and checksums are in [study-evaluation Release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590) and [workflow run #51473356590](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51473356590). | Report nucleotide concordance and coverage with denominators; distinguish the single sequence mismatch from overlapping translation/frame/internal-stop flags and crosswalk exceptions. State same-assembly consistency only, not experimental validation. |
| Gene-model QC | Corrected run-20 target QC: 466,897 GFF3 features; four exon/intron-consistency flags (exon features for one Parent span contigs or strands); 42,575 CDS records; four ambiguous-strand and one out-of-bounds exclusions; seven frame failures, 110 internal-stop records, 112 missing-ATG starts, and 49 missing terminal stops. Exact GFF3/CDS input hashes and the full-report hash/size are committed in the `main`-branch summary from merged PR #113; the full per-record JSON and hash are also preserved in the durable OrthoDB evaluation archive. | These are heuristic diagnostics, not biological validation; sequence-flag categories can overlap and must be interpreted with annotation/translation exceptions. |
| Performance/resource measurement | Controlled run #51492873066 completed 9/9 predeclared replicates (3 at each 1/5/20-family workload), all with four Snakemake cores and all scheduled steps complete. Median wall time: 79.0/112.7/192.4 min; median CPU: 3.51/4.66/7.95 h; median sampled RSS: 7.66/8.33/8.59 GiB; output footprint: 0.147/0.270/0.519 GB. Raw records, per-record checksums, host/cache metadata, summary tables and six SVG plots are in `study/results/benchmarks/run-51492873066/` and durable [benchmark Release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). All jobs used `ubuntu-24.04`/4 cores, but underlying CPU models varied; asset cache missed for all small jobs and hit for medium/large (setup excluded from timing). | Report descriptive resource observations with these limitations; do not claim hardware-controlled or portable scaling. |
| Containers | OCI/Apptainer recipes and CI exist. PR #121's container build/smoke check, Linux install, macOS install, and fast validation all passed before merge. No immutable image digest has yet been recorded for the final publication/release commit. | Report an exact digest only after building and archiving the exact release-candidate image. |
| Citation/archive | Run #20 and the controlled benchmark have durable GitHub Release archives. The manuscript now cites the recorded major workflow/software/database components. The original full-study run manifest reports NCBI Datasets CLI 18.30.1; the dataset specification and later archive-inspection reference downloader report 18.44.1. This is an unresolved provenance discrepancy, not a simple current-vs-historical version change. MEME Suite was invoked, but its exact executable version is not captured in the archived environment snapshot. `CITATION.cff` still contains the unverified Zenodo identifier on current main; its removal is proposed in PR #123 (all checks passed, merge pending). | Preserve run-specific version evidence, recover the exact MEME version if possible, verify per-component license/attribution terms, and do not cite the unverified Zenodo DOI as the archived source. |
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
- The controlled benchmark matrix completed all nine 1/5/20-family four-core replicates; raw records and generated summaries/plots are durably archived, with host and cache variation disclosed. Compact archived-study evidence includes assembly checksum table, species/aggregate CDS comparison and crosswalk exception tables, the full 20-group OrthoDB per-group metrics table, exclusions, reference exceptions, and a regenerated family-level F1 figure under `study/results/publication_evidence/run20/`.

## Claims not supported yet

- A hardware-controlled, linear, or portable scaling claim; the measured runner CPU models varied and external-asset cache state differed between workload groups.
- A claim that heuristic GFF3/CDS QC flags establish biological gene-model errors or genome-wide annotation accuracy.
- A claim that REACTR is experimentally validated or that OrthoDB concordance is biological ground truth.
- A publication-ready immutable container digest for the final source commit.
- A verified Zenodo DOI for the exact source archive (the unverified CFF DOI is proposed for removal in PR #123).
- A fully reconciled executable inventory: the exact MEME Suite version is not present in the captured full-study environment snapshot.
- Independent audit approval or compliance with a selected journal's current author instructions.

## Release gate checklist

- [x] Freeze exact NCBI assembly metadata/files and checksum manifest for the two primary assemblies.
- [x] Freeze a versioned OrthoDB v11 pilot subset with source/API provenance, license attribution and SHA-256 checksums.
- [x] Complete actual OrthoDB pilot recovery evaluation from full-study outputs; preserve denominators and mapping exceptions.
- [x] Complete the automated CDS reconstruction/NCBI crosswalk/comparison for both species; per-record comparison and crosswalk exceptions are preserved in the durable study-evaluation archive.
- [x] Merge PR #113 and commit the compact checksummed run-20 QC summary; the full per-record report and hash are preserved in the durable OrthoDB evaluation archive, with heuristic limitations documented.
- [x] Run three controlled four-core replicates for each 1/5/20-family workload; all nine completed and raw records, logs and environment metadata are in the durable benchmark archive.
- [x] Generate raw CSV, summary TSV/JSON and six SVG plots from the nine raw replicate JSON records; preserve cache/hardware variation and sampling limitations.
- [x] Commit compact archived-study evidence: assembly checksums, per-species/aggregate CDS metrics, crosswalk-exception counts, all 20 OrthoDB per-group metrics, excluded groups, unresolved reference exceptions, and reproducible per-family F1 figure.
- [x] Extend the claim/evidence matrix with explicit SUPPORTED / PARTIALLY SUPPORTED / NOT EVALUATED verdicts and conservative rationales.
- [x] Update manuscript abstract, methods, results, discussion, data availability, claim/evidence matrix, study README and benchmark guide with measured results and explicit limitations.
- [ ] Build and smoke-test OCI/Apptainer images for the exact release commit; record immutable image digest(s).
- [ ] Obtain a fresh independent audit with section-level and overall PASS/PARTIAL/FAIL findings and independent recalculations.
- [ ] Resolve Zenodo concept DOI and version DOI; verify archived source, metadata, license and artifacts.
- [ ] Select a target journal and verify current author instructions.
- [ ] Re-run the evidence builder and review every manuscript claim against the generated evidence inventory.


The benchmark was run after the MCScanX bounds fix in PR #121. Earlier failed benchmark attempts #51479979644 and #51484720848 are retained for diagnosis only and are excluded from all performance summaries.
