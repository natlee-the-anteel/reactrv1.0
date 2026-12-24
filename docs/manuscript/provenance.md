# Study provenance and interpretation notes

This file separates repository engineering history and run-level evidence from the main Basic Protocol text. Run identifiers, source commits, archive hashes, and unresolved provenance boundaries are retained here so that the article can stay readable without hiding the record.

## 1. Pinned two-species full-study run

The full Arabidopsis–rice workflow was executed on 2026-12-23 from source commit 1e9e0d17b9a357dac9a4b14425139aa04ea67a1a (GitHub Actions run [51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309)). The run completed 2,456/2,456 Snakemake steps. The exact selectors were:

- Base/reference: *Arabidopsis thaliana*, taxon 3702, assembly GCF_000001735.4.
- Target: *Oryza sativa* subsp. *japonica*, taxon 39947, assembly GCF_001433935.1.

The full archive and its work directory are preserved in the [study-run release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). The run generated a controller Conda export (conda env export --name reactr --no-builds) and an explicit controller package list (conda list --name reactr --explicit), as well as recorded Python, Snakemake, and NCBI Datasets CLI version outputs. These exports are available inside the archived run artifact.

### NCBI Datasets CLI: separate freeze, full-study, and reference-retrieval operations

The records refer to three distinct operations:

1. **Frozen package acquisition, 2026-12-21:** `study/manifests/datasets.yaml` records `datasets version: 18.44.1`, the standalone executable path under the runner's temporary directory, the two assembly package archives, and SHA-256 values for the archives and extracted assets. The corresponding checksum file was committed with these records.
2. **Full study workflow, 2026-12-23:** the controller Conda environment pins NCBI Datasets CLI **18.30.1**, and the run manifest records `datasets version: 18.30.1`. The runner creates a fresh, isolated work directory; the `download_and_extract_data` rule calls `datasets download` from that controller environment. Thus, 18.30.1 is the CLI used for the full-study downloads. Each species' `download_provenance.json` records its actual bundle SHA-256 and extracted-file byte counts and SHA-256 values.
3. **Archive-inspection reference retrieval:** the later reference-package workflow used CLI **18.44.1** and verified the extracted reference files against the 2026-12-21 freeze-manifest hashes.

The full-study download binary is therefore identified as 18.30.1; 18.44.1 belongs to the separate freeze and later reference-retrieval operations. They are not one shared download event. The archive-inspection package provided direct full-run file bytes for three primary assets, all of which matched the 18.44.1 freeze-manifest SHA-256 values exactly: Arabidopsis genome FASTA (121,164,952 bytes; `de99316d1d5597e9a5d40d943ff919c17d59b77116354a5d388b183b6f21075f`), rice genome FASTA (379,109,349 bytes; `9410fd4f65d64314cc3e48fc8620172ad0713eaef9f5cdf9dcf92929407d23ff`), and rice protein FASTA (24,104,897 bytes; `e6e5453327c7c3307da70be62451cf09fe23822ded5405e1291e8329fb1af630`). The full archive's file inventory also lists per-species `download_provenance.json` files, but their JSON contents and all remaining original package assets were not exposed in the archive-inspection subset reviewed here. The three hash matches corroborate those specific files; they do not prove byte identity of every package component. Before final publication, inspect the full-run provenance records and compare all original package asset hashes with the freeze manifest, or rerun the full study using one pinned CLI with checksum-enforced inputs.
### Controller export versus rule-specific environments

The full-study archive contains a resolved controller Conda YAML export and explicit package list, captured before the pinned pytest/ruff validation dependencies were installed. The study runner separately records a Python pip-freeze output after those packages are installed. The historical archive therefore preserves the controller package inventory across two records but does not contain a single post-install controller Conda export. Snakemake also creates isolated environments for shell-only rules under its rule-environment cache. The historical archive does not contain a separate explicit package lock for every resolved rule environment. Consequently, versions listed only in workflow environment YAML files remain declared pins, not independently observed historical executable versions.

The full-run annotation environment declared MEME Suite 5.5.9. The historical study did not capture a meme -version banner from the resolved rule environment; 5.5.9 must therefore be described as the configured pin, not a confirmed historical executable version. The updated full-study archival workflow records the resolved rule environments and searches for MEME executables to preserve their version output on future runs. This prospective instrumentation does not change the historical record.

## 2. MCScanX build difference between the study and benchmark

The full-study source commit was 1e9e0d17b9a357dac9a4b14425139aa04ea67a1a. The controlled benchmark used commit c270ec0dc9923c104bb9ebb516c0866c1867ffc3, which introduced the REACTR bounds-safety patch dag-score-vector-bounds-v1 to the pinned upstream MCScanX source commit 80282092163088f1315e5bc9d45707771f30287d.

The patch changes the score-vector bounds handling in dagchainer.cc: it handles an empty score vector, uses the current vector size after chain compaction, and avoids iterating to a stale pre-compaction length. The benchmark was run with this patched build; the original full study was run before the patch. This is a real software-state difference. The paper reports the full study and benchmark as separate evidence and does not assert that the two evaluations used identical MCScanX binaries or that their outputs are proven equivalent. A post-patch full-study rerun is required before claiming a single common software state for both evaluations.

## 3. OrthoDB v11 reference subset and evaluation

OrthoDB v11 was retrieved through its versioned API. The frozen manifest records 8,559 candidate groups returned by the search. Qualification was inspected for 26 groups; 20 groups met the complete, unique cross-species mapping rule and were selected, while six examined groups were excluded. The 20 selected groups were the lexicographically smallest qualifying identifiers. The remaining 8,533 candidates were not examined.

The selection is deterministic and reproducible, but it is **not random, stratified, representative, or exhaustive**. It is retained as a pilot only. The manifest and frozen source files are in benchmarks/reference/manifest.json and study/data/processed/. The permanent raw API-response archive is the [OrthoDB v11 raw-data release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1); its compressed archive SHA-256 is 1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd. The raw-response verification workflow checked all 61 payloads against the recorded checksums.

The evaluation produced 37 TP, 32 FP, and 4 FN among 69 unique rice-side predictions (micro precision 0.536, recall 0.902, F1 0.673; macro F1 0.698). All 69 predictions had unique matches to the checksum-verified rice proteome. The 32 FPs are operational membership discordances: the predicted accessions were absent from the corresponding frozen OrthoDB group. They occurred in 15 of 20 groups, with no more than four extra hits in a group. The evaluation did not assign those hits to alternative OrthoDB groups or test whether each reflects paralogy, isoform choice, relaxed search thresholds, or OrthoDB granularity. Those biological explanations are **not established** and must not be asserted in the manuscript.

The current pilot is insufficient for a publication-grade performance claim. Before submission, draw a predeclared stratified or seeded random sample of at least 100–200 eligible OrthoDB groups across family-size strata, document exclusions and mapping attrition, and repeat the evaluation. Include a relevant baseline, such as raw reciprocal-best-hit BLASTP hits or OrthoFinder, using the same assemblies, family sample, and transparent parameterization. Report both family-level and pooled metrics with uncertainty or resampling appropriate to the design. The work in this repository currently does not include that expanded analysis.

## 4. CDS comparison and gene-model QC

The same-assembly CDS comparison uniquely mapped 90,836 reconstructed predictions to NCBI CDS records; 90,835 were exact nucleotide matches. The one same-length Arabidopsis mismatch is chloroplast *rps12* (NP_051037.1) on NC_000932.1. The reconstructed 372-nt record is a circular rotation of the matching NCBI sequence. Its GFF3 model contains multiple ordered parts annotated as trans-spliced. The apparent mismatch therefore reflects the sequence ordering/join representation of a trans-spliced model; it is not an isolated nucleotide substitution.

The QC output includes 42 CDS lengths not divisible by three, 152 internal-stop flags, and 348 translation mismatches. These categories overlap and are diagnostics, not confirmed biological errors. Stratification by the assembly contig accessions yields:

| Species | QC category | Nuclear records | Organellar records | Total |
| --- | --- | ---: | ---: | ---: |
| Arabidopsis | CDS length not divisible by three | 35 | 0 | 35 |
| Rice | CDS length not divisible by three | 3 | 4 | 7 |
| **Combined** | **CDS length not divisible by three** | **38** | **4** | **42** |
| Arabidopsis | Internal-stop flag | 36 | 1 | 37 |
| Rice | Internal-stop flag | 111 | 4 | 115 |
| **Combined** | **Internal-stop flag** | **147** | **5** | **152** |
| Arabidopsis | Translation mismatch | 37 | 33 | 70 |
| Rice | Translation mismatch | 248 | 30 | 278 |
| **Combined** | **Translation mismatch** | **285** | **63** | **348** |

The organellar group includes plastid and mitochondrial records. The standard-code diagnostic does not model RNA editing, alternative organellar translation tables, or trans-splicing. The organellar flags should be reviewed against each annotation; it is not established that every organellar flag is explained by editing or an alternate code.

Two rice internal-stop counts occur in separate reports. The count of 110 belongs to an earlier archive-specific inspection of the original run data. The count of 115 in the manuscript's Table 3 belongs to the later matching-assembly NCBI package re-evaluation. These are not counts from an identical input package. The main table uses the later matching-assembly value and the distinction is stated in the article.

Detailed source tables and reports are preserved in the [CDS study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590) and compact repository outputs under study/results/publication_evidence/run20/sequence/.

## 5. Controlled performance benchmark

The 1-, 5-, and 20-family workloads were each repeated three times on four-core GitHub-hosted Ubuntu runners. All nine replicates completed. Median wall times were 79.0, 112.7, and 192.4 min; median sampled peak RSS was 7.66, 8.33, and 8.59 GiB. The timer covered the full downstream Snakemake execution. Raw genome, annotation, and proteome inputs had already been staged and checksum-verified; external-asset installation and staging were outside the timer. Downstream filtering, indexing, and common preparation within the Snakemake workflow remained inside the timed interval.

All nine jobs restored the Conda cache. External-asset cache hits occurred in all six medium/large jobs and were missed in all three small jobs, although asset installation was outside the timed interval. The runner image label was consistent, but the underlying CPU models varied among AMD EPYC and Intel Xeon families. These are descriptive results, not a hardware-controlled scaling experiment.

The small workload's 79-min median is not query-only compute. It includes every rule scheduled for the one-family workflow, including common dataset processing and genome-wide analysis modules. The small-job logs provide selected operation-level timings (for example, BLAST database creation took less than one second per database in one replicate, while individual MCScanX collinearity operations took tens of seconds and FlashFry reported a 428-s operation). No complete per-rule timing table exists, so these examples cannot be summed into a validated common-preparation versus per-family computation breakdown. An instrumented rerun that records elapsed time by rule on a pinned host is required to answer that question.

The benchmark archive, raw records, logs, workload definitions, and compact summaries are available in the [controlled benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). Its archive asset SHA-256 is fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d.

A stronger timing study remains outstanding: rerun the 1/5/20 workload matrix on one pinned machine or runner image with a uniform and documented warm-cache policy, capture per-rule elapsed time and resource usage, and repeat each workload enough times to estimate variability. Do not compare the current heterogeneous hosted-runner observations as if hardware and cache state were controlled.

## 6. Release and citation provenance

The repository's CITATION.cff lists DOI 10.5281/zenodo.18306541. The DOI resolver is known to resolve, but the live Zenodo metadata, DOI type (concept or version), source commit, file inventory, per-file checksums, and license were not independently inspected in this audit. Until these are checked against the release candidate, use the GitHub release archives above as the directly identified evidence locations and do not claim that the DOI deposits the exact source revision or result files.

An immutable OCI/Apptainer digest for the final source commit has not been recorded. A component-level license and attribution audit for the exact enabled tools, external assets, and databases is also outstanding. The repository has no independent third-party audit or reproduction report; the project proceeded without commissioning one. These points are release/submission limitations, not completed verifications.

## 7. Repository engineering history

Repository engineering discussions and implementation work are retained in GitHub issues and pull requests. In particular, post-study benchmark and packaging changes include the MCScanX bounds-safety patch and workflow artifact-path fixes; manuscript evidence validation was subsequently tied to the merge revision and source artifacts. The main Basic Protocol does not cite pull-request numbers as scientific methods. The exact source commit and archived run identifiers above are the stable provenance record.
