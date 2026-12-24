# Evidence status for the Current Protocols Basic Protocol draft

**Snapshot:** Evidence reviewed against the repository state and archived study, evaluation, and benchmark artifacts available on 2026-12-24. The manuscript is a Basic Protocol draft, not a claim of submission readiness.

## Evidence and permitted interpretation

| Area | Verified evidence | Permitted interpretation and limitation |
| --- | --- | --- |
| Frozen inputs | Arabidopsis base/reference GCF_000001735.4 and rice target GCF_001433935.1; package metadata and SHA-256 manifests retained. | Fixed two-assembly case study; not assembly-independent generality. |
| Full workflow execution | The full pinned run completed 2,456/2,456 Snakemake steps from source commit 1e9e0d17b9a357dac9a4b14425139aa04ea67a1a. | Successful execution on the specified inputs, not biological validation. |
| NCBI Datasets CLI and input provenance | Full-study workflow used controller CLI 18.30.1; the separate 2026-12-21 freeze acquisition and later reference retrieval used 18.44.1. Direct hash comparisons confirm identical Arabidopsis genome, rice genome, and rice protein FASTA files. | The full-study binary is identified and three primary files are byte-identical to the separate freeze. Per-run provenance JSON contents and all remaining original package components still require comparison. |
| Controller environment | The historical full-study archive contains conda env export and conda list --explicit outputs for the controller environment. | A complete controller environment export exists. The historical archive does not contain lockfiles for every separate Snakemake rule environment. |
| MEME Suite | Annotation environment file pins 5.5.9; no historical meme -version output or complete rule-env lock was archived. | Declared version only. Historical executable version is not confirmed. Future workflow archive instrumentation captures it prospectively. |
| MCScanX state | The full study used upstream MCScanX commit 80282092163088f1315e5bc9d45707771f30287d without the REACTR bounds patch. The later benchmark used the same upstream commit with dag-score-vector-bounds-v1. | The two evaluations did not use the exact same MCScanX build. A post-patch full-study rerun is needed to assert a shared software state. |
| OrthoDB v11 pilot | 20 qualifying groups selected lexicographically after 26 of 8,559 candidates were checked; six exclusions and 8,533 unexamined candidates. All 69 rice predictions mapped uniquely; TP=37, FP=32, FN=4; micro P=0.536, R=0.902, F1=0.673; macro F1=0.698. | Deterministic pilot only; not random, stratified, representative, exhaustive, or biological ground truth. |
| FP interpretation | The 32 additional hits are membership discordances against the selected OrthoDB group and occur in 15/20 groups. | Paralogs, alternative isoforms, search thresholds, and OrthoDB granularity have not been individually classified. |
| Baseline comparison | No reciprocal-best-hit BLASTP or OrthoFinder baseline was included in the current archived evaluation. | Baseline comparison remains a pre-submission experiment. |
| CDS comparison | 90,836/90,836 predictions mapped uniquely; 90,835/90,836 exact nucleotide matches (99.9989%); nine reference records unmatched; 275 crosswalk exceptions. | Same-assembly reconstruction consistency, not independent experimental validation. |
| Arabidopsis mismatch | The sole mismatch is chloroplast rps12 (NP_051037.1; NC_000932.1), whose 372-nt reconstructed sequence is a circular rotation of the NCBI sequence and is annotated as trans-spliced. | A GFF3 joined-segment ordering/join-boundary exception, not a confirmed base substitution. |
| Gene-model QC | 42 non-triplet lengths, 152 internal-stop flags, 348 translation mismatches. Accession-based split: 38 nuclear/4 organellar non-triplet; 147 nuclear/5 organellar internal stops; 285 nuclear/63 organellar translation mismatches. | Standard-code diagnostics; organellar translation tables, RNA editing and trans-splicing are not modelled. Flags are not confirmed errors and categories can overlap. |
| Rice internal stops | Earlier archive-specific inspection records 110; later matching-assembly NCBI package re-evaluation used for Table 3 records 115. | Different input package/reprocessing path; main table uses 115 and states the distinction. |
| Controlled benchmark | Nine successful four-core replicates across 1/5/20 families. Median times 79.0/112.7/192.4 min; median sampled RSS 7.66/8.33/8.59 GiB. | Descriptive only. CPU models varied; external-asset cache missed in all small jobs and hit in medium/large jobs. |
| Small-workload timing | Timer includes complete downstream Snakemake execution after raw input staging, including downstream filtering/indexing/shared preparation. No complete per-rule timing table exists. | 79 min is not query-only compute. A pinned-host instrumented run is needed to separate common preparation from per-family compute. |
| Container release | No immutable OCI/Apptainer image digest is recorded for the final release commit. | Image build, smoke test and digest capture remain release gates. |
| Zenodo DOI | CITATION.cff lists 10.5281/zenodo.18306541; the DOI resolver is reported to resolve, but metadata, DOI type, file inventory, checksums, license and source revision were not independently inspected. | Do not claim this DOI identifies the exact source or evidence archives until the record is checked. |
| Licensing | Third-party license and attribution review is incomplete for the exact enabled tools, databases and external assets. | Component-level license review remains a release gate. |
| Independent review | No independent audit or independent reproduction report exists. | Do not imply third-party verification. |
| Journal fit | Topic is relevant to comparative bioinformatics. Current Protocols emphasizes tested methods, reproducible steps for readers with limited computational experience, and the Bioinformatics protocol template. | Basic Protocol structure is appropriate in principle; an unsolicited proposal is subject to editorial vetting and the method must be sufficiently established. |

## Supported claims

- REACTR is a modular, configurable Snakemake workflow for comparative gene-family exploration.
- The fixed Arabidopsis-base/rice-target workflow completed on checksum-pinned assembly inputs.
- The OrthoDB pilot produced the reported concordance values for the selected 20 groups, subject to its explicit selection and mapping limitations.
- The CDS comparison measured high same-assembly sequence concordance and retained the trans-spliced rps12 exception and other crosswalk/QC flags.
- The nine hosted-runner benchmark replicates completed and provide descriptive workload-specific resource observations.

## Claims not supported by the current evidence

- Genome-wide biological accuracy, experimentally confirmed orthology, or experimental functional validation.
- An unbiased OrthoDB performance estimate or a representative family-sampling result.
- Superiority to standard reciprocal-best-hit or OrthoFinder baselines.
- A hardware-controlled, portable, or linear scaling claim.
- A complete historical resolved lock for every rule environment or observed MEME executable version.
- Exact MCScanX build equivalence between the full study and benchmark.
- A validated breakdown of small-workload common-preparation time versus per-family compute.
- DOI-to-release correspondence, an immutable final container digest, or completed component licensing audit.
- Independent reproduction or third-party audit.

## Required next evidence

1. Expand the OrthoDB sample using a predeclared stratified or seeded random design (at least 100–200 eligible groups) and add a same-sample reciprocal-best-hit BLASTP or OrthoFinder baseline.
2. Rerun the full study with the benchmark's patched MCScanX build to reconcile the software state, or keep both as separate evaluations and do not claim equivalence.
3. Rerun 1/5/20 workloads on a pinned machine with uniform cache state and per-rule timings; estimate the common preparation and query-family cost separately.
4. Inspect the archived per-species download-provenance JSON and compare all remaining raw package asset hashes with the 18.44.1 freeze manifest (three primary FASTA files already match), or rerun the full study with one pinned CLI and checksum-enforced inputs. Execute the updated workflow and inspect its per-rule environment exports and MEME version output.
5. Build and smoke-test the final OCI/Apptainer images; capture immutable digests.
6. Inspect the live Zenodo record and exact deposited files/checksums, and finish component-level license/attribution review.
7. Complete author declarations, author affiliation/contact, CRediT roles, reference verification, and editorial proposal/submission requirements.

See [study provenance and interpretation notes](provenance.md), [software inventory](software_inventory.md), and [release checklist](release_checklist.md) for detail.
