# Evidence status and publication claims

**Active target:** *Heredity* Computer Note.  
**Evidence snapshot:** full study run #51241420309, OrthoDB v11 pilot/evaluation, two-species CDS/NCBI comparison, corrected target-side gene-model QC, nine-replicate benchmark, source-linked evidence inventory, and a verified post-PR #131 image/SBOM build at commit `713dcd6d5b19afcba165cce6740f6b1554201630`. The older `b2146a3` build is retained as historical evidence only.  
**Manuscript state:** Computer Note draft expanded with competitor comparison, explicit OrthoDB methods, post hoc discordant-hit review, gene-level sensitivity metrics, two-way CDS denominators and figures; still not submission-final.

## Evidence inventory

| Area | Verified state | Permitted interpretation |
| --- | --- | --- |
| Frozen study inputs | Arabidopsis base/reference GCF_000001735.4 and rice target GCF_001433935.1, with accession and checksum manifests. | A fixed two-assembly case study; do not imply assembly-independent generality. |
| Full workflow execution | Run #51241420309 completed 2,456/2,456 Snakemake steps from source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`. | Successful execution on pinned inputs, not biological correctness. |
| OrthoDB v11 pilot | 20 qualifying groups from 26 inspected candidates at Viridiplantae taxon 33090; six exclusions; 8,533/8,559 candidates unexamined. One longest uniquely mapped Arabidopsis representative per group; target evaluation is BLASTP-only (E<=1e-10, identity>=15%, up to five selected hits/query; no coverage filter). 69/69 predictions map uniquely; protein counts TP=37, FP=32, FN=4 (micro P=0.536, R=0.902, F1=0.673; macro F1=0.698); nine reference-member mapping exceptions. | Concordance with a deterministic lexicographic pilot subset, not random/exhaustive or biological ground truth. No BLASTP/DIAMOND/HMMER consensus is implemented in this evaluation. Correct OrthoDB DOI: 10.1093/nar/gkac998. |
| CDS/NCBI consistency | 90,836/90,836 predictions mapped uniquely; 90,835/90,836 exact matches (99.9989%); nine NCBI reference CDS records unmatched (four Arabidopsis, five rice); mapping exceptions retained. | Same-assembly reconstruction consistency, not independent experimental validation. |
| OrthoDB discordance review | 32 outside-group accessions reviewed against rice GFF3/annotation and archived BLAST HSPs: 13 related-family/probable-paralog; 10 shared-domain/remote-homology; 3 additional isoform accessions at already represented loci; 1 likely family member omitted from the mapped reference because its OrthoDB sequence was incomplete; 4 unresolved partial; 1 unresolved short hit. Collapsing by rice gene ID gives TP=37, FP=20, FN=4 (P=0.649, R=0.902, F1=0.755). | Provisional post hoc review and counting-unit sensitivity analysis on the same 20 groups; not independent phylogenetic or biological confirmation. |
| Gene-model QC | Corrected rice annotation QC and CDS diagnostics have been archived with input/report hashes and documented exceptions. | Heuristic indicators for review, not confirmed biological errors or general annotation accuracy. |
| Controlled benchmark | Run #51492873066: 9/9 successful; three replicates each for 1/5/20 families; four cores; all scheduled steps complete. Median wall times 79.0/112.7/192.4 min. | Descriptive measurements on heterogeneous hosted runners. CPU models and external-assets cache state varied; no hardware-controlled or universal scaling claim. |
| Fast validation | 10/10 checks passed on commit `2eb28a3` in run #51663515460; post-PR #131 fast validation passed on main commit `713dcd6` in [run #51840633814](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51840633814). | Project-generated software checks; not biological validation or independent audit. |
| Container and SBOMs | Post-PR #131 container build [run #51840633775](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51840633775) succeeded for commit `713dcd6d5b19afcba165cce6740f6b1554201630`; immutable Linux/amd64 image `ghcr.io/natlee-the-anteel/reactrv1.0@sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f`; digest manifest artifact #17870276887 (ZIP SHA-256 `12bace08e1f45e1d2ce4e64e219abc213d0e20b69542b816e2292b0269ae2acb`). SPDX artifact #17869852737 (ZIP SHA-256 `b661b92b8e0949abcecdc0bc8624a5f5fe80af3d864f376b14684de457458fce`, 283 packages, 273 `NOASSERTION`); CycloneDX artifact #17868954904 (ZIP SHA-256 `8dbf56e512368a5a6b1225fadd543988c2ae844403b3ee130792352ca8b81050`, 3,141 components). | Build, digest smoke test and SBOM generation are verified for this exact merge commit. SBOMs inventory components but do not establish license clearance. This is not the final release image after future PRs. |
| Software versions | Observed Python 3.12.10, Snakemake 8.25.5, HMMER 3.4 and DIAMOND 2.1.12.166. Original run manifest reports NCBI Datasets CLI 18.30.1; separate dataset specification and later retrieval report 18.44.1. Historical MEME executable version not captured; 5.5.9 is a declared pin. | Retain the version discrepancy and distinction between observed runtime and declared pin. Do not infer an unlogged runtime version. |
| Citation archive | `CITATION.cff` lists DOI `10.5281/zenodo.18306541`; repository history shows `v1.0.0` at commit `c3488876` (2026-01-19), CFF added 2026-07-04, DOI corrected on 2026-12-24 from the malformed `10.5281/zenodo.1830654`. A 23 October README snapshot is cited elsewhere with DOI `10.5281/zenodo.21432121`. | The live record metadata / concept-version type, source commit, file inventory, checksums and license have not been inspected; the provenance ledger records the verified GitHub chronology. |
| Independent audit | No independent audit or third-party reproduction report exists; the maintainer chose not to commission one. | Explicit project limitation; no independent verification claim. |
| Journal preparation | Active draft is a *Heredity* Computer Note with a competitor feature matrix, OrthoDB discordance results and workflow/OrthoDB figures. Draft PR #133 selects *Arabidopsis thaliana* → *Vaccinium darrowii* DELLA and documents the published three-locus reference; no preflight or full family-run outputs exist yet. | Scope/category fit is plausible, not editorial acceptance. A curated family-level alignment/tree/synteny/gene-structure case study, a larger random OrthoDB sample and an external head-to-head benchmark remain missing. |

## Claims supported by the evidence

- REACTR is an open-source Snakemake workflow that integrates data preparation and downstream comparative gene-family characterization.
- The pinned Arabidopsis-base/rice-target workflow completed all 2,456 scheduled steps.
- The OrthoDB v11 pilot has the reported TP/FP/FN and precision/recall/F1 values, with the 20/26 group-selection denominator and mapping exceptions retained.
- The matching-assembly CDS comparison achieved 90,835/90,836 exact nucleotide matches among uniquely mapped predictions; mismatches and crosswalk exceptions are preserved.
- The corrected target-side gene-model QC and nine controlled benchmark replicates produced the documented outputs.
- The source package includes workflow code, installation/configuration guidance, a standalone user manual, and deterministic test fixtures.

## Additional evaluation gaps

- A feature-level comparison with PlantTribes2, PangenePro, PhytoFam and GWIscan has been added. No reproducible head-to-head execution of those tools on common frozen inputs has been completed.
- The present OrthoDB comparison is a BLASTP-only screen. It is not a combined BLASTP/DIAMOND/HMMER method; no independent OrthoFinder run or larger randomized OrthoDB sample has been completed.
- The study has no completed curated single-family result set that reports MSA, phylogeny, synteny and gene structure together. Draft PR #133 documents the literature-backed *V. darrowii* DELLA reference and fixes the target taxon ID in all three config copies; the PR's first quick validation exposed the stale .test/config.yaml copy, which has now been corrected. The NCBI assembly availability preflight has not yet been dispatched and no biological outputs have been generated. Those stages are implemented/documented but should not be presented as biologically validated by the 2,456-step Arabidopsis–rice execution.
- The tiny `.test/fixture/` workflow counts synthetic TSV records and does not invoke the biological REACTR modules.

## Claims not supported

- Experimental or wet-lab validation, biological ground truth, or genome-wide orthology/gene-model accuracy.
- An unbiased estimate of orthology performance from the 20-group lexicographic pilot.
- A hardware-normalized, linear, portable scaling law or general resource guarantee.
- Independent audit, external review or third-party reproduction.
- Legal clearance for every enabled/optional tool, external database, or transitive dependency.
- Verified mapping of the Zenodo DOI to the exact Computer Note source revision and archive contents.
- Editorial endorsement or acceptance by *Heredity*.

## Generated evidence inventory

The [generated inventory](generated/evidence_inventory.md), [CSV](generated/evidence_inventory.csv) and [source manifest](generated/source-manifest.json) map the nine benchmark replicates to their original Actions artifacts/checksums and link validation, OrthoDB and CDS summary inputs to their source workflows and committed files. The inventory is an audit/navigation aid; it is not an independent scientific validation.

## Durable evidence

- OrthoDB raw API archive: [release `reactr-orthodb-v11-raw-51658154662-1`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1); [verification workflow #51658154662](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51658154662), 61/61 payloads matched; archive SHA-256 `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`.
- Full study: [run #51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and [durable study archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1).
- OrthoDB evaluation: [durable evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51473356590), SHA-256 `9f9d9d5c2375018590311ec734fd5f0b10d49d1901b2c3ff787b6883ff34f238`.
- CDS/NCBI evaluation: [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590).
- Controlled benchmark: [run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066) and [durable benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1).
- Historical pre-Computer-Note container: [workflow #51665357617](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51665357617), exact source commit `b2146a3f294e603ed59ca55b7d66eecb26dc31ff`. Post-PR #131 image/SBOM: [workflow #51840633775](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51840633775), exact source commit `713dcd6d5b19afcba165cce6740f6b1554201630`, image digest `sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f`.
- Compact results: `study/results/publication_evidence/run20/` and `study/results/benchmarks/run-51492873066/`.

No independent audit or independent recalculation report exists. This limitation must remain explicit in the manuscript and any accompanying release description.
