# Evidence status and publication claims

**Active target:** *Heredity* Computer Note.  
**Evidence snapshot:** full study run #51241420309, OrthoDB v11 pilot/evaluation, two-species CDS/NCBI comparison, corrected target-side gene-model QC, nine-replicate benchmark, source-linked evidence inventory, and current-main software build at commit \`b2146a3f294e603ed59ca55b7d66eecb26dc31ff\`.  
**Manuscript state:** Computer Note draft prepared; author revision and final submission files remain outstanding.

## Evidence inventory

| Area | Verified state | Permitted interpretation |
| --- | --- | --- |
| Frozen study inputs | Arabidopsis base/reference GCF_000001735.4 and rice target GCF_001433935.1, with accession and checksum manifests. | A fixed two-assembly case study; do not imply assembly-independent generality. |
| Full workflow execution | Run #51241420309 completed 2,456/2,456 Snakemake steps from source commit \`1e9e0d17b9a357dac9a4b14425139aa04ea67a1a\`. | Successful execution on pinned inputs, not biological correctness. |
| OrthoDB v11 pilot | 20 qualifying groups from 26 inspected candidates; six exclusions; 8,533 of 8,559 candidates unexamined; 69/69 unique rice-side predictions mapped; TP=37, FP=32, FN=4; micro P=0.536, R=0.902, F1=0.673; macro F1=0.698; nine reference mapping exceptions. Permanent raw-response release verified 61/61 payloads. | Concordance with a deterministic lexicographic pilot subset, not an exhaustive/random evaluation or biological ground truth. Correct reference DOI: 10.1093/nar/gkac998. |
| CDS/NCBI consistency | 90,836/90,836 predictions mapped uniquely; 90,835/90,836 exact nucleotide matches (99.9989%); nine reference records unmatched; mapping exceptions retained. | Same-assembly reconstruction consistency, not independent experimental validation. |
| Gene-model QC | Corrected rice annotation QC and CDS diagnostics have been archived with input/report hashes and documented exceptions. | Heuristic indicators for review, not confirmed biological errors or general annotation accuracy. |
| Controlled benchmark | Run #51492873066: 9/9 successful; three replicates each for 1/5/20 families; four cores; all scheduled steps complete. Median wall times 79.0/112.7/192.4 min. | Descriptive measurements on heterogeneous hosted runners. CPU models and external-assets cache state varied; no hardware-controlled or universal scaling claim. |
| Fast validation | 10/10 checks passed on commit \`2eb28a3\` in run #51663515460; a subsequent fast-validation run succeeded on current-main commit \`b2146a3\` in run #51665357631. | Project-generated software checks; not biological validation or independent audit. |
| Container and SBOMs | Main commit \`b2146a3f294e603ed59ca55b7d66eecb26dc31ff\`: workflow #51665357617 built/published the image, generated a digest manifest, passed digest-based smoke test, and generated SPDX and CycloneDX SBOMs. OCI digest: \`sha256:1f614ca9ae9d7f4b1c127d11985ed7144b87103a1101c6374a8b84a82d7fb6d6\`. SPDX: 283 packages, 273 \`NOASSERTION\`; CycloneDX: 3,141 components. | Build is verified for that exact main revision only. SBOMs inventory the container but do not establish license clearance; regenerate for the post-Computer-Note merge commit. |
| Software versions | Observed Python 3.12.10, Snakemake 8.25.5, HMMER 3.4 and DIAMOND 2.1.12.166. Original run manifest reports NCBI Datasets CLI 18.30.1; separate dataset specification and later retrieval report 18.44.1. Historical MEME executable version not captured; 5.5.9 is a declared pin. | Retain the version discrepancy and distinction between observed runtime and declared pin. Do not infer an unlogged runtime version. |
| Citation archive | \`CITATION.cff\` lists DOI \`10.5281/zenodo.18306541\`; maintainer reports the DOI resolver works. | The live record type, source revision, file inventory, checksums and license still need inspection. |
| Independent audit | No independent audit or third-party reproduction report exists; the maintainer chose not to commission one. | Explicit project limitation; no independent verification claim. |
| Journal preparation | Active draft is a *Heredity* Computer Note. Abstract is 195 words; manuscript is comfortably below the 7,000-word main-text ceiling and currently contains one table. | Scope/category fit is plausible, not editorial acceptance. Word/LaTeX review file, line numbering, double spacing, anonymization and author declarations remain open. |

## Claims supported by the evidence

- REACTR is an open-source Snakemake workflow that integrates data preparation and downstream comparative gene-family characterization.
- The pinned Arabidopsis-base/rice-target workflow completed all 2,456 scheduled steps.
- The OrthoDB v11 pilot has the reported TP/FP/FN and precision/recall/F1 values, with the 20/26 group-selection denominator and mapping exceptions retained.
- The matching-assembly CDS comparison achieved 90,835/90,836 exact nucleotide matches among uniquely mapped predictions; mismatches and crosswalk exceptions are preserved.
- The corrected target-side gene-model QC and nine controlled benchmark replicates produced the documented outputs.
- The source package includes workflow code, installation/configuration guidance, a standalone user manual, and deterministic test fixtures.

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

- OrthoDB raw API archive: [release \`reactr-orthodb-v11-raw-51658154662-1\`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1); [verification workflow #51658154662](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51658154662), 61/61 payloads matched; archive SHA-256 \`1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd\`.
- Full study: [run #51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and [durable study archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1).
- OrthoDB evaluation: [durable evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884).
- CDS/NCBI evaluation: [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590).
- Controlled benchmark: [run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066) and [durable benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1).
- Current-main container: [workflow #51665357617](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51665357617), exact source commit \`b2146a3f294e603ed59ca55b7d66eecb26dc31ff\`.
- Compact results: \`study/results/publication_evidence/run20/\` and \`study/results/benchmarks/run-51492873066/\`.

No independent audit or independent recalculation report exists. This limitation must remain explicit in the manuscript and any accompanying release description.
