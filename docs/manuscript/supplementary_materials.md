# Supplementary materials and data availability map

This page maps manuscript claims to the exact result packages. It is a navigation guide, not a substitute for checking source manifests and checksums.

## Full workflow and frozen study inputs

- Full study workflow: [Actions run #51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309), source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`, 2,456/2,456 Snakemake steps.
- Durable run archive: [reactr-study-run-51241420309-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1).
- Frozen accessions: Arabidopsis base/reference GCF_000001735.4; rice target GCF_001433935.1.
- Manifests: `study/manifests/datasets.yaml` and `study/manifests/checksums.sha256`.

## DELLA / blueberry case-study diagnostic evidence

- Main-branch assembly/supplement preflight and reusable full-pipeline attempt: [workflow #51868740379](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379), source commit `417255a4cda1caf65e6188cf030ad0fef655ac0a`. Both assemblies supplied genome FASTA, protein FASTA and GFF3; Supplementary Material 1 from PMC article version `PMC11360860.1` was retrieved and parsed.
- Preflight artifact: [#17881395575](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379/artifacts/17881395575). Supplement XLSX: 19,888 bytes; MD5 `d1d59ab93b7b574dab328d89912562a0`; SHA-256 `d2d909e3e45b890b3111c301b34e700a38d4e515b41975d72e928111d08efd9c`.
- Automated published-protein crosswalk: **PASS**, three Table S1 proteins each matched one exact unique target proteome entry at 100% identity and query/subject coverage, and each mapped to one unique gene in the target GFF3:
  - VdDELLA1 → `KAH7834344.1` → `gene-Vadar_015073`, `CM037152.1:8,550,901–8,552,586 (+)`.
  - VdDELLA2 → `KAH7851477.1` → `gene-Vadar_012174`, `CM037158.1:2,310,817–2,312,562 (+)`.
  - VdDELLA3 → `KAH7850284.1` → `gene-Vadar_030397`, `CM037157.1:34,175,947–34,177,572 (−)`.
- Target protein FASTA SHA-256: `56fd558e696244be4c70a3963e5ff86eee8d766aaf38fde53ef7e845c7100eb7`; target GFF3 SHA-256: `731074b6abe8abc7cce72358d63864aa1f04a4e56603963a0f3155df42324cdb`.
- Base-species CDS reconstruction quarantined strand-conflict proteins `BAA84409.1`, `DAB41492.3` and `DAB41493.3`, plus coordinate-conflict protein `DAB41494.3`; target conflict reports were empty. These CDS exceptions did not remove the protein FASTA records from protein-level analysis.
- The full loader stopped after 24/40 tasks at `make_proteome_db`: BLAST+ 2.16.0 rejected the unsupported `-num_threads` option passed to `makeblastdb`. MainPipeline passes 1 and 2 were skipped; no downstream candidate/domain/alignment/tree/synteny/gene-structure results should be inferred from this run. See [Issue #141 / PR #142](https://github.com/natlee-the-anteel/reactrv1.0/pull/142).
- Diagnostic artifact: [#17884635545](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379/artifacts/17884635545), 289,123,853 bytes, ZIP SHA-256 `6a8a856ac45502b75ce9ede57686daafa5e7b4a533fde8756ff5f609e68bf6d2`, temporary Actions retention through 2027-03-26. It contains run inputs/provenance, checksums, CDS conflict reports, crosswalk TSV/JSON/status and logs; it is not a permanent Release archive.
- Runtime-version attribution in the run manifest is under correction: the manifest reported runner Python 3.14.4 while controller runtime log records Python 3.12.10; MEME was probed in the wrong environment although the annotation rule environment pins 5.5.9. See [Issue #143 / PR #144](https://github.com/natlee-the-anteel/reactrv1.0/pull/144).

This evidence confirms the identity and unique NCBI locus mapping of the three published proteins. It does **not** establish end-to-end REACTR family recovery, orthology, domain architecture, phylogenetic placement, synteny, gene structure, or experimental function.

## OrthoDB v11 pilot

The original raw-response transport artifact came from [live-freeze workflow #50894982008](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/50894982008), artifact [#17481835466](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/50894982008/artifacts/17481835466). The permanent [raw-response Release `reactr-orthodb-v11-raw-51658154662-1`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1) was produced by archive workflow [#51658154662](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51658154662), which verified 61/61 payloads (6,886,219 bytes) against the manifest. The `.tar.zst` asset is 592,887 bytes, SHA-256 `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`; its `.sha256` sidecar is included in the Release. The original inner tar.gz was 8,147,792 bytes, SHA-256 `5a30e3ff08ff2006aa8cb948d2e694913544b8b3db05f34f7ab6056299894ee2`. The compact evaluation archive below is separate from this raw API-response archive.

- Reference freeze: `study/data/processed/orthodb_provenance.json` and `benchmarks/reference/manifest.json`.
- Evaluation archive: [reactr-orthodb-evaluation-51241420309-1-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51473356590), SHA-256 `9f9d9d5c2375018590311ec734fd5f0b10d49d1901b2c3ff787b6883ff34f238`. Earlier attempts 51470064884 and 51470079591 remain preserved as distinct historical releases.
- Compact per-group and aggregate results, exclusions and reference exceptions: `study/results/publication_evidence/run20/orthology/`.
- Post hoc accession-level discordance annotations: `study/results/publication_evidence/run20/orthology/discordant_hit_review.tsv`; per-family gene-level sensitivity: `study/results/publication_evidence/run20/orthology/gene_level_metrics.tsv`; interpretation: [OrthoDB discordance review](orthodb_discordance_review.md).
- Selection limitation: 20 qualifying groups selected after 26 of 8,559 candidate groups were inspected; 8,533 remained unexamined.

## CDS reconstruction and NCBI consistency

- Workflow: [archive-inspection run #51473356590](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51473356590).
- Durable archive: [reactr-study-evaluation-51241420309-1-workflow-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590). This is the CDS crosswalk/comparison package; the similarly numbered [OrthoDB-only evaluation release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51473356590) is a separate archive containing OrthoDB prediction/HSP results.
- Compact summaries: `study/results/publication_evidence/run20/sequence/`.
- Prediction-to-reference direction: 90,836/90,836 reconstructed CDS predictions mapped uniquely; 90,835/90,836 were exact nucleotide matches. Reference-to-prediction direction: nine NCBI records were unmatched (four Arabidopsis, five rice). 275 crosswalk relationship exceptions and overlapping sequence/translation flags are retained.

## Controlled benchmark

- Workflow: [run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066), benchmark source revision `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`.
- Durable release: [reactr-benchmarks-51492873066-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1), archive asset SHA-256 `d5d38e37c8b3304cecae1dde22eecb1407a51048a6aa778534ede7444c1ccd4a`. The distinct `fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d` checksum identifies the Actions artifact ZIP for large replicate 3 (artifact #17756633455), not the combined Release asset.
- Committed evidence: `study/results/benchmarks/run-51492873066/` (raw CSV, summary JSON/TSV, per-record/artifact digest manifest and six SVG plots).
- Nine of nine replicates succeeded. Hosted-runner CPU models varied, the external-assets cache was missed for small jobs, CPU/RSS is sampled at 200 ms and disk is measured after completion. Report values as descriptive measurements, not hardware-normalized scaling.

## Software citation and version/archive provenance

See the [version and archive provenance ledger](../release_provenance_ledger.md) for the verified v1.0.0 tag boundary, exact run/result archive revisions, Release-asset SHA-256 values, and unresolved DOI/Zenodo metadata.

The current `CITATION.cff` includes DOI `10.5281/zenodo.18306541`; an older README snapshot dated 23 October cited `10.5281/zenodo.21432121`. The maintainer reports that the current DOI resolver works, but the resolver and live Zenodo record metadata could not be independently inspected in this audit environment. The two identifiers have not been reconciled. Do not claim that either DOI is a verified archive of the exact evaluated commit or every linked result package until the record type, metadata, source revision, files, checksums and license are checked.
