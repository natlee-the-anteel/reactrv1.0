# Supplementary materials and data availability map

This file identifies the permanent, versioned evidence archives associated with the Basic Protocol and separates the source data for the different evidence classes. The full technical explanation of run versions, source commits, QC exceptions, benchmark limits, and unresolved release checks is in [provenance.md](provenance.md).

## Full workflow and frozen study inputs

The frozen dataset manifest and checksums describe a separate acquisition recorded on 2026-12-21 with NCBI Datasets CLI 18.44.1. The full study, executed on 2026-12-23 in a fresh work directory, downloaded its inputs with controller CLI 18.30.1 and wrote per-species download provenance. Direct SHA-256 checks confirm byte identity for the Arabidopsis genome FASTA, rice genome FASTA, and rice protein FASTA. The remaining package assets and full-run `download_provenance.json` contents still require comparison; see provenance.md.

- Full two-species workflow source commit: 1e9e0d17b9a357dac9a4b14425139aa04ea67a1a.
- Durable full-study archive: [reactr-study-run-51241420309-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1).
- Frozen selectors: Arabidopsis base/reference GCF_000001735.4; rice target GCF_001433935.1.
- Configuration and input manifests: study/manifests/datasets.yaml and study/manifests/checksums.sha256.
- The historical full-study archive includes a controller Conda YAML export and explicit package list captured before CI installed the validation-only pytest/ruff packages, plus a Python pip-freeze output recorded by the study runner after installation. It does not include one final post-install Conda export or a separate resolved lock for every Snakemake rule environment. See software_inventory.md.

## OrthoDB v11 reference data and evaluation

- Raw API response archive: [reactr-orthodb-v11-raw-51658154662-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1), SHA-256 1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd.
- Evaluation archive: [reactr-orthodb-evaluation-51241420309-1-51470064884](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884), SHA-256 61e13f8c61e0b183b29b451c80e872c68d3d2e7b479ff8271f485e8cd0292a6e.
- Compact results and source mapping: study/results/publication_evidence/run20/orthology/.
- Sampling limitation: 20 qualifying groups were selected lexicographically from 26 inspected; 8,533 of 8,559 candidate groups were unexamined. This is a pilot, not a representative or random sample.

## CDS reconstruction and NCBI consistency

- Durable archive: [reactr-study-evaluation-51241420309-1-workflow-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590).
- Compact summaries and QC exceptions: study/results/publication_evidence/run20/sequence/.
- Aggregate mapping: 90,836/90,836 predictions mapped uniquely; 90,835 were exact nucleotide matches. The single Arabidopsis mismatch is trans-spliced chloroplast rps12; organellar QC counts and the separate rice internal-stop input sets are described in provenance.md.

## Controlled performance benchmark

- Benchmark source commit: c270ec0dc9923c104bb9ebb516c0866c1867ffc3.
- Durable archive: [reactr-benchmarks-51492873066-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1), archive asset SHA-256 fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d.
- Committed evidence: study/results/benchmarks/run-51492873066/.
- Nine of nine replicates succeeded. Hardware models varied and the external-asset cache was missed in all three small jobs but hit in all medium/large jobs. The timer excluded staging and external asset installation but included downstream indexing and shared preparation. The 79-min small-workload result is not a query-only compute measurement; per-rule durations were not archived.

## Software citation

CITATION.cff lists DOI 10.5281/zenodo.18306541. The DOI's current metadata, concept/version relationship, deposited source revision, exact file inventory, checksums, and license have not been independently inspected in this review. Do not treat the DOI as a verified copy of the study archives until those checks are complete. Use the GitHub release links above for the directly identified evidence packages in the meantime.
