# Arabidopsis–rice case study data

This directory contains the reproducible inputs and outputs for Epic #66.
The primary assemblies are fixed to RefSeq **GCF_000001735.4 (TAIR10.1)**
for *Arabidopsis thaliana* and **GCF_001433935.1 (IRGSP-1.0)** for
*Oryza sativa* subsp. *japonica*.

## Freeze the NCBI inputs

Install NCBI Datasets CLI v2, `unzip`, and the repository's development
dependencies. From the repository root run:

```bash
python study/scripts/freeze_ncbi_assemblies.py
```

The command requests genome, GFF3, RNA, CDS, and protein files for the exact
versioned accessions. It verifies that each extracted NCBI assembly report
contains the requested accession and records CLI version, UTC retrieval time,
commands, archive and extracted-file sizes, source URLs, and SHA-256 values.

The default output is `study/data/raw/`. It is intentionally ignored by Git:
do not commit the large archives or biological sequence files. Commit the
generated compact `study/manifests/datasets.yaml` and
`study/manifests/checksums.sha256` after reviewing them. Preserve the original
archives and extracted package in durable storage and retain the manifest and
checksums alongside that archive.

## Layout

- `data/raw/arabidopsis/`: NCBI package for GCF_000001735.4.
- `data/raw/rice/`: NCBI package for GCF_001433935.1.
- `manifests/datasets.yaml`: retrieval provenance and per-file inventory.
- `manifests/checksums.sha256`: archive and extracted-file SHA-256 checksums.
- `scripts/freeze_ncbi_assemblies.py`: deterministic accession-pinned retrieval.
