# Arabidopsis–rice case study data

This directory contains the accession-pinned biological inputs and compact
provenance records for the REACTR publication-readiness study.

## Fixed NCBI references

| Role | Species | Taxonomy ID | RefSeq accession |
|---|---|---:|---|
| Base/reference | *Arabidopsis thaliana* | 3702 | **GCF_000001735.4 (TAIR10.1)** |
| Target | *Oryza sativa* subsp. *japonica* | 39947 | **GCF_001433935.1 (IRGSP-1.0)** |

Do not resolve species names to newer assemblies or substitute accession
versions.

## Freeze the NCBI inputs

Install NCBI Datasets CLI v2, `unzip`, and PyYAML. NCBI's official CLI
installation instructions are at
https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-start/.

From the repository root:

```bash
python -m pip install PyYAML
curl --fail --location \
  https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets \
  --output datasets
chmod +x datasets
./datasets version
python study/scripts/freeze_ncbi_assemblies.py --datasets ./datasets
```

The freezer retrieves genome FASTA, GFF3, RNA FASTA, CDS FASTA, and protein
FASTA for both exact accessions. It verifies the assembly report's exact
accession, taxonomy ID, and assembly name; requires all five non-empty data
file types; verifies the NCBI package MD5 inventory when supplied; and records
byte sizes and SHA-256 values for the archive and every extracted file.

The workflow `.github/workflows/freeze-study-ncbi.yml` performs this retrieval
for the `study/issue-84-*` pull-request branch and commits only compact
manifests. Large ZIP archives and extracted sequence/annotation files remain
outside Git. The versioned NCBI assembly pages and FTP directories are recorded
in the manifest. GitHub Actions artifacts are only a temporary inspection
convenience, not the durable archive.

## Layout

- `data/raw/arabidopsis/`: NCBI package for GCF_000001735.4 (ignored by Git).
- `data/raw/rice/`: NCBI package for GCF_001433935.1 (ignored by Git).
- `manifests/datasets.yaml`: retrieval metadata, assembly identity, file
  inventory, source URLs, byte sizes and SHA-256 values.
- `manifests/checksums.sha256`: SHA-256 checksums for original archives and
  extracted package files.
- `scripts/freeze_ncbi_assemblies.py`: accession-pinned retrieval/validation.

## Reverification

After re-downloading the exact packages, run from the repository root:

```bash
sha256sum -c study/manifests/checksums.sha256
```

If NCBI changes package metadata or a checksum differs, do not update the
manifest silently. Determine whether the biological payload or only package
metadata changed and document the discrepancy.


## Controlled performance benchmark

The nested 1-, 5-, and 20-family Arabidopsis–rice workloads were each run three times with four Snakemake cores on the frozen inputs described above. All nine replicates completed successfully. The records, exact runner/software/cache metadata, logs, environment snapshots, regenerated summary tables and plots are in [benchmark run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066) and the [durable benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). The run used benchmark revision `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`; the source inputs were staged from full-study run #20.

Median Snakemake wall times were 79.0, 112.7, and 192.4 minutes for 1, 5, and 20 query families (three replicates per scale). These are descriptive measurements only: hosted-runner CPU models varied, external-assets cache-hit status differed for the small workload, and setup was excluded from the timed interval. See [the benchmark protocol and complete summary](../benchmarks/README.md) for medians, ranges, disk/resource measurements, cache details, sampling limitations and archive checksum. Do not interpret the observations as hardware-normalized scaling or general performance guarantees.
