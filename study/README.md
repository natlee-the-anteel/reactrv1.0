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

## Controlled performance benchmark

The nine-replicate benchmark of this frozen case study is complete. The benchmark uses the same base/reference and target assembly accessions listed above, nested OrthoDB v11 workloads of 1, 5 and 20 query families, three fresh replicates per workload, and four Snakemake cores. Staged input files are copied from full-study run #20 and verified before each timed execution.

- Workflow run: [#51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066).
- Durable raw/summary release: [reactr-benchmarks-51492873066-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1).
- Compact summary, evidence manifest and plots: [`study/results/benchmarks/run-51492873066/`](results/benchmarks/run-51492873066/README.md).
- Source commit: `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`; staged source study commit: `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`.

All nine replicates completed successfully and every scheduled Snakemake step completed. Median wall times were 79.0, 112.7 and 192.4 minutes for the 1-, 5- and 20-family workloads. These are descriptive measurements, not a hardware-controlled scaling comparison: the actual CPU models varied across GitHub-hosted runners. Conda cache was hit in all jobs; external-asset cache was missed for all three small jobs and hit for the medium and large jobs. Setup/cache restoration is outside the timed interval. CPU/RSS are sampled every 200 ms and disk use is measured after completion; the whole work-directory size includes staged inputs. See the benchmark README for detailed medians, ranges and interpretation limits.

To regenerate the summary from the raw replicate records, download and extract the durable release archive, then run the checked-in summarizer:

```bash
python benchmarks/summarize_benchmarks.py \
  --records-dir /path/to/extracted/benchmark-raw \
  --output-dir /tmp/reactr-benchmark-summary
```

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
