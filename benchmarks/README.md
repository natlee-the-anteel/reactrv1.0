# Controlled benchmark execution and evidence

This benchmark measures the same Snakemake workflow with nested sets of 1, 5 and 20 OrthoDB v11 query families. The matrix completed in workflow run [#51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066), after merging the artifact-path fix (PR #120) and pinned MCScanX vector-bounds fix (PR #121). All nine four-core replicates completed successfully.

## Results and archived evidence

The durable archive is [reactr-benchmarks-51492873066-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). It contains per-replicate JSON records, logs, exact workload/config/query files, checksums, stage manifest and environment exports, plus the workflow-generated raw CSV/JSONL, summary TSV/JSON and six SVG plots. The compact committed summary and per-record checksum manifest are in [`study/results/benchmarks/run-51492873066/`](../study/results/benchmarks/run-51492873066/README.md).

| Workload | Families | Query residues | Replicates | Median wall time (min) | Median CPU (h) | Median sampled RSS (GiB) | Median output footprint (GB) | Steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small | 1 | 417 | 3/3 | 79.0 | 3.51 | 7.66 | 0.147 | 571 |
| Medium | 5 | 1,486 | 3/3 | 112.7 | 4.66 | 8.33 | 0.270 | 1,226 |
| Large | 20 | 9,179 | 3/3 | 192.4 | 7.95 | 8.59 | 0.519 | 2,454 |

## Method and caveats

Base/reference is *Arabidopsis thaliana* GCF_000001735.4; target is *Oryza sativa* subsp. *japonica* GCF_001433935.1. All replicates use source commit `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`, staged study inputs from run #20, four Snakemake cores and a fresh work directory. The timed interval is full Snakemake execution only; archive download, input staging, setup/cache restoration and dry-run are excluded.

Conda cache was hit in all nine replicates. External-asset cache was missed in all three small replicates (concurrent cache-population race) and hit in all medium/large replicates. Asset installation happened before the timed interval. Although all jobs use the `ubuntu-24.04` label and four logical CPUs, actual CPU models varied among AMD EPYC and Intel Xeon variants; results are descriptive, not a hardware-controlled scaling experiment.

CPU and RSS use 200-ms process-tree sampling and can miss transient children. Disk is a post-run recursive scan; whole-work-directory totals include approximately 7.411 GB of staged inputs. Workloads are a lexicographically selected pilot subset, not a random or exhaustive sample. Do not claim linear/portable scaling or biological validation from these measurements.

## Reproduction

Download and extract the combined release archive, then run:

```bash
python benchmarks/summarize_benchmarks.py \
  --records-dir /path/to/extracted/benchmark-raw \
  --output-dir /tmp/reactr-benchmark-summary
```

The summarizer uses only raw replicate JSON records and withholds medians unless all three predeclared replicates succeed.
