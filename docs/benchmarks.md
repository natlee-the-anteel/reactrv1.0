# Controlled benchmark methodology and results

The publication-facing benchmark is the checksum-pinned workflow documented in
[benchmarks/README.md](../benchmarks/README.md), implemented by
`.github/workflows/run-study-benchmarks.yml`. Older local benchmark helpers
remain available for development, but their output is not the source of the
completed publication measurements.

## Frozen study and workload design

| Role | Species | Taxid | NCBI assembly |
| --- | --- | ---: | --- |
| Base/reference | *Arabidopsis thaliana* | 3702 | GCF_000001735.4 |
| Target | *Oryza sativa* subsp. *japonica* | 39947 | GCF_001433935.1 |

Three nested workloads contain 1, 5, and 20 families from the deterministic,
lexicographically selected OrthoDB v11 pilot subset. The corresponding query
FASTAs contain 1, 5, and 20 sequences with 417, 1,486, and 9,179 residues.
Every replicate uses four Snakemake cores, the same frozen assemblies and
staged input manifest, the same scientific parameters, and the same benchmark
source revision. Each replicate receives a fresh work directory.

The biological inputs were staged from successful full-study run #20
([Actions run #51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309),
source commit
`1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`). The controlled benchmark used
repository revision `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` and stage-manifest
SHA-256
`6f5759db11a9dea9714a2f8e119fd3798a2dd799be5c92ddcec2149e1c2dc088`.

## Completed run

[Benchmark run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066)
completed all nine replicates: three per workload, zero failed or incomplete
records, and all scheduled Snakemake steps completed. Medians and observed
ranges are:

| Workload | Snakemake steps | Wall time, min | CPU time, h | Sampled peak RSS, GiB | Workflow output, MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 family | 571/571 | 79.0 (67.6–79.1) | 3.506 (2.857–3.616) | 7.7 (7.4–8.6) | 140.3 (140.2–140.3) |
| 5 families | 1,226/1,226 | 112.7 (112.0–164.0) | 4.656 (4.649–6.422) | 8.3 (8.2–8.6) | 257.2 (257.1–257.2) |
| 20 families | 2,454/2,454 | 192.4 (163.6–211.3) | 7.947 (7.092–9.024) | 8.6 (8.4–8.6) | 494.9 (494.8–495.0) |

Per-replicate measurements are recorded in
`benchmarks/benchmark-results.csv`. The workflow regenerated raw JSONL/CSV,
summary JSON/TSV, and separate SVG plots from the JSON records. The complete
records, logs, environment exports, generated configs, summary outputs, and
figures are preserved in the durable
[benchmark release `reactr-benchmarks-51492873066-1`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1).
Its release asset SHA-256 is
`fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d`.

## Timing and resource definitions

The timed interval begins immediately before the full Snakemake execution and
ends when that process exits. Archive download, input staging, Conda/environment
installation, external-asset setup, Snakemake dry-run, environment export, and
summary generation are excluded. The same stage manifest is verified before
each run. Genome and annotation retrieval cost is therefore not measured.

Wall time is elapsed Snakemake execution time. Process-tree CPU time and
aggregate peak RSS are sampled every 200 ms with psutil; short-lived children
may start and exit between samples. Disk footprints are recursive file-size
scans after execution, not peak transient disk usage. The per-replicate
`disk_bytes` field in `benchmarks/benchmark-results.csv` is the post-run
workflow output directory only; full staged-data and work-directory sizes are
retained in the raw JSON records.

The runners used four logical CPUs and approximately 15.3–15.6 GiB host memory,
but their reported CPU models varied across replicates. Conda cache hits were
recorded for all nine runs. External-assets cache hits were not recorded for
the three small-workload jobs, while all medium and large jobs recorded hits.
Asset installation occurred before timing. These differences, together with
the small replicate count, mean the reported medians and ranges are descriptive
observations from this run. They do not support a hardware-normalized scaling
law, a general speedup claim, or performance guarantees for other host types,
species, or databases.

## Reproduction

The nine-replicate run can be repeated from **Actions → Run controlled
Arabidopsis-rice benchmarks → Run workflow** on the intended source revision.
Set `confirm_benchmarks=true`, `study_run_id=51241420309`, and
`run_attempt=1`. The workflow verifies the archived source run and its inputs,
creates the nested workload configs, and executes three replicates for each
workload with four cores. Do not modify the workload families, assembly roles,
parameter configuration, or core allocation when attempting an exact
reproduction.

Failed and incomplete replicates must remain visible in the archived records;
do not replace them with estimated or imputed values. A workload median is
reported only when all three predeclared replicates completed successfully and
contain the metric. For further methodology, cache and environment details, and
the archive inventory, see [the controlled benchmark README](../benchmarks/README.md).
