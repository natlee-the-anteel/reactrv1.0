# Controlled benchmark execution

This benchmark is a controlled computational scaling study of REACTR on the
frozen Arabidopsis–rice pilot. It measures the same Snakemake workflow with
nested sets of 1, 5, and 20 OrthoDB v11 query families. Every replicate uses
four cores, the same two NCBI assemblies, the same scientific thresholds,
the same source revision, and the same staged genome, annotation, and
proteome inputs.

## Frozen design

| Role | Species | Taxid | NCBI assembly |
|---|---|---:|---|
| Base/reference | *Arabidopsis thaliana* | 3702 | GCF_000001735.4 |
| Target | *Oryza sativa* subsp. *japonica* | 39947 | GCF_001433935.1 |

The family order is deterministic and lexicographic. The 1-family workload
is a subset of the 5-family workload, which is a subset of the 20-family
workload. The subset is drawn from the first 20 qualifying groups in the
frozen OrthoDB v11 pilot; it is not a random or exhaustive sample. The exact
group IDs, OrthoDB provenance, mapping files, and SHA-256 values are recorded
in `benchmarks/reference/manifest.json` and
`study/data/processed/orthodb_provenance.json`.

The variants inherit `study/config/reactr.yaml`; only the query-family
dictionary changes. Configuration generation verifies that the study config,
query FASTA, and frozen reference tables agree before it marks any workload
ready:

~~~bash
python benchmarks/prepare_workloads.py
~~~

Outputs are written to `benchmarks/generated/{small,medium,large}/` and
replace the descriptive `benchmarks/workloads.json` specification with
resolved per-workload configs, IDs, checksums, query residue counts, and
exact command arguments.

## Input staging and timing boundary

The benchmark workflow downloads the durable archive for successful full
study run #20 and verifies its zstd integrity, release asset sizes/digests,
run manifest status, blockers, exact assembly selectors, and completed
Snakemake command. It extracts the exact base/target genome FASTAs, raw
GFF3 annotations, proteomes, and NCBI download-provenance files.

The stage manifest hashes every staged file. Each replicate verifies those
hashes and copies the staged inputs into a fresh work directory before timing.
The same pinned Conda environments and external bioinformatics assets are
installed for every replicate. Cache restores are recorded per job and may
miss; all environment/asset installation is outside the timed interval.
NCBI download and input staging are also excluded.

The measured interval begins immediately before the full Snakemake
execution and ends when that process exits. Snakemake dry-run, input staging,
environment installation, environment export, and report generation are
excluded. The exact config and query FASTA are saved with every replicate.

## Run

After this branch is merged to `main`, open **Actions → Run controlled
Arabidopsis-rice benchmarks → Run workflow**. Set:

- `confirm_benchmarks`: true.
- `study_run_id`: `51241420309` (successful full-study run #20).
- `run_attempt`: `1`.

The workflow runs three replicates per scale (nine real Snakemake executions).
Each matrix job gets its own Ubuntu 24.04 runner, restores or installs the
pinned Conda and external assets, and uses `--cores 4`. Cache-hit state and
host CPU model are recorded. A replicate receives a unique work directory and
cannot reuse intermediate Snakemake products from another replicate.

Do not populate results with expected, estimated, imputed, or synthetic
measurements. Nine measured replicate rows are now recorded in
`benchmarks/benchmark-results.csv`; full raw records and regenerated summaries
are preserved in the durable release linked below.

## Raw measurements

Each replicate artifact retains:

- Structured JSON record (including failures and preflight errors).
- Exact workload manifest, generated config, and query FASTA.
- Checksums for frozen input files and the staged-input manifest.
- Exact repository commit, run command, exit status, and Snakemake job count.
- Stdout/stderr logs and Conda environment exports.
- Runner OS, kernel, CPU model/count, memory, Python, Snakemake, Datasets CLI,
  and BLAST+ version information.
- Cache hit/miss state, wall time, sampled process-tree CPU time, and sampled
  aggregate peak RSS.
- After-run file counts and disk footprints for the workflow output, staged
  data, and complete work directory.

The summary job regenerates raw JSONL/CSV, summary TSV/JSON, and separate SVG
plots from the replicate JSON records. A workload median is shown only when
all three predeclared replicates are present, exited successfully, and
contain that metric. Failed, incomplete, or missing replicates remain
visible; a partial workload is not assigned a median.

## Measurement limitations

Process-tree CPU and peak RSS are sampled every 200 ms. Children that start
and exit between samples may be missed; these are sampled estimates rather
than kernel-level accounting. Disk footprint is a recursive file-size scan
after execution, not a sampled peak disk measurement. Report these limitations
with any figure or manuscript claim.

The source run #20 is used to stage the same downloaded assembly inputs for
all scales. Consequently, the benchmark measures downstream workflow
execution against those staged inputs, not end-to-end NCBI retrieval cost.

## Durable artifacts

The workflow uploads one artifact per replicate and a combined raw/summary
archive as a GitHub Release named `reactr-benchmarks-RUN-ATTEMPT`. The
archive includes generated configs and the stage checksums. The final
summary reports `complete` only when all nine replicates succeeded and all
required measurements were recorded. A failed attempt is still archived for
diagnosis and must not be presented as a completed controlled benchmark.


## Completed controlled run

The completed nine-replicate run is [Actions run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066), executed on benchmark revision `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`. It used the exact staged assembly inputs from full-study run #20 (source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`; stage-manifest SHA-256 `6f5759db11a9dea9714a2f8e119fd3798a2dd799be5c92ddcec2149e1c2dc088`). All nine records have exit status zero and all scheduled Snakemake steps completed.

| Workload | Query sequences | Residues | Snakemake steps per replicate | Median wall time (range), min | Median CPU time (range), h | Median sampled peak RSS (range), GiB | Median workflow output (range), MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small (1 family) | 1 | 417 | 571/571 | 79.0 (67.6–79.1) | 3.506 (2.857–3.616) | 7.7 (7.4–8.6) | 140.3 (140.2–140.3) |
| Medium (5 families) | 5 | 1,486 | 1,226/1,226 | 112.7 (112.0–164.0) | 4.656 (4.649–6.422) | 8.3 (8.2–8.6) | 257.2 (257.1–257.2) |
| Large (20 families) | 20 | 9,179 | 2,454/2,454 | 192.4 (163.6–211.3) | 7.947 (7.092–9.024) | 8.6 (8.4–8.6) | 494.9 (494.8–495.0) |

These values are descriptive medians/ranges for three replicates per workload. All used four logical CPUs and approximately 15.3–15.6 GiB host memory, but the hosted-runner CPU model varied. Conda cache hits were recorded for all runs; an external-assets cache hit was not recorded for the three small jobs but was recorded for medium and large. Asset installation and setup were outside the timed interval. Do not claim hardware-normalized scaling or general performance from this matrix.

The full per-replicate JSON records, logs, environments, generated workload inputs, raw/summary JSON/CSV/TSV and SVG plots are preserved in [release `reactr-benchmarks-51492873066-1`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). The release asset SHA-256 is `fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d`. The compact replicate table is committed in `benchmarks/benchmark-results.csv`.
