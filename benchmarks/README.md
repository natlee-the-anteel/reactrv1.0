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
The same Conda environments and external bioinformatics assets are restored
from the same cache keys. NCBI download and input staging are not part of the
timed interval.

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
Each matrix job gets its own Ubuntu 24.04 runner, restores the pinned Conda
and external asset caches, and uses `--cores 4`. A replicate receives a
unique work directory and cannot reuse intermediate Snakemake products from
another replicate.

Do not populate results with expected, estimated, imputed, or synthetic
measurements. The existing `benchmarks/benchmark-results.csv` remains
header-only until measured replicate outputs are available.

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
