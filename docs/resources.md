# Resource requirements and execution profiles

REACTR declares Snakemake threads and scheduler-facing resources for its
expensive external-tool rules. `threads` is passed to BLASTP, DIAMOND,
HMMER, MUSCLE, IQ-TREE, and GMAP where the invoked tool supports a worker
option. MCScanX and `gmap_build` are treated as single-threaded because
the workflow does not invoke a supported parallel mode for those commands.
Index-building rules that are not explicitly parallelized likewise request
one thread.

## Resource configuration

The top-level `resources` mapping in `config.yaml` contains
`mem_mb`, `runtime` (minutes), and `disk_mb` request values
for expensive rule groups. They are starting allocations, not empirical
benchmarks or promises of maximum consumption. Measure representative jobs
with the target datasets and scheduler accounting, then tune the values for
your site and workload. The default disk request is a per-job request, not a
prediction of total output size.

FlashFry uses `flashfry_heap_mb` for Java `-Xmx`. Validation
requires this heap to be strictly smaller than
`resources.flashfry_mem_mb`, leaving headroom for JVM native memory and
other process overhead. Increase both settings together when measured runs
require more memory.

Snakemake may cap a rule's effective thread count to the available global
cores. Avoid running several memory-intensive jobs concurrently on a small
node; set the local core/job limits accordingly.

## Local profile

The repository includes `profiles/local/config.yaml`. From the repository
root:

```bash
snakemake --profile profiles/local --use-conda --conda-frontend mamba
```

The profile limits the workflow to eight cores and bounds local concurrency.
Adjust these values to the workstation rather than increasing jobs blindly.

## Slurm profile

The `profiles/slurm/config.yaml` file is a site-neutral template using
Snakemake's Slurm executor plugin. Install a Snakemake version compatible with
the profile and the executor plugin before use:

```bash
conda install -c conda-forge -c bioconda snakemake-executor-plugin-slurm
snakemake --profile profiles/slurm --use-conda --conda-frontend mamba
```bash

Set account, partition, QoS, scratch paths, and site-specific submission
options in a local copy of the profile as required by your cluster. The
template intentionally does not guess those values. Validate it on the
cluster with a small dry-run and one representative job before production
submission; executor-plugin availability and cluster policy are site-specific.

## Manual overrides

Resource values can be overridden in `config.yaml` or through
Snakemake command-line resource options. Example:

```bash
snakemake --profile profiles/local --set-threads diamond_self_blastp=4 \
  --resources mem_mb=16000 disk_mb=50000
```bash

Use `--dry-run` first to inspect the planned DAG and requested resources.
For reproducible capacity planning, record scheduler-reported peak memory,
runtime, disk use, and CPU utilization; do not treat the example defaults as
measured requirements.
