# Installation

## Local setup

Install Miniforge (or another Conda-compatible distribution), clone the
repository, and create the lightweight controller environment:

```bash
bash setup.sh
conda activate reactr
snakemake --use-conda --conda-frontend mamba --cores 8
```

The controller environment is defined by `environment.yaml`. Re-running
`setup.sh` updates that named environment and is safe to repeat. Set
`REACTR_ENV_NAME` to choose another environment name.

## Rule environments

Pinned environment specifications are maintained in `workflow/envs/` and
are intended to be assigned to rules with Snakemake `conda:` directives.
Snakemake creates and caches these environments when the relevant rules
declare their specification and execution uses `--use-conda`. Keep the
controller environment small and dependencies scoped to the rules that need
them.

The current specifications cover sequence analysis, annotation, phylogeny,
and CRISPR. When adding or moving rules, add the corresponding `conda:`
directive and validate a clean environment before removing dependencies from
the existing workflow.

## External assets and optional tools

Large reference data and upstream binaries are deliberately not downloaded
by the controller installer. Store assets under the configured data/preset
locations and record the upstream release, HTTPS source, and SHA-256 digest
in the asset manifest before automating downloads.

MCScanX is pinned to commit
`80282092163088f1315e5bc9d45707771f30287d`; FlashFry uses release `1.15`.
Pfam-A must be pinned to a specific release and verified against its published
checksum. Do not use the mutable `current_release` URL for reproducible runs.

DeepLoc2 and other license-restricted tools remain optional and must be
installed separately under their applicable license terms.

## HPC and containers

On HPC, use the site's supported Conda/Mamba module or a user-owned Miniforge
installation. Put the Snakemake environment cache on writable high-capacity
storage:

```bash
export CONDA_ENVS_PATH="$SCRATCH/reactr-conda/envs"
export SNAKEMAKE_CONDA_PREFIX="$SCRATCH/reactr-conda/snakemake"
snakemake --use-conda --conda-frontend mamba --cores 8
```

For containers, build a site-approved image with the controller environment
and mount the project, reference databases, and writable output directories.
Do not bake licensed software or user-specific paths into a public image.

## Shell configuration

The installer intentionally does not modify shell startup files. Activate
explicitly with `conda activate reactr`, or add a project-local wrapper to
your own shell configuration if desired.
