# Installation

## Local setup

The supported local installer bootstraps Miniforge when Conda is not already
available, creates the named `reactr` environment, downloads the pinned
workflow assets, verifies the Pfam release archive against the checksum
published by Pfam, and checks the required imports and executables.

```bash
git clone https://github.com/natlee-the-anteel/reactrv1.0.git
cd reactrv1.0
bash setup.sh
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate reactr
snakemake --use-conda --conda-frontend mamba --cores 8
```

If Conda is already installed outside `$HOME/miniforge3`, activate its shell
hook instead. Set `REACTR_ENV_NAME` to use another environment name.
Set `REACTR_INSTALL_ASSETS=0` only when the required assets are already
available in the repository's expected paths.

The controller imports Biopython and pandas while Snakemake parses the
workflow. Tool dependencies are isolated into the pinned rule-group
specifications under `workflow/envs/`, and the relevant rules declare their
matching `conda:` directive. Setup creates the controller environment and
then runs Snakemake's `--conda-create-envs-only` mode to solve and cache all
rule environments without executing analysis rules. Run workflows with
`--use-conda` so each rule executes in its declared environment.

## External assets

The installer pins:
- FlashFry release 1.15 (immutable GitHub release URL).
- MCScanX source commit `80282092163088f1315e5bc9d45707771f30287d`.
- Pfam release 39.0, downloaded over HTTPS and verified against the release's
  published `md5_checksums` manifest before decompression.

FlashFry and MCScanX upstream sources do not provide a checksum manifest in
the pinned release/archive endpoint used here; their versions are pinned and
retrieved over HTTPS. Pfam's published MD5 is checked because that is the
checksum format supplied by its release manifest. DeepLoc2 remains optional
and is not installed because it is license-restricted.

## HPC and containers

On HPC, use the site's supported Conda/Mamba module or a user-owned Miniforge
installation. Point Conda and Snakemake caches at writable high-capacity
storage:

```bash
export CONDA_ENVS_PATH="$SCRATCH/reactr-conda/envs"
export SNAKEMAKE_CONDA_PREFIX="$SCRATCH/reactr-conda/snakemake"
bash setup.sh
conda activate reactr
snakemake --use-conda --conda-frontend mamba --cores 8
```

For containers, build a site-approved image with the validated runtime and
mount the project, reference databases, and writable output directories. Do
not bake licensed software or user-specific paths into a public image.

## Shell configuration

The installer does not modify `.bashrc`, `.zshrc`, or other shell startup
files. Activate explicitly in each shell session.
