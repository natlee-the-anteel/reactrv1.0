#!/usr/bin/env bash
# Install the lightweight REACTR workflow controller. Does not modify shell rc files.
set -euo pipefail
REACTR_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_NAME="${REACTR_ENV_NAME:-reactr}"
CONDA_EXE="${CONDA_EXE:-conda}"

if ! command -v "$CONDA_EXE" >/dev/null 2>&1; then
    echo "Conda/Mamba was not found. Install Miniforge first: https://github.com/conda-forge/miniforge"
    exit 1
fi

if ! "$CONDA_EXE" env list | awk '{print $1}' | grep -Fxq "$ENV_NAME"; then
    "$CONDA_EXE" env create --file "$REACTR_DIR/environment.yaml" --name "$ENV_NAME"
else
    "$CONDA_EXE" env update --file "$REACTR_DIR/environment.yaml" --name "$ENV_NAME" --prune
fi

cat <<EOF

REACTR controller environment is ready: $ENV_NAME

Activate it in the current shell:
  conda activate $ENV_NAME

Run a workflow with per-rule Conda environments:
  snakemake --use-conda --conda-frontend mamba --cores 8

Rule environment specifications live in workflow/envs/. Large reference
databases and optional/licensed software are not downloaded by this installer.
It never edits .bashrc, .zshrc, or other shell startup files.

See docs/installation.md for local and HPC/container guidance.
EOF
