#!/usr/bin/env bash
# Reproducible REACTR setup. Never edits user shell startup files.
set -euo pipefail

REACTR_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_NAME="${REACTR_ENV_NAME:-reactr}"
MINIFORGE_PREFIX="${MINIFORGE_PREFIX:-$HOME/miniforge3}"
CONDA_EXE="${CONDA_EXE:-}"

log() { printf '[REACTR] %s\n' "$*"; }
fail() { printf '[REACTR] ERROR: %s\n' "$*" >&2; exit 1; }

if [[ -z "$CONDA_EXE" ]]; then
    if command -v conda >/dev/null 2>&1; then
        CONDA_EXE="$(command -v conda)"
    elif [[ -x "$MINIFORGE_PREFIX/bin/conda" ]]; then
        CONDA_EXE="$MINIFORGE_PREFIX/bin/conda"
    else
        OS="$(uname -s)"
        ARCH="$(uname -m)"
        case "$OS:$ARCH" in
            Linux:x86_64) MINIFORGE_FILE="Miniforge3-Linux-x86_64.sh" ;;
            Linux:aarch64|Linux:arm64) MINIFORGE_FILE="Miniforge3-Linux-aarch64.sh" ;;
            Darwin:arm64) MINIFORGE_FILE="Miniforge3-MacOSX-arm64.sh" ;;
            Darwin:x86_64) MINIFORGE_FILE="Miniforge3-MacOSX-x86_64.sh" ;;
            *) fail "Unsupported platform $OS/$ARCH. Install Miniforge manually and rerun." ;;
        esac
        command -v curl >/dev/null 2>&1 || fail "curl is required to install Miniforge."
        INSTALL_DIR="$(mktemp -d "${TMPDIR:-/tmp}/miniforge.XXXXXX")"
        INSTALLER="$INSTALL_DIR/Miniforge3-installer.sh"
        trap 'rm -rf "$INSTALL_DIR"' EXIT
        log "Installing Miniforge into $MINIFORGE_PREFIX"
        curl --fail --location --retry 3 --retry-delay 2 \
            "https://github.com/conda-forge/miniforge/releases/latest/download/$MINIFORGE_FILE" \
            --output "$INSTALLER"
        # The CI package cache may create this prefix directory before Miniforge is installed.
        # -u allows the installer to populate that existing cache-only directory.
        bash "$INSTALLER" -b -u -p "$MINIFORGE_PREFIX"
        CONDA_EXE="$MINIFORGE_PREFIX/bin/conda"
        trap - EXIT
        rm -rf "$INSTALL_DIR"
    fi
fi

[[ -x "$CONDA_EXE" ]] || command -v "$CONDA_EXE" >/dev/null 2>&1 || fail "Conda executable not found: $CONDA_EXE"
CONTROLLER_ENV="$REACTR_DIR/workflow/envs/controller.yaml"
[[ -s "$CONTROLLER_ENV" ]] || fail "Controller environment file not found: $CONTROLLER_ENV"
log "Creating/updating environment '$ENV_NAME' from workflow/envs/controller.yaml"
if "$CONDA_EXE" env list | awk 'NF && $1 !~ /^#/ {print $1}' | grep -Fxq "$ENV_NAME"; then
    "$CONDA_EXE" env update --file "$CONTROLLER_ENV" --name "$ENV_NAME" --prune
else
    "$CONDA_EXE" env create --file "$CONTROLLER_ENV" --name "$ENV_NAME"
fi

# External assets are opt-out because Pfam is large and HPC users may provide
# shared read-only databases. The main workflow requires these assets.
if [[ "${REACTR_INSTALL_ASSETS:-1}" == "1" ]]; then
    command -v curl >/dev/null 2>&1 || fail "curl is required to install external assets."
    command -v unzip >/dev/null 2>&1 || fail "unzip is required to build MCScanX."
    PRESET="$REACTR_DIR/preset"
    mkdir -p "$PRESET"

    # FlashFry 1.15 is pinned to its immutable GitHub release URL.
    FLASHFRY="$PRESET/FlashFry.jar"
    if [[ ! -s "$FLASHFRY" ]]; then
        TMP_JAR="$FLASHFRY.tmp"
        log "Downloading FlashFry 1.15"
        curl --fail --location --retry 3 \
            "https://github.com/mckennalab/FlashFry/releases/download/1.15/FlashFry-assembly-1.15.jar" \
            --output "$TMP_JAR"
        [[ -s "$TMP_JAR" ]] || fail "FlashFry download was empty."
        mv "$TMP_JAR" "$FLASHFRY"
    fi

    # MCScanX source is pinned to a full commit SHA, not a moving branch/tag.
    # REACTR applies a local bounds fix to dagchainer.cc because upstream v1.0.0
    # iterates to the pre-compaction vector length after print_chains() shrinks it.
    MC_COMMIT="80282092163088f1315e5bc9d45707771f30287d"
    MC_PATCH_ID="dag-score-vector-bounds-v1"
    MC_BUILD_ID="$MC_COMMIT:$MC_PATCH_ID"
    MC_BUILD_MARKER="$PRESET/MCScanX.buildinfo"
    if [[ ! -x "$PRESET/MCScanX" || ! -x "$PRESET/duplicate_gene_classifier" || \
          ! -s "$MC_BUILD_MARKER" || "$(cat "$MC_BUILD_MARKER" 2>/dev/null || true)" != "$MC_BUILD_ID" ]]; then
        TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/mcscanx.XXXXXX")"
        trap 'rm -rf "$TMP_DIR"' EXIT
        log "Building MCScanX at $MC_COMMIT with REACTR patch $MC_PATCH_ID"
        curl --fail --location --retry 3 \
            "https://github.com/wyp1125/MCScanX/archive/$MC_COMMIT.zip" \
            --output "$TMP_DIR/mcscanx.zip"
        unzip -q "$TMP_DIR/mcscanx.zip" -d "$TMP_DIR"
        SRC="$TMP_DIR/MCScanX-$MC_COMMIT"
        [[ -d "$SRC" ]] || fail "MCScanX source archive did not contain the expected directory."
        "$CONDA_EXE" run --name "$ENV_NAME" python "$REACTR_DIR/bin/patch_mcscanx.py" "$SRC/dagchainer.cc"
        (cd "$SRC" && make)
        install -m 0755 "$SRC/MCScanX" "$PRESET/MCScanX"
        install -m 0755 "$SRC/duplicate_gene_classifier" "$PRESET/duplicate_gene_classifier"
        printf '%s\\n' "$MC_BUILD_ID" > "$MC_BUILD_MARKER.tmp"
        mv "$MC_BUILD_MARKER.tmp" "$MC_BUILD_MARKER"
        rm -rf "$TMP_DIR"
        trap - EXIT
    fi

    # Pfam release 39.0 is immutable. Verify the archive against the
    # release's published checksum manifest before decompressing it.
    PFAM_DIR="$PRESET/pfam"
    PFAM_HMM="$PFAM_DIR/Pfam-A.hmm"
    PFAM_VERSION="39.0"
    PFAM_BASE="https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam$PFAM_VERSION"
    mkdir -p "$PFAM_DIR"
    if [[ ! -s "$PFAM_HMM" ]]; then
        TMP_GZ="$PFAM_DIR/Pfam-A.hmm.gz.tmp"
        TMP_SUM="$PFAM_DIR/md5_checksums.tmp"
        log "Downloading Pfam $PFAM_VERSION (large file)"
        PFAM_MIRROR_BASE="https://www.ftp.funet.fi/pub/mirrors/ftp.sanger.ac.uk/pub/databases/Pfam/releases/Pfam$PFAM_VERSION"
        download_pfam_file() {
            local filename="$1"
            local destination="$2"
            local resumable="${3:-0}"
            local curl_args=(
                --fail --location
                --retry 5 --retry-all-errors --retry-delay 10
                --connect-timeout 30
            )
            # Resume interrupted transfers only against the same origin. A
            # partial from EBI must never be appended to bytes from the mirror.
            if [[ "$resumable" == "1" ]]; then
                curl_args+=(--continue-at -)
            fi
            if curl "${curl_args[@]}" "$PFAM_BASE/$filename" --output "$destination"; then
                return 0
            fi
            log "EBI download unavailable; retrying Pfam $PFAM_VERSION from the FUNET mirror"
            rm -f "$destination"
            if curl "${curl_args[@]}" "$PFAM_MIRROR_BASE/$filename" --output "$destination"; then
                return 0
            fi
            # Do not leave a mirror-specific partial behind: a later installer
            # invocation starts cleanly from EBI rather than resuming cross-host.
            rm -f "$destination"
            return 1
        }
        download_pfam_file "md5_checksums" "$TMP_SUM"
        download_pfam_file "Pfam-A.hmm.gz" "$TMP_GZ" "1"
        EXPECTED="$(awk '$2 == "Pfam-A.hmm.gz" || $2 == "*Pfam-A.hmm.gz" {print $1; exit}' "$TMP_SUM")"
        [[ -n "$EXPECTED" ]] || fail "Pfam checksum manifest has no Pfam-A.hmm.gz entry."
        if command -v md5sum >/dev/null 2>&1; then
            ACTUAL="$(md5sum "$TMP_GZ" | awk '{print $1}')"
        else
            ACTUAL="$(md5 -q "$TMP_GZ")"
        fi
        [[ "$ACTUAL" == "$EXPECTED" ]] || fail "Pfam archive checksum mismatch (expected $EXPECTED, got $ACTUAL)."
        gzip -t "$TMP_GZ"
        gzip -dc "$TMP_GZ" > "$PFAM_HMM.tmp"
        mv "$PFAM_HMM.tmp" "$PFAM_HMM"
        rm -f "$TMP_GZ" "$TMP_SUM"
    fi
    PFAM_INDEXES=("$PFAM_HMM.h3f" "$PFAM_HMM.h3i" "$PFAM_HMM.h3m" "$PFAM_HMM.h3p")
    PFAM_NEEDS_INDEX=0
    for index in "${PFAM_INDEXES[@]}"; do
        if [[ ! -s "$index" || "$PFAM_HMM" -nt "$index" ]]; then
            PFAM_NEEDS_INDEX=1
            break
        fi
    done
    if [[ "$PFAM_NEEDS_INDEX" == "1" ]]; then
        log "Indexing Pfam $PFAM_VERSION"
        "$CONDA_EXE" run --name "$ENV_NAME" hmmpress -f "$PFAM_HMM"
    else
        log "Pfam $PFAM_VERSION indexes are current; skipping hmmpress"
    fi
fi

# Validate parser-time imports and executable availability inside the named env.
log "Validating controller imports and core executables"
"$CONDA_EXE" run --name "$ENV_NAME" python -c \
    "import Bio, pandas, gffutils, matplotlib, pygenomeviz, snakemake; from BCBio import GFF; from dna_features_viewer import GraphicFeature; print('Python runtime imports: OK')"
"$CONDA_EXE" run --name "$ENV_NAME" snakemake --version
for tool in blastp makeblastdb hmmscan hmmpress iqtree primer3_core primersearch muscle pal2nal.pl datasets; do
    "$CONDA_EXE" run --name "$ENV_NAME" bash -c "command -v '$tool' >/dev/null" \
        || fail "Run-rule executable '$tool' is missing from controller environment '$ENV_NAME'."
done
(cd "$REACTR_DIR" && "$CONDA_EXE" run --name "$ENV_NAME" snakemake --list >/dev/null)
# Resolve and create every declared rule environment without executing pipeline rules.
log "Creating and validating all Snakemake rule environments"
(cd "$REACTR_DIR" && "$CONDA_EXE" run --name "$ENV_NAME" snakemake \
    --use-conda --conda-frontend mamba --conda-create-envs-only --cores 1)
[[ "${REACTR_INSTALL_ASSETS:-1}" != "1" ]] || {
    [[ -x "$PRESET/MCScanX" && -x "$PRESET/duplicate_gene_classifier" && -s "$PRESET/FlashFry.jar" && -s "$PRESET/pfam/Pfam-A.hmm" ]] \
        || fail "One or more required external assets are missing."
}

cat <<EOF

REACTR installation validated: $ENV_NAME

Activate in your shell:
  source "$("$CONDA_EXE" info --base)/etc/profile.d/conda.sh"
  conda activate $ENV_NAME

Run from the repository root:
  snakemake --use-conda --conda-frontend mamba --cores 8

Snakemake rules use pinned per-rule environments under workflow/envs/.
Python imports and subprocess tools used by Snakemake run: rules remain in the
controller environment. Shell-only tools are isolated in per-rule environments
that Snakemake creates and caches with --use-conda.
The installer never modifies .bashrc, .zshrc, or other shell startup files.
EOF
