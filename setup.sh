#!/usr/bin/env bash
# Backward-compatible entry point; implementation lives under scripts/.
set -euo pipefail
REACTR_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "$REACTR_DIR/scripts/setup.sh" "$@"
