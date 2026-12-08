#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
export CSRNA_SNAKEFILE="${CSRNA_SNAKEFILE:-totalRNA_pipeline_v5.smk}"
exec "$SCRIPT_DIR/run_csrna.localhost.sh" "$@"
