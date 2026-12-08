#!/usr/bin/env bash
# Localhost mode: run the whole KacsRNA-seq pipeline with the LOCAL executor, with Snakemake and
# all tools inside the Apptainer image. This also works inside a single Slurm allocation
# (sbatch-wrapped, see below), where it still uses the local executor.
#
#   ./run_csrna.localhost.sh [config.yaml] [extra snakemake args...]
#
# For per-rule Slurm fan-out (one sbatch job per rule), use run_csrna.slurm.sh instead.
#
# Single Slurm node (still local executor, everything in one allocation):
#   sbatch --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=128G --time=24:00:00 \
#          --job-name=smk --output=smk-%j.log \
#          --wrap="bash run_csrna.localhost.sh /abs/path/config.yaml"
#   (sbatch sets SLURM_CPUS_PER_TASK, which -j picks up automatically.)
#
# --cleanenv plus a disposable --home mapping stops host conda envs from leaking in and gives
# tools a writable cache/config location. Only the directories below are visible in the
# container, so every input/output path must sit under one of them:
#   - this pipeline directory
#   - the directory of the config file
#   - the reference bundle (the directory of `resources_fn`, or $CSRNA_REF_DIR)
#   - anything listed in $CSRNA_BIND (FASTQ dirs, outdir, tmpdir, ...)
#
# Env knobs:
#   CSRNA_SIF       path to the .sif (default: newest containers/*.sif)
#   CSRNA_SNAKEFILE entry point (default: csrna_pipeline_v5.smk)
#   CSRNA_REF_DIR   reference dir to bind (default: directory of resources_fn in the config)
#   CSRNA_BIND      extra host dirs to bind, space-separated
#   JOBS            snakemake -j (default: $SLURM_CPUS_PER_TASK, else 16)
set -euo pipefail

PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
SNAKEFILE="${CSRNA_SNAKEFILE:-csrna_pipeline_v5.smk}"
[[ -f "$PIPE_DIR/$SNAKEFILE" ]] || {
    echo "[run] Snakefile not found: $PIPE_DIR/$SNAKEFILE" >&2
    exit 1
}
CONFIG="${1:-config.yaml}"
[[ $# -ge 1 ]] && shift || true
[[ -f "$CONFIG" ]] || { echo "[run] config not found: $CONFIG" >&2; exit 1; }
CONFIG="$(readlink -f "$CONFIG")"

command -v apptainer >/dev/null 2>&1 || {
    echo "[run] apptainer is not on PATH; install it or load its module first" >&2
    exit 1
}

# -j: explicit JOBS wins; else the sbatch allocation's cpus; else 16.
JOBS="${JOBS:-${SLURM_CPUS_PER_TASK:-16}}"

# --- locate the image -------------------------------------------------------
if [[ -n "${CSRNA_SIF:-}" ]]; then
    SIF="$CSRNA_SIF"
else
    SIF="$(ls -t "$PIPE_DIR"/containers/*.sif 2>/dev/null | head -1 || true)"
fi
[[ -n "$SIF" && -f "$SIF" ]] || { echo "[run] no SIF found; put it in containers/ or set CSRNA_SIF" >&2; exit 1; }
SIF="$(readlink -f "$SIF")"
echo "[run] hashing $SIF"
SIF_SHA256="$(sha256sum "$SIF" | cut -d' ' -f1)"

# --- reference bundle -------------------------------------------------------
# Relative paths in the config resolve against the pipeline dir (--pwd below).
if [[ -n "${CSRNA_REF_DIR:-}" ]]; then
    REF_DIR="$CSRNA_REF_DIR"
else
    RESOURCES_FN="$(sed -n 's/^resources_fn:[[:space:]]*//p' "$CONFIG" | tail -1 \
        | sed -e 's/[[:space:]]#.*$//' -e 's/[[:space:]]*$//' -e "s/^[\"']//" -e "s/[\"']$//")"
    [[ -n "$RESOURCES_FN" ]] || {
        echo "[run] config has no resources_fn; set it to <reference bundle>/resources.yaml" >&2
        exit 1
    }
    RESOURCES_FN="${RESOURCES_FN/#\~/$HOME}"
    [[ "$RESOURCES_FN" == /* ]] || RESOURCES_FN="$PIPE_DIR/$RESOURCES_FN"
    REF_DIR="$(dirname "$RESOURCES_FN")"
    # A symlinked resources.yaml resolves its relative paths against the target.
    REF_DIR_REAL="$(dirname "$(readlink -f "$RESOURCES_FN")")"
fi
[[ -d "$REF_DIR" ]] || { echo "[run] reference dir not found: $REF_DIR" >&2; exit 1; }
REF_DIR="$(cd "$REF_DIR" && pwd)"
REF_DIR_REAL="${REF_DIR_REAL:-$REF_DIR}"

# --- assemble bind mounts ---------------------------------------------------
BIND_DIRS=("$PIPE_DIR" "$(dirname "$CONFIG")" "$REF_DIR" "$REF_DIR_REAL")
for d in ${CSRNA_BIND:-}; do BIND_DIRS+=("$d"); done

# Give tools that cache under ~ a writable throwaway home without exposing the
# host home directory.
RUN_HOME="$(mktemp -d)"
trap 'rm -rf "$RUN_HOME"' EXIT
mkdir -p "$RUN_HOME/.cache" "$RUN_HOME/.config/matplotlib"

BIND_ARGS=()
declare -A SEEN=()
for d in "${BIND_DIRS[@]}"; do
    [[ -n "${SEEN[$d]:-}" ]] && continue
    SEEN[$d]=1
    BIND_ARGS+=(--bind "$d:$d")
done

echo "[run] start=$(date '+%F %T %Z') host=$(hostname) cwd=$(pwd)"
echo "[run] pipeline=$PIPE_DIR version=$(cat "$PIPE_DIR/VERSION") snakefile=$SNAKEFILE"
echo "[run] config=$CONFIG jobs=$JOBS"
echo "[run] sif=$SIF sha256=$SIF_SHA256"
echo "[run] binds: ${BIND_DIRS[*]}"

# Apptainer also mounts the host cwd; launch from the (already bound) pipeline
# dir so the caller's directory is not visible inside the container.
cd "$PIPE_DIR"
apptainer exec --cleanenv --home "$RUN_HOME:$HOME" \
    "${BIND_ARGS[@]}" \
    --env XDG_CACHE_HOME="$HOME/.cache" \
    --env MPLCONFIGDIR="$HOME/.config/matplotlib" \
    --env CSRNA_PIPELINE_CONTAINER=1 \
    --env CSRNA_SIF="$SIF" \
    --env CSRNA_SIF_SHA256="$SIF_SHA256" \
    --pwd "$PIPE_DIR" \
    "$SIF" \
    snakemake -s "$SNAKEFILE" --configfile "$CONFIG" -j "$JOBS" \
        --rerun-incomplete --keep-going --printshellcmds "$@"
