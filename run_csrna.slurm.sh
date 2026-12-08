#!/usr/bin/env bash
# Slurm fan-out mode: the Snakemake controller runs on the host (Snakemake 7.32.x on PATH) and
# submits one sbatch job per rule; each rule's shell runs inside the SIF via the profile's
# `--use-singularity`. This is the "true per-rule Slurm" path, distinct from
# run_csrna.localhost.sh (local executor, everything in one allocation).
#
#   ./run_csrna.slurm.sh [dry-run|pilot|full] [config.yaml]
#
# Run it on a login node (the controller only submits and polls), or as a 1-core control job:
#   sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=36:00:00 \
#          --job-name=smk --output=smk-ctl-%j.log \
#          --wrap="bash run_csrna.slurm.sh full /abs/path/config.yaml"
#
# Account/partition/QOS use sbatch's own input variables, which every submitted job inherits:
#   export SBATCH_ACCOUNT=<account> SBATCH_PARTITION=<partition> [SBATCH_QOS=<qos>]
#
# The pipeline directory, the config directory, the reference bundle and $CSRNA_WORK_DIR must be
# on a filesystem shared by the login and compute nodes.
#
# Env knobs:
#   CSRNA_SIF       path to the .sif (default: newest containers/*.sif)
#   CSRNA_SNAKEFILE entry point (default: csrna_pipeline_v5.smk)
#   CSRNA_REF_DIR   reference dir to bind (default: directory of resources_fn in the config)
#   CSRNA_BIND      extra host dirs to bind into every job, space-separated (FASTQ dirs, outdir, ...)
#   CSRNA_WORK_DIR  shared scratch for TMPDIR, caches and the container home
#                   (default: <pipeline dir>/.csrna_slurm)
#   PILOT_SAMPLE    for `pilot`: the full sample id (usually "<sample>.<genome>"); auto-detected
#                   from the samples sheet if unset.
set -euo pipefail

MODE="${1:-full}"
case "$MODE" in
    dry-run|pilot|full) ;;
    *) echo "Usage: $0 [dry-run|pilot|full] [config.yaml]" >&2; exit 2 ;;
esac
[[ $# -ge 1 ]] && shift || true
CONFIG="${1:-config.yaml}"

PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
cd "$PIPE_DIR"   # so --profile profiles/slurm, logs/slurm/, .snakemake/ resolve here
SNAKEFILE="${CSRNA_SNAKEFILE:-csrna_pipeline_v5.smk}"
[[ -f "$SNAKEFILE" ]] || {
    echo "[slurm] Snakefile not found: $PIPE_DIR/$SNAKEFILE" >&2
    exit 1
}
[[ -f "$CONFIG" ]] || { echo "[slurm] config not found: $CONFIG (run from $PIPE_DIR or pass an abs path)" >&2; exit 1; }
CONFIG="$(readlink -f "$CONFIG")"

WORK_DIR="${CSRNA_WORK_DIR:-$PIPE_DIR/.csrna_slurm}"
CONTAINER_HOME="$WORK_DIR/container_home"

# --- host controller env: Snakemake 7.32.x must be on PATH -------------------
command -v snakemake >/dev/null 2>&1 || {
    echo "[slurm] snakemake is not on PATH; activate an env with snakemake 7.32.4 first" >&2
    exit 1
}
SMK_VER="$(snakemake --version 2>/dev/null || true)"
[[ "$SMK_VER" == 7.* ]] || echo "[slurm] WARNING: controller snakemake is '$SMK_VER' (expected 7.32.4; 8/9 profiles differ)" >&2

# The CONTROLLER (this process) also needs the container runtime on PATH: snakemake's
# --use-singularity runs `shutil.which("singularity")` at startup and aborts if absent.
# apptainer provides the `singularity` compat symlink. (Compute nodes get it from the jobscript.)
if ! command -v singularity >/dev/null 2>&1; then
    if ! command -v module >/dev/null 2>&1; then
        for f in /etc/profile.d/lmod.sh /etc/profile.d/00-lmod.sh /etc/profile.d/z00_lmod.sh \
                 /etc/profile.d/modules.sh /software/lmod/lmod/init/bash "${LMOD_PKG:-}/init/bash"; do
            [[ -r "$f" ]] && { source "$f"; command -v module >/dev/null 2>&1 && break; }
        done
    fi
    if command -v module >/dev/null 2>&1; then
        module load apptainer 2>/dev/null || module load go apptainer 2>/dev/null || true
    fi
fi
command -v singularity >/dev/null 2>&1 || {
    echo "[slurm] ERROR: 'singularity' not on PATH for the controller; 'module load apptainer' failed." >&2
    echo "        Check 'module avail apptainer' on the login node, or load it before running this." >&2
    exit 1
}
command -v apptainer >/dev/null 2>&1 || {
    echo "[slurm] ERROR: 'apptainer' not on PATH after module loading." >&2
    exit 1
}
APPTAINER_BIN="$(command -v apptainer)"

# --- resolve the SIF (must be readable from login AND compute nodes) ---------
if [[ -n "${CSRNA_SIF:-}" ]]; then
    SIF="$CSRNA_SIF"
else
    SIF="$(ls -t "$PIPE_DIR"/containers/*.sif 2>/dev/null | head -1 || true)"
fi
[[ -n "$SIF" && -f "$SIF" ]] || { echo "[slurm] no SIF found; put it in containers/ or set CSRNA_SIF" >&2; exit 1; }
SIF="$(readlink -f "$SIF")"   # canonical path so compute nodes resolve it
echo "[slurm] hashing $SIF"
export CSRNA_SIF="$SIF"
export CSRNA_SIF_SHA256="$(sha256sum "$SIF" | cut -d' ' -f1)"

# --- reference bundle -------------------------------------------------------
if [[ -n "${CSRNA_REF_DIR:-}" ]]; then
    REF_DIR="$CSRNA_REF_DIR"
else
    RESOURCES_FN="$(sed -n 's/^resources_fn:[[:space:]]*//p' "$CONFIG" | tail -1 \
        | sed -e 's/[[:space:]]#.*$//' -e 's/[[:space:]]*$//' -e "s/^[\"']//" -e "s/[\"']$//")"
    [[ -n "$RESOURCES_FN" ]] || {
        echo "[slurm] config has no resources_fn; set it to <reference bundle>/resources.yaml" >&2
        exit 1
    }
    RESOURCES_FN="${RESOURCES_FN/#\~/$HOME}"
    [[ "$RESOURCES_FN" == /* ]] || RESOURCES_FN="$PIPE_DIR/$RESOURCES_FN"
    REF_DIR="$(dirname "$RESOURCES_FN")"
    # A symlinked resources.yaml resolves its relative paths against the target.
    REF_DIR_REAL="$(dirname "$(readlink -f "$RESOURCES_FN")")"
fi
[[ -d "$REF_DIR" ]] || { echo "[slurm] reference dir not found: $REF_DIR" >&2; exit 1; }
REF_DIR="$(cd "$REF_DIR" && pwd)"
REF_DIR_REAL="${REF_DIR_REAL:-$REF_DIR}"

# --- container binds, shared by the pilot probe and every rule job ----------
BIND_DIRS=("$PIPE_DIR" "$(dirname "$CONFIG")" "$REF_DIR" "$REF_DIR_REAL" "$WORK_DIR")
for d in ${CSRNA_BIND:-}; do BIND_DIRS+=("$d"); done
CONTAINER_BINDS=()
declare -A SEEN=()
for d in "${BIND_DIRS[@]}"; do
    [[ -n "${SEEN[$d]:-}" ]] && continue
    SEEN[$d]=1
    CONTAINER_BINDS+=(--bind "$d:$d")
done
SINGULARITY_ARGS="--cleanenv --home $CONTAINER_HOME:$HOME ${CONTAINER_BINDS[*]} \
--env XDG_CACHE_HOME=$HOME/.cache --env MPLCONFIGDIR=$HOME/.config/matplotlib \
--env CSRNA_SIF=$CSRNA_SIF --env CSRNA_SIF_SHA256=$CSRNA_SIF_SHA256"

# --- scratch dirs -----------------------------------------------------------
mkdir -p "$WORK_DIR"
export TMPDIR="$WORK_DIR/tmp"
export XDG_CACHE_HOME="$WORK_DIR/smk_cache"   # keep host snakemake SourceCache off a small $HOME
export CSRNA_SNAKEMAKE_MODE=slurm
mkdir -p \
    "$CONTAINER_HOME/.cache" \
    "$CONTAINER_HOME/.config/matplotlib" \
    "$XDG_CACHE_HOME" \
    "$TMPDIR" \
    logs/slurm
# Avoid inherited runtime overrides; the launcher/profile use the supported
# --home source:destination form instead.
unset APPTAINERENV_HOME APPTAINERENV_XDG_CACHE_HOME 2>/dev/null || true

echo "[slurm] start=$(date '+%F %T %Z') host=$(hostname) mode=$MODE"
echo "[slurm] pipeline=$PIPE_DIR version=$(cat "$PIPE_DIR/VERSION")"
echo "[slurm] sif=$SIF sha256=$CSRNA_SIF_SHA256"
echo "[slurm] snakefile=$SNAKEFILE  config=$CONFIG  snakemake=$SMK_VER"
echo "[slurm] binds: ${BIND_DIRS[*]}"
echo "[slurm] account=${SBATCH_ACCOUNT:-<default>} partition=${SBATCH_PARTITION:-<default>} qos=${SBATCH_QOS:-<default>}"

SMK_ARGS=(
    -s "$SNAKEFILE"
    --configfile "$CONFIG"
    --profile profiles/slurm
    --config "container=$SIF"
    --singularity-args "$SINGULARITY_ARGS"
)

# --- dry-run: build the DAG on the host, no submission ----------------------
if [[ "$MODE" == "dry-run" ]]; then
    snakemake "${SMK_ARGS[@]}" -n
    exit 0
fi

# --- preflight: controller reachable? partition up? -------------------------
scontrol ping 2>&1 | grep -q "is UP" || { echo "[slurm] Slurm controller not reachable (scontrol ping)" >&2; exit 1; }
if [[ -n "${SBATCH_PARTITION:-}" ]]; then
    [[ -n "$(sinfo -h -p "$SBATCH_PARTITION" 2>/dev/null)" ]] || { echo "[slurm] partition '$SBATCH_PARTITION' not available (sinfo)" >&2; exit 1; }
fi

# --- pilot: one sample end-to-end (mirrors the localhost smoke outputs) -----
TARGETS=()
if [[ "$MODE" == "pilot" ]]; then
    mapfile -t PILOT_INFO < <(
        "$APPTAINER_BIN" exec --cleanenv \
            "${CONTAINER_BINDS[@]}" \
            --home "$CONTAINER_HOME:$HOME" \
            --env XDG_CACHE_HOME="$HOME/.cache" \
            --env MPLCONFIGDIR="$HOME/.config/matplotlib" \
            --pwd "$PIPE_DIR" \
            "$SIF" python3 - "$CONFIG" <<'PY'
import csv
import os
import sys
from pathlib import Path

import yaml

config_path = Path(sys.argv[1])
with config_path.open(encoding="utf-8") as handle:
    config = yaml.safe_load(handle)
print(config["outdir"])

sheet = Path(os.path.expanduser(str(config["samples"])))
if not sheet.is_absolute():
    sheet = Path.cwd() / sheet
metadata = {}
table_lines = []
with sheet.open(encoding="utf-8") as handle:
    for line in handle:
        if line.startswith("##"):
            key, value = line[2:].strip().split("=", 1)
            metadata[key.strip()] = value.strip()
        elif not line.startswith("#") and line.strip():
            table_lines.append(line)
row = next(csv.DictReader(table_lines, delimiter="\t"))
sample = row["sample"]
genome = row.get("genome") or metadata.get("genome")
print(f"{sample}.{genome}" if genome else sample)

homology_value = config.get("enable_homology_quant", True)
if isinstance(homology_value, str):
    homology_value = homology_value.strip().lower() in {"1", "true", "yes", "y"}
print("true" if bool(homology_value) else "false")
print(config.get("library_protocol", "r2_umi10"))
PY
    )
    [[ "${#PILOT_INFO[@]}" -eq 4 ]] || {
        echo "[slurm] failed to parse pilot settings inside the SIF" >&2
        exit 1
    }
    OUTDIR="${PILOT_INFO[0]}"
    HOMOLOGY_ENABLED="${PILOT_INFO[2]}"
    LIBRARY_PROTOCOL="${PILOT_INFO[3]}"
    case "$LIBRARY_PROTOCOL" in
        r2_umi10)
            BAM_STEM="rmdup"
            TX_BAM_STEM="transcriptome.rmdup.v5"
            ;;
        standard_pe)
            BAM_STEM="all_reads"
            TX_BAM_STEM="transcriptome.all_reads.v5"
            ;;
        *)
            echo "[slurm] unsupported library_protocol: $LIBRARY_PROTOCOL" >&2
            exit 1
            ;;
    esac
    SAMPLE="${PILOT_SAMPLE:-}"
    if [[ -z "$SAMPLE" ]]; then
        SAMPLE="${PILOT_INFO[1]}"
        echo "[slurm] pilot auto-detected sample: $SAMPLE (override with PILOT_SAMPLE=...)"
    fi
    T="$OUTDIR"
    TARGETS=(
        "$T/alignment_STAR.treatment/$SAMPLE/$SAMPLE.$BAM_STEM.bam"
        "$T/alignment_STAR.treatment/$SAMPLE/$SAMPLE.$TX_BAM_STEM.bam"
        "$T/quant_STAR-salmon.treatment.v5/$SAMPLE/quant.sf"
        "$T/quant_STAR-salmon.treatment.v5/$SAMPLE/quant.genes.sf"
        "$T/featureCounts_STAR_gene.treatment/$SAMPLE/$SAMPLE.gene.fractional.counts"
        "$T/featureCounts_STAR_gene.treatment/$SAMPLE/$SAMPLE.gene.fractional.counts.summary"
        "$T/featureCounts_STAR_gene.treatment/$SAMPLE/$SAMPLE.gene.unique.counts"
        "$T/featureCounts_STAR_gene.treatment/$SAMPLE/$SAMPLE.gene.unique.counts.summary"
        "$T/alignment_STAR.treatment/$SAMPLE/$SAMPLE.insertSizeMetrics.txt"
        "$T/alignment_STAR.treatment/$SAMPLE/$SAMPLE.$BAM_STEM.CPM.fwd.bw"
        "$T/alignment_STAR.treatment/$SAMPLE/$SAMPLE.$BAM_STEM.CPM.rev.bw"
        "$T/stats_and_qc.treatment/$SAMPLE/$SAMPLE.counts.small_RNA.txt"
        "$T/stats_and_qc.treatment/$SAMPLE/$SAMPLE.counts.chrM.txt"
        "$T/stats_and_qc.treatment/$SAMPLE/$SAMPLE.read_distribution.txt"
        "$T/stats_and_qc.treatment/$SAMPLE/$SAMPLE.transcript.insert_size.parquet"
        "$T/stats_and_qc.treatment/$SAMPLE/$SAMPLE.splice_site_count.txt"
        "$T/protocol_qc/$SAMPLE/$SAMPLE.protocol_qc.json"
        "$T/run_manifest.json"
        "$T/run_manifest.tsv"
    )
    if [[ "$HOMOLOGY_ENABLED" == "true" ]]; then
        TARGETS+=(
            "$T/quant_STAR-salmon.treatment.v5/$SAMPLE/quant.homology100.sf"
            "$T/quant_STAR-salmon.treatment.v5/$SAMPLE/quant.homology95.sf"
        )
    fi
fi

RUN_LOG="logs/snakemake_${MODE}_$(date +%Y%m%d_%H%M%S).log"
echo "[slurm] launching fan-out; log -> $RUN_LOG"
snakemake "${SMK_ARGS[@]}" ${TARGETS[@]+"${TARGETS[@]}"} 2>&1 | tee "$RUN_LOG"
