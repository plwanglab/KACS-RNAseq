#!/usr/bin/env bash
# Build the KacsRNA-seq pipeline Apptainer image (needs apptainer with --fakeroot support).
# The image contains every rule-level executable used by the pipeline. A release ships the
# prebuilt SIF; rebuilding resolves conda packages again and is not guaranteed bit-identical.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
cd "$SCRIPT_DIR"

DATE="$(date +%Y-%m-%d)"
SIF="csrna-pipeline_${DATE}.sif"
DEF="csrna-pipeline.def"

# The build needs ~20 GB of temporary space; point these at a large filesystem if /tmp is small.
export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-${TMPDIR:-/tmp}/apptainer_build}"
export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-${TMPDIR:-/tmp}/apptainer_cache}"
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"

echo "[build] host=$(hostname) date=${DATE}"
echo "[build] apptainer=$(apptainer --version)"
echo "[build] TMPDIR=$APPTAINER_TMPDIR CACHEDIR=$APPTAINER_CACHEDIR"
echo "[build] def=$DEF -> sif=$SIF"
echo "[build] start=$(date '+%F %T %Z')"

# mksquashfs args are REQUIRED for a reliable build here:
#  -no-xattrs : apptainer's bundled mksquashfs 4.7.5 segfaults (exit 139) on this image's xattrs;
#               the conda payload does not use xattrs, so dropping them is safe and fixes the crash.
#  -processors 4 : apptainer.conf defaults to procs=0 (all cores), unstable on large shared hosts.
#  -comp zstd -Xcompression-level 1 : the expanded conda environment is slow to pack with gzip,
#              while lz4 is effectively single-threaded in the bundled mksquashfs. Low-level
#              zstd keeps rebuilds practical and retains a portable compressed SIF.
apptainer build --fakeroot --force \
    --mksquashfs-args "-no-xattrs -processors 4 -comp zstd -Xcompression-level 1" \
    "$SIF" "$DEF"

echo "[build] done=$(date '+%F %T %Z')"
ls -lh "$SIF"

echo "[test] required pipeline commands"
apptainer test "$SIF"
