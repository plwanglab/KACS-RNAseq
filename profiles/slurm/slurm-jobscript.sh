#!/bin/bash
# properties = {properties}
#
# Per-job wrapper that snakemake submits to sbatch. Its ONLY job beyond running the payload
# (the single-job snakemake invocation, substituted at the end) is to make `apptainer`
# available on the compute node: a batch (non-login) shell has no `module` function, so we
# source the Lmod init before `module load apptainer`.
#
# Keep this file free of literal curly-brace characters except the two snakemake placeholders
# (above and at the end) — snakemake formats it with str.format and stray braces raise
# KeyError. That is why we use bare dollar-VAR (not the brace default-value form) and no set-u.

# 1) make `module` available (non-login shell). Try the usual Lmod init locations in order.
if ! command -v module >/dev/null 2>&1; then
    for f in /etc/profile.d/lmod.sh /etc/profile.d/00-lmod.sh /etc/profile.d/z00_lmod.sh \
             /etc/profile.d/modules.sh /software/lmod/lmod/init/bash "$LMOD_PKG/init/bash"; do
        if [ -r "$f" ]; then
            # shellcheck disable=SC1090
            . "$f"
            command -v module >/dev/null 2>&1 && break
        fi
    done
fi

# 2) load apptainer. Version-agnostic first (cluster default), then known pins as fallback.
if command -v module >/dev/null 2>&1; then
    module load apptainer 2>/dev/null \
        || module load go apptainer 2>/dev/null \
        || module load apptainer/1.4.1 2>/dev/null \
        || true
fi

# 3) fail early with a clear message if the container runtime still isn't on PATH. snakemake's
#    --use-singularity actually invokes `singularity` (apptainer ships that as a compat symlink),
#    so require that specific command, not just `apptainer`.
if ! command -v singularity >/dev/null 2>&1; then
    echo "ERROR: 'singularity' not found on $(hostname) after Lmod init + module load." >&2
    echo "       snakemake --use-singularity calls the 'singularity' command; apptainer normally" >&2
    echo "       provides it as a symlink. Fix profiles/slurm/slurm-jobscript.sh: correct the Lmod" >&2
    echo "       init path or the 'module load apptainer' name (check 'module avail apptainer')." >&2
    exit 1
fi

# 4) run the actual single-job snakemake payload (executes the rule shell inside the SIF).
{exec_job}
