#!/usr/bin/env bash
# Map a Slurm job state to the three values expected by Snakemake 7.
set -uo pipefail

job_id="${1%%;*}"
state="$(
    sacct -j "$job_id" -n -X -o State -P 2>/dev/null |
        awk 'NF {sub(/[[:space:]].*/, "", $1); print toupper($1); exit}'
)"

if [[ -z "$state" ]]; then
    state="$(
        scontrol show job -o "$job_id" 2>/dev/null |
            awk '{
                for (i = 1; i <= NF; i++) {
                    if ($i ~ /^JobState=/) {
                        sub(/^JobState=/, "", $i)
                        print toupper($i)
                        exit
                    }
                }
            }'
    )"
fi

case "$state" in
    COMPLETED)
        echo success
        ;;
    BOOT_FAIL|CANCELLED*|DEADLINE|FAILED|NODE_FAIL|OUT_OF_MEMORY|PREEMPTED|REVOKED|SPECIAL_EXIT|TIMEOUT)
        echo failed
        ;;
    *)
        echo running
        ;;
esac
