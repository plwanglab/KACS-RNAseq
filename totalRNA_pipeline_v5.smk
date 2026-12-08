#!/usr/bin/env snakemake
"""Total-RNA entry point for the shared v5 raw-data workflow."""


PIPELINE_ASSAY = "totalRNA"
include: "csrna_pipeline_v5.smk"


rule totalrna_all:
    default_target:
        True
    input:
        rules.all.input
