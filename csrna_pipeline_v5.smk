#!/usr/bin/env snakemake

## Date: 2025-04-15

"""
KacsRNA-seq pipeline (v5.x; release number in VERSION)
- protocol-aware trimming
- mapping & quantification: v5
"""


import os
import sys
import json
import hashlib
import yaml
from pathlib import Path


def parse_bool(value, field_name):
    if isinstance(value, bool):
        return value
    if isinstance(value, int):
        if value in (0, 1):
            return bool(value)
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in {"1", "true", "yes", "y"}:
            return True
        if normalized in {"0", "false", "no", "n"}:
            return False
    raise ValueError(f"Invalid boolean value for '{field_name}': {value}")


def parse_choice_int(value, field_name, choices):
    if isinstance(value, bool):
        raise ValueError(
            f"Invalid integer value for '{field_name}': {value!r}"
        )
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Invalid integer value for '{field_name}': {value!r}"
        ) from exc
    if parsed not in choices:
        raise ValueError(
            f"Invalid value for '{field_name}': {parsed}; expected one of "
            f"{sorted(choices)}"
        )
    return parsed


PIPELINE_ASSAY = globals().get("PIPELINE_ASSAY", "kacsrna")
if PIPELINE_ASSAY not in {"kacsrna", "totalRNA"}:
    raise ValueError(f"Unsupported pipeline assay: {PIPELINE_ASSAY!r}")
PIPELINE_ENTRYPOINT = (
    "totalRNA_pipeline_v5.smk"
    if PIPELINE_ASSAY == "totalRNA"
    else "csrna_pipeline_v5.smk"
)


# configfile: "config_B.yaml"
assert len(config) > 0, "Please provide a config file"

IN_APPTAINER = (
    os.environ.get("CSRNA_PIPELINE_CONTAINER") == "1"
    or Path("/.singularity.d").is_dir()
)
SLURM_CONTAINERIZED = os.environ.get("CSRNA_SNAKEMAKE_MODE") == "slurm"
if SLURM_CONTAINERIZED and not config.get("container"):
    raise RuntimeError(
        "CSRNA_SNAKEMAKE_MODE=slurm requires an Apptainer image supplied as "
        "config['container']. Use run_csrna.slurm.sh."
    )
if not IN_APPTAINER and not SLURM_CONTAINERIZED:
    raise RuntimeError(
        "Native host execution is disabled because rule-level tools must run "
        "inside Apptainer. Use run_csrna.localhost.sh or run_csrna.slurm.sh."
    )

# Slurm fan-out (run_csrna.slurm.sh) runs each rule's shell inside the SIF via
# `--use-singularity`; this directive names the image. It is INERT in localhost mode:
# snakemake ignores `container:` unless `--use-singularity` is passed, and
# run_csrna.localhost.sh never passes it. Guarded so an unset key never emits an
# empty container directive (which some snakemake versions reject).
if config.get("container"):
    container: config["container"]

PIPELINE_DIR = Path(workflow.basedir).resolve()
PIPELINE_VERSION = (PIPELINE_DIR / "VERSION").read_text(encoding="utf-8").strip()
# Recorded in run_manifest.json; the launchers export both variables.
CONTAINER_IMAGE = os.environ.get("CSRNA_SIF", str(config.get("container", "")))
CONTAINER_SHA256 = os.environ.get("CSRNA_SIF_SHA256", "")

include: "utils.py"

outdir_prefix = str(config["outdir"])
outdir = Path(outdir_prefix)

SAMPLE_DATA = load_sample_info(
    config["samples"],
    allow_multi_runs=True,
    save_prefix=f"{outdir}/sample_info",
)

VALID_LIBRARY_PROTOCOLS = {"r2_umi10", "standard_pe"}
configured_protocol = config.get("library_protocol")
if PIPELINE_ASSAY == "totalRNA":
    if configured_protocol is None:
        raise ValueError(
            "totalRNA_pipeline_v5.smk requires an explicit "
            "config['library_protocol'] value: r2_umi10 or standard_pe"
        )
    LIBRARY_PROTOCOL = str(configured_protocol).strip()
else:
    LIBRARY_PROTOCOL = (
        "r2_umi10"
        if configured_protocol is None
        else str(configured_protocol).strip()
    )
    if LIBRARY_PROTOCOL != "r2_umi10":
        raise ValueError(
            "csrna_pipeline_v5.smk is pinned to library_protocol=r2_umi10; "
            "use totalRNA_pipeline_v5.smk for standard_pe libraries"
        )
if LIBRARY_PROTOCOL not in VALID_LIBRARY_PROTOCOLS:
    raise ValueError(
        f"Unsupported library_protocol {LIBRARY_PROTOCOL!r}; expected one of "
        f"{sorted(VALID_LIBRARY_PROTOCOLS)}"
    )


def _normalize_assay_label(value):
    return "".join(
        character.lower()
        for character in str(value)
        if character.isalnum()
    )


if PIPELINE_ASSAY == "totalRNA":
    invalid_assays = []
    for sample, data in SAMPLE_DATA.items():
        labels = [
            (column, data[column])
            for column in ("assay", "fraction")
            if data.get(column)
        ]
        if not labels:
            invalid_assays.append(f"{sample}: missing assay/fraction")
            continue
        invalid_labels = [
            f"{column}={value!r}"
            for column, value in labels
            if _normalize_assay_label(value) != "totalrna"
        ]
        if invalid_labels:
            invalid_assays.append(
                f"{sample}: " + ", ".join(invalid_labels)
            )
    if invalid_assays:
        raise ValueError(
            "The total-RNA entry point rejects non-total or mixed assay rows: "
            + "; ".join(invalid_assays)
        )

USE_UMI_DEDUP = LIBRARY_PROTOCOL == "r2_umi10"
ANALYSIS_BAM_STEM = "rmdup" if USE_UMI_DEDUP else "all_reads"
TRANSCRIPTOME_BAM_STEM = (
    "transcriptome.rmdup.v5"
    if USE_UMI_DEDUP
    else "transcriptome.all_reads.v5"
)
DEDUPLICATION_METHOD = "UMICollapse" if USE_UMI_DEDUP else "none"
ANALYSIS_BAM = (
    outdir
    / f"alignment_STAR.{{mode}}/{{sample}}/{{sample}}.{ANALYSIS_BAM_STEM}.bam"
)
ANALYSIS_BAI = Path(f"{ANALYSIS_BAM}.bai")
TRANSCRIPTOME_ANALYSIS_BAM = (
    outdir
    / (
        "alignment_STAR.{mode}/{sample}/{sample}."
        f"{TRANSCRIPTOME_BAM_STEM}.bam"
    )
)
FEATURECOUNTS_STRAND = parse_choice_int(
    config.get("featurecounts_strand", 2),
    "featurecounts_strand",
    {0, 1, 2},
)
CONTROL_DEPLETION = parse_bool(config.get("control", False), "control")

if not config.get("resources_fn"):
    raise ValueError(
        "config['resources_fn'] is required: set it to the resources.yaml at "
        "the root of the unpacked reference bundle"
    )
config["resources_fn"] = os.path.expandvars(
    os.path.expanduser(str(config["resources_fn"]))
)
assert Path(config["resources_fn"]).exists(), f"resources_fn does not exist: {config['resources_fn']}"

with open(config["resources_fn"], encoding="utf-8") as handle:
    RESOURCES = resolve_resource_paths(
        yaml.safe_load(handle), Path(config["resources_fn"]).resolve().parent
    )

assert len(config) > 0

ENABLE_HOMOLOGY_QUANT = parse_bool(
    config.get("enable_homology_quant", True),
    "enable_homology_quant",
)
HOMOLOGY_QUANT_MODES = {
    "100": "exact",
    "95": "near95",
}

HOMOLOGY_REQUIRED_FILES = (
    "homology.groups.tsv",
    "homology.representatives.fa",
    "homology.tx2gene.tsv",
    "homology.gene_table.tsv",
    "homology.manifest.json",
)
HOMOLOGY_REFERENCE_DIRS = RESOURCES.get("HOMOLOGY_REFERENCE_DIR", {})
_VALIDATED_HOMOLOGY_REFERENCES = {}


def _sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def homology_reference_dir(genome, homology_mode):
    """Return and validate the prebuilt homology reference for a genome/mode."""
    if homology_mode not in set(HOMOLOGY_QUANT_MODES.values()):
        raise ValueError(f"Unsupported homology reference mode: {homology_mode!r}")
    cache_key = (genome, homology_mode)
    if cache_key in _VALIDATED_HOMOLOGY_REFERENCES:
        return _VALIDATED_HOMOLOGY_REFERENCES[cache_key]
    if genome not in HOMOLOGY_REFERENCE_DIRS:
        raise ValueError(
            "No HOMOLOGY_REFERENCE_DIR entry for genome "
            f"{genome!r} in {config['resources_fn']}"
        )
    mode_dirs = HOMOLOGY_REFERENCE_DIRS[genome]
    if homology_mode not in mode_dirs:
        raise ValueError(
            f"No HOMOLOGY_REFERENCE_DIR[{genome!r}][{homology_mode!r}] entry "
            f"in {config['resources_fn']}"
        )

    reference_dir = Path(os.path.expanduser(str(mode_dirs[homology_mode])))
    missing = [
        str(reference_dir / filename)
        for filename in HOMOLOGY_REQUIRED_FILES
        if not (reference_dir / filename).is_file()
    ]
    if missing:
        raise FileNotFoundError(
            f"Incomplete {homology_mode} homology reference for {genome}. "
            "Build it with build_homology_reference.py. Missing: "
            + ", ".join(missing)
        )
    manifest_path = reference_dir / "homology.manifest.json"
    with open(manifest_path, "r", encoding="utf-8") as handle:
        manifest = json.load(handle)
    if manifest.get("genome") != genome or manifest.get("mode") != homology_mode:
        raise ValueError(
            f"Homology manifest selection mismatch in {manifest_path}: expected "
            f"genome={genome!r}, mode={homology_mode!r}; observed "
            f"genome={manifest.get('genome')!r}, mode={manifest.get('mode')!r}"
        )
    manifest_files = manifest.get("files")
    if not isinstance(manifest_files, dict):
        raise ValueError(f"Homology manifest has no file checksum table: {manifest_path}")
    for filename in HOMOLOGY_REQUIRED_FILES:
        if filename == "homology.manifest.json":
            continue
        metadata = manifest_files.get(filename)
        expected_digest = metadata.get("sha256") if isinstance(metadata, dict) else None
        expected_size = metadata.get("size_bytes") if isinstance(metadata, dict) else None
        artifact = reference_dir / filename
        if not isinstance(expected_digest, str) or len(expected_digest) != 64:
            raise ValueError(
                f"Missing/invalid SHA-256 for {filename} in {manifest_path}"
            )
        if expected_size is not None and artifact.stat().st_size != expected_size:
            raise ValueError(
                f"Homology reference size mismatch for {artifact}: expected "
                f"{expected_size}, observed {artifact.stat().st_size}"
            )
        observed_digest = _sha256_file(artifact)
        if observed_digest != expected_digest.lower():
            raise ValueError(
                f"Homology reference SHA-256 mismatch for {artifact}: expected "
                f"{expected_digest}, observed {observed_digest}"
            )
    _VALIDATED_HOMOLOGY_REFERENCES[cache_key] = reference_dir
    return reference_dir


homology_quant_targets = []
if ENABLE_HOMOLOGY_QUANT:
    for genome in sorted({data["genome"] for data in SAMPLE_DATA.values()}):
        for homology_mode in HOMOLOGY_QUANT_MODES.values():
            homology_reference_dir(genome, homology_mode)
    homology_quant_targets = list(
        expand(
            outdir
            / "quant_STAR-salmon.{mode}.v5/{sample}/quant.homology{identity}.sf",
            mode=["treatment"],
            sample=SAMPLE_DATA.keys(),
            identity=HOMOLOGY_QUANT_MODES.keys(),
        )
    )

control_targets = []
if CONTROL_DEPLETION:
    missing_control = [
        sample
        for sample, data in SAMPLE_DATA.items()
        if not data.get("control")
    ]
    if missing_control:
        raise ValueError(
            "control=true requires a control genome for every sample. "
            "Missing samples: " + ", ".join(missing_control)
        )
    same_control = [
        sample
        for sample, data in SAMPLE_DATA.items()
        if data["control"] == data["genome"]
    ]
    if same_control:
        raise ValueError(
            "control=true requires a control genome distinct from the target "
            "genome. Invalid samples: " + ", ".join(same_control)
        )
    missing_control_index = sorted(
        {
            data["control"]
            for data in SAMPLE_DATA.values()
            if data["control"]
            not in RESOURCES["STAR_GENOME_TRNA_RRNA_INDEX"]
        }
    )
    if missing_control_index:
        raise ValueError(
            "No STAR_GENOME_TRNA_RRNA_INDEX is configured for control genome(s): "
            + ", ".join(missing_control_index)
        )
    control_targets = [
        output
        for sample in SAMPLE_DATA
        for output in (
            outdir
            / f"control_depletion/{sample}/{sample}.depletion.json",
            outdir
            / f"control_depletion/{sample}/{sample}.depletion.tsv",
        )
    ]

if parse_bool(config.get("blastn_screen", False), "blastn_screen"):
    blastn_targets = list(
        expand(
            outdir / "blastn_screen/{sample}/{sample}_{read}.blastn.txt",
            sample=SAMPLE_DATA.keys(),
            read=["R1", "R2"]
        )
    )
else:
    blastn_targets = []

FASTQ_SCREEN_SETTINGS = config.get("fastq_screen", False)
FASTQ_SCREEN_ENABLED = bool(FASTQ_SCREEN_SETTINGS)
FASTQ_SCREEN_CONFIG = None
fastq_screen_outputs = []
if FASTQ_SCREEN_ENABLED:
    if not isinstance(FASTQ_SCREEN_SETTINGS, dict):
        raise ValueError(
            "fastq_screen must be false or a mapping containing an explicit "
            "'config' path"
        )
    configured_path = FASTQ_SCREEN_SETTINGS.get("config")
    if not configured_path:
        raise ValueError(
            "fastq_screen.config is required when FastQ Screen is enabled"
        )
    FASTQ_SCREEN_CONFIG = Path(
        os.path.expanduser(str(configured_path))
    ).resolve()
    if not FASTQ_SCREEN_CONFIG.is_file():
        raise FileNotFoundError(
            f"FastQ Screen config does not exist: {FASTQ_SCREEN_CONFIG}"
        )
    fastq_screen_outputs.extend(
        outdir / f"fastq_screen/{sample}/{sample}_{read}.trimmed_screen.txt"
        for sample in SAMPLE_DATA
        for read in ("R1", "R2")
    )
    fastq_screen_outputs.extend(
        outdir / f"fastq_screen/fastq_screen_{read}.html"
        for read in ("R1", "R2")
    )

LINK_FASTQ_BIN = PIPELINE_DIR / "scripts" / "link_fastq.py"
assert LINK_FASTQ_BIN.is_file(), f"Cannot find link_fastq.py: {LINK_FASTQ_BIN}"
PROTOCOL_QC_BIN = PIPELINE_DIR / "scripts" / "protocol_qc.py"
assert PROTOCOL_QC_BIN.is_file(), f"Cannot find protocol_qc.py: {PROTOCOL_QC_BIN}"
RUN_MANIFEST_BIN = PIPELINE_DIR / "scripts" / "write_run_manifest.py"
assert RUN_MANIFEST_BIN.is_file(), (
    f"Cannot find write_run_manifest.py: {RUN_MANIFEST_BIN}"
)
PROTOCOL_QC_TARGETS = [
    output
    for sample in SAMPLE_DATA
    for output in (
        outdir / f"protocol_qc/{sample}/{sample}.protocol_qc.json",
        outdir / f"protocol_qc/{sample}/{sample}.protocol_qc.tsv",
    )
]
PROTOCOL_QC_JSON_TARGETS = [
    outdir / f"protocol_qc/{sample}/{sample}.protocol_qc.json"
    for sample in SAMPLE_DATA
]
RUN_MANIFEST_TARGETS = [
    outdir / "run_manifest.json",
    outdir / "run_manifest.tsv",
]

rule all:
    input:
        RUN_MANIFEST_TARGETS,
        PROTOCOL_QC_TARGETS,
        control_targets,
        blastn_targets,
        fastq_screen_outputs,
        expand(outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.sf", mode=["treatment"], sample=SAMPLE_DATA.keys()),
        expand(outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.genes.sf", mode=["treatment"], sample=SAMPLE_DATA.keys()),
        expand(
            outdir / "featureCounts_STAR_gene.{mode}/{sample}/{sample}.gene.{count_policy}.counts",
            mode=["treatment"],
            sample=SAMPLE_DATA.keys(),
            count_policy=["fractional", "unique"],
        ),
        expand(
            outdir / "featureCounts_STAR_gene.{mode}/{sample}/{sample}.gene.{count_policy}.counts.summary",
            mode=["treatment"],
            sample=SAMPLE_DATA.keys(),
            count_policy=["fractional", "unique"],
        ),
        homology_quant_targets,
        expand(
            outdir / "alignment_STAR.{mode}/{sample}/{sample}.insertSizeMetrics.txt",
            mode=["treatment"],
            sample=SAMPLE_DATA.keys()
        ),
        expand(
            outdir / "stats_and_qc.{mode}/{sample}/{sample}.counts.{target}.txt",
            mode=["treatment"],
            target=["small_RNA", "chrM"],
            sample=SAMPLE_DATA.keys()
        ),
        #expand(
        #    outdir / "alignment_STAR.treatment/{sample}/{sample}.rmdup.{norm}_{strand}{sigtype}.bw",
        #    sample=SAMPLE_DATA.keys(),
        #    strand=["plus", "minus"],
        #    sigtype=["All", "Uniq"],
        #    norm=["RPM"]
        #),
        expand(
            outdir
            / (
                "alignment_STAR.treatment/{sample}/{sample}."
                f"{ANALYSIS_BAM_STEM}.{{norm}}.{{strand}}.bw"
            ),
            sample=SAMPLE_DATA.keys(),
            strand=["fwd", "rev"],
            norm=["CPM"]
        ),
        expand(
            outdir / "computeMatrix.treatment/{sample}/{sample}.CPM.{target}.mtx.gz",
            sample=SAMPLE_DATA.keys(),
            target=["gene"],
        ),
        expand(
            outdir / "stats_and_qc.treatment/{sample}/{sample}.read_distribution.txt",
            sample=SAMPLE_DATA.keys()
        ),
        expand(
            outdir / "stats_and_qc.treatment/{sample}/{sample}.transcript.insert_size.parquet",
            sample=SAMPLE_DATA.keys()
        ),
        expand(
            outdir / "stats_and_qc.treatment/{sample}/{sample}.splice_site_count.txt",
            sample=SAMPLE_DATA.keys()
        ),
        expand(
            outdir / "stats_and_qc.treatment/{sample}/{sample}.{target}.R2_start.{primary}.collapsed.{ext}",
            sample=SAMPLE_DATA.keys(),
            ext=["bed.gz", "bed.gz.tbi"],
            target=["genome", "tx"],
            primary=["primary", "all"]
        ),
        expand(
            outdir / "stats_and_qc.treatment/{sample}/{sample}.expressed_regions.bed.gz",
            sample=SAMPLE_DATA.keys()
        )


rule link_fastq_pe:
    input:
        r1 = lambda wildcards: SAMPLE_DATA[wildcards.sample]['R1'],
        r2 = lambda wildcards: SAMPLE_DATA[wildcards.sample]['R2']
    output:
        r1 = outdir / "reads_raw/{sample}/{sample}_R1.fastq.gz",
        r2 = outdir / "reads_raw/{sample}/{sample}_R2.fastq.gz"
    threads:
        1
    params:
        script = str(LINK_FASTQ_BIN)
    shell:
        """
        python3 {params.script:q} \
            -i {input.r1:q} -I {input.r2:q} \
            -o {output.r1:q} -O {output.r2:q}
        """


rule protocol_qc:
    input:
        r1 = outdir / "reads_raw/{sample}/{sample}_R1.fastq.gz",
        r2 = outdir / "reads_raw/{sample}/{sample}_R2.fastq.gz"
    output:
        json = outdir / "protocol_qc/{sample}/{sample}.protocol_qc.json",
        tsv = outdir / "protocol_qc/{sample}/{sample}.protocol_qc.tsv"
    params:
        script = str(PROTOCOL_QC_BIN),
        protocol = LIBRARY_PROTOCOL,
        max_pairs = 100000
    threads:
        1
    resources:
        mem_mb = 1024,
        runtime = 30
    shell:
        """
        python3 {params.script:q} \
            --r1 {input.r1:q} \
            --r2 {input.r2:q} \
            --protocol {params.protocol:q} \
            --max-pairs {params.max_pairs} \
            --sample {wildcards.sample:q} \
            --json {output.json:q} \
            --tsv {output.tsv:q}
        """


rule write_run_manifest:
    input:
        sample_info = outdir / "sample_info.json",
        resources = config["resources_fn"],
        protocol_qc = PROTOCOL_QC_JSON_TARGETS
    output:
        json = outdir / "run_manifest.json",
        tsv = outdir / "run_manifest.tsv"
    params:
        script = str(RUN_MANIFEST_BIN),
        entrypoint = PIPELINE_ENTRYPOINT,
        assay = (
            "totalRNA" if PIPELINE_ASSAY == "totalRNA" else "KacsRNA-seq"
        ),
        batch = str(config.get("batch", "")),
        analysis_release = str(config.get("analysis_release", "")),
        protocol = LIBRARY_PROTOCOL,
        deduplication = DEDUPLICATION_METHOD,
        salmon_libtype = str(config.get("salmon_libtype", "ISR")),
        strand_libtype = str(config.get("strand_libtype", "RF")),
        featurecounts_strand = FEATURECOUNTS_STRAND,
        control_depletion = str(CONTROL_DEPLETION).lower(),
        pipeline_version = PIPELINE_VERSION,
        container = CONTAINER_IMAGE,
        container_sha256 = CONTAINER_SHA256
    threads:
        1
    resources:
        mem_mb = 1024,
        runtime = 30
    shell:
        """
        python3 {params.script:q} \
            --sample-info {input.sample_info:q} \
            --resources {input.resources:q} \
            --protocol-qc {input.protocol_qc:q} \
            --entrypoint {params.entrypoint:q} \
            --pipeline-version {params.pipeline_version:q} \
            --container={params.container:q} \
            --container-sha256={params.container_sha256:q} \
            --assay {params.assay:q} \
            --batch={params.batch:q} \
            --analysis-release={params.analysis_release:q} \
            --library-protocol {params.protocol:q} \
            --deduplication {params.deduplication:q} \
            --salmon-libtype {params.salmon_libtype:q} \
            --strand-libtype {params.strand_libtype:q} \
            --featurecounts-strand {params.featurecounts_strand} \
            --control-depletion {params.control_depletion:q} \
            --json {output.json:q} \
            --tsv {output.tsv:q}
        """


TRIMMING_WORKFLOW = (
    "trim_sequence_v4.smk"
    if LIBRARY_PROTOCOL == "r2_umi10"
    else "trim_sequence_standard_pe.smk"
)
include: "fastqc.smk"
include: "fastq_screen.smk"
include: TRIMMING_WORKFLOW
include: "map_and_quant_v5.smk"
include: "control_depletion.smk"
include: "stats_and_qc.smk"
