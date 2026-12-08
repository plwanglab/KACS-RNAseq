#!/usr/bin/env python3
"""Write JSON and TSV provenance manifests for a pipeline run."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from utils import resolve_resource_paths  # noqa: E402


REFERENCE_KEYS = (
    "STAR_GENOME_TRNA_RRNA_INDEX",
    "STAR_GENOME_TRNA_RRNA_GTF",
    "SALMON_TRANSCRIPTOME_FASTA",
    "TX2GENE_V4",
    "GENE_TABLE",
    "BLACKLIST",
    "HOMOLOGY_REFERENCE_DIR",
)


def sha256_file(path: Path) -> str:
    """Return the hex SHA-256 digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_bool(value: str) -> bool:
    return value.lower() == "true"


def reference_value(resources: dict, key: str, genome: str):
    table = resources.get(key, {})
    if not isinstance(table, dict):
        return None
    return table.get(genome)


def flatten_fastq(value) -> str:
    if isinstance(value, list):
        return ";".join(str(item) for item in value)
    return str(value or "")


def resolve_fastq(value):
    if isinstance(value, list):
        return [str(Path(item).expanduser().resolve()) for item in value]
    return str(Path(value).expanduser().resolve()) if value else ""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample-info", required=True, type=Path)
    parser.add_argument("--resources", required=True, type=Path)
    parser.add_argument("--protocol-qc", nargs="*", default=[], type=Path)
    parser.add_argument("--entrypoint", required=True)
    parser.add_argument("--pipeline-version", default="v5")
    parser.add_argument("--assay", required=True)
    parser.add_argument("--batch", default="")
    parser.add_argument("--analysis-release", default="")
    parser.add_argument("--library-protocol", required=True)
    parser.add_argument("--deduplication", required=True)
    parser.add_argument("--salmon-libtype", required=True)
    parser.add_argument("--strand-libtype", required=True)
    parser.add_argument("--featurecounts-strand", required=True, type=int)
    parser.add_argument("--container", default="")
    parser.add_argument("--container-sha256", default="")
    parser.add_argument("--control-depletion", required=True)
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--tsv", required=True, type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    with args.sample_info.open(encoding="utf-8") as handle:
        sample_info = json.load(handle)
    with args.resources.open(encoding="utf-8") as handle:
        resources = resolve_resource_paths(
            yaml.safe_load(handle), args.resources.resolve().parent
        )

    qc_by_sample = {}
    for path in args.protocol_qc:
        with path.open(encoding="utf-8") as handle:
            report = json.load(handle)
        qc_by_sample[report["sample_id"]] = {
            "report": str(path.resolve()),
            "pairs_inspected": report["pairs_inspected"],
            "r2_first10_unique": report["r2_first10"]["unique_prefixes"],
            "r2_first10_entropy_bits": report["r2_first10"][
                "empirical_entropy_bits"
            ],
        }
    missing_qc = sorted(set(sample_info) - set(qc_by_sample))
    if missing_qc:
        raise ValueError(
            "Missing protocol-QC reports for samples: " + ", ".join(missing_qc)
        )

    genomes = {
        row[key]
        for row in sample_info.values()
        for key in ("genome", "control")
        if row.get(key)
    }
    resolved_references = {
        genome: {
            key: reference_value(resources, key, genome)
            for key in REFERENCE_KEYS
            if reference_value(resources, key, genome) is not None
        }
        for genome in sorted(genomes)
    }

    control_depletion = parse_bool(args.control_depletion)
    manifest_samples = []
    for sample_id, row in sample_info.items():
        item = {"sample_id": sample_id, **row}
        item["R1"] = resolve_fastq(row.get("R1"))
        item["R2"] = resolve_fastq(row.get("R2"))
        item["protocol_qc"] = qc_by_sample[sample_id]
        manifest_samples.append(item)

    manifest = {
        "schema_version": 2,
        "pipeline": {
            "name": "KacsRNA-seq raw-data pipeline",
            "version": args.pipeline_version,
            "entrypoint": args.entrypoint,
        },
        "analysis": {
            "assay": args.assay,
            "batch": args.batch or None,
            "release": args.analysis_release or None,
        },
        "library": {
            "protocol": args.library_protocol,
            "deduplication": args.deduplication,
            "control_depletion": control_depletion,
            "strandedness": {
                "salmon_libtype": args.salmon_libtype,
                "strand_libtype": args.strand_libtype,
                "featurecounts_strand": args.featurecounts_strand,
            },
        },
        "container": {
            "image": args.container or None,
            "sha256": args.container_sha256 or None,
        },
        "resources_file": str(args.resources.resolve()),
        "resources_sha256": sha256_file(args.resources),
        "references": resolved_references,
        "samples": manifest_samples,
    }

    args.json.parent.mkdir(parents=True, exist_ok=True)
    with args.json.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")

    fieldnames = [
        "sample_id",
        "assay",
        "batch",
        "analysis_release",
        "cell",
        "rep",
        "genome",
        "control",
        "R1",
        "R2",
        "library_protocol",
        "deduplication",
        "salmon_libtype",
        "strand_libtype",
        "featurecounts_strand",
        "control_depletion",
        "protocol_qc_report",
        "star_index",
        "star_gtf",
        "salmon_transcriptome",
        "tx2gene",
    ]
    with args.tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for sample_id, row in sample_info.items():
            genome = row["genome"]
            refs = resolved_references.get(genome, {})
            writer.writerow(
                {
                    "sample_id": sample_id,
                    "assay": row.get("assay")
                    or row.get("fraction")
                    or args.assay,
                    "batch": row.get("batch") or args.batch,
                    "analysis_release": args.analysis_release,
                    "cell": row.get("cell", ""),
                    "rep": row.get("rep", ""),
                    "genome": genome,
                    "control": row.get("control", ""),
                    "R1": flatten_fastq(resolve_fastq(row.get("R1"))),
                    "R2": flatten_fastq(resolve_fastq(row.get("R2"))),
                    "library_protocol": args.library_protocol,
                    "deduplication": args.deduplication,
                    "salmon_libtype": args.salmon_libtype,
                    "strand_libtype": args.strand_libtype,
                    "featurecounts_strand": args.featurecounts_strand,
                    "control_depletion": str(control_depletion).lower(),
                    "protocol_qc_report": qc_by_sample[sample_id]["report"],
                    "star_index": refs.get(
                        "STAR_GENOME_TRNA_RRNA_INDEX", ""
                    ),
                    "star_gtf": refs.get("STAR_GENOME_TRNA_RRNA_GTF", ""),
                    "salmon_transcriptome": refs.get(
                        "SALMON_TRANSCRIPTOME_FASTA", ""
                    ),
                    "tx2gene": refs.get("TX2GENE_V4", ""),
                }
            )


if __name__ == "__main__":
    main()
