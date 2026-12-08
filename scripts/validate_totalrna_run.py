#!/usr/bin/env python3
"""Validate a completed r2_umi10 (UMI-deduplicated) v5 run.

Checks the run manifest, the expected per-sample outputs, BAM integrity,
quantification tables and protocol QC. Written for total-RNA runs; pass
``--expected-assay KacsRNA-seq`` to validate a KacsRNA-seq run. Optionally
compares sample/transcript inventories with an archived v4 output.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


STAR_METRIC_PATTERN = re.compile(r"^\s*(.*?)\s*\|\s*(.*?)\s*$")
UMI_METRIC_PATTERN = re.compile(r"^(.*?)\t([0-9.]+)$")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument(
        "--archived-v4",
        type=Path,
        help="Optional archived v4 total-RNA output for structural comparison",
    )
    parser.add_argument(
        "--report-dir",
        type=Path,
        help="Default: OUTPUT_DIR/validation",
    )
    parser.add_argument(
        "--samtools",
        default="samtools",
        help="samtools executable used for BAM quickcheck",
    )
    parser.add_argument(
        "--expected-assay",
        default="totalRNA",
        help="required manifest analysis.assay",
    )
    parser.add_argument(
        "--expected-batch",
        help="required manifest analysis.batch (not checked if unset)",
    )
    parser.add_argument(
        "--expected-release",
        help="required manifest analysis.release (not checked if unset)",
    )
    parser.add_argument(
        "--skip-homology",
        action="store_true",
        help="run used enable_homology_quant: false",
    )
    return parser.parse_args()


def load_json(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def parse_number(value: str):
    normalized = value.strip().replace(",", "")
    if normalized.endswith("%"):
        normalized = normalized[:-1]
    try:
        return int(normalized)
    except ValueError:
        try:
            return float(normalized)
        except ValueError:
            return value.strip()


def parse_star_metrics(path: Path) -> dict:
    metrics = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            match = STAR_METRIC_PATTERN.match(line.rstrip("\n"))
            if match:
                metrics[match.group(1).strip()] = parse_number(match.group(2))
    return metrics


def parse_umi_metrics(path: Path) -> dict:
    metrics = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            match = UMI_METRIC_PATTERN.match(line.rstrip("\n"))
            if match:
                metrics[match.group(1).strip()] = parse_number(match.group(2))
    return metrics


def load_name_set(path: Path) -> tuple[set[str], int]:
    names: set[str] = set()
    row_count = 0
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or "Name" not in reader.fieldnames:
            raise ValueError(f"Quantification table has no Name column: {path}")
        for row in reader:
            name = row["Name"]
            if not name:
                raise ValueError(f"Blank Name value in {path}")
            names.add(name)
            row_count += 1
    if not row_count:
        raise ValueError(f"Quantification table has no records: {path}")
    if len(names) != row_count:
        raise ValueError(f"Duplicate Name values in quantification table: {path}")
    return names, row_count


def expected_sample_files(
    output_dir: Path, sample: str, homology: bool = True
) -> list[Path]:
    alignment = output_dir / "alignment_STAR.treatment" / sample
    quant = output_dir / "quant_STAR-salmon.treatment.v5" / sample
    counts = output_dir / "featureCounts_STAR_gene.treatment" / sample
    stats = output_dir / "stats_and_qc.treatment" / sample
    matrix = output_dir / "computeMatrix.treatment" / sample
    protocol = output_dir / "protocol_qc" / sample

    paths = [
        alignment / f"{sample}.rmdup.bam",
        alignment / f"{sample}.rmdup.bam.bai",
        alignment / f"{sample}.transcriptome.rmdup.v5.bam",
        alignment / f"{sample}.insertSizeMetrics.txt",
        alignment / f"{sample}.rmdup.CPM.fwd.bw",
        alignment / f"{sample}.rmdup.CPM.rev.bw",
        quant / "quant.sf",
        quant / "quant.genes.sf",
        counts / f"{sample}.gene.fractional.counts",
        counts / f"{sample}.gene.fractional.counts.summary",
        counts / f"{sample}.gene.unique.counts",
        counts / f"{sample}.gene.unique.counts.summary",
        matrix / f"{sample}.CPM.gene.mtx.gz",
        protocol / f"{sample}.protocol_qc.json",
        protocol / f"{sample}.protocol_qc.tsv",
        stats / f"{sample}.counts.small_RNA.txt",
        stats / f"{sample}.counts.chrM.txt",
        stats / f"{sample}.read_distribution.txt",
        stats / f"{sample}.transcript.insert_size.parquet",
        stats / f"{sample}.splice_site_count.txt",
        stats / f"{sample}.expressed_regions.bed.gz",
    ]
    if homology:
        paths.extend(
            [quant / "quant.homology100.sf", quant / "quant.homology95.sf"]
        )
    paths.extend(
        stats
        / f"{sample}.{target}.R2_start.{primary}.collapsed.{extension}"
        for target in ("genome", "tx")
        for primary in ("primary", "all")
        for extension in ("bed.gz", "bed.gz.tbi")
    )
    return paths


def quickcheck(samtools: str, paths: list[Path]) -> tuple[bool, str]:
    if any(not path.is_file() for path in paths):
        return False, "input BAM missing"
    result = subprocess.run(
        [samtools, "quickcheck", "-v", *(str(path) for path in paths)],
        check=False,
        capture_output=True,
        text=True,
    )
    message = (result.stdout + result.stderr).strip()
    return result.returncode == 0, message


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def compare_with_v4(
    output_dir: Path,
    archived_v4: Path,
    samples: list[str],
    report_dir: Path,
) -> dict:
    v4_quant_root = archived_v4 / "quant_STAR-salmon.treatment"
    v5_quant_root = output_dir / "quant_STAR-salmon.treatment.v5"
    v4_samples = (
        {path.name for path in v4_quant_root.iterdir() if path.is_dir()}
        if v4_quant_root.is_dir()
        else set()
    )
    expected_samples = set(samples)
    rows = []

    for sample in samples:
        row = {
            "sample_id": sample,
            "v4_sample_present": sample in v4_samples,
            "v5_sample_present": (v5_quant_root / sample).is_dir(),
        }
        for label, filename in (
            ("transcript", "quant.sf"),
            ("gene", "quant.genes.sf"),
        ):
            v4_path = v4_quant_root / sample / filename
            v5_path = v5_quant_root / sample / filename
            if v4_path.is_file() and v5_path.is_file():
                v4_names, v4_rows = load_name_set(v4_path)
                v5_names, v5_rows = load_name_set(v5_path)
                row.update(
                    {
                        f"v4_{label}_rows": v4_rows,
                        f"v5_{label}_rows": v5_rows,
                        f"shared_{label}_ids": len(v4_names & v5_names),
                        f"v4_only_{label}_ids": len(v4_names - v5_names),
                        f"v5_only_{label}_ids": len(v5_names - v4_names),
                    }
                )
            else:
                row.update(
                    {
                        f"v4_{label}_rows": "",
                        f"v5_{label}_rows": "",
                        f"shared_{label}_ids": "",
                        f"v4_only_{label}_ids": "",
                        f"v5_only_{label}_ids": "",
                    }
                )
        rows.append(row)

    fieldnames = [
        "sample_id",
        "v4_sample_present",
        "v5_sample_present",
        "v4_transcript_rows",
        "v5_transcript_rows",
        "shared_transcript_ids",
        "v4_only_transcript_ids",
        "v5_only_transcript_ids",
        "v4_gene_rows",
        "v5_gene_rows",
        "shared_gene_ids",
        "v4_only_gene_ids",
        "v5_only_gene_ids",
    ]
    report_path = report_dir / "v4_v5_structural_comparison.tsv"
    write_tsv(report_path, rows, fieldnames)
    return {
        "informational_only": True,
        "report": str(report_path.resolve()),
        "v4_sample_count": len(v4_samples),
        "v5_sample_count": len(expected_samples),
        "shared_samples": len(v4_samples & expected_samples),
        "v4_only_samples": sorted(v4_samples - expected_samples),
        "v5_only_samples": sorted(expected_samples - v4_samples),
    }


def validate_manifest(
    manifest: dict,
    assay: str = "totalRNA",
    batch: str | None = None,
    release: str | None = None,
) -> list[str]:
    errors = []
    expectations = {
        ("analysis", "assay"): assay,
        ("library", "protocol"): "r2_umi10",
        ("library", "deduplication"): "UMICollapse",
    }
    if batch is not None:
        expectations[("analysis", "batch")] = batch
    if release is not None:
        expectations[("analysis", "release")] = release
    for (section, key), expected in expectations.items():
        observed = manifest.get(section, {}).get(key)
        if observed != expected:
            errors.append(
                f"manifest {section}.{key}: expected {expected!r}, "
                f"observed {observed!r}"
            )
    if manifest.get("library", {}).get("strandedness", {}).get(
        "featurecounts_strand"
    ) != 2:
        errors.append("manifest featurecounts_strand is not 2")
    return errors


def main() -> None:
    args = parse_args()
    output_dir = args.output_dir.resolve()
    report_dir = (
        args.report_dir.resolve()
        if args.report_dir
        else output_dir / "validation"
    )
    report_dir.mkdir(parents=True, exist_ok=True)

    samtools = shutil.which(args.samtools)
    if samtools is None:
        raise FileNotFoundError(f"Cannot find samtools executable: {args.samtools}")

    manifest_path = output_dir / "run_manifest.json"
    manifest_tsv = output_dir / "run_manifest.tsv"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Run manifest does not exist: {manifest_path}")
    manifest = load_json(manifest_path)
    samples = [row["sample_id"] for row in manifest.get("samples", [])]
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Run manifest has no samples or duplicate sample IDs")

    manifest_errors = validate_manifest(
        manifest,
        assay=args.expected_assay,
        batch=args.expected_batch,
        release=args.expected_release,
    )
    if not manifest_tsv.is_file() or manifest_tsv.stat().st_size == 0:
        manifest_errors.append(f"missing/empty manifest TSV: {manifest_tsv}")

    sample_rows = []
    all_missing: list[str] = []
    quickcheck_errors: list[str] = []
    quant_errors: list[str] = []
    protocol_errors: list[str] = []

    for sample in samples:
        expected = expected_sample_files(
            output_dir, sample, homology=not args.skip_homology
        )
        missing = [
            str(path.relative_to(output_dir))
            for path in expected
            if not path.is_file() or path.stat().st_size == 0
        ]
        all_missing.extend(f"{sample}: {path}" for path in missing)

        alignment = output_dir / "alignment_STAR.treatment" / sample
        genomic_bam = alignment / f"{sample}.rmdup.bam"
        transcriptome_bam = alignment / f"{sample}.transcriptome.rmdup.v5.bam"
        genomic_ok, genomic_message = quickcheck(samtools, [genomic_bam])
        transcriptome_ok, transcriptome_message = quickcheck(
            samtools, [transcriptome_bam]
        )
        if not genomic_ok:
            quickcheck_errors.append(
                f"{sample} genomic BAM: {genomic_message or 'quickcheck failed'}"
            )
        if not transcriptome_ok:
            quickcheck_errors.append(
                f"{sample} transcriptome BAM: "
                f"{transcriptome_message or 'quickcheck failed'}"
            )

        quant_dir = output_dir / "quant_STAR-salmon.treatment.v5" / sample
        quant_counts = {
            "quant_transcript_rows": "",
            "quant_gene_rows": "",
            "homology100_rows": "",
            "homology95_rows": "",
        }
        quant_tables = [
            ("quant_transcript_rows", "quant.sf"),
            ("quant_gene_rows", "quant.genes.sf"),
        ]
        if not args.skip_homology:
            quant_tables += [
                ("homology100_rows", "quant.homology100.sf"),
                ("homology95_rows", "quant.homology95.sf"),
            ]
        for field, filename in quant_tables:
            try:
                _, quant_counts[field] = load_name_set(quant_dir / filename)
            except (OSError, ValueError) as exc:
                quant_errors.append(f"{sample}: {exc}")

        star_metrics = {}
        umi_metrics = {}
        star_log = alignment / f"{sample}.Log.final.out"
        umi_log = alignment / f"{sample}.umicollapse_rmdup.log"
        if star_log.is_file():
            star_metrics = parse_star_metrics(star_log)
        if umi_log.is_file():
            umi_metrics = parse_umi_metrics(umi_log)

        protocol_path = (
            output_dir
            / "protocol_qc"
            / sample
            / f"{sample}.protocol_qc.json"
        )
        protocol = load_json(protocol_path) if protocol_path.is_file() else {}
        protocol_expectations = {
            "sample_id": sample,
            "configured_protocol": "r2_umi10",
            "config_is_authoritative": True,
            "protocol_classification_performed": False,
            "paired_names_valid": True,
            "pairs_inspected": 100_000,
        }
        for key, expected_value in protocol_expectations.items():
            observed_value = protocol.get(key)
            if observed_value != expected_value:
                protocol_errors.append(
                    f"{sample} protocol QC {key}: expected "
                    f"{expected_value!r}, observed {observed_value!r}"
                )
        mapped_before_dedup = umi_metrics.get("Number of unremoved reads", "")
        reads_after_dedup = umi_metrics.get(
            "Number of reads after deduplicating", ""
        )
        duplicate_reads_removed = ""
        duplicate_removal_pct = ""
        if isinstance(mapped_before_dedup, int) and isinstance(
            reads_after_dedup, int
        ):
            duplicate_reads_removed = mapped_before_dedup - reads_after_dedup
            duplicate_removal_pct = (
                100 * duplicate_reads_removed / mapped_before_dedup
                if mapped_before_dedup
                else 0.0
            )

        sample_rows.append(
            {
                "sample_id": sample,
                "expected_files": len(expected),
                "present_files": len(expected) - len(missing),
                "missing_files": ";".join(missing),
                "genomic_bam_quickcheck": genomic_ok,
                "transcriptome_bam_quickcheck": transcriptome_ok,
                **quant_counts,
                "star_input_reads": star_metrics.get(
                    "Number of input reads", ""
                ),
                "uniquely_mapped_reads": star_metrics.get(
                    "Uniquely mapped reads number", ""
                ),
                "uniquely_mapped_pct": star_metrics.get(
                    "Uniquely mapped reads %", ""
                ),
                "multimapped_reads": star_metrics.get(
                    "Number of reads mapped to multiple loci", ""
                ),
                "multimapped_pct": star_metrics.get(
                    "% of reads mapped to multiple loci", ""
                ),
                "mapped_before_dedup": mapped_before_dedup,
                "reads_after_dedup": reads_after_dedup,
                "duplicate_reads_removed": duplicate_reads_removed,
                "duplicate_removal_pct": duplicate_removal_pct,
                "protocol_pairs_inspected": protocol.get(
                    "pairs_inspected", ""
                ),
                "r2_first10_unique": protocol.get("r2_first10", {}).get(
                    "unique_prefixes", ""
                ),
                "r2_first10_entropy_bits": protocol.get(
                    "r2_first10", {}
                ).get("empirical_entropy_bits", ""),
            }
        )

    sample_fieldnames = [
        "sample_id",
        "expected_files",
        "present_files",
        "missing_files",
        "genomic_bam_quickcheck",
        "transcriptome_bam_quickcheck",
        "quant_transcript_rows",
        "quant_gene_rows",
        "homology100_rows",
        "homology95_rows",
        "star_input_reads",
        "uniquely_mapped_reads",
        "uniquely_mapped_pct",
        "multimapped_reads",
        "multimapped_pct",
        "mapped_before_dedup",
        "reads_after_dedup",
        "duplicate_reads_removed",
        "duplicate_removal_pct",
        "protocol_pairs_inspected",
        "r2_first10_unique",
        "r2_first10_entropy_bits",
    ]
    sample_report_path = report_dir / "validation_summary.tsv"
    write_tsv(sample_report_path, sample_rows, sample_fieldnames)

    v4_comparison = None
    if args.archived_v4:
        v4_comparison = compare_with_v4(
            output_dir,
            args.archived_v4.resolve(),
            samples,
            report_dir,
        )

    passed = not (
        manifest_errors
        or all_missing
        or quickcheck_errors
        or quant_errors
        or protocol_errors
    )
    report = {
        "schema_version": 1,
        "status": "pass" if passed else "fail",
        "validated_at_utc": datetime.now(timezone.utc).isoformat(),
        "output_dir": str(output_dir),
        "sample_count": len(samples),
        "samtools": samtools,
        "sample_report": str(sample_report_path.resolve()),
        "manifest_errors": manifest_errors,
        "missing_files": all_missing,
        "bam_quickcheck_errors": quickcheck_errors,
        "quantification_errors": quant_errors,
        "protocol_qc_errors": protocol_errors,
        "v4_comparison": v4_comparison,
    }
    json_report_path = report_dir / "validation_summary.json"
    with json_report_path.open("w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, sort_keys=True)
        handle.write("\n")

    print(
        f"Validation {report['status']}: {len(samples)} samples; "
        f"{len(all_missing)} missing files; "
        f"{len(quickcheck_errors)} BAM errors; "
        f"{len(quant_errors)} quantification errors; "
        f"{len(protocol_errors)} protocol-QC errors"
    )
    print(f"Summary: {json_report_path}")
    if not passed:
        sys.exit(1)


if __name__ == "__main__":
    main()
