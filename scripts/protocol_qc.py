#!/usr/bin/env python3
"""Bounded paired-FASTQ QC for an explicitly configured library protocol."""

from __future__ import annotations

import argparse
import gzip
import json
import math
from collections import Counter
from pathlib import Path
from typing import TextIO


ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
VALID_PROTOCOLS = {"r2_umi10", "standard_pe"}


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def canonical_read_name(header: str) -> str:
    if not header.startswith("@"):
        raise ValueError(f"FASTQ header does not start with '@': {header!r}")
    name = header[1:].split()[0]
    if name.endswith("/1") or name.endswith("/2"):
        name = name[:-2]
    return name


def read_record(handle: TextIO, path: Path, record_number: int):
    header = handle.readline()
    if not header:
        return None
    sequence = handle.readline()
    plus = handle.readline()
    quality = handle.readline()
    if not sequence or not plus or not quality:
        raise ValueError(
            f"Truncated FASTQ record {record_number:,} in {path}"
        )
    header = header.rstrip("\r\n")
    sequence = sequence.rstrip("\r\n").upper()
    plus = plus.rstrip("\r\n")
    quality = quality.rstrip("\r\n")
    if not plus.startswith("+"):
        raise ValueError(
            f"Malformed '+' line in FASTQ record {record_number:,} of {path}"
        )
    if len(sequence) != len(quality):
        raise ValueError(
            f"Sequence/quality length mismatch in FASTQ record "
            f"{record_number:,} of {path}: {len(sequence)} != {len(quality)}"
        )
    return header, sequence


def summarize_lengths(lengths: list[int]) -> dict[str, float | int]:
    return {
        "min": min(lengths),
        "max": max(lengths),
        "mean": sum(lengths) / len(lengths),
    }


def empirical_entropy(counts: Counter[str]) -> float:
    total = sum(counts.values())
    return -sum(
        (count / total) * math.log2(count / total)
        for count in counts.values()
    )


def inspect_pairs(
    r1_path: Path,
    r2_path: Path,
    *,
    protocol: str,
    max_pairs: int,
) -> dict:
    if protocol not in VALID_PROTOCOLS:
        raise ValueError(
            f"Unsupported protocol {protocol!r}; expected one of "
            f"{sorted(VALID_PROTOCOLS)}"
        )
    if max_pairs < 1:
        raise ValueError("max_pairs must be positive")

    r1_lengths: list[int] = []
    r2_lengths: list[int] = []
    first10: Counter[str] = Counter()
    base_counts = [Counter() for _ in range(10)]
    adapter_positions = {"R1": Counter(), "R2": Counter()}
    short_r2 = 0

    with open_text(r1_path) as r1_handle, open_text(r2_path) as r2_handle:
        for record_number in range(1, max_pairs + 1):
            r1_record = read_record(r1_handle, r1_path, record_number)
            r2_record = read_record(r2_handle, r2_path, record_number)
            if r1_record is None and r2_record is None:
                break
            if r1_record is None or r2_record is None:
                raise ValueError(
                    "Paired FASTQs contain different numbers of records within "
                    f"the first {max_pairs:,} pairs"
                )

            r1_header, r1_sequence = r1_record
            r2_header, r2_sequence = r2_record
            r1_name = canonical_read_name(r1_header)
            r2_name = canonical_read_name(r2_header)
            if r1_name != r2_name:
                raise ValueError(
                    f"Paired FASTQ name mismatch at record {record_number:,}: "
                    f"{r1_name!r} != {r2_name!r}"
                )

            r1_lengths.append(len(r1_sequence))
            r2_lengths.append(len(r2_sequence))
            if len(r2_sequence) < 10:
                short_r2 += 1
            else:
                prefix = r2_sequence[:10]
                first10[prefix] += 1
                for position, base in enumerate(prefix):
                    base_counts[position][base] += 1

            for read, sequence, adapter in (
                ("R1", r1_sequence, ADAPTER_R1),
                ("R2", r2_sequence, ADAPTER_R2),
            ):
                position = sequence.find(adapter)
                if position >= 0:
                    adapter_positions[read][position] += 1

    if not r1_lengths:
        raise ValueError("Paired FASTQs contain no reads")
    if protocol == "r2_umi10" and short_r2:
        raise ValueError(
            f"{short_r2:,} inspected R2 reads are shorter than the configured "
            "10-nt UMI"
        )

    prefix_total = sum(first10.values())
    base_composition = []
    for position, counts in enumerate(base_counts, start=1):
        denominator = sum(counts.values())
        frequencies = {
            base: counts.get(base, 0) / denominator if denominator else 0.0
            for base in ("A", "C", "G", "T", "N")
        }
        base_composition.append(
            {
                "position": position,
                "counts": dict(sorted(counts.items())),
                "frequencies": frequencies,
            }
        )

    adapter_geometry = {}
    for read in ("R1", "R2"):
        counts = adapter_positions[read]
        adapter_geometry[read] = {
            "full_adapter_matches": sum(counts.values()),
            "fraction_of_pairs": sum(counts.values()) / len(r1_lengths),
            "zero_based_start_counts": {
                str(position): count for position, count in sorted(counts.items())
            },
        }

    return {
        "schema_version": 1,
        "configured_protocol": protocol,
        "config_is_authoritative": True,
        "protocol_classification_performed": False,
        "protocol_classification_note": (
            "Sequence composition is reported for QC only and is not used to "
            "override the configured protocol."
        ),
        "max_pairs": max_pairs,
        "pairs_inspected": len(r1_lengths),
        "paired_names_valid": True,
        "read_length": {
            "R1": summarize_lengths(r1_lengths),
            "R2": summarize_lengths(r2_lengths),
        },
        "r2_first10": {
            "observed_prefixes": prefix_total,
            "unique_prefixes": len(first10),
            "empirical_entropy_bits": empirical_entropy(first10)
            if first10
            else 0.0,
            "base_composition": base_composition,
        },
        "adapter_geometry": adapter_geometry,
    }


def write_tsv(report: dict, output: Path) -> None:
    rows = [
        ("configured_protocol", report["configured_protocol"]),
        ("config_is_authoritative", "true"),
        ("protocol_classification_performed", "false"),
        ("pairs_inspected", report["pairs_inspected"]),
        ("r1_length_min", report["read_length"]["R1"]["min"]),
        ("r1_length_max", report["read_length"]["R1"]["max"]),
        ("r1_length_mean", report["read_length"]["R1"]["mean"]),
        ("r2_length_min", report["read_length"]["R2"]["min"]),
        ("r2_length_max", report["read_length"]["R2"]["max"]),
        ("r2_length_mean", report["read_length"]["R2"]["mean"]),
        ("r2_first10_unique", report["r2_first10"]["unique_prefixes"]),
        (
            "r2_first10_entropy_bits",
            report["r2_first10"]["empirical_entropy_bits"],
        ),
        (
            "r1_full_adapter_matches",
            report["adapter_geometry"]["R1"]["full_adapter_matches"],
        ),
        (
            "r2_full_adapter_matches",
            report["adapter_geometry"]["R2"]["full_adapter_matches"],
        ),
    ]
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\n")
        for key, value in rows:
            handle.write(f"{key}\t{value}\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r1", required=True, type=Path)
    parser.add_argument("--r2", required=True, type=Path)
    parser.add_argument("--protocol", required=True, choices=sorted(VALID_PROTOCOLS))
    parser.add_argument("--max-pairs", type=int, default=100_000)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--tsv", required=True, type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    report = inspect_pairs(
        args.r1,
        args.r2,
        protocol=args.protocol,
        max_pairs=args.max_pairs,
    )
    report["sample_id"] = args.sample
    report["inputs"] = {
        "R1": str(args.r1.resolve()),
        "R2": str(args.r2.resolve()),
    }
    args.json.parent.mkdir(parents=True, exist_ok=True)
    with args.json.open("w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, sort_keys=True)
        handle.write("\n")
    write_tsv(report, args.tsv)


if __name__ == "__main__":
    main()
