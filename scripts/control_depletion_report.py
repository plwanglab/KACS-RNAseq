#!/usr/bin/env python3
"""Validate paired control-depleted FASTQs and report retention."""

from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path


INPUT_READS_PATTERN = re.compile(
    r"^\s*Number of input reads\s*\|\s*([0-9,]+)\s*$"
)


def canonical_name(header: str) -> str:
    if not header.startswith("@"):
        raise ValueError(f"Malformed FASTQ header: {header!r}")
    name = header[1:].split()[0]
    if name.endswith("/1") or name.endswith("/2"):
        name = name[:-2]
    return name


def input_pair_count(star_log: Path) -> int:
    with star_log.open(encoding="utf-8") as handle:
        for line in handle:
            match = INPUT_READS_PATTERN.match(line.rstrip("\n"))
            if match:
                return int(match.group(1).replace(",", ""))
    raise ValueError(f"Could not find 'Number of input reads' in {star_log}")


def validate_paired_fastqs(r1: Path, r2: Path) -> int:
    pairs = 0
    with gzip.open(r1, "rt", encoding="utf-8") as first, gzip.open(
        r2, "rt", encoding="utf-8"
    ) as second:
        while True:
            blocks = []
            for handle, path in ((first, r1), (second, r2)):
                header = handle.readline()
                if not header:
                    blocks.append(None)
                    continue
                sequence = handle.readline()
                plus = handle.readline()
                quality = handle.readline()
                if not sequence or not plus or not quality:
                    raise ValueError(
                        f"Truncated FASTQ record {pairs + 1:,} in {path}"
                    )
                if not plus.startswith("+"):
                    raise ValueError(
                        f"Malformed FASTQ '+' line {pairs + 1:,} in {path}"
                    )
                if len(sequence.rstrip()) != len(quality.rstrip()):
                    raise ValueError(
                        f"Sequence/quality length mismatch at pair "
                        f"{pairs + 1:,} in {path}"
                    )
                blocks.append(header.rstrip())
            if blocks == [None, None]:
                break
            if blocks[0] is None or blocks[1] is None:
                raise ValueError(
                    "Control-depleted R1/R2 FASTQs contain different numbers "
                    "of records"
                )
            if canonical_name(blocks[0]) != canonical_name(blocks[1]):
                raise ValueError(
                    f"Control-depleted paired names differ at pair {pairs + 1:,}: "
                    f"{blocks[0]!r} versus {blocks[1]!r}"
                )
            pairs += 1
    return pairs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--star-log", required=True, type=Path)
    parser.add_argument("--r1", required=True, type=Path)
    parser.add_argument("--r2", required=True, type=Path)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--target-genome", required=True)
    parser.add_argument("--control-genome", required=True)
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--tsv", required=True, type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    total = input_pair_count(args.star_log)
    retained = validate_paired_fastqs(args.r1, args.r2)
    if retained > total:
        raise ValueError(
            f"Retained pair count ({retained:,}) exceeds STAR input count "
            f"({total:,})"
        )
    removed = total - retained
    report = {
        "schema_version": 1,
        "sample_id": args.sample,
        "target_genome": args.target_genome,
        "control_genome": args.control_genome,
        "selection": "both_mates_unmapped",
        "sam_flag_requirement": 12,
        "input_pairs": total,
        "retained_pairs": retained,
        "removed_pairs": removed,
        "retained_fraction": retained / total if total else 0.0,
        "paired_names_valid": True,
        "R1": str(args.r1.resolve()),
        "R2": str(args.r2.resolve()),
    }
    args.json.parent.mkdir(parents=True, exist_ok=True)
    with args.json.open("w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, sort_keys=True)
        handle.write("\n")
    with args.tsv.open("w", encoding="utf-8") as handle:
        handle.write(
            "sample_id\ttarget_genome\tcontrol_genome\tselection\t"
            "input_pairs\tretained_pairs\tremoved_pairs\tretained_fraction\t"
            "paired_names_valid\n"
        )
        handle.write(
            f"{args.sample}\t{args.target_genome}\t{args.control_genome}\t"
            f"both_mates_unmapped\t{total}\t{retained}\t{removed}\t"
            f"{report['retained_fraction']:.12g}\ttrue\n"
        )


if __name__ == "__main__":
    main()
