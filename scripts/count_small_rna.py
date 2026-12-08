#!/usr/bin/env python3
"""Summarize canonical Salmon gene counts by selected RNA biotype."""

from __future__ import annotations

import argparse
import csv
import math
import os
import tempfile
from collections import defaultdict
from pathlib import Path


GENE_TYPES = ("tRNA", "snoRNA", "snRNA", "protein_coding")


def load_gene_types(path: Path) -> dict[str, set[str]]:
    genes: dict[str, set[str]] = defaultdict(set)
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or "gene_type" not in reader.fieldnames:
            raise ValueError(f"Annotation lacks a gene_type column: {path}")
        gene_id_column = reader.fieldnames[0]
        for row in reader:
            gene_type = row.get("gene_type", "")
            gene_id = row.get(gene_id_column, "")
            if gene_type in GENE_TYPES and gene_id:
                genes[gene_type].add(gene_id)
    return genes


def load_num_reads(path: Path) -> dict[str, float]:
    values: dict[str, float] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"Salmon table has no header: {path}")
        name_column = "Name" if "Name" in reader.fieldnames else reader.fieldnames[0]
        if "NumReads" not in reader.fieldnames:
            raise ValueError(f"Salmon table lacks NumReads: {path}")
        for row in reader:
            name = row[name_column]
            if name in values:
                raise ValueError(f"Duplicate Salmon gene identifier {name!r}: {path}")
            values[name] = float(row["NumReads"])
    return values


def summarize(
    annotation: Path,
    quant: Path,
    *,
    sample: str,
) -> list[tuple[str, str, float]]:
    genes = load_gene_types(annotation)
    counts = load_num_reads(quant)
    return [
        (
            sample,
            gene_type,
            math.fsum(counts[gene_id] for gene_id in genes[gene_type] if gene_id in counts),
        )
        for gene_type in GENE_TYPES
    ]


def write_summary(rows: list[tuple[str, str, float]], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{output.name}.",
        suffix=".tmp",
        dir=output.parent,
        text=True,
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerows(rows)
        os.replace(temporary_name, output)
    except BaseException:
        Path(temporary_name).unlink(missing_ok=True)
        raise


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--annotation", type=Path, required=True)
    parser.add_argument("--quant", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    write_summary(
        summarize(args.annotation, args.quant, sample=args.sample),
        args.output,
    )


if __name__ == "__main__":
    main()
