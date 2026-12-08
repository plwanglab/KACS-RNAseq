#!/usr/bin/env python3
"""Stage one or more paired FASTQ lanes under stable workflow filenames."""

from __future__ import annotations

import argparse
import os
import shutil
import tempfile
from pathlib import Path
from uuid import uuid4


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Symlink a single FASTQ lane or concatenate multiple gzip members "
            "without invoking a shell."
        )
    )
    parser.add_argument("-i", "--input-r1", nargs="+", required=True)
    parser.add_argument("-I", "--input-r2", nargs="+", required=True)
    parser.add_argument("-o", "--output-r1", required=True)
    parser.add_argument("-O", "--output-r2", required=True)
    return parser.parse_args()


def _validated_inputs(paths: list[str]) -> list[Path]:
    resolved: list[Path] = []
    for value in paths:
        path = Path(value).expanduser().resolve(strict=True)
        if not path.is_file():
            raise ValueError(f"FASTQ input is not a regular file: {path}")
        resolved.append(path)
    return resolved


def _atomic_symlink(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.parent / f".{destination.name}.{uuid4().hex}.tmp"
    temporary.symlink_to(source)
    os.replace(temporary, destination)


def _atomic_concatenate(sources: list[Path], destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=destination.parent,
    )
    try:
        with os.fdopen(descriptor, "wb") as output_handle:
            for source in sources:
                with source.open("rb") as input_handle:
                    shutil.copyfileobj(input_handle, output_handle, length=1024 * 1024)
        os.replace(temporary_name, destination)
    except BaseException:
        Path(temporary_name).unlink(missing_ok=True)
        raise


def stage_fastqs(sources: list[Path], destination: Path) -> None:
    if len(sources) == 1:
        _atomic_symlink(sources[0], destination)
    else:
        _atomic_concatenate(sources, destination)


def main() -> None:
    args = parse_args()
    if len(args.input_r1) != len(args.input_r2):
        raise ValueError(
            "The number of R1 and R2 FASTQ lanes must be identical "
            f"({len(args.input_r1)} != {len(args.input_r2)})"
        )

    r1_inputs = _validated_inputs(args.input_r1)
    r2_inputs = _validated_inputs(args.input_r2)
    stage_fastqs(r1_inputs, Path(args.output_r1).expanduser())
    stage_fastqs(r2_inputs, Path(args.output_r2).expanduser())


if __name__ == "__main__":
    main()
