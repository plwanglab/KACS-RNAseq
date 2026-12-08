#!/usr/bin/env python3
"""Split an alignment BAM into forward- and reverse-transcript strands."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path


PAIRED_EXPRESSIONS = {
    "FR": (
        "(flag & 99) == 99 || (flag & 147) == 147",
        "(flag & 83) == 83 || (flag & 163) == 163",
    ),
    "RF": (
        "(flag & 83) == 83 || (flag & 163) == 163",
        "(flag & 99) == 99 || (flag & 147) == 147",
    ),
}


def build_view_commands(
    bam: Path,
    prefix: Path,
    *,
    libtype: str,
    threads: int,
) -> tuple[list[str], list[str]]:
    common = ["samtools", "view", "-b", "-@", str(threads)]
    outputs = (Path(f"{prefix}.fwd.bam"), Path(f"{prefix}.rev.bam"))
    if libtype in PAIRED_EXPRESSIONS:
        filters = [
            ["-e", expression] for expression in PAIRED_EXPRESSIONS[libtype]
        ]
    elif libtype == "F":
        filters = [["-F", "16"], ["-f", "16"]]
    elif libtype == "R":
        filters = [["-f", "16"], ["-F", "16"]]
    else:
        raise ValueError(f"Unsupported library type: {libtype}")

    commands = []
    for filter_args, output in zip(filters, outputs, strict=True):
        commands.append(
            [*common, *filter_args, str(bam), "-o", str(output)]
        )
    return commands[0], commands[1]


def split_bam(
    bam: Path,
    prefix: Path,
    *,
    libtype: str,
    threads: int,
) -> tuple[Path, Path]:
    if threads < 1:
        raise ValueError("threads must be at least 1")
    bam = bam.expanduser().resolve(strict=True)
    prefix = prefix.expanduser()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    outputs = (Path(f"{prefix}.fwd.bam"), Path(f"{prefix}.rev.bam"))

    for command, output in zip(
        build_view_commands(bam, prefix, libtype=libtype, threads=threads),
        outputs,
        strict=True,
    ):
        subprocess.run(command, check=True)
        subprocess.run(
            ["samtools", "index", "-@", str(threads), str(output)],
            check=True,
        )
    return outputs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("bam", type=Path)
    parser.add_argument(
        "--libtype",
        "-l",
        choices=("RF", "FR", "R", "F"),
        required=True,
    )
    parser.add_argument("--prefix", "-p", type=Path, required=True)
    parser.add_argument("--threads", "-j", type=int, default=8)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    split_bam(
        args.bam,
        args.prefix,
        libtype=args.libtype,
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
