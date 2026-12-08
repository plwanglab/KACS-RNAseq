#!/usr/bin/env python3
"""Write a fractional (1/NH) coverage bigwig for one strand-split BAM.

Every mapped, non-supplementary alignment record adds 1/NH over its aligned
blocks (pysam ``get_blocks()``, so N and D gaps receive no coverage). A mate
aligned to NH loci therefore carries a total weight of 1, spread evenly over
its copies, and the two mates of a pair are counted separately, as bamCoverage
did. Values are multiplied by ``--scale-factor`` (1e6 / primary mapped mates
for CPM tracks). Blacklisted bases are set to zero and only nonzero runs are
written, at 1-bp resolution.

Uncovered and blacklisted bases have no data (read them as 0, e.g. with
computeMatrix --missingDataAsZero). A track with no signal gets one 0-valued
entry so that bigWigToBedGraph and computeMatrix can read it.

Weights are accumulated as integers in units of 2**-30 so that coverage sums
are exact and uncovered bases are exactly zero; 1/NH is exact for NH that are
powers of two and otherwise rounded by less than 1e-9.
"""

from __future__ import annotations

import argparse
import logging
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyBigWig
import pysam


WEIGHT_UNITS = 2**30
FLUSH_BLOCKS = 1_000_000
RUN_CHUNK = 2**24

logger = logging.getLogger("fractional_coverage")


def read_blacklist(path: Path | None) -> dict[str, list[tuple[int, int]]]:
    """Load BED intervals (0-based, half-open) keyed by chromosome.

    Parameters
    ----------
    path : Path or None
        BED file; ``None`` disables blacklisting.

    Returns
    -------
    dict[str, list[tuple[int, int]]]
        Intervals per chromosome.
    """
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    if path is None:
        return intervals
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            intervals[fields[0]].append((int(fields[1]), int(fields[2])))
    return intervals


def chromosome_coverage(
    bam: pysam.AlignmentFile, chrom: str, length: int
) -> tuple[np.ndarray, int, float]:
    """Accumulate fractional coverage for one chromosome.

    Parameters
    ----------
    bam : pysam.AlignmentFile
        Indexed BAM opened for reading.
    chrom : str
        Reference name.
    length : int
        Reference length.

    Returns
    -------
    coverage : np.ndarray
        int64 per-base coverage in units of ``1 / WEIGHT_UNITS``.
    n_records : int
        Alignment records used.
    read_weight : float
        Sum of 1/NH over the records used.

    Raises
    ------
    ValueError
        If a used record has no positive NH tag.
    """
    diff = np.zeros(length + 1, dtype=np.int64)
    weight_of: dict[int, int] = {}
    starts: list[int] = []
    ends: list[int] = []
    weights: list[int] = []
    n_records = 0
    weight_units_total = 0

    def flush() -> None:
        if starts:
            values = np.asarray(weights, dtype=np.int64)
            np.add.at(diff, np.asarray(starts, dtype=np.int64), values)
            np.subtract.at(diff, np.asarray(ends, dtype=np.int64), values)
            starts.clear()
            ends.clear()
            weights.clear()

    for read in bam.fetch(chrom):
        if read.is_unmapped or read.is_supplementary:
            continue
        if not read.has_tag("NH"):
            raise ValueError(
                f"Alignment record {read.query_name!r} at {chrom}:"
                f"{read.reference_start + 1} has no NH tag"
            )
        nh = read.get_tag("NH")
        weight = weight_of.get(nh)
        if weight is None:
            if nh < 1:
                raise ValueError(
                    f"Alignment record {read.query_name!r} has NH={nh}"
                )
            weight = round(WEIGHT_UNITS / nh)
            weight_of[nh] = weight
        n_records += 1
        weight_units_total += weight
        for start, end in read.get_blocks():
            starts.append(start)
            ends.append(end)
            weights.append(weight)
        if len(starts) >= FLUSH_BLOCKS:
            flush()
    flush()

    np.cumsum(diff, out=diff)
    return diff[:length], n_records, weight_units_total / WEIGHT_UNITS


def nonzero_runs(
    coverage: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return start, end and value of constant nonzero runs.

    Runs are split at ``RUN_CHUNK`` boundaries to bound memory; adjacent
    entries may therefore share a value.

    Parameters
    ----------
    coverage : np.ndarray
        Per-base integer coverage.

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray]
        Run starts, ends (exclusive) and integer values.
    """
    run_starts, run_ends, run_values = [], [], []
    for offset in range(0, len(coverage), RUN_CHUNK):
        block = coverage[offset : offset + RUN_CHUNK]
        if not block.any():
            continue
        change = np.flatnonzero(block[1:] != block[:-1]) + 1
        starts = np.concatenate(([0], change))
        ends = np.concatenate((change, [len(block)]))
        values = block[starts]
        keep = values != 0
        run_starts.append(starts[keep] + offset)
        run_ends.append(ends[keep] + offset)
        run_values.append(values[keep])
    if not run_starts:
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty, empty
    return (
        np.concatenate(run_starts),
        np.concatenate(run_ends),
        np.concatenate(run_values),
    )


def write_fractional_coverage(
    bam_path: Path,
    output: Path,
    scale_factor: float,
    blacklist: Path | None = None,
) -> dict[str, float]:
    """Compute fractional coverage for every reference and write a bigwig.

    Parameters
    ----------
    bam_path : Path
        Coordinate-sorted, indexed BAM with NH tags.
    output : Path
        Output bigwig path.
    scale_factor : float
        Multiplier applied to the fractional coverage.
    blacklist : Path or None
        Optional BED of regions set to zero.

    Returns
    -------
    dict[str, float]
        Totals: records used, summed read weight and signal integral.
    """
    blacklist_intervals = read_blacklist(blacklist)
    unit_scale = scale_factor / WEIGHT_UNITS
    totals = {"records": 0, "read_weight": 0.0, "integral": 0.0}
    n_entries = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        header = list(zip(bam.references, bam.lengths))
        bigwig = pyBigWig.open(str(output), "w")
        try:
            bigwig.addHeader(header, maxZooms=10)
            for chrom, length in header:
                tic = time.time()
                coverage, n_records, read_weight = chromosome_coverage(
                    bam, chrom, length
                )
                if n_records == 0:
                    continue
                for start, end in blacklist_intervals.get(chrom, []):
                    coverage[max(start, 0) : min(end, length)] = 0
                starts, ends, values = nonzero_runs(coverage)
                integral = float(coverage.sum(dtype=np.float64)) * unit_scale
                if len(starts):
                    bigwig.addEntries(
                        [chrom] * len(starts),
                        starts,
                        ends=ends,
                        values=values * unit_scale,
                    )
                    n_entries += len(starts)
                totals["records"] += n_records
                totals["read_weight"] += read_weight
                totals["integral"] += integral
                logger.info(
                    "%s: records=%d read_weight=%.3f runs=%d integral=%.6g "
                    "(%.1fs)",
                    chrom,
                    n_records,
                    read_weight,
                    len(starts),
                    integral,
                    time.time() - tic,
                )
            if n_entries == 0 and header:
                # An index-less bigwig breaks bigWigToBedGraph/computeMatrix.
                bigwig.addEntries([header[0][0]], [0], ends=[1], values=[0.0])
                logger.warning("no signal; wrote one 0-valued entry")
        finally:
            bigwig.close()
    return totals


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("bam", type=Path, help="strand-split, indexed BAM")
    parser.add_argument(
        "--scale-factor",
        type=float,
        required=True,
        help="multiplier, e.g. 1e6 / primary mapped mates for CPM",
    )
    parser.add_argument(
        "--blacklist", type=Path, help="BED of regions set to zero"
    )
    parser.add_argument(
        "--output", "-o", type=Path, required=True, help="output bigwig"
    )
    return parser.parse_args()


def main() -> None:
    """Command-line entry point."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    args = parse_args()
    logger.info("command: %s", " ".join(sys.argv))
    logger.info("cwd: %s", os.getcwd())
    tic = time.time()
    totals = write_fractional_coverage(
        args.bam,
        args.output,
        args.scale_factor,
        blacklist=args.blacklist,
    )
    logger.info(
        "total: records=%d read_weight=%.3f integral=%.6g",
        totals["records"],
        totals["read_weight"],
        totals["integral"],
    )
    logger.info("done in %.1fs: %s", time.time() - tic, args.output)


if __name__ == "__main__":
    main()
