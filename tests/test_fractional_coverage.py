#!/usr/bin/env python3
"""Exact per-base checks for the fractional (1/NH) coverage bigwig."""

from __future__ import annotations

import importlib.util
import math
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import pyBigWig
    import pysam
except ImportError:  # pragma: no cover - exercised only in minimal environments
    pyBigWig = None
    pysam = None


PIPELINE_DIR = Path(__file__).resolve().parent.parent
SCRIPT = PIPELINE_DIR / "scripts" / "fractional_coverage.py"
CHROMS = (("chr1", 100), ("chr2", 50), ("chrEmpty", 30))

# (name, chrom, 0-based pos, cigar, NH, flag); flag 256 = secondary,
# 2048 = supplementary, 4 = unmapped.
RECORDS = (
    ("unique", "chr1", 10, "10M", 1, 0),
    ("spliced", "chr1", 15, "5M10N5M", 2, 0),
    ("spliced", "chr1", 60, "5M", 2, 256),
    ("deletion", "chr1", 18, "4M2D4M", 4, 0),
    ("deletion", "chr1", 40, "8M", 4, 256),
    ("deletion", "chr2", 5, "8M", 4, 256),
    ("deletion", "chr2", 20, "3M1I4M", 4, 256),
    ("supplementary", "chr1", 70, "5M", 1, 2048),
    ("triple", "chr2", 30, "6M", 3, 0),
)
BLACKLIST = (("chr1", 16, 18),)


def load_script():
    spec = importlib.util.spec_from_file_location("fractional_coverage", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_bam(
    path: Path, *, drop_nh: bool = False, records: tuple = RECORDS
) -> None:
    """Write and index a coordinate-sorted BAM holding ``records``."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": length} for name, length in CHROMS],
    }
    names = [name for name, _ in CHROMS]
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as handle:
        for index, (name, chrom, pos, cigar, nh, flag) in enumerate(records):
            record = pysam.AlignedSegment(handle.header)
            record.query_name = name
            record.flag = flag
            record.reference_id = names.index(chrom)
            record.reference_start = pos
            record.cigarstring = cigar
            length = record.infer_query_length()
            record.query_sequence = "A" * length
            record.query_qualities = pysam.qualitystring_to_array("I" * length)
            record.mapping_quality = 255 if nh == 1 else 3
            if not (drop_nh and index == 0):
                record.set_tag("NH", nh)
            handle.write(record)
        if not records:
            handle.close()
            pysam.sort("-o", str(path), str(unsorted))
            pysam.index(str(path))
            return
        unmapped = pysam.AlignedSegment(handle.header)
        unmapped.query_name = "unmapped"
        unmapped.flag = 4
        unmapped.reference_id = 0
        unmapped.reference_start = 80
        unmapped.query_sequence = "A" * 5
        unmapped.query_qualities = pysam.qualitystring_to_array("I" * 5)
        handle.write(unmapped)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))


def expected_coverage(scale: float) -> dict[str, list[float]]:
    """Brute-force per-base expectation from ``RECORDS`` and ``BLACKLIST``."""
    coverage = {name: [0.0] * length for name, length in CHROMS}
    for _, chrom, pos, cigar, nh, flag in RECORDS:
        if flag & (4 | 2048):
            continue
        reference = pos
        for length, operation in _parse_cigar(cigar):
            if operation in "M=X":
                for base in range(reference, reference + length):
                    coverage[chrom][base] += 1 / nh
            if operation in "MDN=X":
                reference += length
    for chrom, start, end in BLACKLIST:
        for base in range(start, end):
            coverage[chrom][base] = 0.0
    return {
        chrom: [value * scale for value in values]
        for chrom, values in coverage.items()
    }


def _float32(value: float) -> float:
    return struct.unpack("f", struct.pack("f", value))[0]


def _parse_cigar(cigar: str) -> list[tuple[int, str]]:
    operations = []
    number = ""
    for character in cigar:
        if character.isdigit():
            number += character
        else:
            operations.append((int(number), character))
            number = ""
    return operations


@unittest.skipUnless(
    pysam is not None and pyBigWig is not None,
    "pysam and pyBigWig are required for the fractional coverage test",
)
class FractionalCoverageTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        self.blacklist = self.root / "blacklist.bed"
        self.blacklist.write_text(
            "".join(f"{c}\t{s}\t{e}\n" for c, s, e in BLACKLIST),
            encoding="utf-8",
        )

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def run_script(self, bam: Path, output: Path, scale: float):
        return subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                str(bam),
                "--scale-factor",
                str(scale),
                "--blacklist",
                str(self.blacklist),
                "--output",
                str(output),
            ],
            check=False,
            capture_output=True,
            text=True,
        )

    def test_per_base_values_match_fractional_weights(self) -> None:
        bam = self.root / "input.bam"
        output = self.root / "coverage.bw"
        write_bam(bam)
        scale = 2.0
        result = self.run_script(bam, output, scale)
        self.assertEqual(result.returncode, 0, result.stderr)

        # bigwig stores float32; dyadic weights (NH=1/2/4) are exact there.
        expected = {
            chrom: [_float32(value) for value in values]
            for chrom, values in expected_coverage(scale).items()
        }
        with pyBigWig.open(str(output)) as bigwig:
            self.assertEqual(bigwig.chroms(), dict(CHROMS))
            for chrom, length in CHROMS:
                observed = [
                    0.0 if math.isnan(value) else value
                    for value in bigwig.values(chrom, 0, length)
                ]
                self.assertEqual(observed, expected[chrom], chrom)
            # Only nonzero runs are written.
            for chrom, _ in CHROMS:
                for _, _, value in bigwig.intervals(chrom) or ():
                    self.assertNotEqual(value, 0.0)
        # Spot checks of the weighting rules.
        self.assertEqual(expected["chr1"][12], 2.0)  # NH=1
        self.assertEqual(expected["chr1"][16], 0.0)  # blacklisted
        self.assertEqual(expected["chr1"][19], 2.0 + 1.0 + 0.5)  # 1 + 1/2 + 1/4
        self.assertEqual(expected["chr1"][22], 0.0)  # deletion gap
        self.assertEqual(expected["chr1"][25], 0.5)  # NH=4 after deletion
        self.assertEqual(expected["chr1"][32], 1.0)  # NH=2 after N gap
        self.assertEqual(expected["chr1"][72], 0.0)  # supplementary skipped

    def test_non_dyadic_weights_are_within_quantisation(self) -> None:
        module = load_script()
        bam = self.root / "input.bam"
        write_bam(bam)
        with pysam.AlignmentFile(str(bam), "rb") as handle:
            coverage, n_records, read_weight = module.chromosome_coverage(
                handle, "chr2", 50
            )
        self.assertEqual(n_records, 3)
        self.assertAlmostEqual(read_weight, 1 / 4 + 1 / 4 + 1 / 3, places=8)
        self.assertAlmostEqual(
            coverage[32] / module.WEIGHT_UNITS, 1 / 3, places=8
        )

    def test_flush_and_run_chunking_do_not_change_values(self) -> None:
        module = load_script()
        bam = self.root / "input.bam"
        write_bam(bam)
        reference = self.root / "reference.bw"
        chunked = self.root / "chunked.bw"
        module.write_fractional_coverage(bam, reference, 2.0, self.blacklist)
        module.FLUSH_BLOCKS, module.RUN_CHUNK = 1, 7
        module.write_fractional_coverage(bam, chunked, 2.0, self.blacklist)
        with pyBigWig.open(str(reference)) as a, pyBigWig.open(str(chunked)) as b:
            for chrom, length in CHROMS:
                self.assertEqual(
                    [0.0 if math.isnan(v) else v for v in a.values(chrom, 0, length)],
                    [0.0 if math.isnan(v) else v for v in b.values(chrom, 0, length)],
                    chrom,
                )

    def test_empty_bam_gives_a_readable_zero_track(self) -> None:
        bam = self.root / "empty.bam"
        output = self.root / "empty.bw"
        write_bam(bam, records=())
        result = self.run_script(bam, output, 1.0)
        self.assertEqual(result.returncode, 0, result.stderr)
        with pyBigWig.open(str(output)) as bigwig:
            self.assertEqual(bigwig.intervals("chr1"), ((0, 1, 0.0),))
        converter = shutil.which("bigWigToBedGraph")
        if converter is not None:
            converted = subprocess.run(
                [converter, str(output), "stdout"],
                check=False,
                capture_output=True,
                text=True,
            )
            self.assertEqual(converted.returncode, 0, converted.stderr)
            self.assertEqual(converted.stdout, "chr1\t0\t1\t0\n")

    def test_missing_nh_tag_fails(self) -> None:
        bam = self.root / "no_nh.bam"
        write_bam(bam, drop_nh=True)
        result = self.run_script(bam, self.root / "no_nh.bw", 1.0)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("has no NH tag", result.stderr)


if __name__ == "__main__":
    unittest.main()
