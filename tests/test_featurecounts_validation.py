#!/usr/bin/env python3
"""Synthetic regression test for the gene-level featureCounts policies."""

from __future__ import annotations

import csv
import shutil
import subprocess
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

try:
    import pysam
except ImportError:  # pragma: no cover - exercised only in minimal environments
    pysam = None


FEATURECOUNTS = shutil.which("featureCounts")
DEPENDENCIES_AVAILABLE = FEATURECOUNTS is not None and pysam is not None


@unittest.skipUnless(
    DEPENDENCIES_AVAILABLE,
    "featureCounts and pysam are required for the synthetic validation test",
)
class FeatureCountsValidationTest(unittest.TestCase):
    """Exercise the exact fractional and unique paired-fragment policies."""

    GENES = (
        ("g_reverse", 101, 160),
        ("g_terminal", 201, 230),
        ("g_overlap_one", 301, 330),
        ("g_overlap_two", 401, 430),
        ("g_multi_a", 501, 560),
        ("g_multi_b", 701, 760),
        ("g_ambiguous_a", 901, 960),
        ("g_ambiguous_b", 921, 980),
        ("g_wrong_strand", 1101, 1160),
        ("g_overlap_14", 1201, 1230),
    )

    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        self.gtf = self.root / "synthetic.gtf"
        self.bam = self.root / "synthetic.bam"
        self._write_gtf()
        self._write_bam()

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def _write_gtf(self) -> None:
        with self.gtf.open("w", encoding="utf-8", newline="") as handle:
            for gene_id, start, end in self.GENES:
                attributes = (
                    f'gene_id "{gene_id}"; '
                    f'transcript_id "{gene_id}.tx";'
                )
                handle.write(
                    f"chr1\tsynthetic\texon\t{start}\t{end}\t.\t+\t.\t"
                    f"{attributes}\n"
                )

    @staticmethod
    def _segment(
        query_name: str,
        *,
        start: int,
        mate_start: int,
        read_length: int,
        read_number: int,
        read1_reverse: bool,
        nh: int,
        hit_index: int,
        secondary: bool,
    ):
        segment = pysam.AlignedSegment()
        segment.query_name = query_name
        segment.query_sequence = "A" * read_length

        if read1_reverse:
            flag = 83 if read_number == 1 else 163
        else:
            flag = 99 if read_number == 1 else 147
        if secondary:
            flag |= 0x100
        segment.flag = flag

        segment.reference_id = 0
        segment.reference_start = start
        segment.mapping_quality = 60
        segment.cigar = ((0, read_length),)
        segment.next_reference_id = 0
        segment.next_reference_start = mate_start

        left = min(start, mate_start)
        right = max(start + read_length, mate_start + read_length)
        template_length = right - left
        segment.template_length = (
            template_length if start == left else -template_length
        )
        segment.query_qualities = pysam.qualitystring_to_array("I" * read_length)
        segment.set_tag("NH", nh)
        segment.set_tag("HI", hit_index)
        return segment

    def _write_pair(
        self,
        handle,
        query_name: str,
        *,
        read1_start: int,
        read2_start: int,
        read_length: int = 20,
        read1_reverse: bool = True,
        nh: int = 1,
        hit_index: int = 1,
        secondary: bool = False,
    ) -> None:
        for read_number, start, mate_start in (
            (1, read1_start, read2_start),
            (2, read2_start, read1_start),
        ):
            handle.write(
                self._segment(
                    query_name,
                    start=start,
                    mate_start=mate_start,
                    read_length=read_length,
                    read_number=read_number,
                    read1_reverse=read1_reverse,
                    nh=nh,
                    hit_index=hit_index,
                    secondary=secondary,
                )
            )

    def _write_bam(self) -> None:
        unsorted_bam = self.root / "synthetic.unsorted.bam"
        header = {
            "HD": {"VN": "1.6", "SO": "unsorted"},
            "SQ": [{"SN": "chr1", "LN": 2000}],
        }
        with pysam.AlignmentFile(unsorted_bam, "wb", header=header) as handle:
            # Reverse-stranded (-s 2) fragments on plus-strand genes: read 1
            # reverse is valid and read 1 forward is invalid. Both mates of the
            # valid fragment overlap, but the pair must count once.
            self._write_pair(
                handle,
                "reverse_valid",
                read1_start=130,
                read2_start=105,
            )
            self._write_pair(
                handle,
                "reverse_invalid",
                read1_start=1105,
                read2_start=1130,
                read1_reverse=False,
            )

            # Exactly 15 bp overlap at the exon end remains assignable even
            # though the remaining 10 bp of read 1 overhang the feature.
            self._write_pair(
                handle,
                "terminal_overhang_15",
                read1_start=215,
                read2_start=170,
                read_length=25,
            )

            # One- and two-base terminal overlaps must fail --minOverlap 15.
            self._write_pair(
                handle,
                "terminal_overlap_1",
                read1_start=329,
                read2_start=270,
            )
            self._write_pair(
                handle,
                "terminal_overlap_2",
                read1_start=428,
                read2_start=370,
            )
            self._write_pair(
                handle,
                "terminal_overlap_14",
                read1_start=1216,
                read2_start=1170,
                read_length=28,
            )

            # One NH:i:2 fragment has two genomic alignments. Fractional mode
            # gives each locus 1/2; unique mode excludes the fragment.
            self._write_pair(
                handle,
                "nh2",
                read1_start=530,
                read2_start=505,
                nh=2,
                hit_index=1,
            )
            self._write_pair(
                handle,
                "nh2",
                read1_start=730,
                read2_start=705,
                nh=2,
                hit_index=2,
                secondary=True,
            )

            # One unique fragment overlaps two genes. -O --fraction splits it
            # equally; the unique policy excludes the ambiguous assignment.
            self._write_pair(
                handle,
                "two_genes",
                read1_start=950,
                read2_start=925,
            )

        pysam.sort("-o", str(self.bam), str(unsorted_bam))
        pysam.index(str(self.bam))

    def _run_featurecounts(
        self, count_policy: str
    ) -> tuple[dict[str, Decimal], dict[str, Decimal]]:
        output = self.root / f"{count_policy}.counts"
        command = [
            FEATURECOUNTS,
            "-T",
            "1",
            "-a",
            str(self.gtf),
            "-o",
            str(output),
            "-F",
            "GTF",
            "-t",
            "exon",
            "-g",
            "gene_id",
            "-s",
            "2",
            "-p",
            "--countReadPairs",
            "--minOverlap",
            "15",
        ]
        if count_policy == "fractional":
            command.extend(("-M", "-O", "--fraction"))
        elif count_policy != "unique":
            raise ValueError(f"Unsupported count policy: {count_policy}")
        command.append(str(self.bam))

        result = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
        )
        self.assertEqual(
            result.returncode,
            0,
            msg=(
                f"featureCounts failed with exit code {result.returncode}\n"
                f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
            ),
        )
        self.assertTrue(output.is_file())
        summary_path = Path(f"{output}.summary")
        self.assertTrue(summary_path.is_file())

        with output.open("r", encoding="utf-8", newline="") as handle:
            rows = (
                line for line in handle
                if line.strip() and not line.startswith("#")
            )
            counts = {
                row["Geneid"]: Decimal(row[next(reversed(row))])
                for row in csv.DictReader(rows, delimiter="\t")
            }

        with summary_path.open("r", encoding="utf-8", newline="") as handle:
            summary_reader = csv.reader(handle, delimiter="\t")
            next(summary_reader)
            summary = {
                row[0]: Decimal(row[-1])
                for row in summary_reader
                if row
            }
        return counts, summary

    def test_fractional_and_unique_gene_counting(self) -> None:
        fractional, fractional_summary = self._run_featurecounts("fractional")
        unique, unique_summary = self._run_featurecounts("unique")

        # Reverse-stranded paired reads contribute one fragment, not two reads.
        self.assertEqual(fractional["g_reverse"], Decimal("1"))
        self.assertEqual(unique["g_reverse"], Decimal("1"))
        self.assertEqual(fractional["g_wrong_strand"], Decimal("0"))
        self.assertEqual(unique["g_wrong_strand"], Decimal("0"))

        # The inclusive 15-bp boundary passes; 1-2 bp overlaps fail.
        self.assertEqual(fractional["g_terminal"], Decimal("1"))
        self.assertEqual(unique["g_terminal"], Decimal("1"))
        for gene_id in ("g_overlap_one", "g_overlap_two"):
            self.assertEqual(fractional[gene_id], Decimal("0"))
            self.assertEqual(unique[gene_id], Decimal("0"))
        self.assertEqual(fractional["g_overlap_14"], Decimal("0"))
        self.assertEqual(unique["g_overlap_14"], Decimal("0"))

        # NH:i:2 alignments receive 1/NH in fractional mode and are omitted
        # when -M is absent.
        self.assertEqual(fractional["g_multi_a"], Decimal("0.5"))
        self.assertEqual(fractional["g_multi_b"], Decimal("0.5"))
        self.assertEqual(unique["g_multi_a"], Decimal("0"))
        self.assertEqual(unique["g_multi_b"], Decimal("0"))

        # A unique fragment assigned to two overlapping genes receives 1/2
        # per gene with -O --fraction and is ambiguous without -O.
        self.assertEqual(fractional["g_ambiguous_a"], Decimal("0.5"))
        self.assertEqual(fractional["g_ambiguous_b"], Decimal("0.5"))
        self.assertEqual(unique["g_ambiguous_a"], Decimal("0"))
        self.assertEqual(unique["g_ambiguous_b"], Decimal("0"))

        self.assertGreaterEqual(
            fractional_summary["Unassigned_Overlapping_Length"],
            Decimal("2"),
        )
        self.assertGreaterEqual(
            unique_summary["Unassigned_MultiMapping"],
            Decimal("1"),
        )
        self.assertGreaterEqual(
            unique_summary["Unassigned_Ambiguity"],
            Decimal("1"),
        )


if __name__ == "__main__":
    unittest.main()
