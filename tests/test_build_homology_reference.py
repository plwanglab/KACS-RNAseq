#!/usr/bin/env python3
"""Small deterministic tests for build_homology_reference.py."""

from __future__ import annotations

import csv
import importlib.util
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


SCRIPT = Path(__file__).resolve().parents[1] / "build_homology_reference.py"
SPEC = importlib.util.spec_from_file_location("build_homology_reference", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
BUILD = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = BUILD
SPEC.loader.exec_module(BUILD)


class HomologyReferenceTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        self.star = self.root / "star"
        self.star.mkdir()
        (self.star / "chrName.txt").write_text("chr1\n", encoding="utf-8")

        self.fasta = self.root / "transcripts.fa"
        self.fasta.write_text(
            ">t1\nAAAT\n"
            ">t2\naaau\n"
            ">same1\nCCCC\n"
            ">same2\nCCCC\n"
            ">p1\nGGGG\n"
            ">p2\nGGGG\n"
            ">off_contig\nTTTT\n",
            encoding="utf-8",
        )
        rows = [
            ("t1", "g1", "tRNA-Ala-AGC-1-1", "tRNA", "chr1"),
            ("t2", "g2", "tRNA-Ala-AGC-2-1", "tRNA", "chr1"),
            ("same1", "g3", "same1", "snoRNA", "chr1"),
            ("same2", "g3", "same2", "snoRNA", "chr1"),
            ("p1", "pg1", "P1", "protein_coding", "chr1"),
            ("p2", "pg2", "P2", "protein_coding", "chr1"),
            ("off_contig", "g4", "off", "tRNA", "chrUn"),
        ]
        self.gtf = self.root / "genes.gtf"
        with self.gtf.open("w", encoding="utf-8") as handle:
            for index, (tx, gene, name, gene_type, chrom) in enumerate(rows, start=1):
                attributes = (
                    f'gene_id "{gene}"; transcript_id "{tx}"; '
                    f'gene_name "{name}"; gene_type "{gene_type}";'
                )
                handle.write(
                    f"{chrom}\ttest\texon\t{index}\t{index + 3}\t.\t+\t.\t{attributes}\n"
                )

        self.tx2gene = self.root / "tx2gene.tsv"
        with self.tx2gene.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            for tx, gene, *_ in rows:
                writer.writerow((tx, gene))

        # g2 is deliberately omitted: the builder must recover it from the GTF.
        self.gene_table = self.root / "gene_table.tsv"
        with self.gene_table.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("gene_id", "gene_name", "gene_type", "chrom", "start", "end", "strand"))
            for gene, name, gene_type in (
                ("g1", "tRNA-Ala-AGC-1-1", "tRNA"),
                ("g3", "SNO", "snoRNA"),
                ("pg1", "P1", "protein_coding"),
                ("pg2", "P2", "protein_coding"),
            ):
                writer.writerow((gene, name, gene_type, "chr1", "1", "100", "+"))

        self.sno = self.root / "sno.tsv"
        self.sno.write_text(
            "gene_id\tgene_name\tbox_type\n"
            "g3\tSNO\tC/D\n",
            encoding="utf-8",
        )
        self.low_confidence = self.root / "low_confidence.txt"
        self.low_confidence.write_text("", encoding="utf-8")
        self.output = self.root / "reference"

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def build(self, mode: str = "exact") -> dict[str, object]:
        args = BUILD.build_parser().parse_args(
            [
                "--genome",
                "hg38",
                "--mode",
                mode,
                "--transcript-fasta",
                str(self.fasta),
                "--gtf",
                str(self.gtf),
                "--star-index",
                str(self.star),
                "--tx2gene",
                str(self.tx2gene),
                "--gene-table",
                str(self.gene_table),
                "--snorna-box",
                str(self.sno),
                "--trna-low-confidence",
                str(self.low_confidence),
                "--output-dir",
                str(self.output),
            ]
        )
        return BUILD.build_reference(args)

    def test_exact_cross_gene_namespace_and_gtf_fallback(self) -> None:
        manifest = self.build()
        self.assertEqual(manifest["input_transcript_count"], 6)
        self.assertEqual(manifest["output_transcript_count"], 5)
        self.assertEqual(manifest["merged_group_count"], 1)
        self.assertEqual(
            manifest["parameters"]["output_identifier"],
            "representative_transcript_id",
        )
        self.assertEqual(
            manifest["parameters"]["output_gene_identifier"],
            "representative_gene_id",
        )
        self.assertEqual(manifest["parameters"]["merged_group_merge_kind"], "exact")

        with (self.output / "homology.groups.tsv").open(
            "r", encoding="utf-8", newline=""
        ) as handle:
            groups = {row["transcript_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
        expected_group = "t1"
        self.assertEqual(groups["t1"]["output_id"], expected_group)
        self.assertEqual(groups["t2"]["output_id"], expected_group)
        self.assertEqual(groups["t1"]["representative_transcript_id"], "t1")
        self.assertEqual(groups["t1"]["merge_kind"], "exact")
        self.assertEqual(groups["t1"]["identity_to_representative"], "1.000000")
        self.assertEqual(groups["same1"]["output_id"], "same1")
        self.assertEqual(groups["same2"]["output_id"], "same2")
        self.assertEqual(groups["p1"]["output_id"], "p1")
        self.assertNotIn("off_contig", groups)

        with (self.output / "homology.tx2gene.tsv").open(
            "r", encoding="utf-8", newline=""
        ) as handle:
            tx2gene = dict(csv.reader(handle, delimiter="\t"))
        self.assertEqual(set(tx2gene), {expected_group, "same1", "same2", "p1", "p2"})
        self.assertEqual(tx2gene[expected_group], "g1")

        with (self.output / "homology.gene_table.tsv").open(
            "r", encoding="utf-8", newline=""
        ) as handle:
            genes = {row["gene_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(set(genes), set(tx2gene.values()))
        self.assertEqual(genes["g1"]["chrom"], "chr1")
        self.assertEqual(genes["g1"]["gene_name"], "tRNA-Ala-AGC-1-1")
        self.assertEqual(genes["g1"]["gene_type"], "tRNA")
        self.assertEqual(genes["g1"]["homology_group_count"], "1")
        self.assertEqual(genes["g1"]["homology_representative_transcript_id"], "t1")
        self.assertEqual(genes["g1"]["homology_member_transcript_ids"], "t1;t2")
        self.assertEqual(genes["g1"]["homology_member_gene_ids"], "g1;g2")

        fasta_headers = {
            line[1:].strip()
            for line in (self.output / "homology.representatives.fa").read_text(
                encoding="utf-8"
            ).splitlines()
            if line.startswith(">")
        }
        self.assertEqual(fasta_headers, set(tx2gene))
        for filename, metadata in manifest["files"].items():
            self.assertEqual(
                metadata["sha256"], BUILD.file_sha256(self.output / filename)
            )

    def test_output_is_deterministic(self) -> None:
        first = self.build()
        first_bytes = {
            path.name: path.read_bytes() for path in self.output.iterdir() if path.is_file()
        }
        second = self.build()
        second_bytes = {
            path.name: path.read_bytes() for path in self.output.iterdir() if path.is_file()
        }
        self.assertEqual(first, second)
        self.assertEqual(first_bytes, second_bytes)

    def test_near_guards_require_complete_compatible_annotations(self) -> None:
        complete = BUILD.TranscriptRecord(
            "tRNA-Ala-AGC-1-1", "ACGT" * 5, "g1", "t1", "tRNA", "trna", "tRNA",
            "chr1", 1, 4, "+", "Ala", "AGC", None, None, False,
        )
        low_conf = BUILD.TranscriptRecord(
            "tRNA-Ala-AGC-2-1", "ACGT" * 5, "g2", "t2", "tRNA", "trna", "tRNA",
            "chr1", 5, 8, "+", "Ala", "AGC", None, None, True,
        )
        ambiguous = BUILD.TranscriptRecord(
            "tRNA-Ala-AGC-3-1", "ACGT" * 4 + "ACGN", "g3", "t3", "tRNA", "trna", "tRNA",
            "chr1", 9, 12, "+", "Ala", "AGC", None, None, False,
        )
        self.assertEqual(
            BUILD.near_guard((complete.transcript_id,), {complete.transcript_id: complete}),
            ("tRNA", "trna", "Ala:AGC"),
        )
        self.assertIsNone(
            BUILD.near_guard((low_conf.transcript_id,), {low_conf.transcript_id: low_conf})
        )
        self.assertIsNone(
            BUILD.near_guard((ambiguous.transcript_id,), {ambiguous.transcript_id: ambiguous})
        )
        self.assertEqual(BUILD.normalize_sno_box("C_D_box"), "C/D")
        self.assertEqual(BUILD.normalize_sno_box("H/ACA"), "H/ACA")

    def test_representative_is_longest_then_lexicographically_first(self) -> None:
        def record(transcript_id: str, sequence: str, low_confidence: bool = False):
            return BUILD.TranscriptRecord(
                transcript_id, sequence, transcript_id, transcript_id, "tRNA",
                "trna", "tRNA", "chr1", 1, len(sequence), "+",
                "Ala", "AGC", None, None, low_confidence,
            )

        longest_records = {
            "a_high_short": record("a_high_short", "A" * 20),
            "z_low_long": record("z_low_long", "C" * 21, low_confidence=True),
        }
        self.assertEqual(
            BUILD.select_representative(longest_records, longest_records),
            "z_low_long",
        )

        tied_records = {
            "a_low_tie": record("a_low_tie", "A" * 21, low_confidence=True),
            "z_high_tie": record("z_high_tie", "C" * 21),
        }
        self.assertEqual(
            BUILD.select_representative(tied_records, tied_records),
            "a_low_tie",
        )

        abc_records = {
            transcript_id: record(transcript_id, "ACGT" * 5)
            for transcript_id in ("A", "B", "C")
        }
        self.assertEqual(
            BUILD.select_representative(abc_records, abc_records),
            "A",
        )

    def test_merge_kind_labels_follow_reference_mode_for_all_safe_families(self) -> None:
        records: dict[str, BUILD.TranscriptRecord] = {}
        for family, gene_type in (
            ("miRNA", "miRNA"),
            ("snRNA", "snRNA"),
            ("scaRNA", "scaRNA"),
        ):
            for suffix in ("a", "b"):
                transcript_id = f"{family}_{suffix}"
                records[transcript_id] = BUILD.TranscriptRecord(
                    transcript_id, "ACGT" * 5, f"{family}_gene_{suffix}",
                    f"{family}_gene_{suffix}", gene_type, gene_type.casefold(),
                    family, "chr1", 1, 20, "+",
                    None, None, None, None, False,
                )

        exact = BUILD.build_groups(
            records,
            mode="exact",
            mmseqs="mmseqs",
            threads=1,
            temp_parent=None,
        )
        self.assertEqual(
            {exact.merge_kinds[component] for component in exact.components if len(component) > 1},
            {"exact"},
        )

        def carry_exact_components(base_components, carried_records, **_kwargs):
            return (
                base_components,
                {
                    component: BUILD.select_representative(component, carried_records)
                    for component in base_components
                },
                {transcript_id: (1.0, 1.0, 1.0) for transcript_id in carried_records},
                {"used": True},
            )

        with mock.patch.object(
            BUILD,
            "near95_components",
            side_effect=carry_exact_components,
        ):
            near95 = BUILD.build_groups(
                records,
                mode="near95",
                mmseqs="mmseqs",
                threads=1,
                temp_parent=None,
            )
        self.assertEqual(
            {
                near95.merge_kinds[component]
                for component in near95.components
                if len(component) > 1
            },
            {"near95"},
        )

    @unittest.skipUnless(shutil.which("mmseqs"), "MMseqs2 is not installed")
    def test_real_mmseqs_near95_smoke(self) -> None:
        sequence = "GCGGATTTAGCTCAGTTGGGAGAGCGCCAGACTGAAGATCTGGAGGTCCTGTGTTCGATCCACAGAATTCGCA"
        self.fasta.write_text(
            ">t1\n" + sequence + "\n"
            ">t2\n" + sequence[:-1] + "T\n"
            ">same1\nCCCC\n"
            ">same2\nCCCC\n"
            ">p1\nGGGG\n"
            ">p2\nGGGG\n"
            ">off_contig\nTTTT\n",
            encoding="utf-8",
        )
        manifest = self.build("near95")
        self.assertTrue(manifest["mmseqs"]["used"])
        with (self.output / "homology.groups.tsv").open(
            "r", encoding="utf-8", newline=""
        ) as handle:
            groups = {row["transcript_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(groups["t1"]["output_id"], groups["t2"]["output_id"])
        self.assertEqual(groups["t1"]["output_id"], "t1")
        self.assertEqual(groups["t1"]["merge_kind"], "near95")
        self.assertGreaterEqual(float(groups["t2"]["identity_to_representative"]), 0.95)
        self.assertGreaterEqual(
            float(groups["t2"]["query_coverage_to_representative"]), 0.95
        )
        self.assertGreaterEqual(
            float(groups["t2"]["representative_coverage"]), 0.95
        )
        self.assertGreaterEqual(
            manifest["near95_similarity_audit"]["minimum_identity"], 0.95
        )


if __name__ == "__main__":
    unittest.main()
