#!/usr/bin/env python3
"""Regression tests for merge_homology_quant.py (stdlib unittest only)."""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import stat
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "merge_homology_quant.py"
SPEC = importlib.util.spec_from_file_location("merge_homology_quant", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
MERGE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MERGE
SPEC.loader.exec_module(MERGE)


class HomologyQuantTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        self.reference = self.root / "reference"
        self.reference.mkdir()
        self.quant = self.root / "quant.sf"
        self.output = self.root / "quant.homology100.sf"

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def write_quant(self, rows: list[tuple[str, str, str, str, str]]) -> None:
        with self.quant.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(MERGE.QUANT_COLUMNS)
            writer.writerows(rows)

    def write_reference(
        self,
        mappings: list[tuple[str, str, str, str]],
        *,
        mode: str = "exact",
        tx2gene_names: list[str] | None = None,
        tx2gene_header: bool = True,
    ) -> None:
        groups = self.reference / "homology.groups.tsv"
        with groups.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(
                (
                    "transcript_id",
                    "output_id",
                    "representative_transcript_id",
                    "merge_kind",
                )
            )
            writer.writerows(mappings)

        output_names = {mapping[1] for mapping in mappings}
        names = sorted(output_names if tx2gene_names is None else tx2gene_names)
        tx2gene = self.reference / "homology.tx2gene.tsv"
        with tx2gene.open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            if tx2gene_header:
                writer.writerow(("transcript_id", "gene_id"))
            writer.writerows((name, name) for name in names)

        input_names = {mapping[0] for mapping in mappings}
        manifest = {
            "genome": "test_genome",
            "mode": mode,
            "input_transcript_count": len(input_names),
            "input_transcript_sha256": MERGE.name_set_sha256(input_names),
            "output_transcript_count": len(output_names),
            "output_transcript_sha256": MERGE.name_set_sha256(output_names),
            "files": {
                "homology.groups.tsv": {"sha256": MERGE.file_sha256(groups)},
                "homology.tx2gene.tsv": {"sha256": MERGE.file_sha256(tx2gene)},
            },
        }
        (self.reference / "homology.manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )

    def read_output(self) -> tuple[list[str], dict[str, dict[str, str]]]:
        with self.output.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows = list(reader)
        return [row["Name"] for row in rows], {row["Name"]: row for row in rows}

    def run_merge(self) -> tuple[int, int]:
        return MERGE.merge_quant(
            self.quant, self.output, reference_dir=self.reference
        )

    def test_merged_math_sorting_conservation_and_passthrough(self) -> None:
        self.write_quant(
            [
                ("z_retained", "101.000", "91.2500", "7.000000", "2.5000"),
                ("C", "80", "80", "0.5", "20"),
                ("A", "80.000", "20", "1.25", "10"),
                ("B", "80", "40", "2.25", "30"),
            ]
        )
        self.write_reference(
            [
                ("A", "A", "A", "exact"),
                ("B", "A", "A", "exact"),
                ("C", "A", "A", "exact"),
                ("z_retained", "z_retained", "z_retained", "retained"),
            ]
        )

        self.assertEqual(self.run_merge(), (4, 2))
        names, rows = self.read_output()
        self.assertEqual(names, ["A", "z_retained"])
        merged = rows["A"]
        self.assertEqual(merged["Length"], "80.000")
        self.assertEqual(Decimal(merged["EffectiveLength"]), Decimal("40"))
        self.assertEqual(Decimal(merged["TPM"]), Decimal("4"))
        self.assertEqual(Decimal(merged["NumReads"]), Decimal("60"))

        retained = rows["z_retained"]
        self.assertEqual(retained["Length"], "101.000")
        self.assertEqual(retained["EffectiveLength"], "91.2500")
        self.assertEqual(retained["TPM"], "7.000000")
        self.assertEqual(retained["NumReads"], "2.5000")

        current_umask = os.umask(0)
        os.umask(current_umask)
        self.assertEqual(
            stat.S_IMODE(self.output.stat().st_mode),
            0o666 & ~current_umask,
        )

        source_tpm = (
            Decimal("7.000000") + Decimal("2.25") + Decimal("1.25") + Decimal("0.5")
        )
        output_tpm = sum((Decimal(row["TPM"]) for row in rows.values()), Decimal(0))
        source_reads = Decimal("2.5000") + Decimal("30") + Decimal("10") + Decimal("20")
        output_reads = sum(
            (Decimal(row["NumReads"]) for row in rows.values()), Decimal(0)
        )
        self.assertEqual(output_tpm, source_tpm)
        self.assertEqual(output_reads, source_reads)

    def test_zero_count_group_uses_representative_effective_length(self) -> None:
        self.write_quant(
            [
                ("a", "30", "21.5000", "0", "0"),
                ("b", "31", "0", "0.000", "0.0"),
            ]
        )
        self.write_reference(
            [("a", "a", "a", "near95"), ("b", "a", "a", "near95")],
            mode="near95",
            tx2gene_header=False,
        )
        self.run_merge()
        _, rows = self.read_output()
        self.assertEqual(rows["a"]["EffectiveLength"], "21.5000")
        self.assertEqual(rows["a"]["TPM"], "0")
        self.assertEqual(rows["a"]["NumReads"], "0")

    def test_positive_count_with_zero_effective_length_is_rejected(self) -> None:
        self.write_quant(
            [("a", "30", "0", "1", "2"), ("b", "31", "20", "1", "2")]
        )
        self.write_reference(
            [("a", "b", "b", "exact"), ("b", "b", "b", "exact")]
        )
        with self.assertRaisesRegex(MERGE.MergeError, "positive NumReads with zero"):
            self.run_merge()

    def test_strictly_rejects_missing_and_extra_quant_names(self) -> None:
        mappings = [
            ("a", "a", "a", "retained"),
            ("b", "b", "b", "retained"),
        ]
        self.write_reference(mappings)
        for rows in (
            [("a", "10", "9", "1", "1")],
            [
                ("a", "10", "9", "1", "1"),
                ("b", "10", "9", "1", "1"),
                ("c", "10", "9", "1", "1"),
            ],
        ):
            with self.subTest(names=[row[0] for row in rows]):
                self.write_quant(rows)
                self.output.write_text("sentinel\n", encoding="utf-8")
                with self.assertRaisesRegex(MERGE.MergeError, "does not exactly match"):
                    self.run_merge()
                self.assertEqual(self.output.read_text(encoding="utf-8"), "sentinel\n")

    def test_rejects_duplicate_quant_and_mapping_names(self) -> None:
        self.write_reference([("a", "a", "a", "retained")])
        self.write_quant(
            [("a", "10", "9", "1", "1"), ("a", "10", "9", "1", "1")]
        )
        with self.assertRaisesRegex(MERGE.MergeError, "duplicate Name"):
            self.run_merge()

        self.write_quant([("a", "10", "9", "1", "1")])
        self.write_reference(
            [
                ("a", "a", "a", "retained"),
                ("a", "a", "a", "retained"),
            ]
        )
        with self.assertRaisesRegex(MERGE.MergeError, "duplicate mapping"):
            self.run_merge()

    def test_rejects_tx2gene_namespace_mismatch(self) -> None:
        self.write_quant([("a", "10", "9", "1", "1")])
        self.write_reference(
            [("a", "a", "a", "retained")], tx2gene_names=["wrong"]
        )
        with self.assertRaisesRegex(MERGE.MergeError, "tx2gene.tsv keys"):
            self.run_merge()

    def test_rejects_group_output_not_equal_to_representative(self) -> None:
        self.write_quant(
            [("a", "10", "9", "1", "1"), ("b", "10", "9", "1", "1")]
        )
        self.write_reference(
            [("a", "b", "a", "exact"), ("b", "b", "a", "exact")]
        )
        with self.assertRaisesRegex(MERGE.MergeError, "must equal its representative"):
            self.run_merge()

    def test_rejects_merge_kind_incompatible_with_group_cardinality(self) -> None:
        self.write_quant(
            [("a", "10", "9", "1", "1"), ("b", "10", "9", "1", "1")]
        )
        self.write_reference(
            [
                ("a", "a", "a", "retained"),
                ("b", "a", "a", "retained"),
            ]
        )
        with self.assertRaisesRegex(MERGE.MergeError, "must have merge_kind"):
            self.run_merge()

        self.write_reference(
            [
                ("a", "a", "a", "exact"),
                ("b", "b", "b", "retained"),
            ]
        )
        with self.assertRaisesRegex(MERGE.MergeError, "one-to-one self mapping"):
            self.run_merge()

    def test_rejects_groups_from_a_different_reference_mode(self) -> None:
        self.write_quant(
            [("a", "10", "9", "1", "1"), ("b", "10", "9", "1", "1")]
        )
        for manifest_mode, merge_kind in (("exact", "near95"), ("near95", "exact")):
            with self.subTest(manifest_mode=manifest_mode, merge_kind=merge_kind):
                self.write_reference(
                    [
                        ("a", "a", "a", merge_kind),
                        ("b", "a", "a", merge_kind),
                    ],
                    mode=manifest_mode,
                )
                with self.assertRaisesRegex(MERGE.MergeError, "different mode"):
                    self.run_merge()

    def test_validation_failure_never_replaces_existing_output(self) -> None:
        self.write_quant(
            [("a", "10", "9", "NaN", "1"), ("b", "10", "9", "1", "-2")]
        )
        self.write_reference(
            [
                ("a", "a", "a", "retained"),
                ("b", "b", "b", "retained"),
            ]
        )
        self.output.write_text("keep me\n", encoding="utf-8")

        with self.assertRaises(MERGE.MergeError):
            self.run_merge()
        self.assertEqual(self.output.read_text(encoding="utf-8"), "keep me\n")
        self.assertEqual(list(self.root.glob(".quant.homology100.sf.*.tmp")), [])

    def test_manifest_digest_is_mandatory_and_checked(self) -> None:
        self.write_quant([("a", "10", "9", "1", "1")])
        self.write_reference([("a", "a", "a", "retained")])
        manifest_path = self.reference / "homology.manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["input_transcript_sha256"] = "0" * 64
        manifest_path.write_text(json.dumps(manifest) + "\n", encoding="utf-8")
        with self.assertRaisesRegex(MERGE.MergeError, "input universe mismatch"):
            self.run_merge()

    def test_expected_genome_and_mode_are_checked(self) -> None:
        self.write_quant([("a", "10", "9", "1", "1")])
        self.write_reference([("a", "a", "a", "retained")])

        with self.assertRaisesRegex(MERGE.MergeError, "reference genome mismatch"):
            MERGE.merge_quant(
                self.quant,
                self.output,
                reference_dir=self.reference,
                expected_genome="wrong_genome",
                expected_mode="exact",
            )
        with self.assertRaisesRegex(MERGE.MergeError, "homology mode mismatch"):
            MERGE.merge_quant(
                self.quant,
                self.output,
                reference_dir=self.reference,
                expected_genome="test_genome",
                expected_mode="near95",
            )

    def test_rejects_one_column_tx2gene(self) -> None:
        self.write_quant([("a", "10", "9", "1", "1")])
        self.write_reference([("a", "a", "a", "retained")])
        tx2gene = self.reference / "homology.tx2gene.tsv"
        tx2gene.write_text("a\n", encoding="utf-8")
        manifest_path = self.reference / "homology.manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["files"]["homology.tx2gene.tsv"]["sha256"] = MERGE.file_sha256(
            tx2gene
        )
        manifest_path.write_text(json.dumps(manifest) + "\n", encoding="utf-8")

        with self.assertRaisesRegex(MERGE.MergeError, "exactly two"):
            self.run_merge()

    def test_tampered_groups_file_is_rejected_by_artifact_digest(self) -> None:
        self.write_quant(
            [("a", "10", "9", "1", "1"), ("b", "10", "9", "2", "2")]
        )
        self.write_reference(
            [
                ("a", "a", "a", "retained"),
                ("b", "b", "b", "retained"),
            ]
        )
        groups = self.reference / "homology.groups.tsv"
        groups.write_text(
            "transcript_id\toutput_id\trepresentative_transcript_id\tmerge_kind\n"
            "a\ta\ta\texact\n"
            "b\ta\ta\texact\n",
            encoding="utf-8",
        )
        self.output.write_text("unchanged\n", encoding="utf-8")

        with self.assertRaisesRegex(MERGE.MergeError, "SHA-256 mismatch"):
            self.run_merge()
        self.assertEqual(self.output.read_text(encoding="utf-8"), "unchanged\n")


if __name__ == "__main__":
    unittest.main()
