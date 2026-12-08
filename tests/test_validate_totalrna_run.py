#!/usr/bin/env python3
"""Focused tests for the production total-RNA completion validator."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parent.parent
VALIDATOR_PATH = PIPELINE_DIR / "scripts" / "validate_totalrna_run.py"
SPEC = importlib.util.spec_from_file_location(
    "validate_totalrna_run", VALIDATOR_PATH
)
assert SPEC is not None and SPEC.loader is not None
VALIDATOR = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(VALIDATOR)


class TotalRnaValidatorTest(unittest.TestCase):
    def test_expected_outputs_are_unique_and_cover_both_bams(self) -> None:
        paths = VALIDATOR.expected_sample_files(Path("/output"), "S1.hg38")
        self.assertEqual(len(paths), 31)
        self.assertEqual(len(paths), len(set(paths)))
        names = {path.name for path in paths}
        self.assertIn("S1.hg38.rmdup.bam", names)
        self.assertIn("S1.hg38.transcriptome.rmdup.v5.bam", names)
        self.assertIn("quant.homology100.sf", names)
        self.assertIn("quant.homology95.sf", names)
        without = VALIDATOR.expected_sample_files(
            Path("/output"), "S1.hg38", homology=False
        )
        self.assertEqual(len(without), 29)
        self.assertNotIn("quant.homology100.sf", {path.name for path in without})

    def test_manifest_contract_accepts_primary_total_rna_release(self) -> None:
        manifest = {
            "analysis": {
                "assay": "totalRNA",
                "batch": "202606",
                "release": "202607",
            },
            "library": {
                "protocol": "r2_umi10",
                "deduplication": "UMICollapse",
                "strandedness": {"featurecounts_strand": 2},
            },
        }
        self.assertEqual(VALIDATOR.validate_manifest(manifest), [])
        manifest["library"]["protocol"] = "standard_pe"
        self.assertTrue(VALIDATOR.validate_manifest(manifest))

    def test_quant_name_loader_rejects_duplicate_identifiers(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "quant.sf"
            path.write_text(
                "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                "tx1\t10\t9\t1\t1\n"
                "tx1\t10\t9\t2\t2\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Duplicate Name"):
                VALIDATOR.load_name_set(path)


if __name__ == "__main__":
    unittest.main()
