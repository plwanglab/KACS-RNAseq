#!/usr/bin/env python3
"""Contracts and dry-runs for total-RNA protocol support."""

from __future__ import annotations

import gzip
import importlib.util
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parent.parent
SNAKEMAKE = shutil.which("snakemake")


def load_module(name: str, relative_path: str):
    path = PIPELINE_DIR / relative_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


PROTOCOL_QC = load_module("protocol_qc", "scripts/protocol_qc.py")
CONTROL_REPORT = load_module(
    "control_depletion_report", "scripts/control_depletion_report.py"
)


def write_placeholder_references(root: Path) -> Path:
    """Copy the shipped resources.yaml next to empty placeholder references.

    Exercises the relative-path resolution: every path in the copied file is
    relative to its directory, as in the reference bundle.
    """
    import yaml

    refs = root / "refs"
    refs.mkdir()
    text = (PIPELINE_DIR / "resources.yaml").read_text(encoding="utf-8")
    (refs / "resources.yaml").write_text(text, encoding="utf-8")
    directories = {"STAR_GENOME_TRNA_RRNA_INDEX", "HOMOLOGY_REFERENCE_DIR"}

    def leaves(value):
        if isinstance(value, dict):
            for item in value.values():
                yield from leaves(item)
        else:
            yield value

    for key, table in yaml.safe_load(text).items():
        for relative in leaves(table):
            path = refs / relative
            if key in directories:
                path.mkdir(parents=True, exist_ok=True)
            else:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.touch()
    return refs / "resources.yaml"


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        for name, sequence in records:
            handle.write(
                f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n"
            )


class ProtocolHelperTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def test_protocol_qc_reports_but_does_not_infer_protocol(self) -> None:
        r1 = self.root / "R1.fastq.gz"
        r2 = self.root / "R2.fastq.gz"
        write_fastq(
            r1,
            [("pair1/1", "ACGTACGTACGT"), ("pair2/1", "TGCATGCATGCA")],
        )
        write_fastq(
            r2,
            [("pair1/2", "AAAAAAAAAACC"), ("pair2/2", "CCCCCCCCCCAA")],
        )
        report = PROTOCOL_QC.inspect_pairs(
            r1, r2, protocol="r2_umi10", max_pairs=100_000
        )
        self.assertEqual(report["pairs_inspected"], 2)
        self.assertEqual(report["r2_first10"]["unique_prefixes"], 2)
        self.assertFalse(report["protocol_classification_performed"])
        self.assertTrue(report["config_is_authoritative"])

    def test_protocol_qc_rejects_mismatched_pair_names(self) -> None:
        r1 = self.root / "R1.fastq.gz"
        r2 = self.root / "R2.fastq.gz"
        write_fastq(r1, [("pair1/1", "ACGTACGTACGT")])
        write_fastq(r2, [("different/2", "ACGTACGTACGT")])
        with self.assertRaisesRegex(ValueError, "name mismatch"):
            PROTOCOL_QC.inspect_pairs(
                r1, r2, protocol="standard_pe", max_pairs=100_000
            )

    def test_control_report_validates_pairing_and_counts_retention(self) -> None:
        star_log = self.root / "Log.final.out"
        star_log.write_text(
            "Number of input reads | 5\n", encoding="utf-8"
        )
        r1 = self.root / "retained_R1.fastq.gz"
        r2 = self.root / "retained_R2.fastq.gz"
        write_fastq(
            r1,
            [("pair1/1", "ACGT"), ("pair2/1", "TGCA")],
        )
        write_fastq(
            r2,
            [("pair1/2", "TGCA"), ("pair2/2", "ACGT")],
        )
        self.assertEqual(CONTROL_REPORT.input_pair_count(star_log), 5)
        self.assertEqual(CONTROL_REPORT.validate_paired_fastqs(r1, r2), 2)


@unittest.skipUnless(SNAKEMAKE is not None, "snakemake is required for DAG tests")
class TotalRnaDagTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        (self.root / "cache").mkdir()
        (self.root / "tmp").mkdir()
        self.r1 = self.root / "R1.fastq.gz"
        self.r2 = self.root / "R2.fastq.gz"
        write_fastq(self.r1, [("pair1/1", "ACGTACGTACGTACGT")])
        write_fastq(self.r2, [("pair1/2", "TGCATGCATGCATGCA")])
        self.environment = os.environ.copy()
        self.environment["CSRNA_PIPELINE_CONTAINER"] = "1"
        self.environment["XDG_CACHE_HOME"] = str(self.root / "cache")
        self.environment["TMPDIR"] = str(self.root / "tmp")
        self.resources = write_placeholder_references(self.root)

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def write_fixture(
        self,
        *,
        protocol: str | None,
        assay: str = "totalRNA",
        control: bool = False,
        control_genome: str = "",
        strand_libtype: str = "RF",
    ) -> Path:
        sample_sheet = self.root / "samples.tsv"
        control_header = "\tcontrol" if control_genome else ""
        control_value = f"\t{control_genome}" if control_genome else ""
        sample_sheet.write_text(
            f"##path={self.root}\n"
            f"sample\tgenome\tassay\tbatch\tR1\tR2{control_header}\n"
            f"S1\thg38\t{assay}\t202606\t"
            f"{self.r1.name}\t{self.r2.name}{control_value}\n",
            encoding="utf-8",
        )
        config = self.root / "config.yaml"
        protocol_line = (
            f"library_protocol: {protocol}\n" if protocol is not None else ""
        )
        config.write_text(
            f"outdir: {self.root / 'output'}\n"
            f"samples: {sample_sheet}\n"
            f"tmpdir: {self.root / 'tmp'}\n"
            f"resources_fn: {self.resources}\n"
            "enable_homology_quant: false\n"
            f"strand_libtype: {strand_libtype}\n"
            f"control: {str(control).lower()}\n"
            f"{protocol_line}",
            encoding="utf-8",
        )
        return config

    def run_snakemake(
        self,
        config: Path,
        *,
        entrypoint: str = "totalRNA_pipeline_v5.smk",
        graph: bool = False,
        extra: tuple[str, ...] = (),
    ) -> subprocess.CompletedProcess[str]:
        command = [
            SNAKEMAKE,
            "-s",
            entrypoint,
            "--configfile",
            str(config),
        ]
        command.append("--rulegraph" if graph else "-n")
        command.extend(extra)
        return subprocess.run(
            command,
            cwd=PIPELINE_DIR,
            env=self.environment,
            check=False,
            capture_output=True,
            text=True,
        )

    def test_umi_protocol_dag_uses_extraction_and_umicollapse(self) -> None:
        result = self.run_snakemake(
            self.write_fixture(protocol="r2_umi10"), graph=True
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("extract_umi", result.stdout)
        self.assertIn("umicollapse_rmdup", result.stdout)
        self.assertNotIn("cutadapt_trim_standard_pe", result.stdout)
        self.assertNotIn("sort_star_bam_all_reads", result.stdout)

    def test_standard_protocol_dag_has_no_umi_or_dedup_rules(self) -> None:
        result = self.run_snakemake(
            self.write_fixture(protocol="standard_pe"), graph=True
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("cutadapt_trim_standard_pe", result.stdout)
        self.assertIn("sort_star_bam_all_reads", result.stdout)
        self.assertIn("retain_transcriptome_all_reads_v5", result.stdout)
        self.assertNotIn("extract_umi", result.stdout)
        self.assertNotIn("umicollapse_rmdup", result.stdout)

    def test_totalrna_requires_explicit_protocol(self) -> None:
        result = self.run_snakemake(self.write_fixture(protocol=None))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(
            "requires an explicit config['library_protocol']",
            result.stdout + result.stderr,
        )

    def test_totalrna_rejects_non_total_assay_rows(self) -> None:
        result = self.run_snakemake(
            self.write_fixture(protocol="r2_umi10", assay="KacsRNA-seq")
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(
            "rejects non-total or mixed assay rows",
            result.stdout + result.stderr,
        )

    def test_kacsrna_entry_defaults_to_umi_protocol(self) -> None:
        result = self.run_snakemake(
            self.write_fixture(protocol=None),
            entrypoint="csrna_pipeline_v5.smk",
            graph=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("extract_umi", result.stdout)
        self.assertIn("umicollapse_rmdup", result.stdout)

    def test_control_depletion_dag_keeps_only_fully_unmapped_pairs(self) -> None:
        result = self.run_snakemake(
            self.write_fixture(
                protocol="r2_umi10",
                control=True,
                control_genome="mm10",
            ),
            graph=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("star_align_control_depletion", result.stdout)
        self.assertIn("retain_both_unmapped_control_pairs", result.stdout)

    def shell_commands(self, config: Path, entrypoint: str) -> str:
        result = self.run_snakemake(
            config, entrypoint=entrypoint, extra=("--printshellcmds",)
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def test_umi_trimming_dry_run_is_sense_first(self) -> None:
        commands = self.shell_commands(
            self.write_fixture(protocol="r2_umi10"), "totalRNA_pipeline_v5.smk"
        )
        self.assertIn(
            "cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA "
            "-A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
            commands,
        )
        self.assertIn("--minimum-length 25:15", commands)
        self.assertRegex(
            commands, r"-u -3[\s\\]+-U 3[\s\\]+-U -10[\s\\]+--poly-a"
        )
        self.assertRegex(
            commands, r"-o \S+_R2\.trimmed\.fastq\.gz -p \S+_R1\.trimmed\.fastq\.gz"
        )
        self.assertIn("python3", commands)
        self.assertIn("fractional_coverage.py", commands)

    def test_standard_pe_dry_run_mate_order_follows_strand_libtype(self) -> None:
        orders = {}
        for libtype in ("RF", "FR"):
            commands = self.shell_commands(
                self.write_fixture(
                    protocol="standard_pe", strand_libtype=libtype
                ),
                "totalRNA_pipeline_v5.smk",
            )
            block = commands[commands.index("cutadapt"):]
            block = block[: block.index("--poly-a")]
            orders[libtype] = block
        self.assertIn("-a AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", orders["RF"])
        self.assertIn("-a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", orders["FR"])

    def test_control_genome_must_differ_from_target(self) -> None:
        result = self.run_snakemake(
            self.write_fixture(
                protocol="r2_umi10",
                control=True,
                control_genome="hg38",
            )
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(
            "control genome distinct from the target genome",
            result.stdout + result.stderr,
        )


class TotalRnaStaticContractTest(unittest.TestCase):
    def test_entrypoint_launchers_and_primary_metadata(self) -> None:
        entrypoint = (PIPELINE_DIR / "totalRNA_pipeline_v5.smk").read_text()
        self.assertIn('PIPELINE_ASSAY = "totalRNA"', entrypoint)
        self.assertIn('include: "csrna_pipeline_v5.smk"', entrypoint)

        for launcher_name in (
            "run_csrna.localhost.sh",
            "run_csrna.slurm.sh",
        ):
            launcher = (PIPELINE_DIR / launcher_name).read_text()
            self.assertIn("CSRNA_SNAKEFILE", launcher)
            self.assertIn('SNAKEFILE="${CSRNA_SNAKEFILE:-', launcher)
        for wrapper_name in (
            "run_totalrna.localhost.sh",
            "run_totalrna.slurm.sh",
        ):
            wrapper = (PIPELINE_DIR / wrapper_name).read_text()
            self.assertIn("totalRNA_pipeline_v5.smk", wrapper)

    def test_example_sample_sheet_loads(self) -> None:
        utils = load_module("pipeline_utils", "utils.py")
        samples = utils.load_sample_info(
            str(PIPELINE_DIR / "samples.example.tsv"), allow_multi_runs=True
        )
        self.assertEqual(list(samples), ["HEK_rep1.hg38", "HEK_rep2.hg38"])
        self.assertTrue(samples["HEK_rep1.hg38"]["R1"].startswith("/path/to/fastq/"))

    def test_control_rule_uses_sam_flag_12_and_keep_pairs(self) -> None:
        control = (PIPELINE_DIR / "control_depletion.smk").read_text()
        self.assertIn("--outSAMunmapped Within KeepPairs", control)
        self.assertIn("samtools fastq", control)
        self.assertIn("-f 12", control)
        self.assertIn("-F 2304", control)


if __name__ == "__main__":
    unittest.main()
