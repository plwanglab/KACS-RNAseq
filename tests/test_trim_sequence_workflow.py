#!/usr/bin/env python3
"""Regression coverage for KacsRNA-seq UMI and terminal trimming order."""

from __future__ import annotations

import os
import random
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parent.parent
WORKFLOW = PIPELINE_DIR / "trim_sequence_v4.smk"
STANDARD_WORKFLOW = PIPELINE_DIR / "trim_sequence_standard_pe.smk"
CUTADAPT = shutil.which("cutadapt")
UMI_TOOLS = shutil.which("umi_tools")


def umi_tools_supports_pattern2_only() -> bool:
    if UMI_TOOLS is None:
        return False
    result = subprocess.run(
        [UMI_TOOLS, "--version"],
        check=False,
        capture_output=True,
        text=True,
    )
    match = re.search(r"(\d+)\.(\d+)\.(\d+)", result.stdout + result.stderr)
    return match is not None and tuple(map(int, match.groups())) >= (1, 1, 6)


DEPENDENCIES_AVAILABLE = (
    CUTADAPT is not None and umi_tools_supports_pattern2_only()
)

ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
UMI = "TTTCTGATTT"
STRUCTURE = "GTC"  # R1 5' structure; its reverse complement precedes R2's adapter
R1_CORE = "CGGCCGTACCGGTTACCGTC"
R2_CORE = "CACGGTAACCGGTACGGCCG"

# Exact cutadapt arguments of the r2_umi10 workflow (pinned by the contract test).
STEP1_MINLEN = "25:15"
STEP2_MINLEN = "15"


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def rule_block(text: str, rule_name: str) -> str:
    start = text.index(f"rule {rule_name}:")
    next_rule = re.search(r"^rule \w+:", text[start + 1 :], flags=re.MULTILINE)
    if next_rule is None:
        return text[start:]
    return text[start : start + 1 + next_rule.start()]


def write_fastq(path: Path, name: str, sequence: str) -> None:
    path.write_text(
        f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n",
        encoding="utf-8",
    )


def read_fastq(path: Path) -> tuple[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) != 4:
        raise AssertionError(f"Expected one FASTQ record in {path}, found {len(lines)} lines")
    return lines[0].removeprefix("@").split()[0], lines[1]


def write_fastq_records(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, sequence in records:
            handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def read_fastq_records(path: Path) -> dict[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    return {
        lines[index].removeprefix("@").split()[0].split("_")[0]: lines[index + 1]
        for index in range(0, len(lines), 4)
    }


def random_sequence(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


class TrimSequenceWorkflowContractTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.workflow = WORKFLOW.read_text(encoding="utf-8")
        cls.standard_workflow = STANDARD_WORKFLOW.read_text(encoding="utf-8")

    def test_rule_order_and_raw_umi_contract(self) -> None:
        self.assertLess(
            self.workflow.index("rule extract_umi:"),
            self.workflow.index("rule cutadapt_trim_PE:"),
        )
        extract = rule_block(self.workflow, "extract_umi")
        self.assertIn('outdir / "reads_raw/{sample}/{sample}_R2.fastq.gz"', extract)
        self.assertIn('bc_pattern2 = "N" * 10', extract)
        self.assertIn("_R2.umi_extracted.fastq.gz", extract)

    def test_adapter_trim_uses_plain_adapters(self) -> None:
        adapter_trim = rule_block(self.workflow, "cutadapt_trim_PE")
        self.assertIn("_R1.umi_extracted.fastq.gz", adapter_trim)
        self.assertIn("_R2.umi_extracted.fastq.gz", adapter_trim)
        self.assertIn(f'a1 = "{ADAPTER_R1}"', adapter_trim)
        self.assertIn(f'a2 = "{ADAPTER_R2}"', adapter_trim)
        self.assertIn("-a {params.a1} -A {params.a2}", adapter_trim)
        self.assertNotIn("min_overlap", adapter_trim)
        self.assertIn("minlen_r1 = 25", adapter_trim)
        self.assertIn("minlen_r2 = 15", adapter_trim)
        self.assertIn(
            "--minimum-length {params.minlen_r1}:{params.minlen_r2}",
            adapter_trim,
        )
        self.assertNotIn("--poly-a", adapter_trim)

    def test_step2_fixed_cuts_and_sense_first_poly_a(self) -> None:
        structure_trim = rule_block(self.workflow, "cutadapt_trim_step2")
        self.assertIn("_R1.trimmed.tmp.fastq.gz", structure_trim)
        self.assertIn("_R2.trimmed.tmp.fastq.gz", structure_trim)
        self.assertIn("minlen = 15", structure_trim)
        self.assertIn("r1_five_prime_structure_length = 3", structure_trim)
        self.assertIn("r1_three_prime_umi_length = 10", structure_trim)
        self.assertIn("r2_three_prime_structure_length = 3", structure_trim)
        # R2 is passed first, so -u cuts R2 and -U cuts R1.
        self.assertIn("-u -{params.r2_three_prime_structure_length}", structure_trim)
        self.assertIn("-U {params.r1_five_prime_structure_length}", structure_trim)
        self.assertIn("-U -{params.r1_three_prime_umi_length}", structure_trim)
        self.assertIn("--poly-a", structure_trim)
        self.assertIn("-o {output.r2} -p {output.r1}", structure_trim)
        self.assertIn("{input.r2} {input.r1}", structure_trim)

    def test_standard_pe_has_no_fixed_or_umi_trimming(self) -> None:
        standard = rule_block(
            self.standard_workflow, "cutadapt_trim_standard_pe"
        )
        self.assertIn('outdir / "reads_raw/{sample}/{sample}_R1.fastq.gz"', standard)
        self.assertIn("--poly-a", standard)
        self.assertNotIn("umi_tools", self.standard_workflow)
        self.assertNotIn("extract_umi", self.standard_workflow)
        self.assertNotRegex(standard, r"(?m)^\s+-[uU]\s")

    def test_standard_pe_mate_order_follows_strand_libtype(self) -> None:
        self.assertIn(
            'if config.get("strand_libtype", "RF") in {"RF", "R"}',
            self.standard_workflow,
        )
        standard = rule_block(
            self.standard_workflow, "cutadapt_trim_standard_pe"
        )
        self.assertIn(
            "-a {params.first_adapter} -A {params.second_adapter}", standard
        )
        self.assertIn(
            "-o {params.first_out:q} -p {params.second_out:q}", standard
        )
        self.assertIn("{params.first_in:q} {params.second_in:q}", standard)


@unittest.skipUnless(
    DEPENDENCIES_AVAILABLE,
    "cutadapt and umi_tools >=1.1.6 are required for the synthetic trimming test",
)
class TrimSequenceSyntheticTest(unittest.TestCase):
    """Run the r2_umi10 commands (umi_tools, step 1, step 2) on synthetic pairs."""

    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        self.environment = os.environ.copy()
        self.environment["MPLCONFIGDIR"] = str(self.root / "matplotlib")

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def run_command(self, command: list[str]) -> None:
        result = subprocess.run(
            command,
            check=False,
            cwd=self.root,
            env=self.environment,
            capture_output=True,
            text=True,
        )
        if result.returncode != 0:
            self.fail(
                f"Command failed ({result.returncode}): {' '.join(command)}\n"
                f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
            )

    def trim(
        self, pairs: dict[str, tuple[str, str]]
    ) -> tuple[dict[str, str], dict[str, str]]:
        """Trim raw (R1, R2) pairs; return final R1 and R2 keyed by name."""
        names = list(pairs)
        write_fastq_records(
            self.root / "raw_R1.fastq", [(n, pairs[n][0]) for n in names]
        )
        write_fastq_records(
            self.root / "raw_R2.fastq", [(n, pairs[n][1]) for n in names]
        )
        self.run_command(
            [
                UMI_TOOLS, "extract", "--bc-pattern2", "N" * 10,
                "-I", "raw_R1.fastq", "--read2-in", "raw_R2.fastq",
                "-S", "umi_R1.fastq", "--read2-out", "umi_R2.fastq",
                "--extract-method=string",
            ]
        )
        self.run_command(
            [
                CUTADAPT, "-a", ADAPTER_R1, "-A", ADAPTER_R2,
                "--minimum-length", STEP1_MINLEN, "--quality-cutoff", "20",
                "--cores", "1",
                "-o", "step1_R1.fastq", "-p", "step1_R2.fastq",
                "umi_R1.fastq", "umi_R2.fastq",
            ]
        )
        self.run_command(
            [
                CUTADAPT, "--cores", "1", "--minimum-length", STEP2_MINLEN,
                "--quality-cutoff", "20", "-u", "-3", "-U", "3", "-U", "-10",
                "--poly-a",
                "-o", "final_R2.fastq", "-p", "final_R1.fastq",
                "step1_R2.fastq", "step1_R1.fastq",
            ]
        )
        return (
            read_fastq_records(self.root / "final_R1.fastq"),
            read_fastq_records(self.root / "final_R2.fastq"),
        )

    @staticmethod
    def readthrough(r1_insert: str, r2_insert: str) -> tuple[str, str]:
        """Raw pair whose reads run through the UMI/structure into the adapter."""
        return (
            STRUCTURE + r1_insert + reverse_complement(UMI) + ADAPTER_R1,
            UMI + r2_insert + reverse_complement(STRUCTURE) + ADAPTER_R2,
        )

    def test_t_rich_raw_umi_is_extracted_before_trimming(self) -> None:
        final_r1, final_r2 = self.trim(
            {"pair": self.readthrough(R1_CORE, R2_CORE)}
        )
        self.assertEqual(final_r1["pair"], R1_CORE)
        self.assertEqual(final_r2["pair"], R2_CORE)
        names = (self.root / "final_R2.fastq").read_text().splitlines()[0]
        self.assertTrue(names.split()[0].endswith(f"_{UMI}"))

    def test_poly_a_is_trimmed_in_sense_orientation_only(self) -> None:
        final_r1, final_r2 = self.trim(
            {
                # poly(A) tail: R2 3' (sense) / poly(T) head at R1 5'.
                "tail": self.readthrough("TTTTTT" + R1_CORE, R2_CORE + "AAAAAA"),
                # T-run at the R2 5' RT-stop and its complement at R1 3'.
                "rtstop": self.readthrough(R1_CORE + "AAAAAA", "TTTTTT" + R2_CORE),
                # tRNA 3' CCA (+1 A) is not a poly(A) tail.
                "cca": self.readthrough("TTGG" + R1_CORE, R2_CORE + "CCAA"),
            }
        )
        self.assertEqual(final_r1["tail"], R1_CORE)
        self.assertEqual(final_r2["tail"], R2_CORE)
        self.assertEqual(final_r1["rtstop"], R1_CORE + "AAAAAA")
        self.assertEqual(final_r2["rtstop"], "TTTTTT" + R2_CORE)
        self.assertEqual(final_r1["cca"], "TTGG" + R1_CORE)
        self.assertEqual(final_r2["cca"], R2_CORE + "CCAA")

    def test_reads_without_readthrough_lose_fixed_3prime_bases(self) -> None:
        # Known M6 limitation (KNOWN_ISSUES): the fixed 10-nt (R1) and 3-nt
        # (R2) 3' cuts also remove genuine cDNA when there is no read-through.
        rng = random.Random(7)
        r1_body = "G" + random_sequence(rng, 145) + "C"
        r2_body = "C" + random_sequence(rng, 134) + "GCCTC"
        final_r1, final_r2 = self.trim(
            {"long": (STRUCTURE + r1_body, UMI + r2_body)}
        )
        self.assertEqual(final_r1["long"], r1_body[:-10])
        self.assertEqual(final_r2["long"], r2_body[:-3])

    def test_operative_length_floor_is_15_nt(self) -> None:
        final_r1, final_r2 = self.trim(
            {
                "insert15": self.readthrough(R1_CORE[:15], R2_CORE[:15]),
                "insert14": self.readthrough(R1_CORE[:14], R2_CORE[:14]),
                "insert11": self.readthrough(R1_CORE[:11], R2_CORE[:11]),
            }
        )
        self.assertEqual(set(final_r1), {"insert15"})
        self.assertEqual(set(final_r2), {"insert15"})
        self.assertEqual(final_r1["insert15"], R1_CORE[:15])
        self.assertEqual(final_r2["insert15"], R2_CORE[:15])


@unittest.skipUnless(
    CUTADAPT is not None,
    "cutadapt is required for the standard paired-end synthetic trimming test",
)
class StandardPairedEndSyntheticTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def run_rf(self, r1: str, r2: str) -> tuple[str, str]:
        """Run the RF (R2-first) standard_pe command on one pair."""
        raw_r1 = self.root / "raw_R1.fastq"
        raw_r2 = self.root / "raw_R2.fastq"
        final_r1 = self.root / "final_R1.fastq"
        final_r2 = self.root / "final_R2.fastq"
        write_fastq(raw_r1, "standard", r1)
        write_fastq(raw_r2, "standard", r2)
        result = subprocess.run(
            [
                CUTADAPT,
                "-a", ADAPTER_R2, "-A", ADAPTER_R1,
                "--minimum-length", "15", "--quality-cutoff", "20",
                "--poly-a", "--cores", "1",
                "-o", str(final_r2), "-p", str(final_r1),
                str(raw_r2), str(raw_r1),
            ],
            check=False,
            cwd=self.root,
            capture_output=True,
            text=True,
        )
        if result.returncode != 0:
            self.fail(
                f"cutadapt failed:\nstdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}"
            )
        name_r1, sequence_r1 = read_fastq(final_r1)
        name_r2, sequence_r2 = read_fastq(final_r2)
        self.assertEqual(name_r1, "standard")
        self.assertEqual(name_r2, "standard")
        return sequence_r1, sequence_r2

    def test_biological_terminal_bases_are_retained(self) -> None:
        r1_core = "AACCGGTTAACTGACCTGACCGTACG"
        r2_core = "TTGGAACCTTGTACGGTACCTGACCA"
        sequence_r1, sequence_r2 = self.run_rf(
            r1_core + ADAPTER_R1, r2_core + ADAPTER_R2
        )
        self.assertEqual(sequence_r1, r1_core)
        self.assertEqual(sequence_r2, r2_core)

    def test_rf_poly_a_tail_is_trimmed_at_r2_3prime_and_r1_5prime(self) -> None:
        r1_core = "CCGGTTAACTGACCTGACCGTACG"
        r2_core = "TTTTTTGGAACCTTGTACGGTACC"
        sequence_r1, sequence_r2 = self.run_rf(
            "TTTTTTTT" + r1_core + ADAPTER_R1,
            r2_core + "AAAAAAAA" + ADAPTER_R2,
        )
        self.assertEqual(sequence_r1, r1_core)
        # The R2 5' T-run is sequence, not a poly(T) head of the sense read.
        self.assertEqual(sequence_r2, r2_core)


if __name__ == "__main__":
    unittest.main()
