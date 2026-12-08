#!/usr/bin/env python3
"""Focused regressions for the self-contained Apptainer pipeline runtime."""

from __future__ import annotations

import gzip
import importlib.util
import json
import os
import tempfile
import unittest
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parent.parent


def load_module(name: str, relative_path: str):
    path = PIPELINE_DIR / relative_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


LINK = load_module("link_fastq", "scripts/link_fastq.py")
SPLIT = load_module("split_bam_by_strand", "scripts/split_bam_by_strand.py")
COUNT = load_module("count_small_rna", "scripts/count_small_rna.py")
UTILS = load_module("pipeline_utils", "utils.py")


class LocalHelperTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)

    def tearDown(self) -> None:
        self.temporary_directory.cleanup()

    def write_gzip(self, name: str, text: str) -> Path:
        path = self.root / name
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
        return path

    def test_link_fastq_symlinks_one_lane_and_concatenates_multiple(self) -> None:
        lane1 = self.write_gzip("lane1.fastq.gz", "lane1\n")
        lane2 = self.write_gzip("lane2.fastq.gz", "lane2\n")

        linked = self.root / "single.fastq.gz"
        LINK.stage_fastqs([lane1.resolve()], linked)
        self.assertTrue(linked.is_symlink())
        self.assertEqual(linked.resolve(), lane1.resolve())

        merged = self.root / "merged.fastq.gz"
        LINK.stage_fastqs([lane1.resolve(), lane2.resolve()], merged)
        self.assertFalse(merged.is_symlink())
        with gzip.open(merged, "rt", encoding="utf-8") as handle:
            self.assertEqual(handle.read(), "lane1\nlane2\n")

    def test_sample_loader_merges_lanes_and_writes_inventory(self) -> None:
        sheet = self.root / "samples.tsv"
        sheet.write_text(
            f"##path={self.root}\n"
            "##genome=hg38\n"
            "sample\tR1\tR2\trun\n"
            "S1\tone_R1.fastq.gz\tone_R2.fastq.gz\t1\n"
            "S1\ttwo_R1.fastq.gz\ttwo_R2.fastq.gz\t2\n",
            encoding="utf-8",
        )
        prefix = self.root / "output" / "sample_info"
        with self.assertWarns(UserWarning):
            samples = UTILS.load_sample_info(
                str(sheet),
                allow_multi_runs=True,
                save_prefix=str(prefix),
            )

        self.assertEqual(list(samples), ["S1.hg38"])
        self.assertEqual(
            samples["S1.hg38"]["R1"],
            [
                str(self.root / "one_R1.fastq.gz"),
                str(self.root / "two_R1.fastq.gz"),
            ],
        )
        self.assertEqual(samples["S1.hg38"]["__layout__"], "PE")
        self.assertEqual(
            json.loads(Path(f"{prefix}.json").read_text(encoding="utf-8")),
            samples,
        )
        self.assertTrue(Path(f"{prefix}.csv").is_file())

    def test_strand_command_contract(self) -> None:
        bam = Path("/data/input.bam")
        prefix = Path("/data/output")
        rf_fwd, rf_rev = SPLIT.build_view_commands(
            bam,
            prefix,
            libtype="RF",
            threads=4,
        )
        self.assertIn("(flag & 83) == 83", " ".join(rf_fwd))
        self.assertIn("(flag & 99) == 99", " ".join(rf_rev))
        self.assertEqual(rf_fwd[-2:], ["-o", "/data/output.fwd.bam"])
        self.assertEqual(rf_rev[-2:], ["-o", "/data/output.rev.bam"])

        f_fwd, f_rev = SPLIT.build_view_commands(
            bam,
            prefix,
            libtype="F",
            threads=1,
        )
        self.assertIn("-F", f_fwd)
        self.assertIn("-f", f_rev)

    def test_resource_paths_resolve_against_resources_dir(self) -> None:
        base = self.root / "refs"
        resources = {
            "STAR_GENOME_TRNA_RRNA_INDEX": {"hg38": "hg38/STAR"},
            "HOMOLOGY_REFERENCE_DIR": {
                "mm10": {"exact": "mm10/exact", "near95": "/abs/near95"}
            },
            "BLACKLIST": {"hg38": "~/bl.bed", "mm10": "$CSRNA_TEST_REF/bl.bed"},
            "EMPTY": {"dm6": ""},
            "LIST": ["a.txt", 3],
        }
        os.environ["CSRNA_TEST_REF"] = "/env/refs"
        try:
            resolved = UTILS.resolve_resource_paths(resources, base)
        finally:
            del os.environ["CSRNA_TEST_REF"]
        self.assertEqual(
            resolved["STAR_GENOME_TRNA_RRNA_INDEX"]["hg38"], str(base / "hg38/STAR")
        )
        self.assertEqual(
            resolved["HOMOLOGY_REFERENCE_DIR"]["mm10"],
            {"exact": str(base / "mm10/exact"), "near95": "/abs/near95"},
        )
        self.assertEqual(
            resolved["BLACKLIST"]["hg38"], os.path.expanduser("~/bl.bed")
        )
        self.assertEqual(resolved["BLACKLIST"]["mm10"], "/env/refs/bl.bed")
        self.assertEqual(resolved["EMPTY"]["dm6"], "")
        self.assertEqual(resolved["LIST"], [str(base / "a.txt"), 3])

    def test_shipped_resources_are_relative_and_cover_hg38_mm10(self) -> None:
        import yaml

        resources = yaml.safe_load(
            (PIPELINE_DIR / "resources.yaml").read_text(encoding="utf-8")
        )
        for key in (
            "STAR_GENOME_TRNA_RRNA_INDEX",
            "STAR_GENOME_TRNA_RRNA_GTF",
            "SALMON_TRANSCRIPTOME_FASTA",
            "TX2GENE_V4",
            "GENE_TABLE",
            "HOMOLOGY_REFERENCE_DIR",
            "COMPUTEMATRIX_REF",
            "BLACKLIST",
            "RSEQC_REF",
        ):
            self.assertEqual(set(resources[key]), {"hg38", "mm10"}, key)
        leaves = []

        def collect(value):
            if isinstance(value, dict):
                for item in value.values():
                    collect(item)
            else:
                leaves.append(value)

        collect(resources)
        self.assertTrue(leaves)
        for leaf in leaves:
            self.assertFalse(str(leaf).startswith(("/", "~", "$")), leaf)

    def test_run_manifest_accepts_empty_optional_labels(self) -> None:
        import hashlib
        import subprocess
        import sys

        refs = self.root / "refs"
        refs.mkdir()
        resources = refs / "resources.yaml"
        resources.write_text(
            "STAR_GENOME_TRNA_RRNA_INDEX:\n  hg38: hg38/STAR\n", encoding="utf-8"
        )
        sample_info = self.root / "sample_info.json"
        sample_info.write_text(
            json.dumps({"S1.hg38": {"genome": "hg38", "R1": "a", "R2": "b"}}),
            encoding="utf-8",
        )
        qc = self.root / "S1.protocol_qc.json"
        qc.write_text(
            json.dumps(
                {
                    "sample_id": "S1.hg38",
                    "pairs_inspected": 1,
                    "r2_first10": {
                        "unique_prefixes": 1,
                        "empirical_entropy_bits": 0.0,
                    },
                }
            ),
            encoding="utf-8",
        )
        manifest = self.root / "run_manifest.json"
        workflow = (PIPELINE_DIR / "csrna_pipeline_v5.smk").read_text()
        for option in ("container", "container-sha256", "batch", "analysis-release"):
            self.assertRegex(workflow, rf"--{option}=\{{params\.\w+:q\}}")
        result = subprocess.run(
            [
                sys.executable,
                str(PIPELINE_DIR / "scripts" / "write_run_manifest.py"),
                "--sample-info", str(sample_info),
                "--resources", str(resources),
                "--protocol-qc", str(qc),
                "--entrypoint", "csrna_pipeline_v5.smk",
                "--pipeline-version", "5.1.0",
                "--container=",
                "--container-sha256=",
                "--assay", "KacsRNA-seq",
                "--batch=",
                "--analysis-release=",
                "--library-protocol", "r2_umi10",
                "--deduplication", "UMICollapse",
                "--salmon-libtype", "ISR",
                "--strand-libtype", "RF",
                "--featurecounts-strand", "2",
                "--control-depletion", "false",
                "--json", str(manifest),
                "--tsv", str(self.root / "run_manifest.tsv"),
            ],
            check=False,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(manifest.read_text(encoding="utf-8"))
        self.assertEqual(report["schema_version"], 2)
        self.assertEqual(report["pipeline"]["version"], "5.1.0")
        self.assertEqual(report["container"], {"image": None, "sha256": None})
        self.assertIsNone(report["analysis"]["batch"])
        self.assertEqual(
            report["resources_sha256"],
            hashlib.sha256(resources.read_bytes()).hexdigest(),
        )
        self.assertEqual(
            report["references"]["hg38"]["STAR_GENOME_TRNA_RRNA_INDEX"],
            str(refs / "hg38/STAR"),
        )

    def test_small_rna_summary_matches_gene_intersection(self) -> None:
        annotation = self.root / "genes.tsv"
        annotation.write_text(
            "gene_id\tgene_type\n"
            "g1\ttRNA\n"
            "g2\ttRNA\n"
            "g3\tsnoRNA\n"
            "g4\tsnRNA\n"
            "g5\tprotein_coding\n"
            "absent\ttRNA\n",
            encoding="utf-8",
        )
        quant = self.root / "quant.genes.sf"
        quant.write_text(
            "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
            "g1\t10\t9\t0\t1.25\n"
            "g2\t10\t9\t0\t2.75\n"
            "g3\t10\t9\t0\t3\n"
            "g4\t10\t9\t0\t4\n"
            "g5\t10\t9\t0\t5\n",
            encoding="utf-8",
        )
        rows = COUNT.summarize(annotation, quant, sample="S1.hg38")
        self.assertEqual(
            rows,
            [
                ("S1.hg38", "tRNA", 4.0),
                ("S1.hg38", "snoRNA", 3.0),
                ("S1.hg38", "snRNA", 4.0),
                ("S1.hg38", "protein_coding", 5.0),
            ],
        )


class WorkflowContractTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.main = (PIPELINE_DIR / "csrna_pipeline_v5.smk").read_text()
        cls.mapping = (PIPELINE_DIR / "map_and_quant_v5.smk").read_text()
        cls.stats = (PIPELINE_DIR / "stats_and_qc.smk").read_text()
        cls.fastq_screen = (PIPELINE_DIR / "fastq_screen.smk").read_text()
        cls.definition = (
            PIPELINE_DIR / "containers" / "csrna-pipeline.def"
        ).read_text()
        cls.environment = (
            PIPELINE_DIR / "containers" / "environment" / "bioinfo.yml"
        ).read_text()
        cls.localhost = (PIPELINE_DIR / "run_csrna.localhost.sh").read_text()
        cls.slurm = (PIPELINE_DIR / "run_csrna.slurm.sh").read_text()
        cls.slurm_profile = (
            PIPELINE_DIR / "profiles" / "slurm" / "config.yaml"
        ).read_text()

    def test_native_rule_execution_is_rejected(self) -> None:
        self.assertIn("CSRNA_PIPELINE_CONTAINER", self.main)
        self.assertIn("CSRNA_SNAKEMAKE_MODE", self.main)
        self.assertIn("Native host execution is disabled", self.main)

    def test_no_run_directive_or_active_biock_command_remains(self) -> None:
        for workflow in PIPELINE_DIR.glob("*.smk"):
            for line in workflow.read_text().splitlines():
                self.assertFalse(
                    line.lstrip().startswith("run:"),
                    f"non-containerized run directive in {workflow}",
                )
        runtime_text = "\n".join(
            (self.main, self.mapping, self.stats, self.fastq_screen)
        )
        for forbidden in (
            "biock_split_bam_by_strand",
            "biock_multiqc",
            "merge_bed.py",
            "biock_pipelines_root",
            "link_fastq_bin",
        ):
            self.assertNotIn(forbidden, runtime_text)

    def test_strand_bam_indexes_are_explicit_coverage_inputs(self) -> None:
        self.assertIn("bai = STRANDED_ANALYSIS_BAI", self.stats)
        self.assertIn(
            'STRANDED_ANALYSIS_BAI = Path(f"{STRANDED_ANALYSIS_BAM}.bai")',
            self.stats,
        )
        coverage = self.stats[
            self.stats.index("rule bamCoverage:"):
            self.stats.index("rule computeMatrix_scaled_regions_stranded:")
        ]
        self.assertIn("python3 {params.script:q}", coverage)
        self.assertIn("{input.bam:q}", coverage)
        self.assertIn("str(FRACTIONAL_COVERAGE_BIN)", coverage)
        self.assertNotIn("bamCoverage \\", coverage)

    def test_launchers_use_supported_writable_home_mapping(self) -> None:
        for launcher in (self.localhost, self.slurm):
            self.assertIn("--home", launcher)
            self.assertNotIn("--env HOME=", launcher)
            self.assertNotIn("--no-home", launcher)
            self.assertIn("MPLCONFIGDIR", launcher)
        self.assertIn("--home $CONTAINER_HOME:$HOME", self.slurm)
        self.assertIn('--singularity-args "$SINGULARITY_ARGS"', self.slurm)
        self.assertNotIn("--env HOME=", self.slurm_profile)
        self.assertNotIn("--no-home", self.slurm_profile)

    def test_localhost_launcher_runs_from_pipeline_dir(self) -> None:
        # Apptainer auto-mounts the host cwd; it must be the bound pipeline dir.
        self.assertLess(
            self.localhost.index('cd "$PIPE_DIR"\napptainer exec'),
            self.localhost.index("snakemake -s"),
        )

    def test_container_installs_fastq_screen_without_vendor_sources(self) -> None:
        self.assertIn("fastq-screen=0.16.0", self.environment)
        self.assertNotIn("macs3=", self.environment)
        self.assertNotIn("vendor/", self.definition)
        self.assertNotIn("/opt/biock", self.definition)
        self.assertNotIn("CSRNA_FASTQ_SCREEN", self.definition)
        self.assertIn("fastq_screen", self.definition)

    def test_fastq_screen_requires_only_an_explicit_config(self) -> None:
        self.assertIn("fastq_screen.config is required", self.main)
        self.assertIn("fastq_screen", self.fastq_screen)
        self.assertNotIn('get("bin"', self.fastq_screen)
        self.assertNotIn("CSRNA_FASTQ_SCREEN", self.fastq_screen)
        self.assertIn("--subset 200000", self.fastq_screen)
        self.assertNotIn("--nohits", self.fastq_screen)
        self.assertIn("multiqc", self.fastq_screen)

    def test_v4_mapping_rules_are_retired(self) -> None:
        for obsolete in (
            "csrna_pipeline_v4.smk",
            "map_and_quant_v4.smk",
            "transcriptome_v5.smk",
            "featurecounts_validation.smk",
        ):
            self.assertFalse((PIPELINE_DIR / obsolete).exists(), obsolete)
        self.assertIn('include: "map_and_quant_v5.smk"', self.main)
        self.assertNotIn('include: "map_and_quant_v4.smk"', self.main)

    def test_one_star_rule_emits_genome_and_corrected_transcriptome_bams(
        self,
    ) -> None:
        self.assertEqual(self.mapping.count("rule star_align"), 1)
        self.assertIn("rule star_align_v5:", self.mapping)
        self.assertNotIn("star_align_transcriptome_v5", self.mapping)
        for required in (
            "--outSAMtype BAM Unsorted",
            "--quantMode TranscriptomeSAM",
            "--quantTranscriptomeSAMoutput BanSingleEnd",
            "{sample}.Aligned.out.bam",
            "{sample}.v5.Aligned.toTranscriptome.out.bam",
        ):
            self.assertIn(required, self.mapping)

    def test_v5_salmon_is_the_only_production_transcriptome_quant(self) -> None:
        self.assertIn(
            '"quant_STAR-salmon.{mode}.v5/{sample}/quant.genes.sf"',
            self.main,
        )
        self.assertNotIn(
            '"quant_STAR-salmon.{mode}/{sample}/quant.sf"',
            self.main,
        )
        self.assertNotIn(
            '"quant_STAR-salmon.{mode}/{sample}/quant.sf"',
            self.mapping,
        )
        for corrected_input in (
            "quant_STAR-salmon.{mode}.v5/{sample}/quant.genes.sf",
            "bam = TRANSCRIPTOME_ANALYSIS_BAM",
        ):
            self.assertIn(corrected_input, self.stats)

    def test_featurecounts_policies_are_production_targets(self) -> None:
        for required in (
            'rule featurecounts_star_gene:',
            '"fractional": "-M -O --fraction"',
            '"unique": ""',
            "--countReadPairs",
            "--minOverlap 15",
        ):
            self.assertIn(required, self.mapping)
        for target in (
            'TX_BAM_STEM="transcriptome.rmdup.v5"',
            'TX_BAM_STEM="transcriptome.all_reads.v5"',
            "quant_STAR-salmon.treatment.v5",
            "gene.fractional.counts",
            "gene.unique.counts",
        ):
            self.assertIn(target, self.slurm)
        self.assertNotIn(
            "quant_STAR-salmon.treatment/$SAMPLE/quant.sf",
            self.slurm,
        )


if __name__ == "__main__":
    unittest.main()
