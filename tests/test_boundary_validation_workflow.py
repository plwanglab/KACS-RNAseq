#!/usr/bin/env python3
"""Static contracts for the consolidated production v5 workflow."""

from pathlib import Path
import unittest


PIPELINE_DIR = Path(__file__).resolve().parent.parent


def rule_block(text: str, rule_name: str, next_rule_name: str) -> str:
    start = text.index(f"rule {rule_name}:")
    end = text.index(f"rule {next_rule_name}:", start)
    return text[start:end]


class BoundaryValidationWorkflowTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.main = (PIPELINE_DIR / "csrna_pipeline_v5.smk").read_text()
        cls.mapping = (PIPELINE_DIR / "map_and_quant_v5.smk").read_text()

    def test_one_star_rule_emits_both_coordinate_systems(self) -> None:
        star = rule_block(self.mapping, "star_align_v5", "sort_star_bam")
        for shared_option in (
            "--readFilesCommand zcat",
            "--outFilterType BySJout",
            "--sjdbGTFfile {params.gtf:q}",
            "--outFilterMultimapNmax {params.multimap_n}",
            "--outSAMtype BAM Unsorted",
            "--outReadsUnmapped Fastx",
            "--quantMode TranscriptomeSAM",
            "--quantTranscriptomeSAMoutput BanSingleEnd",
        ):
            self.assertIn(shared_option, star)
        self.assertEqual(self.mapping.count("rule star_align"), 1)
        self.assertIn("{sample}.Aligned.out.bam", star)
        self.assertIn("{sample}.v5.Aligned.toTranscriptome.out.bam", star)

    def test_only_v5_transcriptome_bam_feeds_salmon_and_homology(self) -> None:
        for salmon_option in (
            "--discardOrphans",
            "--seqBias",
            "--gcBias",
            "--numBootstraps 30",
        ):
            self.assertIn(salmon_option, self.mapping)
        self.assertIn("samtools quickcheck", self.mapping)
        self.assertIn(".transcriptome.rmdup.v5.bam", self.mapping)
        self.assertIn(
            'outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.sf"',
            self.mapping,
        )
        self.assertNotIn(
            'outdir / "quant_STAR-salmon.{mode}/{sample}/quant.sf"',
            self.mapping,
        )
        self.assertIn("rule merge_homology_quant_v5:", self.mapping)

    def test_featurecounts_policy_is_pinned(self) -> None:
        for common_option in (
            "-F GTF",
            "-t exon",
            "-g gene_id",
            "-s {params.strand}",
            "--countReadPairs",
            "--minOverlap 15",
        ):
            self.assertIn(common_option, self.mapping)
        self.assertIn("strand = FEATURECOUNTS_STRAND", self.mapping)
        self.assertIn('config.get("featurecounts_strand", 2)', self.main)
        self.assertIn('"fractional": "-M -O --fraction"', self.mapping)
        self.assertIn('"unique": ""', self.mapping)
        for forbidden_option in (
            "--fracOverlap",
            "--primary",
            "--ignoreDup",
            "-B",
            "-C",
        ):
            self.assertNotIn(forbidden_option, self.mapping)

    def test_default_dag_targets_v5_salmon_and_both_count_policies(self) -> None:
        self.assertIn(
            'outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.sf"',
            self.main,
        )
        self.assertIn(
            '"featureCounts_STAR_gene.{mode}/{sample}/'
            '{sample}.gene.{count_policy}.counts"',
            self.main,
        )
        self.assertIn('count_policy=["fractional", "unique"]', self.main)
        self.assertIn('include: "map_and_quant_v5.smk"', self.main)
        self.assertNotIn('include: "map_and_quant_v4.smk"', self.main)
        self.assertNotIn('include: "transcriptome_v5.smk"', self.main)
        self.assertNotIn('include: "featurecounts_validation.smk"', self.main)


if __name__ == "__main__":
    unittest.main()
