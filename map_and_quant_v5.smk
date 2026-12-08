
STAR_INDEX = RESOURCES["STAR_GENOME_TRNA_RRNA_INDEX"]
STAR_GTF = RESOURCES["STAR_GENOME_TRNA_RRNA_GTF"]
SALMON_LIBTYPE = config.get("salmon_libtype", "ISR")
assert SALMON_LIBTYPE in {"ISR", "ISF", "IU", "A"}, (
    "Unsupported salmon_libtype. Use one of: ISR, ISF, IU, A."
)
TMPDIR = os.path.expanduser(str(config.get("tmpdir", outdir / "tmp")))


def star_alignment_input(wildcards, read):
    if CONTROL_DEPLETION and wildcards.mode == "treatment":
        return (
            outdir
            / (
                f"control_depletion/{wildcards.sample}/{wildcards.sample}_"
                f"{read}.both_unmapped.fastq.gz"
            )
        )
    return (
        outdir
        / (
            f"reads_trimmed/{wildcards.sample}/{wildcards.sample}_"
            f"{read}.trimmed.fastq.gz"
        )
    )


rule star_align_v5:
    wildcard_constraints:
        mode = "treatment|control"
    input:
        r1 = lambda wildcards: star_alignment_input(wildcards, "R1"),
        r2 = lambda wildcards: star_alignment_input(wildcards, "R2"),
    output:
        genome_bam = temp(outdir / "alignment_STAR.{mode}/{sample}/{sample}.Aligned.out.bam"),
        tx_bam = temp(
            outdir
            / "alignment_STAR.{mode}/{sample}/{sample}.v5.Aligned.toTranscriptome.out.bam"
        ),
    params:
        index = lambda wildcards: STAR_INDEX[SAMPLE_DATA[wildcards.sample]['genome' if wildcards.mode == "treatment" else "control"]],
        gtf = lambda wildcards: STAR_GTF[SAMPLE_DATA[wildcards.sample]['genome' if wildcards.mode == "treatment" else "control"]],
        prefix = lambda wildcards: f"{outdir}/alignment_STAR.{wildcards.mode}/{wildcards.sample}/{wildcards.sample}.",
        star_tx_bam = lambda wildcards: (
            f"{outdir}/alignment_STAR.{wildcards.mode}/{wildcards.sample}/"
            f"{wildcards.sample}.Aligned.toTranscriptome.out.bam"
        ),
        multimap_n = 100
    log:
        outdir / "logs/alignment_STAR.{mode}/{sample}/{sample}.star_align_v5.log"
    threads:
        16
    resources:
        mem_mb = lambda wildcards, attempt: 1024 * min(96, (40 + 16 * (attempt - 1))),
        runtime = lambda wildcards, attempt: 120 + 600 * (attempt - 1)
    shell:
        """
        STAR \
            --runThreadN {threads} \
            --genomeDir {params.index:q} \
            --readFilesIn {input.r1:q} {input.r2:q} \
            --readFilesCommand zcat \
            --outFilterType BySJout \
            --outFileNamePrefix {params.prefix:q} \
            --sjdbGTFfile {params.gtf:q} \
            --outFilterMultimapNmax {params.multimap_n} \
            --outSAMtype BAM Unsorted \
            --outReadsUnmapped Fastx \
            --quantMode TranscriptomeSAM \
            --quantTranscriptomeSAMoutput BanSingleEnd \
            > {log:q} 2>&1 && \
        mv {params.star_tx_bam:q} {output.tx_bam:q} && \
        gzip -f {params.prefix:q}Unmapped.out.mate1 && \
        gzip -f {params.prefix:q}Unmapped.out.mate2
        """

rule sort_star_bam:
    wildcard_constraints:
        mode = "treatment|control",
    input:
        bam = outdir / "alignment_STAR.{mode}/{sample}/{sample}.Aligned.out.bam",
    output:
        sorted_bam = temp(outdir / "alignment_STAR.{mode}/{sample}/{sample}.Aligned.sortedByCoord.out.bam"),
        bai = temp(outdir / "alignment_STAR.{mode}/{sample}/{sample}.Aligned.sortedByCoord.out.bam.bai")
    threads:
        8
    resources:
        mem_mb = 1024 * 20
    shell:
        """
        samtools sort -@ {threads} -m 1800M -o {output.sorted_bam} {input.bam} && \
        samtools index -@ {threads} {output.sorted_bam}
        """


rule sort_star_bam_all_reads:
    wildcard_constraints:
        mode = "treatment|control",
    input:
        bam = outdir / "alignment_STAR.{mode}/{sample}/{sample}.Aligned.out.bam",
    output:
        bam = outdir / "alignment_STAR.{mode}/{sample}/{sample}.all_reads.bam",
        bai = outdir / "alignment_STAR.{mode}/{sample}/{sample}.all_reads.bam.bai"
    threads:
        8
    resources:
        mem_mb = 1024 * 20
    shell:
        """
        samtools sort -@ {threads} -m 1800M \
            -o {output.bam:q} {input.bam:q} &&
        samtools index -@ {threads} {output.bam:q}
        """


rule umicollapse_rmdup:
    wildcard_constraints:
        mode = "treatment|control",
    priority:
        1000
    input:
        outdir / "alignment_STAR.{mode}/{sample}/{sample}.Aligned.sortedByCoord.out.bam",
        outdir / "alignment_STAR.{mode}/{sample}/{sample}.Aligned.sortedByCoord.out.bam.bai",
    output:
        bam = outdir / "alignment_STAR.{mode}/{sample}/{sample}.rmdup.bam",
        bai = outdir / "alignment_STAR.{mode}/{sample}/{sample}.rmdup.bam.bai"
    log:
        outdir / "alignment_STAR.{mode}/{sample}/{sample}.umicollapse_rmdup.log",
    resources:
        # mem_mb = 1024 * 64,
        mem_mb = lambda wildcards, attempt: 1024 * min(120, (100 + 30 * (attempt - 1))),
        tmpdir = TMPDIR
    threads:
        8
    shell:
        """
        mkdir -p {resources.tmpdir} && \
        export TMPDIR={resources.tmpdir} && \
        export _JAVA_OPTIONS="-Xms4G -Xmx64G -Xss1G -Djava.io.tmpdir={resources.tmpdir}" && \
        umicollapse bam \
            -i {input[0]} \
            -o {output.bam} \
            --umi-sep _ \
            --data delete --algo adj \
            --paired --two-pass 2>&1 | tee {log} && \
        samtools index -@ {threads} {output.bam}
        """

rule get_unique_readnames:
    wildcard_constraints:
        mode = "treatment|control",
    input:
        bam = outdir / "alignment_STAR.{mode}/{sample}/{sample}.rmdup.bam",
    output:
        txt = outdir / "alignment_STAR.{mode}/{sample}/{sample}.rmdup_readnames.txt.gz"
    threads:
        8
    resources:
        mem_mb = 1024 * 20
    shell:
        """
        samtools view -@ {threads} {input.bam} | cut -f1 | uniq | sort --parallel={threads} -S 4G | uniq | gzip > {output.txt}
        """

rule dedup_transcriptome_bam_v5:
    wildcard_constraints:
        mode = "treatment|control",
    input:
        tx_bam = (
            outdir
            / "alignment_STAR.{mode}/{sample}/{sample}.v5.Aligned.toTranscriptome.out.bam"
        ),
        readnames = (
            outdir
            / "alignment_STAR.{mode}/{sample}/{sample}.rmdup_readnames.txt.gz"
        )
    output:
        tx_dedup_bam = (
            outdir
            / "alignment_STAR.{mode}/{sample}/{sample}.transcriptome.rmdup.v5.bam"
        )
    log:
        (
            outdir
            / "logs/alignment_STAR.{mode}/{sample}/{sample}.dedup_transcriptome_v5.log"
        )
    threads:
        8
    resources:
        mem_mb = 1024 * 8
    shell:
        """
        samtools view -b -@ {threads} -N <(zcat {input.readnames:q}) \
            {input.tx_bam:q} -o {output.tx_dedup_bam:q} \
            > {log:q} 2>&1 && \
        samtools quickcheck {output.tx_dedup_bam:q} >> {log:q} 2>&1
        """


rule retain_transcriptome_all_reads_v5:
    wildcard_constraints:
        mode = "treatment|control",
    input:
        tx_bam = (
            outdir
            / "alignment_STAR.{mode}/{sample}/{sample}.v5.Aligned.toTranscriptome.out.bam"
        )
    output:
        tx_bam = (
            outdir
            / "alignment_STAR.{mode}/{sample}/{sample}.transcriptome.all_reads.v5.bam"
        )
    log:
        (
            outdir
            / "logs/alignment_STAR.{mode}/{sample}/{sample}.retain_transcriptome_all_reads_v5.log"
        )
    threads:
        8
    resources:
        mem_mb = 1024 * 8
    shell:
        """
        samtools view -b -@ {threads} {input.tx_bam:q} \
            -o {output.tx_bam:q} > {log:q} 2>&1 &&
        samtools quickcheck {output.tx_bam:q} >> {log:q} 2>&1
        """


SALMON_TX_FASTA = RESOURCES["SALMON_TRANSCRIPTOME_FASTA"]
SALMON_TX2GENE = RESOURCES["TX2GENE_V4"]
rule salmon_quant_alignment_v5:
    input:
        tx_bam = TRANSCRIPTOME_ANALYSIS_BAM,
    output:
        sf = outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.sf",
        genesf = outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.genes.sf",
    params:
        index = lambda wildcards: SALMON_TX_FASTA[SAMPLE_DATA[wildcards.sample]['genome' if wildcards.mode == "treatment" else "control"]],
        outdir = lambda wildcards: (
            outdir / f"quant_STAR-salmon.{wildcards.mode}.v5/{wildcards.sample}"
        ),
        libtype = SALMON_LIBTYPE,
        genemap = lambda wildcards: SALMON_TX2GENE[SAMPLE_DATA[wildcards.sample]['genome' if wildcards.mode == "treatment" else "control"]],
        salmon = "salmon"
    log:
        outdir / "quant_STAR-salmon.{mode}.v5/{sample}/salmon_quant.log",
    threads:
        8
    resources:
        # mem_mb = 1024 * 48
        mem_mb = lambda wildcards, attempt: 1024 * min(120, (60 + 30 * (attempt - 1))),
    shell:
        """
        {params.salmon} quant \
            -t {params.index} \
            -l {params.libtype} \
            -a {input.tx_bam} \
            -o {params.outdir} \
            --geneMap {params.genemap} \
            --discardOrphans \
            --seqBias \
            --gcBias \
            --numBootstraps 30 \
            -p {threads} \
            > {log} 2>&1
        """


HOMOLOGY_MERGE_BIN = PIPELINE_DIR / "merge_homology_quant.py"
assert HOMOLOGY_MERGE_BIN.is_file(), (
    f"Cannot find homology quantification helper: {HOMOLOGY_MERGE_BIN}"
)


def _homology_genome(wildcards):
    genome_field = "genome" if wildcards.mode == "treatment" else "control"
    return SAMPLE_DATA[wildcards.sample][genome_field]


def _homology_mode(wildcards):
    return HOMOLOGY_QUANT_MODES[wildcards.identity]


def _homology_reference_file(wildcards, filename):
    return homology_reference_dir(
        _homology_genome(wildcards), _homology_mode(wildcards)
    ) / filename


rule merge_homology_quant_v5:
    wildcard_constraints:
        mode = "treatment|control",
        identity = "100|95"
    input:
        sf = outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.sf",
        groups = lambda wildcards: _homology_reference_file(
            wildcards, "homology.groups.tsv"
        ),
        representatives = lambda wildcards: _homology_reference_file(
            wildcards, "homology.representatives.fa"
        ),
        tx2gene = lambda wildcards: _homology_reference_file(
            wildcards, "homology.tx2gene.tsv"
        ),
        gene_table = lambda wildcards: _homology_reference_file(
            wildcards, "homology.gene_table.tsv"
        ),
        manifest = lambda wildcards: _homology_reference_file(
            wildcards, "homology.manifest.json"
        )
    output:
        sf = (
            outdir
            / "quant_STAR-salmon.{mode}.v5/{sample}/quant.homology{identity}.sf"
        )
    params:
        bin = str(HOMOLOGY_MERGE_BIN),
        reference_dir = lambda wildcards: homology_reference_dir(
            _homology_genome(wildcards), _homology_mode(wildcards)
        ),
        genome = _homology_genome,
        homology_mode = _homology_mode
    threads:
        1
    resources:
        mem_mb = 2048,
        runtime = 30
    shell:
        """
        python3 {params.bin:q} \
            --quant {input.sf:q} \
            --reference-dir {params.reference_dir:q} \
            --expected-genome {params.genome:q} \
            --expected-mode {params.homology_mode:q} \
            --output {output.sf:q}
        """


FEATURECOUNTS_GTF = RESOURCES["STAR_GENOME_TRNA_RRNA_GTF"]
FEATURECOUNTS_POLICY_FLAGS = {
    "fractional": "-M -O --fraction",
    "unique": "",
}


def _featurecounts_genome(wildcards):
    """Select the reference genome associated with the requested alignment."""
    genome_field = "genome" if wildcards.mode == "treatment" else "control"
    try:
        return SAMPLE_DATA[wildcards.sample][genome_field]
    except KeyError as exc:
        raise ValueError(
            f"Sample {wildcards.sample!r} has no {genome_field!r} genome "
            f"for featureCounts mode {wildcards.mode!r}"
        ) from exc


def _featurecounts_gtf(wildcards):
    """Resolve the combined genome/tRNA/rRNA GTF for this sample."""
    genome = _featurecounts_genome(wildcards)
    try:
        return FEATURECOUNTS_GTF[genome]
    except KeyError as exc:
        raise ValueError(
            "No STAR_GENOME_TRNA_RRNA_GTF resource is configured for "
            f"genome {genome!r}"
        ) from exc


rule featurecounts_star_gene:
    wildcard_constraints:
        mode = "treatment|control",
        count_policy = "fractional|unique"
    input:
        bam = ANALYSIS_BAM,
        bai = ANALYSIS_BAI,
        gtf = _featurecounts_gtf
    output:
        counts = (
            outdir
            / "featureCounts_STAR_gene.{mode}/{sample}/{sample}.gene.{count_policy}.counts"
        ),
        summary = (
            outdir
            / "featureCounts_STAR_gene.{mode}/{sample}/{sample}.gene.{count_policy}.counts.summary"
        )
    params:
        policy_flags = lambda wildcards: FEATURECOUNTS_POLICY_FLAGS[
            wildcards.count_policy
        ],
        strand = FEATURECOUNTS_STRAND,
        output_dir = lambda wildcards: (
            outdir / f"featureCounts_STAR_gene.{wildcards.mode}/{wildcards.sample}"
        ),
        log_dir = lambda wildcards: (
            outdir
            / f"logs/featureCounts_STAR_gene.{wildcards.mode}/{wildcards.sample}"
        )
    log:
        (
            outdir
            / "logs/featureCounts_STAR_gene.{mode}/{sample}/{sample}.gene.{count_policy}.log"
        )
    threads:
        8
    resources:
        mem_mb = lambda wildcards, attempt: min(32768, 8192 * attempt),
        runtime = lambda wildcards, attempt: 120 + 240 * (attempt - 1)
    shell:
        """
        mkdir -p {params.output_dir:q} {params.log_dir:q} && \
        featureCounts \
            -T {threads} \
            -a {input.gtf:q} \
            -o {output.counts:q} \
            -F GTF \
            -t exon \
            -g gene_id \
            -s {params.strand} \
            -p \
            --countReadPairs \
            --minOverlap 15 \
            {params.policy_flags} \
            {input.bam:q} \
            > {log:q} 2>&1
        """
