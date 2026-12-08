"""Optional cross-species depletion retaining only fully unmapped read pairs."""


CONTROL_DEPLETION_REPORT_BIN = (
    PIPELINE_DIR / "scripts" / "control_depletion_report.py"
)
assert CONTROL_DEPLETION_REPORT_BIN.is_file(), (
    f"Cannot find control depletion reporter: {CONTROL_DEPLETION_REPORT_BIN}"
)


rule star_align_control_depletion:
    input:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed.fastq.gz",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed.fastq.gz"
    output:
        bam = temp(
            outdir
            / "control_depletion/{sample}/{sample}.Aligned.out.bam"
        ),
        final_log = temp(
            outdir
            / "control_depletion/{sample}/{sample}.Log.final.out"
        )
    params:
        index = lambda wildcards: STAR_INDEX[
            SAMPLE_DATA[wildcards.sample]["control"]
        ],
        prefix = lambda wildcards: (
            f"{outdir}/control_depletion/{wildcards.sample}/"
            f"{wildcards.sample}."
        ),
        multimap_n = 100
    log:
        outdir / "logs/control_depletion/{sample}/{sample}.star.log"
    threads:
        16
    resources:
        mem_mb = lambda wildcards, attempt: 1024
        * min(96, (40 + 16 * (attempt - 1))),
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
            --outFilterMultimapNmax {params.multimap_n} \
            --outSAMtype BAM Unsorted \
            --outSAMunmapped Within KeepPairs \
            > {log:q} 2>&1
        """


rule retain_both_unmapped_control_pairs:
    input:
        bam = (
            outdir
            / "control_depletion/{sample}/{sample}.Aligned.out.bam"
        ),
        final_log = (
            outdir
            / "control_depletion/{sample}/{sample}.Log.final.out"
        )
    output:
        r1 = (
            outdir
            / "control_depletion/{sample}/{sample}_R1.both_unmapped.fastq.gz"
        ),
        r2 = (
            outdir
            / "control_depletion/{sample}/{sample}_R2.both_unmapped.fastq.gz"
        ),
        report_json = (
            outdir
            / "control_depletion/{sample}/{sample}.depletion.json"
        ),
        report_tsv = (
            outdir
            / "control_depletion/{sample}/{sample}.depletion.tsv"
        )
    params:
        name_sorted = lambda wildcards: (
            f"{outdir}/control_depletion/{wildcards.sample}/"
            f"{wildcards.sample}.name_sorted.bam"
        ),
        report_bin = str(CONTROL_DEPLETION_REPORT_BIN),
        target_genome = lambda wildcards: SAMPLE_DATA[wildcards.sample][
            "genome"
        ],
        control_genome = lambda wildcards: SAMPLE_DATA[wildcards.sample][
            "control"
        ]
    log:
        outdir / "logs/control_depletion/{sample}/{sample}.retain_pairs.log"
    threads:
        8
    resources:
        mem_mb = 1024 * 20,
        runtime = 240
    shell:
        """
        samtools sort -n -@ {threads} -m 1800M \
            -o {params.name_sorted:q} {input.bam:q} &&
        samtools fastq -@ {threads} -f 12 -F 2304 -n \
            -1 >(gzip -c > {output.r1:q}.tmp) \
            -2 >(gzip -c > {output.r2:q}.tmp) \
            -0 /dev/null -s /dev/null \
            {params.name_sorted:q} > {log:q} 2>&1 &&
        mv {output.r1:q}.tmp {output.r1:q} &&
        mv {output.r2:q}.tmp {output.r2:q} &&
        python3 {params.report_bin:q} \
            --star-log {input.final_log:q} \
            --r1 {output.r1:q} \
            --r2 {output.r2:q} \
            --sample {wildcards.sample:q} \
            --target-genome {params.target_genome:q} \
            --control-genome {params.control_genome:q} \
            --json {output.report_json:q} \
            --tsv {output.report_tsv:q} &&
        rm -f {params.name_sorted:q}
        """
