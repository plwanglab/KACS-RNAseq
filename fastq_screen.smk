"""Optional FastQ Screen contamination QC using the in-image executable."""


def _fastq_screen_config(_wildcards):
    if FASTQ_SCREEN_CONFIG is None:
        raise ValueError(
            "FastQ Screen target requested while fastq_screen is disabled"
        )
    return str(FASTQ_SCREEN_CONFIG)


rule fastq_screen_PE:
    wildcard_constraints:
        read = "R1|R2"
    input:
        outdir / "reads_trimmed/{sample}/{sample}_{read}.trimmed.fastq.gz"
    output:
        outdir / "fastq_screen/{sample}/{sample}_{read}.trimmed_screen.txt"
    params:
        config = _fastq_screen_config,
        output_dir = lambda wildcards: outdir / f"fastq_screen/{wildcards.sample}"
    log:
        temp(outdir / "fastq_screen/{sample}_{read}.log")
    threads:
        4
    resources:
        mem_mb = 4096,
        runtime = 120
    shell:
        """
        mkdir -p {params.output_dir:q} && \
        rm -f {params.output_dir:q}/{wildcards.sample}_{wildcards.read}.trimmed_screen.* && \
        fastq_screen \
            --aligner bowtie2 \
            --conf {params.config:q} \
            --threads {threads} \
            --subset 200000 \
            --outdir {params.output_dir:q} \
            {input:q} \
            > {log:q} 2>&1
        """


rule summary_fastq_screen:
    wildcard_constraints:
        read = "R1|R2"
    input:
        [
            outdir / f"fastq_screen/{sample}/{sample}_{{read}}.trimmed_screen.txt"
            for sample in SAMPLE_DATA
        ]
    output:
        html = outdir / "fastq_screen/fastq_screen_{read}.html",
        file_list = temp(outdir / "fastq_screen/.fastq_screen_{read}.files.txt")
    threads:
        1
    resources:
        mem_mb = 2048,
        runtime = 30
    params:
        report_name = lambda wildcards: f"fastq_screen_{wildcards.read}.html"
    shell:
        """
        printf '%s\n' {input:q} > {output.file_list:q} && \
        multiqc \
            --file-list {output.file_list:q} \
            --filename {params.report_name:q} \
            --outdir {outdir}/fastq_screen \
            --force
        """
