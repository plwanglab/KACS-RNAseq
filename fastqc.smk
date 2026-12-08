"""Paired-end FastQC rules used by the KacsRNA-seq workflow."""


rule fastqc_pretrim:
    input:
        r1 = outdir / "reads_raw/{sample}/{sample}_R1.fastq.gz",
        r2 = outdir / "reads_raw/{sample}/{sample}_R2.fastq.gz"
    output:
        r1 = outdir / "reads_raw/{sample}/{sample}_R1_fastqc.html",
        r2 = outdir / "reads_raw/{sample}/{sample}_R2_fastqc.html"
    log:
        temp(outdir / "reads_raw/{sample}.fastqc.log")
    threads:
        2
    resources:
        mem_mb = 1024,
        runtime = 30
    shell:
        """
        mkdir -p {outdir}/reads_raw/{wildcards.sample} && \
        fastqc \
            --threads {threads} \
            --outdir {outdir}/reads_raw/{wildcards.sample} \
            {input.r1:q} {input.r2:q} \
            > {log:q} 2>&1
        """


rule fastqc_posttrim:
    input:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed.fastq.gz",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed.fastq.gz"
    output:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed_fastqc.html",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed_fastqc.html"
    log:
        temp(outdir / "reads_trimmed/{sample}.fastqc.log")
    threads:
        2
    resources:
        mem_mb = 1024,
        runtime = 30
    shell:
        """
        mkdir -p {outdir}/reads_trimmed/{wildcards.sample} && \
        fastqc \
            --threads {threads} \
            --outdir {outdir}/reads_trimmed/{wildcards.sample} \
            {input.r1:q} {input.r2:q} \
            > {log:q} 2>&1
        """
