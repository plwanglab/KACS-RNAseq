"""Adapter/quality/poly(A) trimming for ordinary paired-end RNA libraries."""


STANDARD_PE_ADAPTERS = {
    "r1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    "r2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
}
# cutadapt --poly-a assumes the first read is the sense read: it trims poly(A)
# tails from the first read and poly(T) heads from the second. For RF/R
# libraries R2 is the sense read, so R2 is passed first.
STANDARD_PE_MATE_ORDER = (
    ("r2", "r1")
    if config.get("strand_libtype", "RF") in {"RF", "R"}
    else ("r1", "r2")
)


rule cutadapt_trim_standard_pe:
    wildcard_constraints:
        sample="|".join(list(SAMPLE_DATA.keys()))
    input:
        r1 = outdir / "reads_raw/{sample}/{sample}_R1.fastq.gz",
        r2 = outdir / "reads_raw/{sample}/{sample}_R2.fastq.gz"
    output:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed.fastq.gz",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed.fastq.gz"
    params:
        first_adapter = STANDARD_PE_ADAPTERS[STANDARD_PE_MATE_ORDER[0]],
        second_adapter = STANDARD_PE_ADAPTERS[STANDARD_PE_MATE_ORDER[1]],
        first_in = lambda wildcards, input: input[STANDARD_PE_MATE_ORDER[0]],
        second_in = lambda wildcards, input: input[STANDARD_PE_MATE_ORDER[1]],
        first_out = lambda wildcards, output: output[STANDARD_PE_MATE_ORDER[0]],
        second_out = lambda wildcards, output: output[STANDARD_PE_MATE_ORDER[1]],
        minq = 20,
        minlen = 15
    threads:
        8
    log:
        outdir / "reads_trimmed/{sample}/{sample}.cutadapt_standard_pe.log"
    shell:
        """
        cutadapt \
            -a {params.first_adapter} -A {params.second_adapter} \
            --minimum-length {params.minlen} \
            --quality-cutoff {params.minq} \
            --poly-a \
            --cores {threads} \
            -o {params.first_out:q} -p {params.second_out:q} \
            {params.first_in:q} {params.second_in:q} \
            > {log} 2>&1
        """


GENOMES = RESOURCES.get("BLASTN_GENOME_FASTA", {})


rule blastn_screen:
    wildcard_constraints:
        read="R[12]"
    input:
        outdir / "reads_trimmed/{sample}/{sample}_{read}.trimmed.fastq.gz",
    output:
        fa = temp(outdir / "blastn_screen/{sample}/{sample}_{read}.sample.fa"),
        txt = outdir / "blastn_screen/{sample}/{sample}_{read}.blastn.txt",
    params:
        db = lambda wildcards: GENOMES[SAMPLE_DATA[wildcards.sample]["genome"]],
        num_seqs = 1000,
        fields = "qseqid qlen length pident qstart qend sseqid evalue bitscore"
    resources:
        mem_mb = 1024 * 32,
        runtime = 60
    threads:
        8
    log:
        outdir / "blastn_screen/{sample}/{sample}_{read}.blastn.log",
    shell:
        """
        seqtk sample -s 0 {input} {params.num_seqs} | \
            seqtk seq -A > {output.fa} && \
        blastn -query {output.fa} \
            -num_threads {threads} \
            -db {params.db} \
            -max_target_seqs 3 -max_hsps 1 \
            -outfmt "7 {params.fields}" > {output.txt} 2> {log}
        """


rule fastp_get_short_sequences:
    input:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed.fastq.gz",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed.fastq.gz"
    output:
        outdir / "reads_trimmed/{sample}/{sample}.merged.short.fastq.gz"
    params:
        minlen = 15,
        maxlen = 30
    threads:
        8
    log:
        outdir / "reads_trimmed/{sample}/{sample}.fastp_short_reads.log"
    shell:
        """
        fastp \
            --merge \
            --in1 {input.r1} --in2 {input.r2} \
            --merged_out {output} \
            --json {output}.json \
            --html {output}.html \
            --length_required {params.minlen} \
            --length_limit {params.maxlen} \
            --thread {threads} \
            >> {log} 2>&1
        """
