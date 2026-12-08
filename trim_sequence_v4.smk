rule extract_umi:
    wildcard_constraints:
        sample="|".join(list(SAMPLE_DATA.keys()))
    input:
        r1 = outdir / "reads_raw/{sample}/{sample}_R1.fastq.gz",
        r2 = outdir / "reads_raw/{sample}/{sample}_R2.fastq.gz"
    output:
        r1 = temp(outdir / "reads_trimmed/{sample}/{sample}_R1.umi_extracted.fastq.gz"),
        r2 = temp(outdir / "reads_trimmed/{sample}/{sample}_R2.umi_extracted.fastq.gz")
    params:
        prog = "umi_tools",
        bc_pattern2 = "N" * 10
    log:
        outdir / "reads_trimmed/{sample}/{sample}.umi_tools_extract.log"
    threads:
        1
    resources:
        mem_mb = 1024 * 8  # 8 GB
    shell:
        """
        {params.prog} extract \
            --bc-pattern2 {params.bc_pattern2} \
            -I {input.r1} \
            --read2-in {input.r2} \
            -S {output.r1} \
            --read2-out {output.r2} \
            --extract-method=string > {log} 2>&1
        """

rule cutadapt_trim_PE:
    wildcard_constraints:
        sample="|".join(list(SAMPLE_DATA.keys()))
    input:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.umi_extracted.fastq.gz",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.umi_extracted.fastq.gz"
    output:
        r1 = temp(outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed.tmp.fastq.gz"),
        r2 = temp(outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed.tmp.fastq.gz"),
    params:
        a1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        a2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
        minq = 20,
        minlen_r1 = 25,
        minlen_r2 = 15
    threads:
        8
    log:
        outdir / "reads_trimmed/{sample}/{sample}.cutadapt_trim_PE.log"
    shell:
        """
        # Remove adapters first so the R1 3-prime reverse-complement UMI is
        # exposed for fixed-length removal in cutadapt_trim_step2.
        cutadapt -a {params.a1} -A {params.a2} \
                 --minimum-length {params.minlen_r1}:{params.minlen_r2} \
                 --quality-cutoff {params.minq} \
                 --cores {threads} \
                 -o {output.r1} -p {output.r2} \
                 {input.r1} {input.r2} \
                 &> {log}
        """

# BLAST databases for the optional blastn contamination screen; paths live in resources.yaml
# (BLASTN_GENOME_FASTA) so nothing host-specific is hard-coded here. Empty default keeps parsing
# safe when the screen is disabled (blastn_screen: false).
GENOMES = RESOURCES.get("BLASTN_GENOME_FASTA", {})
rule blastn_screen:
    wildcard_constraints:
        read="R[12]"
    input:
        outdir / "reads_trimmed/{sample}/{sample}_{read}.trimmed.tmp.fastq.gz",
    output:
        fa = temp(outdir / "blastn_screen/{sample}/{sample}_{read}.sample.fa"),
        txt = outdir / "blastn_screen/{sample}/{sample}_{read}.blastn.txt",
    params:
        db = lambda wildcards: GENOMES[SAMPLE_DATA[wildcards.sample]["genome"]],
        num_seqs=1000,
        fields = "qseqid qlen length pident qstart qend sseqid evalue bitscore"
    resources:
        mem_mb = 1024 * 32,  # 32 GB
        runtime = 60  # 1 hour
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

rule cutadapt_trim_step2:
    wildcard_constraints:
        sample="|".join(list(SAMPLE_DATA.keys()))
    input:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed.tmp.fastq.gz",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed.tmp.fastq.gz"
    output:
        r1 = outdir / "reads_trimmed/{sample}/{sample}_R1.trimmed.fastq.gz",
        r2 = outdir / "reads_trimmed/{sample}/{sample}_R2.trimmed.fastq.gz"
    params:
        minlen = 15,
        minq = 20,
        r1_five_prime_structure_length = 3,
        r1_three_prime_umi_length = 10,
        r2_three_prime_structure_length = 3
    threads:
        8
    log:
        outdir / "reads_trimmed/{sample}/{sample}.cutadapt_extract_UMI.log"
    shell:
        """
        # R2's 5-prime UMI was extracted into the QNAME by extract_umi.
        # After adapter removal, R1 ends with the reverse complement of that
        # UMI; remove this 10-nt copy along with the two 3-nt structure ends.
        # R2 is the sense read of this RF library and is passed first (so -u
        # cuts R2 and -U cuts R1); --poly-a then trims the poly(A) tail at
        # R2 3' and the poly(T) head at R1 5', never the R2 5' RT-stop end.
        cutadapt \
            --cores {threads} \
            --minimum-length {params.minlen} \
            --quality-cutoff {params.minq} \
            -u -{params.r2_three_prime_structure_length} \
            -U {params.r1_five_prime_structure_length} \
            -U -{params.r1_three_prime_umi_length} \
            --poly-a \
            -o {output.r2} -p {output.r1} \
            {input.r2} {input.r1} &>> {log}
        """

rule fastp_get_short_sequences:
    # merge short reads below 30nt into single-end fastq files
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
            &>> {log}
        """
