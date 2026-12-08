
from pathlib import Path

COMPUTEMATRIX_REF = RESOURCES["COMPUTEMATRIX_REF"]
BLACKLIST = RESOURCES["BLACKLIST"]
PIPELINE_SCRIPT_DIR = Path(workflow.basedir).resolve()
TO_PARQUET_BIN = PIPELINE_SCRIPT_DIR / "to_parquet.py"
COUNT_SPLICESITE_BIN = PIPELINE_SCRIPT_DIR / "count_splicesite.py"
FETCH_RT_STOPS_BIN = PIPELINE_SCRIPT_DIR / "fetch_read_ends_from_bam.py"
COUNT_SMALL_RNA_BIN = PIPELINE_SCRIPT_DIR / "scripts" / "count_small_rna.py"
SPLIT_BAM_BY_STRAND_BIN = (
    PIPELINE_SCRIPT_DIR / "scripts" / "split_bam_by_strand.py"
)
FRACTIONAL_COVERAGE_BIN = (
    PIPELINE_SCRIPT_DIR / "scripts" / "fractional_coverage.py"
)
STRAND_LIBTYPE = config.get("strand_libtype", "RF")
assert STRAND_LIBTYPE in {"RF", "FR", "F", "R"}, (
    "Unsupported strand_libtype. Use one of: RF, FR, F, R."
)
STRANDED_ANALYSIS_BAM = (
    outdir
    / (
        "alignment_STAR.{mode}/{sample}/{sample}."
        f"{ANALYSIS_BAM_STEM}.{{strand}}.bam"
    )
)
STRANDED_ANALYSIS_BAI = Path(f"{STRANDED_ANALYSIS_BAM}.bai")
ANALYSIS_BIGWIG = (
    outdir
    / (
        "alignment_STAR.{mode}/{sample}/{sample}."
        f"{ANALYSIS_BAM_STEM}.{{norm}}.{{strand}}.bw"
    )
)
assert TO_PARQUET_BIN.exists(), f"Missing helper script: {TO_PARQUET_BIN}"
assert COUNT_SPLICESITE_BIN.exists(), f"Missing helper script: {COUNT_SPLICESITE_BIN}"
assert FETCH_RT_STOPS_BIN.exists(), f"Missing helper script: {FETCH_RT_STOPS_BIN}"
assert COUNT_SMALL_RNA_BIN.exists(), f"Missing helper script: {COUNT_SMALL_RNA_BIN}"
assert SPLIT_BAM_BY_STRAND_BIN.exists(), (
    f"Missing helper script: {SPLIT_BAM_BY_STRAND_BIN}"
)
assert FRACTIONAL_COVERAGE_BIN.exists(), (
    f"Missing helper script: {FRACTIONAL_COVERAGE_BIN}"
)

rule count_chrM:
    input:
        bam = ANALYSIS_BAM
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.counts.chrM.txt"
    threads: 4
    resources:
        mem_mb = 1000 * 2,
        runtime = 60
    shell:
        """
        n=`samtools view -h {input.bam} chrM | samtools view -@ {threads} -F 0x900 -c`
        echo -e "{wildcards.sample}\tchrM_unique\t$n" > {output}
        n=`samtools view -h {input.bam} chrM | samtools view -@ {threads} -f 2 -c`
        echo -e "{wildcards.sample}\tchrM_all\t$n" >> {output}
        """

GENE_ANNO = RESOURCES["GENE_TABLE"]
rule count_small_RNA:
    wildcard_constraints:
        mode="treatment|control"
    input:
        gene_sf = (
            outdir / "quant_STAR-salmon.{mode}.v5/{sample}/quant.genes.sf"
        ),
        anno = lambda wildcards: GENE_ANNO[
            SAMPLE_DATA[wildcards.sample][
                "genome" if wildcards.mode == "treatment" else "control"
            ]
        ]
    params:
        script = str(COUNT_SMALL_RNA_BIN)
    output:
        txt = outdir / "stats_and_qc.{mode}/{sample}/{sample}.counts.small_RNA.txt"
    threads: 
        1
    resources:
        mem_mb = 1000 * 2,
        runtime = 60
    shell:
        """
        python3 {params.script:q} \
            --annotation {input.anno:q} \
            --quant {input.gene_sf:q} \
            --sample {wildcards.sample:q} \
            --output {output.txt:q}
        """

rule count_total_reads:
    input:
        bam = ANALYSIS_BAM
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.primary_reads.count.txt"
    threads: 
        8
    resources:
        mem_mb = 1000 * 2,
        runtime = 300
    shell:
        """
        samtools view -@ {threads} -c -F 2308 {input.bam} > {output}
        """
def get_scale_factor(wildcards):
    fn = outdir / f"stats_and_qc.{wildcards.mode}/{wildcards.sample}/{wildcards.sample}.primary_reads.count.txt"
    with open(fn) as f:
        total_reads = int(f.readline().strip())
    if total_reads == 0:
        return 1.0
    scale_factor = 1e6 / total_reads
    return scale_factor

rule bamCoverage:
    # Fractional coverage: each alignment of a read mapped to NH loci adds
    # 1/NH, so every mate weighs 1 in the signal, matching the primary-mate
    # denominator of the CPM scale factor (scripts/fractional_coverage.py).
    wildcard_constraints:
        mode="treatment|control",
        strand="fwd|rev",
        norm ="CPM|None"
    input:
        bam = STRANDED_ANALYSIS_BAM,
        bai = STRANDED_ANALYSIS_BAI,
        read_count = outdir / "stats_and_qc.{mode}/{sample}/{sample}.primary_reads.count.txt"
    output:
        ANALYSIS_BIGWIG,
    log:
        outdir
        / (
            "alignment_STAR.{mode}/{sample}/{sample}."
            f"{ANALYSIS_BAM_STEM}.{{norm}}.{{strand}}.bamCoverage.log"
        )
    params:
        script = str(FRACTIONAL_COVERAGE_BIN),
        bl = lambda wildcards: get_blacklist_option(wildcards, "--blacklist"),
        sf = lambda wildcards: get_scale_factor(wildcards) if wildcards.norm == "CPM" else 1.0,
    threads:
        1
    resources:
        mem_mb = 1024 * 8,
        runtime = 240
    shell:
        """
        python3 {params.script:q} \
            {input.bam:q} \
            --scale-factor {params.sf} \
            {params.bl} \
            --output {output:q} \
            > {log:q} 2>&1
        """

def get_blacklist_option(wildcards, flag="--blackListFileName"):
    genome = SAMPLE_DATA[wildcards.sample]['genome' if wildcards.mode == "treatment" else 'control']
    if genome in BLACKLIST:
        return f"{flag} {BLACKLIST[genome]}"
    else:
        return ""

rule computeMatrix_scaled_regions_stranded:
    wildcard_constraints:
        strand = "fwd|rev",
    input:
        ANALYSIS_BIGWIG,
    output:
        mtx = outdir / "computeMatrix.{mode}/{sample}/{sample}.{norm}.{target}.{strand}.mtx.gz",
        tab = outdir / "computeMatrix.{mode}/{sample}/{sample}.{norm}.{target}.{strand}.tab",
        bed = outdir / "computeMatrix.{mode}/{sample}/{sample}.{norm}.{target}.{strand}.regions.bed",
    params:
        ref = lambda wildcards: COMPUTEMATRIX_REF[SAMPLE_DATA[wildcards.sample]['genome' if wildcards.mode == "treatment" else 'control']][wildcards.target][wildcards.strand],
        sample_label = lambda wildcards: f"{wildcards.sample} {wildcards.target}",
        extra = "-m 2000 -b 1000 -a 1000 -bs 20 --missingDataAsZero --sortRegions keep",
        bl = lambda wildcards: get_blacklist_option(wildcards),
    log:
        outdir / "computeMatrix.{mode}/{sample}/{sample}.{norm}.{target}.{strand}.log"
    threads:
        8
    resources:
        mem_mb = 1000 * 16,
        runtime = 120
    shell:
        """
        computeMatrix scale-regions \
            -S {input} \
            -R {params.ref} \
            -p {threads} \
            {params.extra} \
            {params.bl} \
            --samplesLabel "{params.sample_label}" \
            --outFileName {output.mtx} \
            --outFileNameMatrix {output.tab} \
            --outFileSortedRegions {output.bed} \
            > {log} 2>&1
        """

rule merge_computeMatrix:
    wildcard_constraints:
        mode="treatment|control",
    input:
        plus = outdir / "computeMatrix.{mode}/{sample}/{sample}.{norm}.{target}.fwd.mtx.gz",
        minus = outdir / "computeMatrix.{mode}/{sample}/{sample}.{norm}.{target}.rev.mtx.gz",
    output:
        merged = outdir / "computeMatrix.{mode}/{sample}/{sample}.{norm}.{target}.mtx.gz",
    params:
        prog = "computeMatrixOperations",
    threads:
        1
    resources:
        mem_mb = 1000 * 2,
        runtime = 30
    shell:
        """
        {params.prog} rbind -m {input.plus} {input.minus} -o {output.merged}
        """

rule read_distribution:
    input:
        bam = ANALYSIS_BAM
    output:
        txt = outdir / "stats_and_qc.{mode}/{sample}/{sample}.read_distribution.txt"
    log:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.read_distribution.log"
    params:
        refseq = lambda wildcards: RESOURCES["RSEQC_REF"][SAMPLE_DATA[wildcards.sample]['genome' if wildcards.mode == "treatment" else 'control']],
    threads:
        1
    resources:
        mem_mb = 1024 * 4,
        runtime = 60
    shell:
        """
        read_distribution.py \
            -i {input.bam} \
            -r {params.refseq} \
            > {output.txt} 2> {log}
        """



rule split_bam_by_strand:
    input:
        bam = ANALYSIS_BAM,
    output:
        fwd = temp(
            outdir
            / (
                "alignment_STAR.{mode}/{sample}/{sample}."
                f"{ANALYSIS_BAM_STEM}.fwd.bam"
            )
        ),
        fwd_bai = temp(
            outdir
            / (
                "alignment_STAR.{mode}/{sample}/{sample}."
                f"{ANALYSIS_BAM_STEM}.fwd.bam.bai"
            )
        ),
        rev = temp(
            outdir
            / (
                "alignment_STAR.{mode}/{sample}/{sample}."
                f"{ANALYSIS_BAM_STEM}.rev.bam"
            )
        ),
        rev_bai = temp(
            outdir
            / (
                "alignment_STAR.{mode}/{sample}/{sample}."
                f"{ANALYSIS_BAM_STEM}.rev.bam.bai"
            )
        ),
    log:
        outdir / "alignment_STAR.{mode}/{sample}/{sample}.split_strand.log"
    threads:
        8
    resources:
        mem_mb = 1024 * 12  # 8 GB
    params:
        libtype = STRAND_LIBTYPE,
        script = str(SPLIT_BAM_BY_STRAND_BIN),
        prefix = lambda wildcards: (
            f"{outdir}/alignment_STAR.{wildcards.mode}/"
            f"{wildcards.sample}/{wildcards.sample}.{ANALYSIS_BAM_STEM}"
        )
    shell:
        """
        python3 {params.script:q} \
            {input.bam:q} \
            -l {params.libtype} \
            -j {threads} \
            -p {params.prefix:q} \
            > {log:q} 2>&1
        """

rule picard_collectinsertsize:
    input:
        ANALYSIS_BAM
    output:
        outdir / "alignment_STAR.{mode}/{sample}/{sample}.insertSizeMetrics.txt",
        outdir / "alignment_STAR.{mode}/{sample}/{sample}.InsertSizeMetrics.pdf"
    log:
        outdir / "alignment_STAR.{mode}/{sample}/{sample}.insertSizeMetrics.log"
    threads:
        4
    shell:
        """
        picard CollectInsertSizeMetrics \
            I={input} \
            O={output[0]} \
            H={output[1]} \
            &> {log}
        """
    
rule stat_insertsize_in_transcriptome:
    input:
        bam = TRANSCRIPTOME_ANALYSIS_BAM,
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.transcript.insert_size.txt.gz"
    log:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.transcript.insert_size.log"
    threads:
        8
    resources:
        mem_mb = 1024 * 8,
        runtime = 180
    shell:
        """
        samtools view -@ {threads} -F 0x904 {input.bam} | \
        awk -v OFS="\t" '$9 > 0 {{print $3,$9}}' | \
        gzip > {output} 2> {log}
        """

rule to_parquet:
    input:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.transcript.insert_size.txt.gz"
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.transcript.insert_size.parquet"
    threads:
        4
    params:
        prog = str(TO_PARQUET_BIN)

    resources:
        mem_mb = 1024 * 8,
        runtime = 60
    shell:
        """
        {params.prog} {input} {output}
        """

rule count_splice_sites:
    input:
        bam = ANALYSIS_BAM
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.splice_site_count.txt"
    threads:
        1
    params:
        count_splicesite = str(COUNT_SPLICESITE_BIN)
    shell:
        """
        {params.count_splicesite} \
            {input.bam} > {output}
        """
        
rule get_expressed_regions:
    input:
        bw_fwd = (
            outdir
            / (
                "alignment_STAR.{mode}/{sample}/{sample}."
                f"{ANALYSIS_BAM_STEM}.CPM.fwd.bw"
            )
        ),
        bw_rev = (
            outdir
            / (
                "alignment_STAR.{mode}/{sample}/{sample}."
                f"{ANALYSIS_BAM_STEM}.CPM.rev.bw"
            )
        ),
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.expressed_regions.bed.gz",
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.expressed_regions.bed.gz.tbi"
    resources:
        mem_mb = 1024 * 8,
        runtime = 120
    params:
        min_cpm = 0.1,
    threads:
        4
    shell:
        # regions with coverage > 10 is considered expressed (before scaling, so scale factor is applied)
        """
        bigWigToBedGraph {input.bw_fwd} stdout | \
        awk -v OFS="\t" -v min_cpm={params.min_cpm} '$4 >= min_cpm {{print $1,$2,$3,"+"}}' | \
        cat - <(bigWigToBedGraph {input.bw_rev} stdout | \
        awk -v OFS="\t" -v min_cpm={params.min_cpm} '$4 >= min_cpm {{print $1,$2,$3,"-"}}') | \
        sort -k1,1 -k2,2n --parallel={threads} | awk -v OFS="\t" '{{print $1,$2,$3,".",".",$4}}' | \
        bedtools sort -i - | \
        bedtools merge -s -c 6 -o distinct -i - | \
        awk -v OFS="\t" '{{print $1,$2,$3,".",".",$4}}' | \
        sort -k1,1 -k2,2n --parallel={threads} | bgzip > {output[0]} && \
        tabix -p bed {output[0]}
        """

rule fetch_RT_stops_transcripts:
    input:
        bam = TRANSCRIPTOME_ANALYSIS_BAM,
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.tx.R2_start.{primary}.bed.gz",
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.tx.R2_start.{primary}.collapsed.bed.gz",
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.tx.R2_start.{primary}.collapsed.bed.gz.tbi",
    threads:
        1
    params:
        fetch_rt_stops = str(FETCH_RT_STOPS_BIN),
        prefix = lambda wildcards: f"{outdir}/stats_and_qc.{wildcards.mode}/{wildcards.sample}/{wildcards.sample}.tx.R2_start.{wildcards.primary}",
        primary_opt = lambda wildcards: "--primary_only" if wildcards.primary == "primary" else "",
        libtype = STRAND_LIBTYPE,
    resources:
        mem_mb = 1024 * 8,
        runtime = 120
    shell:
        """
        {params.fetch_rt_stops} \
            {input.bam} \
            -l {params.libtype} \
            -u read2 \
            {params.primary_opt} \
            -p {params.prefix} && \
        gzip {params.prefix}.bed && \
        sort -k1,1 -k2,2n -S 6G --parallel={threads} {params.prefix}.collapsed.bed | bgzip > {output[1]} && \
        tabix -p bed {output[1]} && rm -f {params.prefix}.collapsed.bed
        """



rule fetch_RT_stops_genome:
    input:
        bam = ANALYSIS_BAM,
    output:
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.genome.R2_start.{primary}.bed.gz",
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.genome.R2_start.{primary}.collapsed.bed.gz",
        outdir / "stats_and_qc.{mode}/{sample}/{sample}.genome.R2_start.{primary}.collapsed.bed.gz.tbi",
    threads:
        1
    params:
        fetch_rt_stops = str(FETCH_RT_STOPS_BIN),
        prefix = lambda wildcards: f"{outdir}/stats_and_qc.{wildcards.mode}/{wildcards.sample}/{wildcards.sample}.genome.R2_start.{wildcards.primary}",
        primary_opt = lambda wildcards: "--primary_only" if wildcards.primary == "primary" else "",
        libtype = STRAND_LIBTYPE,
    resources:
        mem_mb = 1024 * 8,
        runtime = 120,
    shell:
        """
        {params.fetch_rt_stops} \
            {input.bam} \
            -l {params.libtype} \
            -u read2 \
            {params.primary_opt} \
            -p {params.prefix} && \
        gzip {params.prefix}.bed && \
        sort -k1,1 -k2,2n -S 6G --parallel={threads} {params.prefix}.collapsed.bed | bgzip > {output[1]} && \
        tabix -p bed {output[1]} && rm -f {params.prefix}.collapsed.bed
        """
