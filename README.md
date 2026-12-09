# KacsRNA-seq raw-data pipeline v5.1.0

Snakemake workflows that take paired-end KacsRNA-seq (or total-RNA) FASTQs to
trimmed reads, STAR genome/transcriptome alignments, UMI deduplication,
Salmon and featureCounts quantification, strand-specific coverage tracks,
RT-stop (R2 5′ end) tables and QC. Every rule-level tool runs inside one
Apptainer image; the workflow refuses to run on the host directly.

- `csrna_pipeline_v5.smk`: KacsRNA-seq entry point (`library_protocol: r2_umi10`).
- `totalRNA_pipeline_v5.smk`: total-RNA entry point sharing the same rules
  (`r2_umi10` or `standard_pe`).
- Supported genomes: `hg38` (GENCODE v46 + GtRNAdb tRNAs + rRNA) and `mm10`
  (GENCODE vM25 + GtRNAdb tRNAs + rRNA), shipped as a separate reference bundle.

Remaining caveats are listed in [KNOWN_ISSUES.md](KNOWN_ISSUES.md).

## Release files

| file | content |
|---|---|
| `kacsrna-pipeline-v5.1.0.zip` | this directory (workflows, helpers, launchers, tests, container recipe) |
| `kacsrna-pipeline-v5.1.0.sif` | Apptainer image with every tool (STAR 2.7.11b, Salmon, cutadapt 5.0, UMICollapse, Snakemake 7.32.4, ...) |
| `kacsrna-refs-v5.1.0/` (`kacsrna-refs-v5.1.0.{hg38,mm10}.tar.gz` or a synced copy) | reference bundle: tRNA/rRNA annotation components, homology groups, tx2gene, gene tables, BEDs, `resources.yaml`, `fetch_annotation.sh`, `build_star_index.sh` |
| `SHA256SUMS` | checksums of the files above |

## Data and Dependencies

Due to file size limits on GitHub, the required large files (e.g., `sif` files, reference files, or datasets) for running KACS-RNA-seq are **NOT** included in this repository. 

Please download them from our Zenodo archive: 
👉 **[Download Required Packages and Reference Files (Zenodo)](https://doi.org/10.5281/zenodo.24971265)**

After downloading, please extract the files and place them in the  appropriate directory before running the pipeline.


## Requirements

- Linux x86_64 with Apptainer ≥ 1.2 (or SingularityCE ≥ 3.9).
- ~32 cores recommended. RAM: ~40 GB to build or load a STAR index; up to
  ~100 GB for UMI deduplication of a deep library (UMICollapse runs with a
  64 GB Java heap). 128 GB is a comfortable minimum for one machine.
- Disk: ~8 GB per unpacked reference genome plus ~28 GB (hg38) / ~25 GB (mm10)
  for its STAR index; tens of GB per library for intermediates and BAMs.
- For Slurm fan-out only: Snakemake 7.32.x on the login node.

## Quick start

### 1. Unpack and verify

```bash
sha256sum -c --ignore-missing SHA256SUMS
unzip kacsrna-pipeline-v5.1.0.zip
mv kacsrna-pipeline-v5.1.0.sif kacsrna-pipeline-v5.1.0/containers/   # or set CSRNA_SIF
tar -xzf kacsrna-refs-v5.1.0.hg38.tar.gz      # both bundles unpack into kacsrna-refs-v5.1.0/
tar -xzf kacsrna-refs-v5.1.0.mm10.tar.gz      # (skip if the bundle was synced to you)
(cd kacsrna-refs-v5.1.0 && sha256sum -c --ignore-missing SHA256SUMS)
```

The launchers use the newest `containers/*.sif`; set
`CSRNA_SIF=/path/to/image.sif` to use an image stored elsewhere.

### 2. Generate the annotation and build the STAR index (once per genome)

`fetch_annotation.sh` downloads the GENCODE GTF and transcript FASTA
(md5-checked) and merges them with the bundled tRNA/rRNA components into the
annotation and Salmon transcriptome the pipeline uses; the result is checked
against the sha256 the homology groups were built from. `build_star_index.sh`
rebuilds the STAR index from the GENCODE primary-assembly FASTA with the
original parameters:

```bash
cd kacsrna-refs-v5.1.0
./fetch_annotation.sh hg38             # bash + wget/curl, no container needed
CSRNA_SIF=../kacsrna-pipeline-v5.1.0/containers/kacsrna-pipeline-v5.1.0.sif \
    ./build_star_index.sh hg38 32      # ~1 h, ~40 GB RAM
```

See the bundle's `README.md` for details and offline use (`GENOME_FASTA=`).

### 3. Sample sheet and config

```bash
cd kacsrna-pipeline-v5.1.0
cp samples.example.tsv /path/to/project/samples.tsv
cp config.example.yaml /path/to/project/config.yaml
```

Sample sheet (TSV): `##path=` is the FASTQ base directory, `##genome=` a
default genome; columns `sample`, `R1`, `R2` are required, `genome`, `cell`,
`rep`, `assay`, `batch`, `run`, `control` are optional. Rows with the same
`sample` are treated as lanes and concatenated. Output sample IDs are
`<sample>.<genome>`.

Config: set `outdir`, `samples`, `tmpdir` and
`resources_fn: /path/to/kacsrna-refs-v5.1.0/resources.yaml`, all as absolute
paths. Relative paths inside `resources.yaml` resolve against its own
directory, so the bundle can live anywhere.

### 4. Dry run, then run

```bash
CSRNA_BIND="/path/to/fastq /path/to/project" \
    ./run_csrna.localhost.sh /path/to/project/config.yaml -n
CSRNA_BIND="/path/to/fastq /path/to/project" JOBS=32 \
    ./run_csrna.localhost.sh /path/to/project/config.yaml --resources mem_mb=200000
```

Extra arguments are passed to Snakemake. `--resources mem_mb=<MB>` makes the
local scheduler respect the per-rule memory declarations.

The container sees only: this directory, the config file's directory, the
reference bundle (the directory of `resources_fn`, or `CSRNA_REF_DIR`) and the
space-separated directories in `CSRNA_BIND`. FASTQ directories, `outdir` and
`tmpdir` must lie under one of them.

Total RNA uses the same procedure with `config.totalRNA.example.yaml` and
`./run_totalrna.localhost.sh`. Its entry point requires an explicit
`library_protocol` and an `assay` (or `fraction`) column equal to `totalRNA`
in every sample row.

### 5. Slurm

Single allocation (local executor inside one job):

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=128G --time=24:00:00 \
       --job-name=smk --output=smk-%j.log \
       --wrap="bash run_csrna.localhost.sh /path/to/project/config.yaml"
```

Per-rule fan-out (controller on the login node, one `sbatch` job per rule,
each rule shell inside the SIF):

```bash
export SBATCH_ACCOUNT=<account> SBATCH_PARTITION=<partition>   # SBATCH_QOS optional
export CSRNA_BIND="/path/to/fastq /path/to/project"
./run_csrna.slurm.sh dry-run /path/to/project/config.yaml
./run_csrna.slurm.sh pilot   /path/to/project/config.yaml   # first sample end-to-end
./run_csrna.slurm.sh full    /path/to/project/config.yaml
```

The pipeline directory, config directory, reference bundle and
`CSRNA_WORK_DIR` (default `<pipeline>/.csrna_slurm`, holding the
controller's TMPDIR, the Snakemake cache and the container home) must be on a
filesystem shared with the compute nodes. Rule temporary files go to the
config `tmpdir`. Job
names are the generic `smk`; per-rule logs are `logs/slurm/<rule>-<jobid>.out`.
`profiles/slurm/slurm-jobscript.sh` runs `module load apptainer` on compute
nodes; adapt it if your site provides Apptainer differently.

## Library structure and trimming (`r2_umi10`)

```text
R1: [3-nt structure][insert, antisense ...][rc(UMI) 10 nt][adapter AGATCGGAAGAGCACACGTCTGAACTCCAGTCA]
R2: [UMI 10 nt][insert, sense ...][rc(structure) 3 nt][adapter AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT]
```

The library is reverse-stranded (Salmon `ISR`, `strand_libtype: RF`,
featureCounts `-s 2`); the R2 5′ end after the UMI is the RT-stop position.

1. `umi_tools extract` moves the raw R2 10-nt UMI into the read name.
2. `cutadapt` step 1 removes the adapters (default 3-nt minimum overlap) and
   quality-trims at Q20; pairs with R1 < 25 nt or R2 < 15 nt are dropped.
3. `cutadapt` step 2 receives the mates sense-first (R2, R1). It cuts the
   fixed ends: the R2 3′ 3-nt structure copy (`-u -3`), the R1 5′ 3-nt
   structure (`-U 3`) and the R1 3′ 10-nt UMI copy (`-U -10`). It then runs
   `--poly-a`, which trims a poly(A) tail at R2 3′ and a poly(T) head at R1 5′
   and never touches the R2 5′ RT-stop. Pairs with a mate shorter than 15 nt
   are dropped.

The fixed 3′ cuts assume adapter read-through, which holds for most pairs
of this short-insert library; pairs without read-through lose 10 (R1) and 3
(R2) genuine 3′ nt (see KNOWN_ISSUES.md).

The `r2_umi10` construct is reverse-stranded by design, so step 2 always
passes R2 first. `standard_pe` (total RNA without UMIs) runs one cutadapt
pass with plain adapters, Q20, `--poly-a` in the sense-first order given by
`strand_libtype` (R2 first for `RF`/`R`), and no deduplication.

## Mapping and quantification

- STAR 2.7.11b, one pass per sample: `--outFilterType BySJout`,
  `--outFilterMultimapNmax 100`, splice junctions from the bundle GTF at
  mapping time, and a transcriptome projection with
  `--quantTranscriptomeSAMoutput BanSingleEnd`.
- UMICollapse (`--algo adj --paired --two-pass`) deduplicates the genome BAM;
  the transcriptome BAM is filtered to the surviving read names.
- Salmon in alignment mode on the deduplicated transcriptome BAM
  (`--seqBias --gcBias --discardOrphans`, 30 bootstraps).
- featureCounts on the genome BAM, fragment-level, ≥ 15 nt overlap, two
  policies: `fractional` (`-M -O --fraction`) and `unique`.
- Homology-collapsed tables `quant.homology100.sf` (exact-identical sequences
  spanning ≥ 2 genes) and `quant.homology95.sf` (guarded 95 % identity:
  same tRNA isotype/anticodon, snoRNA box class or rRNA subtype) are derived
  from `quant.sf` with the prebuilt groups in the bundle. Use the
  `homology.tx2gene.tsv`/`homology.gene_table.tsv` of the matching bundle
  directory (`exact` or `near95`) with these tables.
  `enable_homology_quant: false` skips them.

## Outputs (per sample `<S>` = `<sample>.<genome>`)

```text
<outdir>/
├── sample_info.{json,csv}, run_manifest.{json,tsv}
├── protocol_qc/<S>/<S>.protocol_qc.{json,tsv}
├── reads_trimmed/<S>/<S>_R{1,2}.trimmed.fastq.gz (+ cutadapt/umi_tools logs)
├── alignment_STAR.treatment/<S>/
│   ├── <S>.rmdup.bam(.bai)                     genome BAM after UMI deduplication
│   ├── <S>.transcriptome.rmdup.v5.bam          input to Salmon
│   ├── <S>.rmdup.CPM.{fwd,rev}.bw              fractional strand coverage, CPM
│   └── <S>.insertSizeMetrics.txt, STAR Log.final.out, ...
├── quant_STAR-salmon.treatment.v5/<S>/quant.sf, quant.genes.sf, quant.homology{100,95}.sf
├── featureCounts_STAR_gene.treatment/<S>/<S>.gene.{fractional,unique}.counts(.summary)
├── computeMatrix.treatment/<S>/<S>.CPM.gene.mtx.gz (+ fwd/rev)
├── stats_and_qc.treatment/<S>/
│   ├── <S>.{genome,tx}.R2_start.{primary,all}.collapsed.bed.gz(.tbi)   RT-stop counts
│   ├── <S>.expressed_regions.bed.gz             CPM ≥ 0.1 regions, strand-aware
│   └── counts.{small_RNA,chrM}.txt, read_distribution.txt, splice_site_count.txt, ...
└── logs/
```

With `standard_pe`, `rmdup` becomes `all_reads`.

**Coverage tracks.** Every alignment record of a mate mapped to NH loci adds
1/NH over its aligned blocks, so each mate carries a total weight of 1 spread
evenly over identical copies (tRNA, rDNA). The CPM scale is
1e6 / primary mapped mates. `fractional_coverage.py` logs the summed weight
(`read_weight`) and the integral per strand: fwd+rev `read_weight` ÷ primary
mates should be ≈ 1, and the fwd+rev integral ≈ 1e6 × mean aligned mate
length × the share of weight outside the blacklist (hg38 KacsRNA-seq puts
~17 % of its weight on the blacklisted chr21 rDNA copies, which are zeroed).
Uncovered and blacklisted bases have no data: treat them as 0 (`computeMatrix
--missingDataAsZero`); `pyBigWig.values()` returns NaN there and mean-type
summaries average over covered bases only.

**Run manifest.** `run_manifest.json` records the pipeline version, entry
point, library/strandedness settings, container path and sha256, the
resources file and its sha256, the resolved reference paths, and each
sample's FASTQs and protocol-QC summary.

## Configuration keys

| key | default | meaning |
|---|---|---|
| `outdir`, `samples`, `resources_fn` | required | see above |
| `tmpdir` | `<outdir>/tmp` | UMICollapse temporary files |
| `library_protocol` | `r2_umi10` | `r2_umi10` or `standard_pe` (total RNA only) |
| `salmon_libtype` | `ISR` | `ISR`, `ISF`, `IU`, `A` |
| `strand_libtype` | `RF` | `RF`, `FR`, `F`, `R`; strand split (and poly(A) orientation for `standard_pe`) |
| `featurecounts_strand` | `2` | `0`, `1`, `2` |
| `enable_homology_quant` | `true` | homology-collapsed tables |
| `control` | `false` | deplete pairs mapping to a `control` genome first |
| `blastn_screen` | `false` | BLAST screen of 1,000 reads (needs `BLASTN_GENOME_FASTA`) |
| `fastq_screen` | `false` | `{config: /path/fastq_screen.conf}` to enable |
| `assay`, `batch`, `analysis_release` | | labels recorded in the manifest |

The three strandedness keys are not cross-checked; keep them consistent.

## Tests and validation

```bash
cd kacsrna-pipeline-v5.1.0
apptainer exec --cleanenv containers/kacsrna-pipeline-v5.1.0.sif python -m pytest -q
apptainer test containers/kacsrna-pipeline-v5.1.0.sif
```

The suite includes synthetic cutadapt/UMI trimming cases, exact per-base
checks of the fractional coverage writer, the homology builder/merger, and
Snakemake dry-runs against placeholder references. One test is skipped
unless MMseqs2 is installed (needed only to rebuild near-95 homology groups).

After a run, `scripts/validate_totalrna_run.py --output-dir <outdir>`
(`--expected-assay KacsRNA-seq` for KacsRNA-seq runs, `--skip-homology` if
`enable_homology_quant: false`) checks every expected output, BAM integrity
and the quantification tables of an `r2_umi10` run.

## Rebuilding references

`build_homology_reference.py` rebuilds the homology groups from the bundle
files (`--snorna-box`, `--trna-low-confidence` inputs are included);
`near95` needs MMseqs2. `containers/build.sh` rebuilds the image from
`containers/csrna-pipeline.def`; conda resolution makes a rebuilt image not
bit-identical, so prefer the shipped SIF.

## License

BSD 3-Clause, see [LICENSE](LICENSE).
