# Known issues (v5.1.0)

Open items from the 2026-08-24 code review that apply to this release, one
line each (review IDs in brackets). None affects whether the pipeline runs;
several matter for interpretation.

## Results and interpretation

- **Short-RNA TPM depends on effective length [C3].** Salmon learns the fragment-length distribution and applies `--seqBias --gcBias`. As a result, tRNA effective lengths are ~16–30 nt, and `EffectiveLength > Length` occurs for thousands of transcripts. TPM per read for small RNAs is therefore large and library-dependent. Prefer `NumReads`/CPM when comparing small RNAs across libraries or methods.
- **Transcripts that cannot be quantified [M3].**
  - mm10: 9 rRNA accessions in the transcript FASTA/GTF lie on contigs absent from the STAR index, so they and 2 `tRX` entries never receive reads.
  - hg38: 2 tRNAs on `chr1_KI270713v1_random` (`tRNA-Asn-GTT-26-1`, `tRNA-Glu-TTC-14-1`) never receive reads.
  - These transcripts are reported as zero, not as missing.
- **Metagene feature definitions differ by genome [M15].** The hg38 `COMPUTEMATRIX_REF` BEDs are canonical-transcript spans and the mm10 BEDs are whole gene bodies. Both produce `*.CPM.gene.mtx.gz`, so human-vs-mouse metagenes compare different features.
- **Coverage weight drifts slightly from 1 per mate [C2 residual].** UMICollapse deduplicates alignment records, not fragments. Some of a multimapper's NH records can be removed while others survive, so a mate's surviving weight can be below or above 1. Expect the logged fwd+rev `read_weight` ÷ primary mates within ~0.05–1 % of 1 (HEK pilot: 0.993). The fwd+rev integral is ≈ 1e6 × mean aligned mate length × the share of weight outside the blacklist; hg38 KacsRNA-seq puts ~17 % of its weight on the blacklisted chr21 rDNA copies, so expect ~0.8.
- **Fixed 3′ cuts remove genuine cDNA without read-through [M6].** Step 2 always cuts 10 nt from R1 3′ (the UMI copy) and 3 nt from R2 3′ (the structure copy), which assumes adapter read-through; the ~8–10 % of pairs with longer inserts lose those genuine bases. A read-through-conditional trim (N-prefixed adapters, `min_overlap` 16/9) was evaluated on a HEK KacsRNA-seq library and reverted: pairs whose reads end inside the UMI copy or within 1–5 adapter bases kept up to 15 junk nt, STAR newly rejected 20,059 pairs while rescuing 5,161 (−0.7 % mapped pairs; "too short" 5.79 % → 6.49 %), and Salmon assigned 2.2 % fewer fragments. The planned fix is pair-overlap-aware trimming.
- **Transcriptome deduplication is per read name [N38].** A fragment is kept in the transcriptome BAM if it survives UMI deduplication at any genomic locus, which makes deduplication weaker for multimappers.
- **Homology gene tables [N38].** These tables attribute a cross-gene group to the representative transcript's gene.
- **Different tRX-\* counts [N19].** The hg38 (58) and mm10 (672) references contain very different numbers of `tRX-*` entries. This distorts cross-species tRNA gene-count and diversity metrics, although it affects ~0.01 % of reads.
- **`count_chrM` labels [M13].** `chrM_unique` is the primary-record count. `chrM_all` counts proper-pair records, including secondaries. The two are not nested subsets.
- **featureCounts `.summary` categories count alignment instances, not molecules.** For multimapping reads, do not report them as molecule-level assignment rates.

## Workflow behavior

- **Inert UMICollapse retries [M11].** The rule pins `-Xmx64G` while `mem_mb` escalates on retry, so an out-of-memory retry fails the same way. Raise the heap in `map_and_quant_v5.smk` for very deep libraries.
- **Undeclared outputs [M12].** The RT-stop bigwigs and STAR side files (`._STARgenome/`, `SJ.out.tab`, unmapped-read gzips) are not tracked by Snakemake, so Snakemake does not clean or regenerate them.
- **Parse-time side effects [M17].** Every invocation, including `-n`, rewrites `outdir/sample_info.{json,csv}`. As a result, `write_run_manifest` re-runs on every invocation and a dry run never reports "Nothing to be done".
- **Partial provenance [M10].** The manifest does not record the Snakemake version, per-tool versions or the full feature-flag set. Keep the launcher log, which prints the version, SIF hash and binds.
- **Latent control-depletion path [M16].** It is off by default (`control: false`). When enabled:
  - reads that map to > 100 loci in the control genome are handed on as "depleted";
  - the control `Log.final.out` is temporary.
- **No validation of unknown config keys [N1].** Typos silently fall back to defaults, and the `assay:` key is only recorded.
- **Strandedness settings are not cross-checked [N14].** Nothing checks that `salmon_libtype`, `strand_libtype` and `featurecounts_strand` agree. `salmon_libtype: A` would desynchronize them.
- **Per-sample `library_type`/`group` columns are not used [N3].** They are validated but never consumed; strandedness comes from the config only.
- **Sample-sheet quirks.**
  - A relative `##path=` resolves against the pipeline directory (the launchers' working directory), not against the sheet [N25].
  - Lane merging keeps only the last `run` value [N21].
  - A ragged row raises an unhelpful error [N24].
- **Append-mode logs [N20].** The step-2 cutadapt log is opened in append mode. Its historical name `cutadapt_extract_UMI.log` is kept.
- **Dead or unreachable rules [N4, N5, N6, N8].** These are the FastQC rules, `fastp_get_short_sequences`, the `mode=control` branch and a commented-out RPM target.
- **Not comparable across protocols [N22].** The optional `blastn_screen` samples step-1 reads in `r2_umi10` but final reads in `standard_pe`.
- **Fragile Salmon mode selection [N16].** `salmon_quant_alignment_v5` lacks a `mode` wildcard constraint; a non-`treatment` mode would select the control genome.
- **UMICollapse ignores unknown flags [N17].** Do not edit its arguments without checking the log.
- **Missing logs [N11].** Several stats rules have no `log:`. Snakemake's own log, and the job logs in Slurm mode, capture their stderr.
- **Undeclared `.bai` inputs [N36].** `count_chrM` and `count_splice_sites` read `.bai` files they do not declare.
- **Mate-unmapped reads [N34].** `fetch_read_ends_from_bam.py` raises on mate-unmapped records. Current BAMs contain only proper pairs.
- **`protocol_qc` metrics [N23].** The entropy metric saturates at log2(pairs inspected). The adapter-geometry metric is an exact full-length match.
- **Slurm launcher [N26, N27].**
  - `run_csrna.slurm.sh` ignores extra Snakemake arguments; use the `dry-run` mode, not `-n`.
  - `slurm-status.sh` reports `running` for a job that vanished from `sacct`/`scontrol`.
- **Native execution guard [N12].** The guard is an environment variable (`CSRNA_PIPELINE_CONTAINER=1`) that the image sets. Setting it on a host bypasses the guard; do not do this.
