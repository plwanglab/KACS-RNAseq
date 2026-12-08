#!/usr/bin/env python3

import argparse
from collections import Counter, defaultdict
from typing import Literal, Iterator

import pysam

try:
    import pyBigWig
except ImportError:
    pyBigWig = None

def infer_strand(
        read: pysam.AlignedSegment, 
        libtype: Literal["RF", "FR", "F", "R"]
    ) -> Literal["+", "-"]:
    """Infer the strand of a read based on library type."""
    flag = read.flag

    if libtype == "FR":
        # FR stranded pairs: flags 99/147 are forward, 83/163 are reverse
        if (flag & 99) == 99 or (flag & 147) == 147:
            return "+"
        if (flag & 83) == 83 or (flag & 163) == 163:
            return "-"
    elif libtype == "RF":
        # RF stranded pairs: flags 83/163 are forward, 99/147 are reverse
        if (flag & 83) == 83 or (flag & 163) == 163:
            return "+"
        if (flag & 99) == 99 or (flag & 147) == 147:
            return "-"
    elif libtype == "F":
        # Single-end forward stranded: reverse-complement bit tells direction
        return "+" if not read.is_reverse else "-"
    elif libtype == "R":
        # Single-end reverse stranded: reverse-complement bit inverted
        return "-" if not read.is_reverse else "+"

    raise ValueError(f"Cannot infer strand for libtype={libtype}, flag={flag}")

def fetch_rt_stop(
        bam: str,
        libtype: Literal["RF", "FR", "F", "R"],
        primary_only: bool,
        min_mapq: int,
        use_read: Literal["read1", "read2"],
        shift: int = 0
    ) -> Iterator[tuple]:
    assert use_read in ["read1", "read2"], "use_read must be 'read1' or 'read2'"
    use_read1 = use_read == "read1"
    with pysam.AlignmentFile(bam, mode='rb') as bamfile:
        for read in bamfile.fetch(until_eof=True):
            if primary_only and (read.is_secondary or read.is_supplementary):
                continue
            if use_read1 and not read.is_read1:
                continue
            if not use_read1 and not read.is_read2:
                continue
            if read.is_unmapped:
                continue
            if read.mapping_quality < min_mapq:
                continue
            strand = infer_strand(read, libtype)

            if strand == "+":
                pos = read.reference_start
                pos += shift
            else:
                pos = read.reference_end - 1
                pos -= shift

            if pos < 0:
                continue

            start = pos
            end = pos + 1
            yield (
                read.reference_name,
                start,
                end,
                read.query_name,
                read.mapping_quality,
                strand
            )

def write_bed_outputs(
        bam: str,
        libtype: Literal["RF", "FR", "F", "R"],
        primary_only: bool,
        min_mapq: int,
        use_read: Literal["read1", "read2"],
        shift: int,
        prefix: str
    ) -> None:
    bed_path = f"{prefix}.bed"
    collapsed_path = f"{prefix}.collapsed.bed"
    plus_bw = f"{prefix}.plus.bw"
    minus_bw = f"{prefix}.minus.bw"

    plus_counts = defaultdict(Counter)
    minus_counts = defaultdict(Counter)

    with open(bed_path, "w") as bed_out:
        for chrom, start, end, qname, score, strand in fetch_rt_stop(
            bam, libtype, primary_only, min_mapq, use_read, shift
        ):
            bed_out.write(
                f"{chrom}\t{start}\t{end}\t{qname}\t{score}\t{strand}\n"
            )
            if strand == "+":
                plus_counts[chrom][start] += 1
            else:
                minus_counts[chrom][start] += 1

    with open(collapsed_path, "w") as collapsed_out:
        for chrom in sorted(set(list(plus_counts.keys()) + list(minus_counts.keys()))):
            for start, count in sorted(plus_counts[chrom].items()):
                collapsed_out.write(
                    f"{chrom}\t{start}\t{start + 1}\trt_stop\t0\t+\t{count}\n"
                )
            for start, count in sorted(minus_counts[chrom].items()):
                collapsed_out.write(
                    f"{chrom}\t{start}\t{start + 1}\trt_stop\t0\t-\t{count}\n"
                )

    if pyBigWig is None:
        raise ImportError(
            "pyBigWig is required to write bigwig files. Install with `pip install pyBigWig`."
        )

    with pysam.AlignmentFile(bam, mode="rb") as bamfile:
        chrom_sizes = dict(zip(bamfile.references, bamfile.lengths))

    def write_bigwig(path: str, counts: dict) -> None:
        with pyBigWig.open(path, "w") as bw:
            bw.addHeader(list(chrom_sizes.items()))
            for chrom in chrom_sizes:
                if chrom not in counts or not counts[chrom]:
                    continue
                starts = sorted(counts[chrom])
                ends = [s + 1 for s in starts]
                values = [float(counts[chrom][s]) for s in starts]
                bw.addEntries(
                    [chrom] * len(starts),
                    starts,
                    ends=ends,
                    values=values,
                    validate=False,
                )

    write_bigwig(plus_bw, plus_counts)
    write_bigwig(minus_bw, minus_counts)

def get_args():
    parser = argparse.ArgumentParser(
        description="Fetch RT stop positions from BAM file based on library type and read selection."
    )
    parser.add_argument(
        "bam", type=str, help="Input BAM file."
    )
    parser.add_argument(
        "--libtype", '-l', type=str, choices=["RF", "FR", "F", "R"], required=True,
        help="Library type: RF (Reverse-Forward), FR (Forward-Reverse), F (Forward only), R (Reverse only)."
    )
    parser.add_argument(
        "--primary_only", action='store_true',
        help="Consider only primary alignments."
    )
    parser.add_argument(
        "--min_mapq", '-q', type=int, default=0,
        help="Minimum mapping quality to consider a read."
    )
    parser.add_argument(
        "--use_read", '-u', type=str, choices=["read1", "read2"], required=True,
        help="Specify which read to use: read1 or read2."
    )
    parser.add_argument(
        "--shift", '-s', type=int, default=0,
        help="Shift RT stop position by this amount (positive: downstream, negative: upstream)."
    )
    parser.add_argument(
        "--prefix", "-p", type=str, default=None,
        help="Prefix for output files. Defaults to BAM basename without extension."
    )
    return parser.parse_args()

if __name__ == "__main__":
    args = get_args()
    output_prefix = args.prefix
    if output_prefix is None:
        output_prefix = args.bam.rsplit(".", 1)[0]

    write_bed_outputs(
        args.bam,
        args.libtype,
        args.primary_only,
        args.min_mapq,
        args.use_read,
        args.shift,
        output_prefix,
    )
