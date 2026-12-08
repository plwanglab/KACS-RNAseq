#!/usr/bin/env python3
"""
Count the number of splice sites in a bam file

"""

import os
import sys
from collections import defaultdict
import argparse
import pysam

def count_splice_site(bam):
    with pysam.AlignmentFile(bam, "rb") as bamfile:
        n_reads = 0
        n_reads_with_ss = 0
        # skip non-primary alignments
        for read in bamfile.fetch():
            if read.is_secondary or read.is_supplementary:
                continue
            n_reads += 1
            if read.cigartuples and any(op == 3 for op, _ in read.cigartuples):  # 3 = N (splice)
                n_reads_with_ss += 1
    return n_reads, n_reads_with_ss

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Count splice sites in a BAM file")
    parser.add_argument("bam", help="Input BAM file")
    parser.add_argument("-l", "--label", help="Label for output", default=None)
    args = parser.parse_args()
    n_reads, n_reads_with_ss = count_splice_site(args.bam)
    label = args.label if args.label else os.path.basename(args.bam)
    print("#sample\tn_total_reads\tn_reads_with_splice_site\tfracion_with_splice_site")
    print(f"{label}\t{n_reads}\t{n_reads_with_ss}\t{n_reads_with_ss/n_reads if n_reads > 0 else 0:.6f}")
