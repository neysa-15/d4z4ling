#!/usr/bin/env python3
"""Fraction of bases and Gb in reads >= threshold, from uBAM/BAM or FASTQ(.gz).
Prints one line: sample frac_ge Gb_ge (space-separated, no header, like the LOD file)."""

import argparse
import gzip
import sys
from pathlib import Path


def bam_lengths(path, threads):
    import pysam
    # check_sq=False: uBAMs have no @SQ lines
    with pysam.AlignmentFile(path, "rb", check_sq=False, threads=threads) as bam:
        for r in bam:
            if r.is_secondary or r.is_supplementary:  # don't double count if given a mapped BAM
                continue
            yield r.query_length


def fastq_lengths(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:  # sequence line
                yield len(line.rstrip(b"\r\n"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", nargs="+", help="uBAM/BAM or FASTQ(.gz); multiple files are summed")
    p.add_argument("-s", "--sample", help="default: first input's name up to the first '.'")
    p.add_argument("--threshold", type=int, default=33000, help="length cutoff (bp)")
    p.add_argument("-t", "--threads", type=int, default=4, help="BAM decompression threads")
    a = p.parse_args()

    sample = a.sample or Path(a.inputs[0]).name.split(".")[0]
    total = ge = 0
    for f in a.inputs:
        lengths = bam_lengths(f, a.threads) if f.endswith(".bam") else fastq_lengths(f)
        for L in lengths:
            total += L
            if L >= a.threshold:
                ge += L

    if total == 0:
        sys.exit(f"ERROR: no bases found in {a.inputs}")
    print(f"{sample} {ge / total:.4f} {ge / 1e9:.3f}")


if __name__ == "__main__":
    main()