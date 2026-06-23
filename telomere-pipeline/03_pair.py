#!/usr/bin/env python3
"""
03_pair.py — pair telomeres per chromosome.

Reads the combined CSV (sample, chromosome, arm, length, T2T_flag) and, for
every sample, emits a tidy table that always contains both arms (left/right) of
chr1..chr22, chrX and chrY. Missing arms are filled with zero-length rows so the
downstream plot and summary have a complete, regular grid. Any non-standard
chromosome rows are appended unchanged at the end of each sample.

Defaults come from config.py; override with command-line arguments.
"""
import argparse
import csv
from collections import defaultdict

import config


def standard_chromosomes():
    return [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def is_standard(chrom):
    if not chrom.startswith("chr"):
        return False
    tail = chrom[3:]
    return (tail.isdigit() and 1 <= int(tail) <= 22) or chrom in ("chrX", "chrY")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", default=config.MERGED_CSV,
                   help=f"combined CSV from the merge step (default: {config.MERGED_CSV})")
    p.add_argument("-o", "--output", default=config.PAIRED_CSV,
                   help=f"paired output CSV (default: {config.PAIRED_CSV})")
    args = p.parse_args()

    # sample -> chromosome -> arm -> (length, t2t_flag)
    data = defaultdict(lambda: defaultdict(dict))
    non_standard_rows = defaultdict(list)

    with open(args.input, "r") as f:
        for row in csv.reader(f):
            sample, chrom, pos, length, val = row
            if is_standard(chrom):
                data[sample][chrom][pos] = (int(length), int(val))
            else:
                non_standard_rows[sample].append(row)

    output_rows = []
    for sample in data:
        for chrom in standard_chromosomes():
            chrom_data = data[sample].get(chrom, {})
            for arm in ("left", "right"):
                if arm in chrom_data:
                    length, val = chrom_data[arm]
                    output_rows.append([sample, chrom, arm, length, val])
                else:
                    output_rows.append([sample, chrom, arm, 0, 0])
        # Keep any non-standard chromosomes at the end of the sample block.
        output_rows.extend(non_standard_rows.get(sample, []))

    with open(args.output, "w", newline="") as f:
        csv.writer(f).writerows(output_rows)

    print(f"Done. Paired table written to {args.output}")


if __name__ == "__main__":
    main()
