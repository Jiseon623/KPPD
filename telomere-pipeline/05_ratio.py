#!/usr/bin/env python3
"""
05_ratio.py — fraction of chromosome arms that carry a telomere.

Prints two numbers for the paired CSV:
  1. unweighted ratio  : (#arms with length > 0) / (#chr arms)
  2. sex-weighted ratio: chrX / chrY counted with weight 0.5, others 1.0

Defaults come from config.py; override with command-line arguments.
"""
import argparse
import csv

import config


def read_rows(input_file):
    with open(input_file, "r") as f:
        for row in csv.reader(f):
            if len(row) < 5:
                continue
            yield row


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", default=config.PAIRED_CSV,
                   help=f"paired CSV from 03_pair.py (default: {config.PAIRED_CSV})")
    args = p.parse_args()

    # --- 1. Unweighted ratio (chrX/chrY counted the same as autosomes) -------
    total_count = 0
    positive_count = 0
    for sample, chrom, pos, length, val in read_rows(args.input):
        if not chrom.startswith("chr"):
            continue
        total_count += 1
        try:
            if int(length) > 0:
                positive_count += 1
        except ValueError:
            continue

    if total_count > 0:
        ratio = positive_count / total_count
        print(f"Total arms (chr*): {total_count}")
        print(f"Arms with length > 0: {positive_count}")
        print(f"Ratio: {ratio:.4f} ({ratio * 100:.2f}%)")
    else:
        print("No matching data.")

    # --- 2. Sex-weighted ratio (chrX/chrY weight 0.5) ------------------------
    total_weight = 0.0
    positive_weight = 0.0
    for sample, chrom, pos, length, val in read_rows(args.input):
        if not chrom.startswith("chr"):
            continue
        weight = 0.5 if chrom in config.SEX else 1.0
        total_weight += weight
        try:
            if int(length) > 0:
                positive_weight += weight
        except ValueError:
            continue

    if total_weight > 0:
        ratio = positive_weight / total_weight
        print("\nWeighted (chrX/chrY = 0.5):")
        print(f"Total weight: {total_weight:.1f}")
        print(f"Positive weight: {positive_weight:.1f}")
        print(f"Ratio: {ratio:.4f} ({ratio * 100:.2f}%)")
    else:
        print("No matching data.")


if __name__ == "__main__":
    main()
