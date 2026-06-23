#!/usr/bin/env python3
"""
06_summary.py — per-sample telomere summary table.

For every sample it computes:
  Total_tel_number          number of arms with a telomere (length > 0)
  T2T_number                sum of the T2T flag column, divided by 2
  Non-acro_tel_number       telomeres on metacentric/submetacentric chromosomes
  Acro_tel_number           telomeres on acrocentric chromosomes
  Sex_tel_number            telomeres on chrX/chrY
  Total_tel_average_length  mean length over arms with length > 0

Chromosome classes (NONACRO / ACRO / SEX) come from config.py. Defaults come
from config.py; override with command-line arguments.

Note: by default this reads SUMMARY_INPUT_CSV (telomere_chr.csv), kept from the
original workflow. If you do not maintain a separate chr-only file, pass
`--input telomere.csv` (the paired output) instead.
"""
import argparse

import pandas as pd

import config


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", default=config.SUMMARY_INPUT_CSV,
                   help=f"input CSV (default: {config.SUMMARY_INPUT_CSV})")
    p.add_argument("-o", "--output", default=config.SUMMARY_OUTPUT_CSV,
                   help=f"summary output CSV (default: {config.SUMMARY_OUTPUT_CSV})")
    args = p.parse_args()

    # Columns (0-indexed): 0=sample 1=chromosome 2=arm 3=length 4=T2T_flag
    data = pd.read_csv(args.input, sep=",", header=None)

    result = []
    for sample, group in data.groupby(0):
        total_tel = int((group[3] > 0).sum())
        t2t = int(group[4].sum() / 2)
        nonacro = int(((group[1].isin(config.NONACRO)) & (group[3] > 0)).sum())
        acro = int(((group[1].isin(config.ACRO)) & (group[3] > 0)).sum())
        sex = int(((group[1].isin(config.SEX)) & (group[3] > 0)).sum())
        avg_len = round(group[group[3] > 0][3].mean(), 2) if total_tel > 0 else 0.00
        result.append([sample, total_tel, t2t, nonacro, acro, sex, avg_len])

    result_df = pd.DataFrame(result, columns=[
        "Sample", "Total_tel_number", "T2T_number", "Non-acro_tel_number",
        "Acro_tel_number", "Sex_tel_number", "Total_tel_average_length"])

    result_df.to_csv(args.output, index=False)
    print(result_df)
    print(f"\nSummary written to {args.output}")


if __name__ == "__main__":
    main()
