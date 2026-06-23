#!/usr/bin/env python3
"""
04_plot.py — violin plot of telomere length per chromosome arm.

For each chromosome arm (chrN_L / chrN_R) it draws two side-by-side violins:
one for the "black" display group (HPRC + CHM13Y) and one for the "red" group
(KPP + KPPT2T). Individual samples are overlaid as points, a filled arrowhead
highlights the reference-only / T2T-only subsets, and the fraction of samples
with a non-zero telomere is printed above each violin. The figure is split into
two stacked panels (chr1-chr12 and chr13-chrY) and saved as PNG and PDF.

Group membership, colours and legend come from config.py. 
Defaults come from config.py;
override with command-line arguments.
"""
import argparse
import csv
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import config


def load(input_file):
    data = defaultdict(list)
    with open(input_file, "r") as f:
        for row in csv.reader(f):
            sample, chrom, pos, length, val = row
            if chrom.startswith("chr"):
                data[sample].append((chrom, pos, int(length)))
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", default=config.PAIRED_CSV,
                   help=f"paired CSV from 03_pair.py (default: {config.PAIRED_CSV})")
    p.add_argument("-o", "--output-prefix", default=config.PLOT_PREFIX,
                   help=f"output prefix; .png and .pdf are appended (default: {config.PLOT_PREFIX})")
    p.add_argument("--dpi", type=int, default=300, help="output resolution (default: 300)")
    args = p.parse_args()

    data = load(args.input)

    # x-axis labels: chrN_L, chrN_R for chr1..chr22, chrX, chrY
    chromosomes = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    x_labels = []
    for chrom in chromosomes:
        x_labels.append(f"{chrom}_L")
        x_labels.append(f"{chrom}_R")

    # Collect (sample, length) per arm-label, split into the two display groups.
    groups = {"black": defaultdict(list), "red": defaultdict(list)}
    for sample, rows in data.items():
        g = config.classify_group(sample)
        if g is None:
            continue
        for chrom, pos, length in rows:
            key = f"{chrom}_{pos[0].upper()}"   # e.g. chr1_L
            groups[g][key].append((sample, length))

    # Per-group, per-label: lengths, sample names, and non-zero ratio.
    lengths = {g: {lbl: [] for lbl in x_labels} for g in groups}
    samples = {g: {lbl: [] for lbl in x_labels} for g in groups}
    ratio = {g: {lbl: 0 for lbl in x_labels} for g in groups}
    for g, gdata in groups.items():
        for lbl in x_labels:
            entries = gdata.get(lbl, [])
            if entries:
                positive = sum(1 for _, x in entries if x > 0)
                ratio[g][lbl] = positive / len(entries)
                for s, length in entries:
                    lengths[g][lbl].append(length)
                    samples[g][lbl].append(s)

    fig, axes = plt.subplots(2, 1, figsize=(20, 10), sharey=True)
    split_point = len(x_labels) // 2
    panels = [x_labels[:split_point], x_labels[split_point:]]
    offsets = {"black": -0.2, "red": +0.2}

    for ax, panel_labels in zip(axes, panels):
        x_positions = np.arange(len(panel_labels))
        for g in ("black", "red"):
            style = config.GROUP_STYLES[g]
            positions = x_positions + offsets[g]
            violins = [lengths[g][lbl] for lbl in panel_labels if lengths[g][lbl]]
            if violins:
                vp = ax.violinplot(violins, positions=positions, widths=0.4,
                                   showmeans=False, showextrema=False)
                for pc in vp["bodies"]:
                    pc.set_facecolor(style["face"])
                    pc.set_edgecolor(style["edge"])
                    pc.set_alpha(0.7)

        # Points, arrowheads and ratio labels.
        for i, lbl in enumerate(panel_labels):
            for g in ("black", "red"):
                style = config.GROUP_STYLES[g]
                pos_x = x_positions[i] + offsets[g]
                for sample, length in zip(samples[g][lbl], lengths[g][lbl]):
                    ax.scatter([pos_x], [length], color=style["point"], marker="o",
                               s=10, alpha=0.4, edgecolors=style["point"],
                               linewidths=0.5, facecolors="none")
                    if config.is_arrowhead(sample, g):
                        ax.scatter([pos_x + 0.1], [length], color=style["point"],
                                   marker="<", s=15, alpha=0.5)
            y_max = max(max(lengths["black"][lbl], default=0),
                        max(lengths["red"][lbl], default=0))
            for g in ("black", "red"):
                if lengths[g][lbl]:
                    ax.text(x_positions[i] + offsets[g], y_max + 100,
                            f"{ratio[g][lbl]:.2f}", ha="center", va="bottom",
                            fontsize=6, color=config.GROUP_STYLES[g]["edge"])

        ax.set_xticks(range(len(panel_labels)))
        ax.set_xticklabels(panel_labels, rotation=90, fontsize=8)
        ax.set_xlabel("Chromosome (Left/Right)")
        ax.set_ylabel("Sequence Length (bp)")

    axes[0].set_title("Telomere Length Distribution (chr1 - chr12)")
    axes[1].set_title("Telomere Length Distribution (chr13 - chrY)")

    legend_elements = []
    for label, g, marker_style in config.LEGEND:
        edge = config.GROUP_STYLES[g]["edge"]
        if marker_style == "open":
            legend_elements.append(
                Line2D([0], [0], marker="o", color="w", label=label,
                       markeredgecolor=edge, markerfacecolor="none", markersize=6))
        else:
            legend_elements.append(
                Line2D([0], [0], marker="<", color="w", label=label,
                       markeredgecolor=edge, markerfacecolor=edge, markersize=6))
    fig.legend(handles=legend_elements, loc="upper right",
               bbox_to_anchor=(0.99, 1.05), fontsize=8)

    plt.tight_layout()
    plt.savefig(f"{args.output_prefix}.png", dpi=args.dpi, bbox_inches="tight")
    plt.savefig(f"{args.output_prefix}.pdf", dpi=args.dpi, bbox_inches="tight")
    plt.close()
    print(f"Saved {args.output_prefix}.png and {args.output_prefix}.pdf")


if __name__ == "__main__":
    main()
