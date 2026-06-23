import argparse
import os
import glob
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
import numpy as np
from statsmodels.stats.multitest import multipletests


# =============================================================================
# Subcommand: boxplot — population-grouped SD boxplots
# =============================================================================

# Read the sample-to-population mapping file.
def read_sample_pop(sample_pop):
    df = pd.read_csv(sample_pop, sep="\t", header=None)
    df.columns = ["sample", "pop1", "pop2", "pop3", "pop4", "pop5"]
    return df

# Process the per-sample files.
def process_files(directory, samples, pop_col, pop_groups):
    group_data = {group: [] for group in pop_groups}

    for _, row in samples.iterrows():
        sample_name = row["sample"]
        pop = row[pop_col]
        if pop not in pop_groups:
            continue

        file_path = os.path.join(directory, sample_name)
        if not os.path.exists(file_path):
            print(f"Sample file {file_path} not found")
            continue

        try:
            df = pd.read_csv(file_path, sep="\t", header=None)
            values = (df[2] - df[1]).sum() / 1_000_000  # in Mb
            group_data[pop].append(values)
        except Exception as e:
            print(f"Error processing {sample_name}: {e}")
            continue

    return [group_data[group] for group in pop_groups]

# Draw box plot and scatter (dot) plot.
def plot_boxplot(data, groups, ylabel, output_file, p_values, output_dir):
    plt.figure(figsize=(4, 5))
    # Box plot (transparent, wider boxes).
    bp = plt.boxplot(data, labels=groups, patch_artist=True, showfliers=False, widths=[0.7, 0.7, 0.7])
    for box in bp['boxes']:
        box.set(facecolor='none')
    for median in bp['medians']:
        median.set(color='black')

    # Scatter plot (black, blue, red; semi-transparent, wider jitter, small points).
    colors = ['#C00000', '#C00000', '#1F4E9E']
    markers = ['D', 'o', 'o']
    for i, group_data in enumerate(data):
        x = [i + 1 + np.random.uniform(-0.3, 0.3) for _ in group_data]
        plt.scatter(x, group_data, color=colors[i], alpha=0.5, marker=markers[i], label=groups[i], s=5)

    plt.ylabel(ylabel, fontsize=14)
    plt.grid(True, axis="y", linestyle="--", alpha=0.7)
    plt.ylim(bottom=0)  # start y-axis at 0

    plt.yticks(fontsize=12)

    # Replace x-tick text.
    new_labels = ["Non-East Asian\n(HPRC)", "East Asian\n(HPRC)", "KPP"]
    plt.xticks([1, 2, 3], new_labels, fontsize=12, rotation=45, ha='right', rotation_mode='anchor')

    # Display p-values (scientific notation).
    if any(p is not None for p in p_values):
        y_max = max([max(d, default=0) for d in data], default=0) * 1.02 or 1
        p_text = []
        pairs = [(0, 1, "1-2"), (0, 2, "1-3"), (1, 2, "2-3")]
        for i, (p, pair) in enumerate(zip(p_values, [p[2] for p in pairs])):
            if p is not None:
                p_format = f'{p:.2e}' if p < 0.0001 else f'{p:.4f}'
                p_text.append(f'P{pair}: {p_format}')
        plt.text(2, y_max, '\n'.join(p_text), ha='center', va='bottom', fontsize=12)

#    plt.legend()
    plt.savefig(os.path.join(output_dir, output_file), dpi=300, bbox_inches="tight")
    plt.close()

# Statistical analysis (pairwise Mann-Whitney U + Bonferroni).
def perform_stats(data):
    if all(len(d) > 0 for d in data):
        p_values = []
        pairs = [(0, 1), (0, 2), (1, 2)]  # groups 0-1, 0-2, 1-2
        for i, j in pairs:
            stat, p = mannwhitneyu(data[i], data[j], alternative="two-sided")
            p_values.append(p)
        # Bonferroni correction
        adjusted_p = multipletests(p_values, method='bonferroni')[1]
        return adjusted_p  # [p12, p13, p23]
    return [None] * 3

# Main entry for the boxplot subcommand.
def run_boxplot(args):
    inter_dir = args.inter_dir
    intra_dir = args.intra_dir
    output_dir = args.output_dir

    # Create the output directory.
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # Read sample_with_pop.
    samples = read_sample_pop(args.sample_pop)

    # Define groups.
    pop_groups = {
        "pop3": ["Non-East Asian", "East Asian", "Korean"]} #,
#        "pop4": ["Non-Asian", "Asian", "Korean"],
#        "pop5": ["African", "Non-African", "Korean"]
#    }

    # Process and plot interchromosomal data.
    for pop_col, groups in pop_groups.items():
        data = process_files(inter_dir, samples, pop_col, groups)
        p_values = perform_stats(data)
        plot_boxplot(data, groups, "Interchromosomal SDs (Mb)",
                     f"inter_{pop_col}.pdf", p_values, output_dir)

    # Process and plot intrachromosomal data.
    for pop_col, groups in pop_groups.items():
        data = process_files(intra_dir, samples, pop_col, groups)
        p_values = perform_stats(data)
        plot_boxplot(data, groups, "Intrachromosomal SDs (Mb)",
                     f"intra_{pop_col}.pdf", p_values, output_dir)


# =============================================================================
# Subcommand: stacked-bar — KPP/HPRC/common SD stacked bar chart
# =============================================================================

def run_stacked_bar(args):
    # File list.
    files = args.files
    # Binning size.
    bin_size = 36
    # val1 range.
    val1_min, val1_max = 1, 359
    bins = [val1_min, val1_min + 1] + list(range(val1_min + bin_size, val1_max, bin_size)) + [val1_max, val1_max + 1]
    #bins = [val1_min] + list(range(val1_min + 1, val1_max, bin_size)) + [val1_max, val1_max + 1]

    # Debug: check data and binning.
    data_dict = {}
    for file in files:
        print(f"\nProcessing file: {file}")
        try:
            # Read file.
            df = pd.read_csv(file, sep='\t', names=['chr', 'start', 'end', 'val1', 'val2'])
            print(f"File {file} head:\n{df.head()}")

            # Validate data.
            if df['val1'].isnull().any():
                print(f"Warning: Missing values in val1 for {file}")
            if not df['val1'].between(1, 359).all():
                print(f"Warning: val1 values out of range [1, 359] in {file}")
                print(df[~df['val1'].between(1, 359)][['val1']])
            if (df['end'] <= df['start']).any():
                print(f"Warning: Invalid end <= start in {file}")

            # Compute end - start.
            df['length'] = df['end'] - df['start']
            print(f"Length (end - start) stats:\n{df['length'].describe()}")

            # Bin val1.
            df['bin'] = pd.cut(df['val1'], bins=bins, include_lowest=True, right=False)
            print(f"Bin counts:\n{df['bin'].value_counts().sort_index()}")
            print(df)

            # Sum of end - start per bin.
            grouped = df.groupby('bin', observed=False)['length'].sum() / 1000
            grouped = grouped.reindex(pd.IntervalIndex.from_breaks(bins, closed='left')).fillna(0)
            print(f"Grouped sum for {file}:\n{grouped}")

            # Store data.
            data_dict[file] = grouped.values
        except Exception as e:
            print(f"Error processing {file}: {e}")

    # Build dataframe.
    #df_plot = pd.DataFrame(data_dict, index=[f'{int(b.left)}-{int(b.right-1)}' for b in grouped.index])
    df_plot = pd.DataFrame(data_dict, index=[f'{val1_min}', f'{val1_min + 1}-{val1_min+bin_size-1}'] + [f'{i}-{min(i+bin_size-1, val1_max - 1)}' for i in range(val1_min + bin_size, val1_max, bin_size)] + [f'{val1_max}'])
    #df_plot = pd.DataFrame(data_dict, index=[f'{val1_min}'] + [f'{i}-{min(i+bin_size-1, val1_max - 1)}' for i in range(val1_min + 1, val1_max, bin_size)] + [f'{val1_max}'])
    print("\nFinal data for plotting:\n", df_plot)

    # Validate data.
    if df_plot.empty or df_plot.eq(0).all().all():
        print("Error: No data to plot. Check input files or binning.")
    else:
        # Stacked bar graph
        fig, ax = plt.subplots(figsize=(5, 6))
        df_plot.plot(kind='bar', stacked=True, ax=ax, color=['#808080', '#C00000', '#1F4E9E'], width=0.8)

        # Axes and labels.
        ax.set_xlabel('SD frequency', fontsize=14)
        ax.set_ylabel('Sum of SD length (Kb)', fontsize=14)
#        ax.set_title('Cumulative Bar Graph')
        ax.set_title('Intrachromosomal SD', fontsize=18)
        ax.legend(labels=['Common', 'HPRC-specific', 'KPP-specific'], fontsize=14)

        # Set y-axis range.
#        ax.set_ylim(0, df_plot.values.max() * 1.1)  # 1.1x the maximum

        # Rotate and reposition x-axis labels.
#        plt.xticks(rotation=45, ha='right', fontsize=10)
        # 1. Get the original tick positions and label texts.
        major_ticks = ax.get_xticks()
        labels = [item.get_text() for item in ax.get_xticklabels()]
        # 2. Hide the major-tick labels (keep the grid lines).
        ax.set_xticks(major_ticks)
        ax.tick_params(axis='x', which='major', labelbottom=False)
        # 3. Set minor-tick positions where labels will be shown (original positions + 0.3).
        minor_ticks = [tick + 0.3 for tick in major_ticks]
        ax.set_xticks(minor_ticks, minor=True)
        # 4. Set the minor-tick labels and apply styling.
        ax.set_xticklabels(labels, minor=True, rotation=45, ha='right', fontsize=12)
        # 5. Hide the minor-tick lines.
        ax.tick_params(axis='x', which='minor', length=0)

        ax.tick_params(axis='y', labelsize=12)

        plt.tight_layout()

        # Save and (optionally) show the figure.
        plt.savefig(args.output, dpi=300, bbox_inches='tight')
#        plt.show()


# =============================================================================
# CLI
# =============================================================================

def main():
    parser = argparse.ArgumentParser(description="SD plots")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # boxplot subcommand
    p_box = subparsers.add_parser("boxplot", help="population-grouped SD boxplots")
    p_box.add_argument("--inter-dir", default="SD_inter_map_filter1_filter2_merge")
    p_box.add_argument("--intra-dir", default="SD_intra_map_filter1_filter2_merge")
    p_box.add_argument("--output-dir", default="SD_pop_groups")
    p_box.add_argument("--sample-pop", default="sample_with_pop")
    p_box.set_defaults(func=run_boxplot)

    # stacked-bar subcommand
    p_bar = subparsers.add_parser("stacked-bar", help="KPP/HPRC/common SD stacked bar chart")
    p_bar.add_argument("--files", nargs=3,
                       default=['SD_KPP_vs_HPRC/common_intra', 'SD_KPP_vs_HPRC/HPRC_intra', 'SD_KPP_vs_HPRC/KPP_intra'])
    p_bar.add_argument("--output", default='SD_KPP_vs_HPRC/intra_%_stacked_bar_graph.pdf')
    p_bar.set_defaults(func=run_stacked_bar)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
