#!/usr/bin/env python3
"""Gene copy-number analysis (phase 6).

Subcommands:
  family         single-linkage grouping of overlapping genes (reads overlaps from stdin)
  count           count gene copies per sample (.bed -> .csv)
  family-count   collapse gene families per sample (.csv -> .family.csv)
  combine         merge all samples into one CV table
  zero-histo      histogram of per-gene zero-copy sample counts
  cv-histo        histogram of CV across genes
  cv-group        assign Zero/Low/High CV groups
  kpp-hprc-histo  KPP vs HPRC copy-number difference histogram
"""

import argparse
import os
import re
import sys
import glob

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


# =============================================================================
# family (single-linkage gene grouping from overlap pairs on stdin)
# =============================================================================
def parse_gene_info(gene):
    m = re.match(r"^(.+)::([^:]+):(\d+)-(\d+)$", gene)
    if not m:
        return None, None, None, None
    genename, chrom, start, end = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
    return genename, chrom, start, end


def cmd_family(args):
    adj = {}

    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        u, v = line.split("\t")
        adj.setdefault(u, set()).add(v)
        adj.setdefault(v, set()).add(u)

    visited = set()
    family_id = 1

    for node in sorted(adj.keys()):
        if node not in visited:
            family = []
            stack = [node]
            visited.add(node)

            while stack:
                curr = stack.pop()
                family.append(curr)
                for neighbor in adj.get(curr, []):
                    if neighbor not in visited:
                        visited.add(neighbor)
                        stack.append(neighbor)

            best_gene = None
            best_degree = -1
            best_length = -1
            best_locus = "NA"

            for g in family:
                degree = len(adj.get(g, set()))
                _, chrom, start, end = parse_gene_info(g)

                if chrom is None:
                    length = -1
                    locus = "NA"
                else:
                    length = end - start + 1
                    locus = f"{chrom}:{start}-{end}"

                if (
                    degree > best_degree or
                    (degree == best_degree and length > best_length) or
                    (degree == best_degree and length == best_length and (best_gene is None or g < best_gene))
                ):
                    best_gene = g
                    best_degree = degree
                    best_length = length
                    best_locus = locus

            sys.stdout.write(f"Family{family_id}::{best_locus}\t{','.join(sorted(family))}\n")
            family_id += 1


# =============================================================================
# count (count gene copies per sample: .bed -> .csv)
# =============================================================================
def cmd_count(args):
    input_dir = args.input_dir  # directory path

    # For each .bed file, count occurrences of column 4 (gene) and write sample.csv
    for file in os.listdir(input_dir):
        if file.endswith(".bed"):
            sample_name = file.replace(".bed", "")
            file_path = os.path.join(input_dir, file)

            # Read .bed file (tab-separated, only column 4).
            try:
                df = pd.read_csv(file_path, sep="\t", header=None, usecols=[3])
            except Exception as e:
                print(f"Error reading {file_path}: {e}")
                continue

#        print(df.head())
            # Count occurrences per value in column 4 (gene)
            counts = df[3].value_counts().reset_index()
            counts.columns = ["gene", "count"]

            # Save as sample.csv
            output_csv = os.path.join(input_dir, f"{sample_name}.csv")
            counts.to_csv(output_csv, index=False)
            print(f"Generated {output_csv}")


# =============================================================================
# family-count (collapse gene families per sample: .csv -> .family.csv)
# =============================================================================
def cmd_family_count(args):
    # Path setup
    family_tsv = args.family_tsv
    input_dir = args.input_dir

    if not os.path.exists(family_tsv):
        print(f"Error: family file ({family_tsv}) not found.")
        return

    # 1. Load family information
    families = []
    try:
        # Read TSV (col 1: Family, col 2: gene1,gene2,...)
        # Assume no header, so read with header=None.
        family_info = pd.read_csv(family_tsv, sep='\t', header=None)
        for _, row in family_info.iterrows():
            family_name = str(row[0])
            gene_list = str(row[1]).split(',')
            families.append((family_name, gene_list))
    except Exception as e:
        print(f"Error while reading family file: {e}")
        return

    # 2. Get the list of sample files to process
    # Exclude already-generated .family.csv files from processing.
    csv_files = [f for f in glob.glob(os.path.join(input_dir, "*.csv"))
                 if not f.endswith(".family.csv")]

    if not csv_files:
        print(f"No CSV files to process in '{input_dir}' directory.")
        return

    print(f"Processing {len(csv_files)} files in total.")

    for file_path in csv_files:
        try:
            df = pd.read_csv(file_path)

            # Variables to track grouping results and processed genes
            new_data = []
            handled_genes = set()

            # 3. Compute max count value for each family
            for family_name, gene_list in families:
                # Filter rows in the sample belonging to the current family
                family_subset = df[df['gene'].isin(gene_list)]

                if not family_subset.empty:
                    # Select the highest count value
                    max_count = family_subset['count'].max()
                    new_data.append({'gene': family_name, 'count': max_count})
                    # Add these genes to the processed set
                    handled_genes.update(family_subset['gene'])

            # 4. Extract the remaining genes not included in any family
            ungrouped_df = df[~df['gene'].isin(handled_genes)]

            # 5. Combine family results with the remaining genes
            family_results_df = pd.DataFrame(new_data)
            final_df = pd.concat([family_results_df, ungrouped_df], ignore_index=True)

            # 6. Save result (sample.csv -> sample.family.csv)
            output_path = file_path.replace('.csv', '.family.csv')
            final_df.to_csv(output_path, index=False)
            print(f"Success: {output_path}")

        except Exception as e:
            print(f"Error while processing file {file_path}: {e}")


# =============================================================================
# combine (merge all samples, compute CV)
# =============================================================================
def cmd_combine(args):
    input_dir = args.input_dir  # input directory
    output_dir = args.output_dir  # output directory

    # Create output directory if missing
    os.makedirs(output_dir, exist_ok=True)

    # 2. Merge all sample.family.csv files. Exclude CHM13.
    csv_files = [f for f in os.listdir(input_dir) if f.endswith(".family.csv") and not f.startswith("C")]
    print(csv_files)
    if not csv_files:
        print("No .csv files found in input_dir")
        exit(1)

    # Build the set of all gene values
    all_gene = set()
    for csv_file in csv_files:
        df = pd.read_csv(os.path.join(input_dir, csv_file))
        all_gene.update(df["gene"].values)

    # Initialize merged DataFrame
    merged_df = pd.DataFrame({"gene": list(all_gene)})

    # Collect counts from each sample.family.csv into a list
    sample_dfs = []
    for csv_file in csv_files:
        sample_name = csv_file.replace(".family.csv", "")
        df = pd.read_csv(os.path.join(input_dir, csv_file))
        df = df.set_index("gene")["count"].reindex(all_gene, fill_value=0).reset_index()
        df = df.rename(columns={"count": sample_name})  # rename column to sample_name
        sample_dfs.append(df[["gene", sample_name]])

    # Merge all sample dataframes on gene
    merged_df = sample_dfs[0][["gene"]]  # initialize with the gene column only
    for df in sample_dfs:
        merged_df = merged_df.merge(df, on="gene", how="left")

    # 3. Compute CV (Coefficient of Variation), round to 2 decimals. Exclude CHM13 from the calculation.
    merged_df['cv'] = (merged_df.iloc[:, 1:].std(axis=1) / merged_df.iloc[:, 1:].mean(axis=1)) * 100
    merged_df['cv'] = merged_df['cv'].round(2)  # round to 2 decimals

    # Reorder columns: gene, cv, samples
    sample_columns = [col for col in merged_df.columns if col not in ["gene", "cv"]]
    merged_df = merged_df[["gene", "cv"] + sample_columns]

    # 4. Sort by cv descending and write
    merged_df = merged_df.sort_values(by="cv", ascending=False)
    output_file = os.path.join(output_dir, "combined_gene_copy_number_raw.csv")
    merged_df.to_csv(output_file, index=False)
    print(f"Combined file saved as {output_file}")


# =============================================================================
# zero-histo (histogram of per-gene zero-copy sample counts)
# =============================================================================
def cmd_zero_histo(args):
    # Read CSV (drop the first row implicitly via header; drop the first two columns)
    file_path = args.input_file  # set to the actual path
    df = pd.read_csv(file_path, sep=",")
    print(df)

    # Drop columns 1 and 2 (0-based indices 0 and 1)
    df = df.drop(columns=df.columns[[0, 1]])
    print(df)

    # Count zeros per row
    zero_counts = (df == 0).sum(axis=1)
    print(zero_counts)

    # Keep only non-zero zero_counts
    non_zero_counts = zero_counts[zero_counts > 0]
    print(non_zero_counts)
    # Draw histogram
    plt.figure(figsize=(10, 6))  # figure size
    plt.hist(non_zero_counts, bins=range(non_zero_counts.max() + 2), edgecolor='black', color='#808080') #, align='left', rwidth=0.8)
    plt.xlabel('Sample count (Copy number = 0)', fontsize=14)
    plt.ylabel('Gene or gene family count', fontsize=14)
    plt.xticks(fontsize=12)
    plt.yticks(fontsize=12)
#    plt.title('Distribution of Zero Counts per Row')
#    plt.grid(True, alpha=0.3)
    plt.savefig(args.output_file, bbox_inches='tight')


# =============================================================================
# cv-histo (histogram of CV across genes)
# =============================================================================
def cmd_cv_histo(args):
    # Load example data (replace with your data)
    df = pd.read_csv(args.input_file)  # data file loading example
    # or df = your_dataframe  # if you already have a DataFrame

    # Select the second column (index 1)
    column_data = df.iloc[:, 1]

    # Convert column_data.max() to an integer so bin size is 1
    max_value = int(np.ceil(column_data.max()))  # round up to integer
    bins = range(max_value + 2)  # use integers in range

    # Draw histogram
    plt.figure(figsize=(10, 6))  # figure size
#    plt.hist(column_data, bins=100, edgecolor='black')  # bins is the number of intervals, adjustable
    plt.hist(column_data, bins=bins, edgecolor='black', color='#808080')
#    plt.title('Histogram of gene CN Coefficient of Variation')  # title
    plt.xlabel('Coefficient of variation', fontsize=14)  # x-axis label
    plt.ylabel('Gene or gene family count', fontsize=14)  # y-axis label
    plt.xticks(fontsize=12)
    plt.yticks(fontsize=12)
#    plt.grid(True, alpha=0.3)  # add grid (optional)
#    plt.show()
    plt.savefig(args.output_file, bbox_inches="tight")


# =============================================================================
# cv-group (assign Zero/Low/High CV groups)
# =============================================================================
def cmd_cv_group(args):
    # Input data (CSV file or example data)
    input_data = pd.read_csv(args.input_file)

    # gene-column parsing function
    def parse_gene(row):
        parts = row['gene'].split('::')
        gene_name = parts[0]
        chr_pos = parts[1].split(':')
        chromosome = chr_pos[0]
        start_end = chr_pos[1].split('-')
        start = int(start_end[0])
        end = int(start_end[1])
        return pd.Series([gene_name, chromosome, start, end])

    # Data processing
    gene_data = input_data.copy()
    gene_data[['Gene', 'Chromosome', 'Start', 'End']] = gene_data.apply(parse_gene, axis=1)

    # Group-assignment function
    def assign_group(cv):
        if cv == 0:
            return 'Zero'
        elif 0 < cv <= 9:
            return 'Low'
        elif cv > 9:
            return 'High'
        else:
            return 'Unknown'

    gene_data['Group'] = gene_data['cv'].apply(assign_group)

    # Select required columns and save
    gene_data = gene_data[['Group', 'Gene', 'Chromosome', 'Start', 'End']]
    gene_data.to_csv(args.output_file, index=False)


# =============================================================================
# kpp-hprc-histo (KPP vs HPRC copy-number difference histogram)
# =============================================================================
def cmd_kpp_hprc_histo(args):
    # Read CSV (first column as index, first row as column names)
    df = pd.read_csv(args.input_file, index_col=0)

    # 1. Extract columns whose names start with H or N
    HPRC_columns = [col for col in df.columns if col.startswith(('H', 'N'))]
    df_HPRC = df[HPRC_columns]

    # Compute per-row mean and add 'Mean' and 'Std' columns
#    df_HPRC.insert(loc=0, column='Mean', value=df_HPRC.mean(axis=1))
    # Treat 0 values as NaN, exclude them from the mean, compute row-wise (axis=1) mean
    df_HPRC.insert(loc=0, column='Mean', value=df_HPRC.mask(df_HPRC == 0).mean(axis=1))
    df_HPRC.insert(loc=1, column='Std', value=df_HPRC.std(axis=1).round(2))
#    df_HPRC.to_csv('gene_copy_number_variation/combined_gene_copy_number_filtered_HPRC.csv', index=True)


    # 2. Extract columns whose names start with K
    KPP_columns = [col for col in df.columns if col.startswith('K')]
    df_KPP = df[KPP_columns]
#    df_KPP.insert(loc=0, column='Mean', value=df_KPP.mean(axis=1))
    df_KPP.insert(loc=0, column='Mean', value=df_KPP.mask(df_KPP == 0).mean(axis=1))
    df_KPP.insert(loc=1, column='Std', value=df_KPP.std(axis=1).round(2))
#    df_KPP.to_csv('gene_copy_number_variation/combined_gene_copy_number_filtered_KPP.csv', index=True)


    #3. Visualize the difference of means between the two datasets as a histogram.

    # Make sure indices match and extract the second column (first non-index column)
    col1 = df_HPRC.iloc[:, 0]
    col2 = df_KPP.iloc[:, 0]

    # Compute the difference positionally (keep index)
    differences = ((col2 - col1)/col1 * 100).round(1)
    print(differences.head())

    # Sort the differences descending
    differences_sorted = pd.concat([differences, col1, col2], axis=1)
    differences_sorted.columns= ['Percent_change','HPRC_mean','KPP_mean']
    differences_sorted= differences_sorted.sort_values(by='Percent_change', ascending=False)

    # Save sorted differences to CSV (including index)
    differences_sorted.to_csv(args.diff_csv, index=True) #header=['Percent_change','HPRC_mean','KPP_mean'], index=True)

    # 4. Function to draw the plot.
    def plot_consistent_histogram():
        data = differences.dropna()
        # Genes to annotate separately
        target_mapping = {'Gene1': 'Gene1', 'Gene2': 'Gene2', 'Gene3': 'Gene3', 'Gene4': 'Gene4'}

        # bin-size setup.
        min_val, max_val = data.min(), data.max()
        step = 2.0  # use a uniform bar width of 2.0

        # Build bins extending in both directions from -20 and 20 (could just use a 2-wide step without the -20/20 anchors)
        bins_mid = np.arange(-20, 20 + step, step)
        bins_left = np.arange(-20 - step, min_val - step, -step)[::-1]
        bins_right = np.arange(20 + step, max_val + step, step)
        bins = np.concatenate([bins_left, bins_mid, bins_right])
        # --------------------------

        counts, bin_edges = np.histogram(data, bins=bins)
        bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

        fig, ax = plt.subplots(figsize=(6.5, 8))

        for i in range(len(counts)):
            if bin_edges[i+1] <= -20:
                color = '#C00000' # red
            elif bin_edges[i] >= 20:
                color = '#1F4E9E' # blue
            else:
                color = '#808080' # grey

            ax.bar(bin_centers[i], counts[i], width=np.diff(bin_edges)[i],
                   color=color, edgecolor='white', linewidth=0.5)

        # Arrow and text annotations (heights decrease toward the right)
        # Set the Y-axis height range where text starts (adjustable to the frequency distribution)
        y_start_high = ax.get_ylim()[1] * 1.9  # text height at the left end (min_val)
        y_start_low = ax.get_ylim()[1] * -0.38   # text height at the right end (max_val)
        y_arrow_tip = 5                       # fixed bottom height the arrow points to

#        for key in target_keys:
        for key, display_name in target_mapping.items():
            matched_index = [idx for idx in differences.index if str(idx).startswith(f"{key}::")]

            if matched_index:
                actual_idx = matched_index[0]
                raw_val = differences.loc[actual_idx]
                val = float(raw_val.iloc[0]) if isinstance(raw_val, pd.Series) else float(raw_val)

                # Compute y so it decreases linearly as x increases (linear interpolation)
                # y_start_high at x=min_val, y_start_low at x=max_val
                y_text = y_start_high - (y_start_high - y_start_low) * (val - min_val) / (max_val - min_val)

                # 1) Draw the arrow only (text set to empty string '')
                ax.annotate(
                    '',
                    xy=(val, y_arrow_tip),
                    xytext=(val, y_text),
                    arrowprops=dict(arrowstyle='->', color='black', lw=1.2)
                )

                # 2) Draw the text separately
                ax.text(
                    val,    # start right above the arrow
                    y_text + 5,       # 5 higher than the arrow tail height
                    display_name,
                    ha='left',    # align the left end of the text to the coordinate
                    va='center',  # center the text vertically with the arrow tail
                    fontsize=11,
                    fontweight='bold'
                )


        ax.set_xlabel(r'Percentage Difference in Gene Copy Number ($\frac{KPP-HPRC}{HPRC} \times 100$, %)', fontsize=12, labelpad=15)
        ax.set_ylabel('Counts', fontsize=14)

        ax.tick_params(labelsize=12)
        ax.set_ylim(0, ax.get_ylim()[1] * 1.01)

#        plt.subplots_adjust(right=0.85)
        plt.tight_layout()
        plt.savefig(args.output_file)

    # Run
    plot_consistent_histogram()


# =============================================================================
# CLI
# =============================================================================
def main():
    parser = argparse.ArgumentParser(description="Gene copy-number analysis (phase 6).")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("family", help="single-linkage gene grouping from overlap pairs on stdin")
    p.set_defaults(func=cmd_family)

    p = sub.add_parser("count", help="count gene copies per sample (.bed -> .csv)")
    p.add_argument("--input-dir", default="gene_map_filtered3_dip")
    p.set_defaults(func=cmd_count)

    p = sub.add_parser("family-count", help="collapse gene families per sample (.csv -> .family.csv)")
    p.add_argument("--family-tsv", default="gene_map_family/gene_family.tsv")
    p.add_argument("--input-dir", default="gene_map_filtered3_dip")
    p.set_defaults(func=cmd_family_count)

    p = sub.add_parser("combine", help="merge all samples, compute CV")
    p.add_argument("--input-dir", default="gene_map_filtered3_dip")
    p.add_argument("--output-dir", default="gene_copy_number_variation")
    p.set_defaults(func=cmd_combine)

    p = sub.add_parser("zero-histo", help="histogram of per-gene zero-copy sample counts")
    p.add_argument("--input-file", default="gene_copy_number_variation/combined_gene_copy_number_raw.csv")
    p.add_argument("--output-file", default="gene_copy_number_variation/histo_count0copy.pdf")
    p.set_defaults(func=cmd_zero_histo)

    p = sub.add_parser("cv-histo", help="histogram of CV across genes")
    p.add_argument("--input-file", default="gene_copy_number_variation/combined_gene_copy_number_filtered.csv")
    p.add_argument("--output-file", default="gene_copy_number_variation/combined_gene_copy_number_filtered_cv.pdf")
    p.set_defaults(func=cmd_cv_histo)

    p = sub.add_parser("cv-group", help="assign Zero/Low/High CV groups")
    p.add_argument("--input-file", default="gene_copy_number_variation/combined_gene_copy_number_filtered.csv")
    p.add_argument("--output-file", default="gene_copy_number_variation/combined_gene_copy_number_filtered_cv_grouped.csv")
    p.set_defaults(func=cmd_cv_group)

    p = sub.add_parser("kpp-hprc-histo", help="KPP vs HPRC copy-number difference histogram")
    p.add_argument("--input-file", default="gene_copy_number_variation/combined_gene_copy_number_filtered.csv")
    p.add_argument("--diff-csv", default="gene_copy_number_variation/difference_of_geneCN_KPP_vs_HPRC.csv")
    p.add_argument("--output-file", default="gene_copy_number_variation/histo_for_difference_of_geneCN_KPP_vs_HPRC_full_final.pdf")
    p.set_defaults(func=cmd_kpp_hprc_histo)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
