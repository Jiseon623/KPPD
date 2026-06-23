import os
import glob
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns


# =============================================================================
# count: count gene copies per haplotype
# =============================================================================
def count_gene_copy(input_dir, output_dir):
    # Create output directory if it does not exist
    os.makedirs(output_dir, exist_ok=True)

    # Count occurrences of column 4 (gene) in each .bed file and generate sample.csv
    for file in os.listdir(input_dir):
        if file.endswith(".bed"):
            sample_name = file.replace(".bed", "")
            file_path = os.path.join(input_dir, file)

            # Read .bed file (tab-separated, only column 4)
            try:
                df = pd.read_csv(file_path, sep="\t", header=None, usecols=[3])
            except Exception as e:
                print(f"Error reading {file_path}: {e}")
                continue

#            print(df.head())
            # Count occurrences per value in column 4 (gene)
            counts = df[3].value_counts().reset_index()
            counts.columns = ["gene", "count"]

            # Save as sample.csv
            output_csv = os.path.join(output_dir, f"{sample_name}.csv")
            counts.to_csv(output_csv, index=False)
            print(f"Generated {output_csv}")


# =============================================================================
# family-count: collapse gene counts by family
# =============================================================================
def family_gene_count(family_tsv, input_dir):
    if not os.path.exists(family_tsv):
        print(f"Error: family file ({family_tsv}) not found.")
        return

    # 1. Load family information
    families = []
    try:
        # Read TSV file (col1: Family, col2: gene1,gene2,...)
        # Assume no header, so read with header=None.
        family_info = pd.read_csv(family_tsv, sep='\t', header=None)
        for _, row in family_info.iterrows():
            family_name = str(row[0])
            gene_list = str(row[1]).split(',')
            families.append((family_name, gene_list))
    except Exception as e:
        print(f"Error reading family file: {e}")
        return

    # 2. Get the list of sample files to process
    # Exclude already-generated .family.csv files from processing.
    csv_files = [f for f in glob.glob(os.path.join(input_dir, "*.csv"))
                 if not f.endswith(".family.csv")]

    if not csv_files:
        print(f"No CSV files to process in directory '{input_dir}'.")
        return

    print(f"Processing {len(csv_files)} files in total.")

    for file_path in csv_files:
        try:
            df = pd.read_csv(file_path)

            # Variables to track grouping results and handled genes
            new_data = []
            handled_genes = set()

            # 3. Compute the maximum count per family
            for family_name, gene_list in families:
                # Filter sample rows belonging to the current family
                family_subset = df[df['gene'].isin(gene_list)]

                if not family_subset.empty:
                    # Select the highest count value
                    max_count = family_subset['count'].max()
                    new_data.append({'gene': family_name, 'count': max_count})
                    # Add these genes to the handled list
                    handled_genes.update(family_subset['gene'])

            # 4. Extract remaining genes not included in any family
            ungrouped_df = df[~df['gene'].isin(handled_genes)]

            # 5. Combine family results with the remaining genes
            family_results_df = pd.DataFrame(new_data)
            final_df = pd.concat([family_results_df, ungrouped_df], ignore_index=True)

            # 6. Save results (sample.csv -> sample.family.csv)
            output_path = file_path.replace('.csv', '.family.csv')
            final_df.to_csv(output_path, index=False)
            print(f"Success: {output_path}")

        except Exception as e:
            print(f"Error processing file {file_path}: {e}")


# =============================================================================
# combine: merge per-sample copy numbers and compute CV
# =============================================================================
def gene_copy_number(input_dir, output_dir):
    # Create output directory if it does not exist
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

    # Initialize the merged DataFrame
    merged_df = pd.DataFrame({"gene": list(all_gene)})

    # Collect the count of each sample.family.csv into a list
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

    # 3. Compute CV (Coefficient of Variation) rounded to two decimals. Computed excluding CHM13.
    merged_df['cv'] = (merged_df.iloc[:, 1:].std(axis=1) / merged_df.iloc[:, 1:].mean(axis=1)) * 100
    merged_df['cv'] = merged_df['cv'].round(2)  # round to two decimals

    # Reorder columns: gene, cv, samples
    sample_columns = [col for col in merged_df.columns if col not in ["gene", "cv"]]
    merged_df = merged_df[["gene", "cv"] + sample_columns]

    # 4. Sort by cv descending and output
    merged_df = merged_df.sort_values(by="cv", ascending=False)
    output_file = os.path.join(output_dir, "combined_gene_copy_number_raw.csv")
    merged_df.to_csv(output_file, index=False)
    print(f"Combined file saved as {output_file}")


# =============================================================================
# dist: plot copy-number distributions for target genes
# =============================================================================
def plot_gene_distributions(file_path):
    # 1. Load data
    # Assumes data is 'data.csv'. Edit to the actual file name.
    df = pd.read_csv(file_path)

    print(df.head())

    # 2. Set target genes
    target_genes = ['Gene1::chr:start-end', 'Gene2::chr:start-end', 'Gene3::chr:start-end', 'Gene4::chr:start-end']

    # 3. Classify sample columns per group
    # Extract only sample columns, excluding 'gene' and 'cv'
    sample_cols = [col for col in df.columns if col not in ['gene', 'cv']]

    # Group starting with K
    group_k = [col for col in sample_cols if col.startswith('K')]
    # Group starting with H or N
    group_hn = [col for col in sample_cols if col.startswith('H') or col.startswith('N')]

    # 4. Figure setup (2x2 subplots)
    fig, axes = plt.subplots(2, 2, figsize=(10, 6))
    axes = axes.flatten()

    # Color settings
    color_k = '#1F4E9E'
    color_hn = '#C00000'

    for i, gene in enumerate(target_genes):
        if gene not in df['gene'].values:
            print(f"Warning: data for {gene} not found in file.")
            continue

        # Extract data for this gene
        gene_data = df[df['gene'] == gene]

        # Extract per-group data (Values)
        vals_k = gene_data[group_k].values.flatten()
        vals_hn = gene_data[group_hn].values.flatten()

        # Distribution visualization (KDE plot)
        sns.kdeplot(vals_k, ax=axes[i], fill=True, color=color_k, label='KPP', alpha=0.4)
        sns.kdeplot(vals_hn, ax=axes[i], fill=True, color=color_hn, label='HPRC', alpha=0.4)

        # Graph detail settings
        display_name = gene.split('::')[0]
        if display_name == "Gene3":
            display_name = "Gene3"
        elif display_name == "Gene4":
            display_name = "Gene4"


        axes[i].set_title(f'{display_name}', fontsize=18)
        axes[i].set_xlabel('Copy number', fontsize=14)
        axes[i].set_ylabel('Density', fontsize=14)
        axes[i].legend(fontsize=14)

        axes[i].tick_params(axis='x', labelsize=14) # X-axis ticks
        axes[i].tick_params(axis='y', labelsize=14) # Y-axis ticks

    plt.tight_layout()
    plt.savefig('gene_copy_number_variation_hap/gene_copy_distribution_hap.pdf', dpi=300)
#    plt.show()


def main():
    parser = argparse.ArgumentParser(description="Haplotype-aware gene copy-number analysis.")
    subparsers = parser.add_subparsers(dest='command', required=True)

    # count
    p_count = subparsers.add_parser('count', help="Count gene copies per .bed file.")
    p_count.add_argument('--input-dir', default='gene_map_filtered3', help="Input directory")
    p_count.add_argument('--output-dir', default='gene_map_filtered3_hap', help="Output directory")

    # family-count
    p_family = subparsers.add_parser('family-count', help="Collapse gene counts by family.")
    p_family.add_argument('--family-tsv', default='gene_map_family/gene_family.tsv', help="Family TSV file")
    p_family.add_argument('--input-dir', default='gene_map_filtered3_hap', help="Input directory")

    # combine
    p_combine = subparsers.add_parser('combine', help="Merge per-sample copy numbers and compute CV.")
    p_combine.add_argument('--input-dir', default='gene_map_filtered3_hap', help="Input directory")
    p_combine.add_argument('--output-dir', default='gene_copy_number_variation_hap', help="Output directory")

    # dist
    p_dist = subparsers.add_parser('dist', help="Plot copy-number distributions for target genes.")
    p_dist.add_argument('--file-path', default='gene_copy_number_variation_hap/combined_gene_copy_number_raw.csv', help="Combined copy-number CSV")

    args = parser.parse_args()

    if args.command == 'count':
        count_gene_copy(args.input_dir, args.output_dir)
    elif args.command == 'family-count':
        family_gene_count(args.family_tsv, args.input_dir)
    elif args.command == 'combine':
        gene_copy_number(args.input_dir, args.output_dir)
    elif args.command == 'dist':
        plot_gene_distributions(args.file_path)


if __name__ == "__main__":
    main()
