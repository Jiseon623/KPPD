import argparse

import gffutils
import os

import pandas as pd
import matplotlib.pyplot as plt


def filter_genes(gff_file, output_gff_file, output_bed_file, db_file):
    # --- 1. Create database from GFF3 file ---
    # Configured to overwrite if the file already exists.
    #if os.path.exists(db_file):
    #    os.remove(db_file)

    # gffutils automatically recognizes and handles .gz files.
    #print(f"Creating a database from '{gff_file}'...")
    #db = gffutils.create_db(gff_file, db_file, force=True, keep_order=True,
    #                        merge_strategy='create_unique', sort_attribute_values=True)
    #print("Database creation complete.")

    # Load the pre-built database file and assign it to the 'db' variable
    db = gffutils.FeatureDB(db_file)

    # --- 2. Collect gene IDs to filter ---
    genes_to_keep = set()

    print("Starting filtering...")
    # Iterate over all 'gene' features in the database.
    for gene in db.features_of_type('gene', order_by='start'):

        # Condition 1: check whether gene_biotype is 'protein_coding'
        biotype = gene.attributes.get('gene_biotype', [None])[0]
        if biotype != 'protein_coding':
            continue

        transcripts = list(db.children(gene, featuretype='transcript'))
        if not transcripts:
            continue

        # Condition 3: check whether all transcripts are single exon
        is_multi_exon_gene = False
        for transcript in transcripts:
            if len(list(db.children(transcript, featuretype='exon'))) > 1:
                is_multi_exon_gene = True
                break
        if not is_multi_exon_gene:
            continue

        # Condition 2: check whether the maximum CDS length across transcripts is under 200bp
        max_cds_length_for_gene = 0
        for transcript in transcripts:
            total_cds_length = sum(len(cds) for cds in db.children(transcript, featuretype='CDS'))
            if total_cds_length > max_cds_length_for_gene:
                max_cds_length_for_gene = total_cds_length
        if max_cds_length_for_gene < 200:
            continue

        genes_to_keep.add(gene.id)

    print(f"A total of {len(genes_to_keep)} genes passed the filtering conditions.")

    # --- 3. Write a new GFF3 file with the filtered results ---
    print(f"Saving filtered gene information to '{output_gff_file}'...")

    with open(output_gff_file, 'w') as outfile:
        for gene_id in sorted(list(genes_to_keep)):
            gene = db[gene_id]
            outfile.write(str(gene) + '\n')
            for child in db.children(gene, order_by='start'):
                outfile.write(str(child) + '\n')

    # --- 4. Create a BED file from the filtered genes (newly added) ---
    print(f"Creating '{output_bed_file}' from the filtered genes...")

    with open(output_bed_file, 'w') as bed_outfile:
        # Sort gene IDs for consistent output order
        for gene_id in sorted(list(genes_to_keep)):
            gene = db[gene_id]

            # Convert GFF (1-based) to BED (0-based) coordinates
            chrom = gene.chrom
            start = gene.start - 1
            end = gene.end

            # Get the gene_name for the 4th column.
            # If the 'gene_name' attribute is missing, use 'gene_id' instead.
            gene_name = gene.attributes.get('gene_name', [gene.id])[0]

            # Write one line in BED format (chrom, start, end, name).
            bed_line = f"{chrom}\t{start}\t{end}\t{gene_name}\n"
            bed_outfile.write(bed_line)

    print("All tasks complete.")


def repeat_histo(paf_file, output_pdf):
    # Load example data (replace with your data)
    df = pd.read_csv(paf_file, sep="\t")  # example of loading a data file
    # or df = your_dataframe  # if you already have a DataFrame

    # Select the 13th column (index 12)
    column_data = df.iloc[:, 12]
    #column_data = df.iloc[:, 0]

    # Plot histogram
    plt.figure(figsize=(10, 6))  # set figure size
    plt.hist(column_data, bins=100, edgecolor='black', color='#808080')  # bins is number of bins, adjustable
    #plt.title('Histogram of Column ')  # title
    plt.xlabel('Proportion of repetitive sequences (%)', fontsize=14)  # x-axis label
    plt.ylabel('Alignment count', fontsize=14)  # y-axis label
    plt.xticks(fontsize=12)
    plt.yticks(fontsize=12)
    #plt.grid(True, alpha=0.3)  # add grid (optional)
    #plt.show()
    plt.savefig(output_pdf, bbox_inches='tight')


def main():
    parser = argparse.ArgumentParser(description="Gene filtering and repeat-percentage histogram.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # --- filter subcommand ---
    p_filter = subparsers.add_parser("filter", help="Build gene DB lookup and filter genes (gene_filter1).")
    p_filter.add_argument("--gff-file", default="tmp_IDfixed_genes.gff",
                          help="Input GFF3 file path (.gz supported).")
    p_filter.add_argument("--output-gff-file", default="tmp_1st_filtered_genes.gff3",
                          help="Output filtered GFF3 file path.")
    p_filter.add_argument("--output-bed-file", default="tmp_1st_filtered_genes.bed",
                          help="Output filtered BED file path.")
    p_filter.add_argument("--db-file", default="gff.db",
                          help="gffutils database file path.")

    # --- repeat-histo subcommand ---
    p_histo = subparsers.add_parser("repeat-histo", help="Plot histogram of repetitive-sequence proportion.")
    p_histo.add_argument("--paf-file", default="gene_map_filtered2/CHM13Y.paf",
                         help="Input PAF file path.")
    p_histo.add_argument("--output-pdf", default="CHM13_repeat_percent.pdf",
                         help="Output PDF file path.")

    args = parser.parse_args()

    if args.command == "filter":
        filter_genes(args.gff_file, args.output_gff_file, args.output_bed_file, args.db_file)
    elif args.command == "repeat-histo":
        repeat_histo(args.paf_file, args.output_pdf)


if __name__ == "__main__":
    main()
