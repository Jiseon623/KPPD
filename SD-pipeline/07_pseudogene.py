import os
import re
import argparse
from collections import defaultdict

def extract_none_sequences(file_path):
    none_info = []
    with open(file_path, 'r') as f:
        lines = f.readlines()

    for i, line in enumerate(lines):
        if line.strip() == '# (none)':
            if i >= 3:
                target_line = lines[i-3].strip()
                # Extract name, removing the trailing ')'
                match = re.search(r'name\s*=\s*([^\s)]+)', target_line)
                if match:
                    name = match.group(1)
                    none_info.append(f"Gene not found for sequence: {name}")
    return none_info

def parse_gff3(file_path):
    genes = defaultdict(lambda: defaultdict(list))  # gene_id -> transcript_id -> [CDS lines]
    gene_seqids = {}  # gene_id -> seqid

    with open(file_path, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9:
                continue
            seqid, source, feature_type, start, end, score, strand, phase, attributes = fields

            # Parse attributes
            attr_dict = {}
            for attr in attributes.split(';'):
                if '=' in attr:
                    key, value = attr.split('=', 1)
                    attr_dict[key] = value

            if feature_type == 'gene':
                gene_id = attr_dict.get('ID')
                if gene_id:
                    genes[gene_id]  # initialize
                    gene_seqids[gene_id] = seqid  # store seqid

            elif feature_type == 'mRNA' or feature_type == 'transcript':
                transcript_id = attr_dict.get('ID')
                parent_gene = attr_dict.get('Parent')
                if transcript_id and parent_gene:
                    genes[parent_gene][transcript_id]  # initialize transcript dict

            elif feature_type == 'CDS':
                parent_transcript = attr_dict.get('Parent')
                if parent_transcript:
                    for gene_id, transcripts in genes.items():
                        if parent_transcript in transcripts:
                            transcripts[parent_transcript].append((int(start), int(end)))
                            break

    return genes, gene_seqids

def find_single_exon_genes(genes, gene_seqids):
    results = []
    for gene_id, transcripts in genes.items():
        seqid = gene_seqids.get(gene_id, 'unknown')  # get seqid
        if not transcripts:  # no transcript
            results.append(f"Gene {gene_id} ({seqid}): No transcripts found")
            continue

        is_single_exon = True
        for transcript_id, cds_list in transcripts.items():
            if len(cds_list) == 0:
                results.append(f"Gene {gene_id} ({seqid}), Transcript {transcript_id}: No CDS found")
                is_single_exon = False
            elif len(cds_list) > 1:
                is_single_exon = False

        if is_single_exon and any(len(cds_list) == 1 for cds_list in transcripts.values()):
            results.append(f"Gene {gene_id} ({seqid}): Single-exon gene")

    return results

def process_directory(directory_path, output_file):
    with open(output_file, 'w') as out_f:
        for filename in sorted(os.listdir(directory_path)):
            if filename.endswith('.gff'):
                file_path = os.path.join(directory_path, filename)
                out_f.write(f"--- File: {filename} ---\n")

                # Parse GFF and find single-exon genes
                try:
                    # Handle (none)
                    none_info = extract_none_sequences(file_path)

                    # Print transcripts structure
                    genes, gene_seqids = parse_gff3(file_path)
                    out_f.write("Parsed transcripts structure:\n")
                    for gene_id, transcripts in genes.items():
                        seqid = gene_seqids.get(gene_id, 'unknown')
                        out_f.write(f"Gene {gene_id} ({seqid}):\n")
                        for transcript_id, cds_list in transcripts.items():
                            out_f.write(f"  Transcript {transcript_id}: {len(cds_list)} CDS entries\n")

                    # Combine results
                    single_exon_results = find_single_exon_genes(genes, gene_seqids)
                    out_f.write("\nResults:\n")
                    # Append none_info under Results
                    for info in none_info:
                        out_f.write(f"{info}\n")
                    # Append single-exon results
                    if single_exon_results:
                        for result in single_exon_results:
                            out_f.write(f"{result}\n")
                    elif not none_info:
                        out_f.write("No single-exon genes or special cases found.\n")
                except Exception as e:
                    out_f.write(f"Error processing file: {str(e)}\n")

                out_f.write("\n")


def main():
    parser = argparse.ArgumentParser(description="Detect processed pseudogenes (single-exon genes) from AUGUSTUS GFF output.")
    parser.add_argument('--directory-path', default='gene_copy_analysis',
                        help="Directory containing GFF files")
    parser.add_argument('--output-file', default='gene_copy_analysis/processed_pseudogene_results.txt',
                        help="Output results file")
    args = parser.parse_args()

    process_directory(args.directory_path, args.output_file)
    print(f"Results saved to {args.output_file}")


if __name__ == "__main__":
    main()
