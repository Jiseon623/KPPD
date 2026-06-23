#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# NOTE: the current PAF files were mapped without regard to gene strand, so
# AUGUSTUS is run with strand=both and the unwanted predictions are removed afterwards.

# =============================================================================
# ORF analysis (AUGUSTUS) for high-copy genes
# =============================================================================

gene_copy="gene_copy_number_variation/gene_copy_high.txt"
in_dir="gene_map_filtered3"
out_dir="gene_copy_analysis"
genomes_dir="$GENOMES_DIR"

mkdir -p "$out_dir"

# Analysis within high-copy KPP and HPRC samples.
cat "$gene_copy" | while read -r gene sample; do
    # Get the mapped position of the gene and add 1kb flanking on each side.
    grep "$gene" "$in_dir"/"$sample".bed | awk '$5=="hap1"' | sort -k1,1 -k2,2n | bedtools slop -b 1000 -i - -g "$genomes_dir"/"$sample".hap1.fa.fai | sort -k1,1 -k2,2n > "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.bed
    grep "$gene" "$in_dir"/"$sample".bed | awk '$5=="hap2"' | sort -k1,1 -k2,2n | bedtools slop -b 1000 -i - -g "$genomes_dir"/"$sample".hap2.fa.fai | sort -k1,1 -k2,2n > "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.bed

    # Extract sequence forward or reverse according to strand (-s).
    bedtools getfasta -fi "$genomes_dir"/"$sample".hap1.fa -bed "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.bed -fo "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.fa -s
    bedtools getfasta -fi "$genomes_dir"/"$sample".hap2.fa -bed "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.bed -fo "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.fa -s

    # ORF analysis with AUGUSTUS.
    augustus --species="$AUGUSTUS_SPECIES" --strand=both --gff3=on "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.fa > "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.gff
    augustus --species="$AUGUSTUS_SPECIES" --strand=both --gff3=on "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.fa > "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.gff

    # Use the ORF gff to extract spliced CDS and protein sequences.
    "$GFFREAD" -x "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.CDS.fa -y "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.faa -g "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.fa "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.gff
    "$GFFREAD" -x "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.CDS.fa -y "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.faa -g "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.fa "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.gff

    # Use the ORF gff to generate spliced CDS bed files.
    agat_convert_sp_gff2bed.pl --gff "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.gff -o "$out_dir"/"${gene%%::*}"."$sample".hap1.1kb.CDS.bed
    agat_convert_sp_gff2bed.pl --gff "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.gff -o "$out_dir"/"${gene%%::*}"."$sample".hap2.1kb.CDS.bed

done


# Analysis within the control (CHM13) used in the figures.
cat "$gene_copy" | while read -r gene sample; do
    if [[ "$sample" == KPP* ]]; then

    grep "$gene" "$in_dir"/CHM13Y.bed | sort -k1,1 -k2,2n | bedtools slop -b 1000 -i - -g "$genomes_dir"/CHM13Y.fa.fai | sort -k1,1 -k2,2n > "$out_dir"/"${gene%%::*}".ctr.1kb.bed

    bedtools getfasta -fi "$genomes_dir"/CHM13Y.fa -bed "$out_dir"/"${gene%%::*}".ctr.1kb.bed -fo "$out_dir"/"${gene%%::*}".ctr.1kb.fa -s

    augustus --species="$AUGUSTUS_SPECIES" --strand=both --gff3=on "$out_dir"/"${gene%%::*}".ctr.1kb.fa > "$out_dir"/"${gene%%::*}".ctr.1kb.gff

    "$GFFREAD" -x "$out_dir"/"${gene%%::*}".ctr.1kb.CDS.fa -y "$out_dir"/"${gene%%::*}".ctr.1kb.faa -g "$out_dir"/"${gene%%::*}".ctr.1kb.fa "$out_dir"/"${gene%%::*}".ctr.1kb.gff

    agat_convert_sp_gff2bed.pl --gff "$out_dir"/"${gene%%::*}".ctr.1kb.gff -o "$out_dir"/"${gene%%::*}".ctr.1kb.CDS.bed
    fi
done


# Use AUGUSTUS to generate a gff per gene and extract protein sequences for CHM13.
cat "$gene_copy" | while read -r gene sample; do
    if [[ "$sample" == KPP* ]]; then

    awk -v gene="${gene%%::*}" '$4==gene' "$GENE_STRAND_BED" | sort -k1,1 -k2,2n | bedtools slop -b 1000 -i - -g "$genomes_dir"/CHM13Y.fa.fai > "$out_dir"/"${gene%%::*}".CHM13.1kb.bed
    bedtools getfasta -fi "$genomes_dir"/CHM13Y.fa -bed "$out_dir"/"${gene%%::*}".CHM13.1kb.bed -fo "$out_dir"/"${gene%%::*}".CHM13.1kb.fa -s
    # DNA sequence already extracted considering strand, so use --strand=forward.
    augustus --species="$AUGUSTUS_SPECIES" --strand=forward --gff3=on "$out_dir"/"${gene%%::*}".CHM13.1kb.fa > "$out_dir"/"${gene%%::*}".CHM13.1kb.gff
    "$GFFREAD" -x "$out_dir"/"${gene%%::*}".CHM13.1kb.CDS.fa -y "$out_dir"/"${gene%%::*}".CHM13.1kb.faa -g "$out_dir"/"${gene%%::*}".CHM13.1kb.fa "$out_dir"/"${gene%%::*}".CHM13.1kb.gff
    agat_convert_sp_gff2bed.pl --gff "$out_dir"/"${gene%%::*}".CHM13.1kb.gff -o "$out_dir"/"${gene%%::*}".CHM13.1kb.CDS.bed
    fi
done


# =============================================================================
# Gene coding capacity (CPC2)
# =============================================================================

gene_copy="gene_copy_number_variation/gene_copy_high.txt"
dir="gene_copy_analysis"


cat "$gene_copy" | while read -r gene sample; do
    # Coding possibility from spliced CDS fasta using CPC2.
    "$CPC2" -i "$dir"/"${gene%%::*}"."$sample".hap1.1kb.CDS.fa -o "$dir"/"${gene%%::*}"."$sample".hap1.1kb.CDprob
    "$CPC2" -i "$dir"/"${gene%%::*}"."$sample".hap2.1kb.CDS.fa -o "$dir"/"${gene%%::*}"."$sample".hap2.1kb.CDprob
    "$CPC2" -i "$dir"/"${gene%%::*}".CHM13.1kb.CDS.fa -o "$dir"/"${gene%%::*}".CHM13.1kb.CDprob
    "$CPC2" -i "$dir"/"${gene%%::*}".ctr.1kb.CDS.fa -o "$dir"/"${gene%%::*}".ctr.1kb.CDprob
done
