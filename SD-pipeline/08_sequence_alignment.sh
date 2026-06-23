#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# =============================================================================
# Collect protein sequences per gene
# =============================================================================

gene_copy="gene_copy_number_variation/gene_copy_high.txt"
dir="gene_copy_analysis"

rm tmp*.faa

# Collect protein sequences per gene into a single file.
# Extract sample protein sequences and append CHM13/hap1/hap2/ctr to the AUGUSTUS gene name.

cat "$gene_copy"| while read -r gene sample; do
    echo "$sample"

    if [[ "$sample" == KPP* ]]; then
    bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap1""\n"$seq}' "$dir"/"${gene%%::*}"."$sample".hap1.1kb.faa > tmp2.faa
    bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap2""\n"$seq}' "$dir"/"${gene%%::*}"."$sample".hap2.1kb.faa > tmp3.faa
    elif [[ "$sample" == HG* ]]; then
    bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap1""\n"$seq}' "$dir"/"${gene%%::*}"."$sample".hap1.1kb.faa > tmp4.faa
    bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap2""\n"$seq}' "$dir"/"${gene%%::*}"."$sample".hap2.1kb.faa > tmp5.faa
    fi

    bioawk -c fastx '{print ">"$name"_CHM13""\n"$seq}' "$dir"/"${gene%%::*}".CHM13.1kb.faa > tmp1.faa

    bioawk -c fastx '{print ">"$name"_ctr""\n"$seq}' "$dir"/"${gene%%::*}".ctr.1kb.faa > tmp6.faa

    # Collect into one file.
    cat tmp1.faa tmp2.faa tmp3.faa tmp4.faa tmp5.faa tmp6.faa > "$dir"/"${gene%%::*}".faa
done


# =============================================================================
# Align protein sequences (MUSCLE)
# =============================================================================

gene_copy="gene_copy_number_variation/gene_copy_high.txt"
dir="gene_copy_analysis"

cat "$gene_copy" | while read -r gene sample; do
    if [[ "$sample" == KPP* ]]; then
    # muscle -> jalview to check frameshifts and indels
    # Generate a diversified ensemble of replicates
    muscle -align "$dir"/"${gene%%::*}".faa -diversified -output "$dir"/"${gene%%::*}".diversified_ensemble.efa
    # Extract the best alignment (highest confidence)
    muscle -maxcc "$dir"/"${gene%%::*}".diversified_ensemble.efa -output "$dir"/"${gene%%::*}".best_alignment.afa
    # Compute confidence and generate a Jalview feature file
    muscle -letterconf "$dir"/"${gene%%::*}".diversified_ensemble.efa -ref "$dir"/"${gene%%::*}".best_alignment.afa -jalview "$dir"/"${gene%%::*}".alignment.features
    # Visualize with Jalview
#    jalview "$dir"/"${gene%%::*}".best_alignment.afa "$dir"/"${gene%%::*}".alignment.features
    fi
done


# =============================================================================
# Get genic DNA sequences
# =============================================================================

gene_copy="gene_copy_number_variation/gene_copy_high.txt"
dir="gene_copy_analysis"

cat "$gene_copy" | while read -r gene sample; do
    if [[ "$sample" == KPP* ]]; then

        # Initialize output file
        : > "$dir"/"${gene%%::*}".DNA.fa

        # Correct strand orientation of the 1kb flanking sequence for CHM13.
        # Extract chrom (col1) and strand (col6) from the BED file
        awk '{OFS="\t"; print $1, $6}' "$dir"/"${gene%%::*}".CHM13.1kb.CDS.bed | while read -r seq_id strand; do
            if [ "$strand" = "-" ]; then
                # Call reverse complement
                seqtk subseq "$dir"/"${gene%%::*}".CHM13.1kb.fa <(echo "$seq_id") | seqtk seq -r | bioawk -c fastx '{print ">"$name"_CHM13""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
                echo "Reverse complementing $seq_id"
            else
                # Output as is
                seqtk subseq "$dir"/"${gene%%::*}".CHM13.1kb.fa <(echo "$seq_id") | bioawk -c fastx '{print ">"$name"_CHM13""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
            fi
        done

        # Correct strand orientation of the 1kb flanking sequence for ctr.
        # Extract chrom (col1) and strand (col6) from the BED file
        awk '{OFS="\t"; print $1, $6}' "$dir"/"${gene%%::*}".ctr.1kb.CDS.bed | while read -r seq_id strand; do
            if [ "$strand" = "-" ]; then
                # Call reverse complement
                seqtk subseq "$dir"/"${gene%%::*}".ctr.1kb.fa <(echo "$seq_id") | seqtk seq -r | bioawk -c fastx '{print ">"$name"_ctr""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
                echo "Reverse complementing $seq_id"
            else
                # Output as is
                seqtk subseq "$dir"/"${gene%%::*}".ctr.1kb.fa <(echo "$seq_id") | bioawk -c fastx '{print ">"$name"_ctr""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
            fi
        done
    fi
done


cat "$gene_copy" | while read -r gene sample; do
        # Correct strand orientation of the 1kb flanking sequence for sample.hap1.
        # Extract chrom (col1) and strand (col6) from the BED file
        awk '{OFS="\t"; print $1, $6}' "$dir"/"${gene%%::*}"."$sample".hap1.1kb.CDS.bed | while read -r seq_id strand; do
            if [ "$strand" = "-" ]; then
                # Call reverse complement
                seqtk subseq "$dir"/"${gene%%::*}"."$sample".hap1.1kb.fa <(echo "$seq_id") | seqtk seq -r | bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap1""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
                echo "Reverse complementing $seq_id"
            else
                # Output as is
                seqtk subseq "$dir"/"${gene%%::*}"."$sample".hap1.1kb.fa <(echo "$seq_id") | bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap1""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
            fi
        done

        # Correct strand orientation of the 1kb flanking sequence for sample.hap2.
        # Extract chrom (col1) and strand (col6) from the BED file
        awk '{OFS="\t"; print $1, $6}' "$dir"/"${gene%%::*}"."$sample".hap2.1kb.CDS.bed | while read -r seq_id strand; do
            if [ "$strand" = "-" ]; then
                # Call reverse complement
                seqtk subseq "$dir"/"${gene%%::*}"."$sample".hap2.1kb.fa <(echo "$seq_id") | seqtk seq -r | bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap2""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
                echo "Reverse complementing $seq_id"
            else
                # Output as is
                seqtk subseq "$dir"/"${gene%%::*}"."$sample".hap2.1kb.fa <(echo "$seq_id") | bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap2""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
            fi
        done
done


echo "done1"

# Extract from CDS start (col7) to end (col8) considering strand; append CHM13/hap1/hap2 to the name.
cat "$gene_copy" | while read -r gene sample; do
    if [[ "$sample" == KPP* ]]; then
        awk '{OFS="\t"; $2 = $7; $3 = $8; print }' "$dir"/"${gene%%::*}".CHM13.1kb.CDS.bed | bedtools getfasta -fi "$dir"/"${gene%%::*}".CHM13.1kb.fa -bed - -s -name | bioawk -c fastx '{print ">"$name"_CHM13_CDS""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
        awk '{OFS="\t"; $2 = $7; $3 = $8; print }' "$dir"/"${gene%%::*}".ctr.1kb.CDS.bed | bedtools getfasta -fi "$dir"/"${gene%%::*}".ctr.1kb.fa -bed - -s -name | bioawk -c fastx '{print ">"$name"_ctr_CDS""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
    fi
done

echo "done2"

cat "$gene_copy" | while read -r gene sample; do
        awk '{OFS="\t"; $2 = $7; $3 = $8; print }' "$dir"/"${gene%%::*}"."$sample".hap1.1kb.CDS.bed | bedtools getfasta -fi "$dir"/"${gene%%::*}"."$sample".hap1.1kb.fa -bed - -s -name |\
             bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap1_CDS""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
        awk '{OFS="\t"; $2 = $7; $3 = $8; print }' "$dir"/"${gene%%::*}"."$sample".hap2.1kb.CDS.bed | bedtools getfasta -fi "$dir"/"${gene%%::*}"."$sample".hap2.1kb.fa -bed - -s -name |\
             bioawk -c fastx -v sample="$sample" '{print ">"$name"_"sample"_hap2_CDS""\n"$seq}' >> "$dir"/"${gene%%::*}".DNA.fa
done
echo "done3"


# =============================================================================
# Align genic DNA sequences (Clustal Omega)
# =============================================================================

gene_copy="gene_copy_number_variation/gene_copy_high.txt"
dir="gene_copy_analysis"

# clustalo -> jalview to check genic DNA alignment
cat "$gene_copy" | while read -r gene sample; do
    if [[ "$sample" == KPP* ]]; then
    # CDS sequences have low similarity, so iterations are added.
    clustalo -i "$dir"/"${gene%%::*}".DNA.fa -o "$dir"/"${gene%%::*}".DNA.aln --outfmt=clustal  --threads=40 --seqtype=DNA --output-order=input-order --max-hmm-iterations=2 --max-guidetree-iterations=2 -v
    # Visualize with Jalview.
    fi
done
