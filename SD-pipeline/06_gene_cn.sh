#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# =============================================================================
# Filter gene-mapping PAF files and convert to BED (per sample/haplotype)
# =============================================================================

# Input and output directories
input_dir="gene_map_filtered2"  # input directory
output_dir="gene_map_filtered3"  # output directory
tmp_dir="tmp_repeat"  # temporary directory
gap_dir="$GAP_DIR"

# Create output and temporary directories if missing
mkdir -p "$output_dir"
mkdir -p "$tmp_dir"

# Process every .paf file in the input directory
for file in "$input_dir"/*.paf; do
    # Make sure the file actually exists
    if [[ ! -f "$file" ]]; then
        echo "No .paf files found in $input_dir"
        exit 1
    fi

    # Extract filename and base name
    filename=$(basename "$file")
    sample_name="${filename%.paf}"  # strip .paf extension
    prefix="${sample_name:0:1}"  # first character of the file name
    output_file="$output_dir/${sample_name}.bed"

    # 1. Keep only rows where column 13 (repetitive seq percent) < 98 & convert to BED (col 4 = gene name, col 5 = strand direction (+/-))
    awk -F'\t' '$13 < 98 {OFS="\t"; print $6,$8,$9,$1,$5}' "$file"  > "${tmp_dir}/repeat_${sample_name}.bed"

    # Filter out regions within 10kb of a gap.
    bedtools subtract -A -a "${tmp_dir}/repeat_${sample_name}.bed" -b "${gap_dir}/${sample_name}_gap_10kb.bed" > "$tmp_dir/temp_${filename}"

    # 2. Depending on the file name, put hap1 or hap2 into column 5 and move the original column 5 (direction) to column 6.
    if [[ "$filename" == *hap1* && "$prefix" != "C" ]]; then
        # hap1 case: insert hap1 into column 5
        awk -F'\t' '{
            printf "%s\t%s\t%s\t%s\thap1\t%s\n", $1, $2, $3, $4, $5
        }' "$tmp_dir/temp_${filename}" > "$output_file"

    elif [[ "$filename" == *hap2* && "$prefix" != "C" ]]; then
        # hap2 case: insert hap2 into column 5
        awk -F'\t' '{
            printf "%s\t%s\t%s\t%s\thap2\t%s\n", $1, $2, $3, $4, $5
        }' "$tmp_dir/temp_${filename}" > "$output_file"

    else
        # Files starting with C, or without hap1/hap2: put "." in column 5 and move the strand direction to column 6.
        awk -F'\t' '{OFS="\t"; print $1,$2,$3,$4,".",$5}' "$tmp_dir/temp_${filename}" > "$output_file"
    fi
done

echo "Processing complete. Results saved in $output_dir"


# =============================================================================
# Build gene overlap table (self-intersection) for grouping
# =============================================================================

# User-defined variables
INPUT_BED="gene_map_filtered3/CHM13Y.bed"
OUT_DIR="gene_map_family"
FINAL_TSV="$OUT_DIR/gene_map_overlaps.tsv"

# Create output directory
mkdir -p "$OUT_DIR"

echo "Step 1: Preprocessing data and running bedtools intersect..."

# 1. Drop columns 5,6 and sort (for bedtools)
# 2. Run bedtools intersect -wo (includes self-intersection)
# 3. Filter and compute ratios with awk
cut -f1-4 "$INPUT_BED" | bedtools sort -i - > "$OUT_DIR/temp_sorted.bed"

bedtools intersect -a "$OUT_DIR/temp_sorted.bed" -b "$OUT_DIR/temp_sorted.bed" -wo | \
awk -v OFS="\t" '
BEGIN {
    # Result file header (optional)
    # print "chrom1", "start1", "end1", "name1", "chrom2", "start2", "end2", "name2", "overlap_len", "max_mate_ratio", "overlap_ratio"
}
{
    # $4: name1, $8: name2, $9: overlap_len

    # [extra code] If column 2 (start1) > column 6 (start2), swap columns 1-4 with 5-8
    if ($6 < $2) {
        t1=$1; $1=$5; $5=t1; # chromosome swap
        t2=$2; $2=$6; $6=t2; # start swap
        t3=$3; $3=$7; $7=t3; # end swap
        t4=$4; $4=$8; $8=t4; # name swap
    }

    # [filter] Exclude self-overlap (when coordinates and names are all identical)
    if ($2 == $6 && $3 == $7 && $4 == $8) next;

    # [condition 1] Keep only rows where the first two characters of columns 4 and 8 (gene names) match
    char1 = substr($4, 1, 2);
    char2 = substr($8, 1, 2);
    if (char1 != char2) next;

# Not used.
#    # [condition 2] Remove the part after :: in columns 4 and 8 (data processing)
#    split($4, a, "::"); name1 = a[1];
#    split($8, b, "::"); name2 = b[1];

    # Remove if gene names are identical.
    if ($4 == $8) next;

    # Length computation
    l1 = $3 - $2;
    l2 = $7 - $6;
    ov = $9;
    union = l1 + l2 - ov;
    min_l = (l1 < l2) ? l1 : l2;
    max_l = (l1 > l2) ? l1 : l2;

    # [conditions 3 & 4] Ratio computation
    r1 = l1 / union;
    r2 = l2 / union;
    max_mate_ratio = (r1 > r2) ? r1 : r2;
    overlap_ratio = ov / union;

# Initially run without this filter and inspect these values in the survivors. This is not used; the filter below is sufficient.
## [condition 5] Ratio filtering (keep only when max_mate_ratio >= 0.8 and overlap_ratio >= 0.5)
#    if (max_mate_ratio < 0.8 || overlap_ratio < 0.5) next;

    # New proposed filter criteria (Overlap Coefficient & Max ratio)
    ov_min = ov / min_l;
    ov_max = ov / max_l;
    if (ov_min < 0.8 || ov_max < 0.6) next;

    # Output result
    print $1, $2, $3, $4, $5, $6, $7, $8, ov, max_mate_ratio, overlap_ratio, ov_min, ov_max
#    print $1, $2, $3, $4, $5, $6, $7, $8, ov, max_mate_ratio, overlap_ratio
#    print $1, $2, $3, name1, $5, $6, $7, name2, ov, max_mate_ratio, overlap_ratio
}' | sort -u > "$FINAL_TSV"

echo "Step 2: Bash processing complete. Result file: $FINAL_TSV"

# Remove temporary file
rm "$OUT_DIR/temp_sorted.bed"


# =============================================================================
# Group genes from the overlap table
# =============================================================================

awk -F'\t' '{print $4"\t"$8}' gene_map_family/gene_map_overlaps.tsv \
| sort -u \
| python3 "$SCRIPT_DIR/06_gene_cn.py" family \
> gene_map_family/gene_family.tsv


# =============================================================================
# Merge hap1/hap2 BED files into diploid per-sample BED
# =============================================================================

# 1. Directory and variable setup
SRC_DIR="gene_map_filtered3"
DST_DIR="gene_map_filtered3_dip"

# Create output directory
mkdir -p "$DST_DIR"

echo "Starting work..."

# 1. CHM13 file
cp "$SRC_DIR/CHM13Y.bed" "$DST_DIR/CHM13Y.bed"

# 2. Merge hap1/hap2 for samples starting with H, N, K
# Find the [HNK]*.hap1.bed pattern and extract the sample-name list.
# e.g. HG002.hap1.bed -> HG002
samples=$(find "$SRC_DIR" -maxdepth 1 -name "[HNK]*.hap1.bed" | sed "s|.*/||;s|\.hap1\.bed||" | sort -u)

# Array to track merged files
processed_files=()

for sample in $samples; do
    hap1="$SRC_DIR/$sample.hap1.bed"
    hap2="$SRC_DIR/$sample.hap2.bed"

    if [[ -f "$hap1" && -f "$hap2" ]]; then
        echo ">> Merging: $sample (hap1 + hap2)"
        # Concatenate the two files and sort by chromosome (col 1) then start (col 2)
        cat "$hap1" "$hap2" | sort -k1,1 -k2,2n > "$DST_DIR/$sample.bed"
    fi
done

echo "All tasks completed!"
echo "Output directory: $DST_DIR"


# =============================================================================
# Per-sample gene copy-number counting and combined CV table
# =============================================================================
# Run the Python copy-number subcommands in sequence:
#   1) count          : count gene copies per sample (.bed -> .csv)
#   2) family-count  : collapse gene families (.csv -> .family.csv)
#   3) combine        : merge all samples, compute CV (combined_gene_copy_number_raw.csv)

python3 "$SCRIPT_DIR/06_gene_cn.py" count
python3 "$SCRIPT_DIR/06_gene_cn.py" family-count
python3 "$SCRIPT_DIR/06_gene_cn.py" combine


# =============================================================================
# Filter out genes with frequent zero copy number
# =============================================================================

# Remove genes whose copy number is 0 in more than 15 samples (31 genes).
awk -F',' '{count=0; for(i=3;i<=NF;i++) if($i==0) count++; if(count<=15) print $0}' gene_copy_number_variation/combined_gene_copy_number_raw.csv > gene_copy_number_variation/combined_gene_copy_number_filtered.csv


# =============================================================================
# Downstream plots (run after filtering)
# =============================================================================
# zero-histo      : histogram of per-gene zero-copy sample counts (31_gene_CN_zero.py)
# cv-histo        : histogram of CV across genes (33_gene_CN_cv_histo.py)
# cv-group        : assign Zero/Low/High CV groups (34_gene_CN_cv_group.py)
# kpp-hprc-histo  : KPP vs HPRC copy-number difference histogram (36_KPP_vs_HPRC_gene_CN_full_axis.py)
#
#   python3 "$SCRIPT_DIR/06_gene_cn.py" zero-histo
#   python3 "$SCRIPT_DIR/06_gene_cn.py" cv-histo
#   python3 "$SCRIPT_DIR/06_gene_cn.py" cv-group
#   python3 "$SCRIPT_DIR/06_gene_cn.py" kpp-hprc-histo
#
# The karyoplot (06_gene_cn_karyoplot.R) is run separately under R after cv-group.
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               