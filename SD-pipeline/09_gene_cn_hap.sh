#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# =============================================================================
# PAF filter 3 (haplotype-aware)
# =============================================================================

# Input and output directory settings
input_dir="gene_map_filtered2"  # input directory path
output_dir="gene_map_filtered3_hap"  # output directory path
tmp_dir="tmp_repeat"  # temporary directory path
gap_dir="$GAP_DIR"

# Create output and temporary directories if they do not exist
mkdir -p "$output_dir"
mkdir -p "$tmp_dir"

# Process all .paf files in the input directory
for file in "$input_dir"/*.paf; do
    # Check the file actually exists
    if [[ ! -f "$file" ]]; then
        echo "No .paf files found in $input_dir"
        exit 1
    fi

    # Extract file name and base name
    filename=$(basename "$file")
    sample_name="${filename%.paf}"  # remove .paf extension
    prefix="${sample_name:0:1}"  # first character of the file name
    output_file="$output_dir/${sample_name}.bed"

    # 1. Keep only lines where column 13 (repetitive seq percent) < 98 & convert to bed (col4 = gene name, col5 = strand direction (+/-))
    awk -F'\t' '$13 < 98 {OFS="\t"; print $6,$8,$9,$1,$5}' "$file"  > "${tmp_dir}/repeat_${sample_name}.bed"

    # Filter out regions within 10kb of a gap.
    bedtools subtract -A -a "${tmp_dir}/repeat_${sample_name}.bed" -b "${gap_dir}/${sample_name}_gap_10kb.bed" > "$tmp_dir/temp_${filename}"

    # 2. Depending on the file name, put hap1 or hap2 in col5 and move the original col5 direction to col6.
    if [[ "$filename" == *hap1* && "$prefix" != "C" ]]; then
        # hap1 present: insert hap1 in col5
        awk -F'\t' '{
            printf "%s\t%s\t%s\t%s\thap1\t%s\n", $1, $2, $3, $4, $5
        }' "$tmp_dir/temp_${filename}" > "$output_file"

    elif [[ "$filename" == *hap2* && "$prefix" != "C" ]]; then
        # hap2 present: insert hap2 in col5
        awk -F'\t' '{
            printf "%s\t%s\t%s\t%s\thap2\t%s\n", $1, $2, $3, $4, $5
        }' "$tmp_dir/temp_${filename}" > "$output_file"

    else
        # Files starting with C or without hap1/hap2: add "." in col5 and move strand direction to col6.
        awk -F'\t' '{OFS="\t"; print $1,$2,$3,$4,".",$5}' "$tmp_dir/temp_${filename}" > "$output_file"
    fi
done

echo "Processing complete. Results saved in $output_dir"
