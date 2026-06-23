#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# =============================================================================
# Extract SD coordinates per sample (chromosome level)
# =============================================================================

# 1. Target and output directories
INPUT_DIRS=("SD_intra_map_filter1_filter2" "SD_inter_map_filter1_filter2")

# 2. Extraction and cleanup function
extract_coords() {
    local input_file="$1"
    local output_dir="$2"
    local filename=$(basename "$input_file")

    # AWK logic:
    # 1. Split column 4 ($4) on "__" and keep the first part (chr1:start1-end1)
    # 2. Split that first part on ":" and "-" to extract chr1, start1, end1
    # 3. Print the extracted values tab-separated, together with the original column 4
    awk 'BEGIN {OFS="\t"} {
        split($4, a, "__");           # a[1] = "chr1:start1-end1"
        split(a[1], b, /[:-]/);        # b[1]=chr1, b[2]=start1, b[3]=end1
        if (b[1] != "" && b[2] != "" && b[3] != "") {
            print b[1], b[2], b[3], $4
        }
    }' "$input_file" | sort -k1,1 -k2,2n | uniq > "${output_dir}/${filename}"
}

export -f extract_coords

# 3. Main loop
for dir in "${INPUT_DIRS[@]}"; do
    # Build output directory name
    out_dir="${dir/_map_filter1_filter2/_final_on_each_sample_chr}"
    mkdir -p "$out_dir"

    echo "Processing: $dir -> $out_dir"

    # Process files concurrently with GNU Parallel
    find "$dir" -maxdepth 1 -type f | \
    parallel -j 80 --progress "extract_coords {} $out_dir"
done

echo "Extraction and purification completed!"


# =============================================================================
# Liftover SD coordinates from scaffold level to contig level
# =============================================================================

# 1. Target directories
INPUT_DIRS=("SD_inter_final_on_each_sample_chr" "SD_intra_final_on_each_sample_chr")
AGP_ROOT="agpFiles"
TMP_AGP_DIR="tmp_agp_files"

# 2. Create temporary directory
mkdir -p "$TMP_AGP_DIR"

for DIR in "${INPUT_DIRS[@]}"; do
    # Output directory: strip trailing 'chr' and append 'ctg'
    OUT_DIR="${DIR%chr}ctg"
    mkdir -p "$OUT_DIR"

    echo "--------------------------------------------------"
    echo ">>> Processing directory: $DIR"
    echo "--------------------------------------------------"

    # 3. Iterate over BED files
    for BED_PATH in "$DIR"/*; do
        # Skip if the file does not exist
        [ -e "$BED_PATH" ] || continue

        BED_FILE=$(basename "$BED_PATH")

        # Skip files starting with CHM13
        if [[ "$BED_FILE" == CHM13* ]]; then
            echo "[-] Skipping $BED_FILE (CHM13 origin)"
            continue
        fi

        # 4. Extract sample name
        SAMPLE_NAME="$BED_FILE"

        AGP_FILE="$AGP_ROOT/$SAMPLE_NAME.agp"
        MODIFIED_AGP="$TMP_AGP_DIR/$SAMPLE_NAME.agp"

        # Check whether the AGP file exists
        if [ ! -f "$AGP_FILE" ]; then
            echo "[!] Warning: AGP not found for $SAMPLE_NAME ($AGP_FILE)"
            continue
        fi

        # 5. Pre-process the AGP file (remove the _RagTag pattern)
        if [ ! -f "$MODIFIED_AGP" ]; then
            sed 's/_RagTag//g' "$AGP_FILE" > "$MODIFIED_AGP"
        fi

        # 6. Run the scaffold-to-contig liftover
        echo "[+] Lifting over: $SAMPLE_NAME"
        python3 "$SCRIPT_DIR/04_scaffold_to_contig.py" "$MODIFIED_AGP" "$BED_PATH" > "$OUT_DIR/$BED_FILE"
    done
done

# 7. Clean up temporary directory
rm -rf "$TMP_AGP_DIR"
echo "--------------------------------------------------"
echo ">>> All tasks completed successfully!"
