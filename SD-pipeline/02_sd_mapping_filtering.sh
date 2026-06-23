#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

## 1. Extract SD sequences and map them to the reference (minimap2)
# conda activate biser

# 1. paths and reference genome
GENOME_DIR="$GENOMES_DIR"

# input directories
INTRA_BED_DIR="SD_intra_locus_chrA_gapFilter"
INTER_BED_DIR="SD_inter_locus_chrA_gapFilter"

# create output directories
INTRA_SEQ_DIR="SD_intra_locus_chrA_gapFilter_seq"
INTER_SEQ_DIR="SD_inter_locus_chrA_gapFilter_seq"
INTRA_MAP_DIR="SD_intra_map"
INTER_MAP_DIR="SD_inter_map"

mkdir -p "$INTRA_SEQ_DIR" "$INTER_SEQ_DIR" "$INTRA_MAP_DIR" "$INTER_MAP_DIR"

# 2. integrated processing function
process_dna_mapping() {
    sample="$1"
    ref="$2"
    genome_dir="$3"

    # file paths
    # (handles the case where files have no extension)
    intra_bed="$INTRA_BED_DIR/$sample"
    inter_bed="$INTER_BED_DIR/$sample"
    sample_genome="$genome_dir/${sample}.fa"

    # output file paths
    intra_fa="$INTRA_SEQ_DIR/${sample}.fa"
    inter_fa="$INTER_SEQ_DIR/${sample}.fa"
    intra_paf="$INTRA_MAP_DIR/${sample}.paf"
    inter_paf="$INTER_MAP_DIR/${sample}.paf"

    # --- Step 1: extract DNA sequences ---
    # Intra-chromosomal
    if [ -s "$intra_bed" ]; then
#        seqkit subseq --bed "$intra_bed" "$sample_genome" -j 4 -o "$intra_fa"
        bedtools getfasta -fi "$sample_genome" -bed "$intra_bed" -nameOnly -fo "$intra_fa"
        # --- Step 2: mapping (Minimap2) ---
        minimap2 -x asm10 -c --eqx --secondary=no -I 8G -K 1G -t 4 "$ref" "$intra_fa" > "$intra_paf"
    fi

    # Inter-chromosomal
    if [ -s "$inter_bed" ]; then
#        seqkit subseq --bed "$inter_bed" "$sample_genome" -j 4 -o "$inter_fa"
        bedtools getfasta -fi "$sample_genome" -bed "$inter_bed" -nameOnly -fo "$inter_fa"
        # --- Step 2: mapping (Minimap2) ---
        minimap2 -x asm10 -c --eqx --secondary=no -I 8G -K 1G -t 4 "$ref" "$inter_fa" > "$inter_paf"
    fi

    echo "Sample ${sample}: Sequence extraction and mapping complete."
}

export -f process_dna_mapping
export INTRA_BED_DIR INTER_BED_DIR INTRA_SEQ_DIR INTER_SEQ_DIR INTRA_MAP_DIR INTER_MAP_DIR

# 3. build sample list and run in parallel
# get sample names based on the Intra directory.
samples=$(find "$INTRA_BED_DIR" -maxdepth 1 -type f | xargs -n 1 basename)

# Run GNU Parallel (process 23 samples concurrently)
echo "$samples" | parallel -j 23 process_dna_mapping {} "$REF_GENOME" "$GENOME_DIR"

echo "All analyses are complete."


## 2. Map filter step 1: coverage, identity and orthologous-projection filtering

# 1. input and output directories
INTRA_IN="SD_intra_map"
INTRA_OUT="SD_intra_map_filter1"
INTER_IN="SD_inter_map"
INTER_OUT="SD_inter_map_filter1"

# create output directories
mkdir -p "$INTRA_OUT" "$INTER_OUT"

# 2. filtering function
filter_paf() {
    input_file=$1
    output_dir=$2
    base_name=$(basename "$input_file" .paf)
    output_file="$output_dir/$base_name"

    awk -v OFS="\t" '
    {
        # column variable definitions
        q_name = $1; q_len = $2; q_start = $3; q_end = $4;
        t_name = $6; t_start = $8; t_end = $9;
        matches = $10; align_len = $11;

        # calculations
        q_aligned_len = q_end - q_start;
        coverage = q_aligned_len / q_len;
        identity = (matches / align_len) * 100;

        # --- Condition 1: coverage filtering ---
        # (tiered filter)
        if (q_aligned_len < 1000) next; # drop if < 1kb
        else if (q_aligned_len <= 10000 && coverage < 0.9) next; # 1kb~10kb, drop if < 90%
        else if (q_aligned_len > 10000 && q_aligned_len <= 50000 && coverage < 0.8) next; # 10kb~50kb, drop if < 80%
        # > 50kb always passes

#        # (NOT USED) To skip the tiered filter and apply identity >= 90, coverage >= 0.8 regardless of length, remove the if/else above and use this:
#        if (q_aligned_len < 1000 || coverage < 0.8) next;

        # --- Condition 2: identity filtering ---
        if (identity < 90) next;

        # --- Condition 3: chromosome number comparison (Orthologous Projection) ---
        # If each query name stores both the SD and its mate location, keep the alignment when the target chromosome matches either the SD's or the SD mate's chromosome.

        # extract chromosome numbers
        # extract all chr names from q_name into an array at once (using regex)
        match(q_name, /^([^:]+):.*__([^:]+):/, arr);
        q_chr1 = arr[1];
        q_chr2 = arr[2];
        t_chr = t_name;

        # first filter: check whether t_chr matches q_chr1 or q_chr2
        if (t_chr != q_chr1 && t_chr != q_chr2) {
            next;
        }

        # second filter: check whether t_chr is within chr1 ~ chr22 only
        # regex: ^chr(1-9 | 10-19 | 20-22)$
        if (t_chr !~ /^chr([1-9]|1[0-9]|2[0-2])$/) {
            next;
        }


        #(NOT USED) Below is for when q_name holds only a single SD (no SD mate info). Keep only if q_chr and t_chr are equal.
#        # extract chromosome numbers
#        q_chr = substr(q_name, 1, index(q_name, "_")-1);
#        t_chr = t_name;
#        # drop if q_chr != t_chr
#        if (q_chr != t_chr) next;




        # output format (CHM13 coordinates and original query name)
        print t_name, t_start, t_end, q_name;
    }' "$input_file" > "$output_file"
}

# export function and variables for use in parallel
export -f filter_paf

# 3. run in parallel with GNU Parallel (60 jobs concurrently)
echo "Starting Parallel Filtering..."

# process Intra
ls "$INTRA_IN"/*.paf | parallel -j 60 filter_paf {} "$INTRA_OUT"

# process Inter
ls "$INTER_IN"/*.paf | parallel -j 60 filter_paf {} "$INTER_OUT"

echo "Filtering completed. Results are in $INTRA_OUT and $INTER_OUT"


## 3. Map filter step 2: remove hard-filter regions and repeat-rich SDs

# safety guards to prevent the script from silently producing wrong results
# (detect command failures, unset variables, and pipeline failures)
set -euo pipefail

# 1. environment setup
export MAP_DIR="map_filter2"
export HARD_FILTERS="temp_hard_filters.bed"
INPUT_DIRS=("SD_intra_map_filter1" "SD_inter_map_filter1")
# input files must be 4-column. provide files in the form: chr start end name.

# create output directories (append _filter2 to the existing directory names)
for dir in "${INPUT_DIRS[@]}"; do
    mkdir -p "${dir}_filter2"
done

# 2. merge hard-filter regions (centromere, p-arm, telomere)
echo "Setting up hard filters..."
cat "$MAP_DIR/centromere_CHM13.bed" \
    "$MAP_DIR/p_arm_in_acrocentricCHR_CHM13Y.bed" \
    "$MAP_DIR/telomere_CHM13.bed" | \
    bedtools sort -i - | bedtools merge -i - > "$HARD_FILTERS"

# 3. per-file processing function
filter_sample() {
    local sample_path=$1
    local filename=$(basename "$sample_path")
    local parent_dir=$(dirname "$sample_path")
    local out_dir="${parent_dir}_filter2"

    # bedtools pipeline
    # works correctly even without a file extension, as long as the file content is BED (tab-separated).
    bedtools intersect -v -a "$sample_path" -b "$HARD_FILTERS" | \
    bedtools sort -i - | \
    bedtools coverage -a - -b "$MAP_DIR/Satellite_CHM13.bed" | \
    bedtools coverage -a - -b "$MAP_DIR/rRNA_CHM13.bed" | \
    bedtools coverage -a - -b "$MAP_DIR/repeat_CHM13.bed" | \
    awk 'BEGIN {OFS="\t"} {
        # extract ratio columns (for BED4: 8 (satellite ratio), 12 (rRNA ratio), 16 (repeat ratio))
        sat_ratio = $8;  rrna_ratio = $12; rep_ratio = $16;

        if (sat_ratio <= 0.8 && rrna_ratio <= 0.8 && rep_ratio <= 0.9) {
            print $1, $2, $3, $4, sat_ratio, rrna_ratio, rep_ratio
        }
    }' > "$out_dir/$filename"
}

export -f filter_sample

# 4. run GNU Parallel (over all files)
echo "Starting parallel processing for ALL files..."
# -maxdepth 1: target only files directly under the directory
# -type f: select 'files' only, not directories
find "${INPUT_DIRS[@]}" -maxdepth 1 -type f | \
parallel --progress --jobs 80 filter_sample {}

# clean up temporary file
rm "$HARD_FILTERS"
echo "Done! All files have been filtered and saved to their respective _filter2 directories."


## 4. Merge overlapping SD features per sample
# conda activate biser

# 1. target directories
INPUT_DIRS=(
    "SD_intra_map_filter1_filter2"
    "SD_inter_map_filter1_filter2"
)

# 2. merge function
merge_sd_features() {
    local input_file="$1"
    local output_dir="$2"
    local filename=$(basename "$input_file")

    #

    # sort then merge
    # -c 4: operate on column 4 (name)
    # -o collapse: join names of overlapping regions with commas
    sort -k1,1 -k2,2n "$input_file" | \
    bedtools merge -i - -c 4 -o collapse > "${output_dir}/${filename}"
}

export -f merge_sd_features

# 3. main loop: run in parallel for each directory
for dir in "${INPUT_DIRS[@]}"; do
    # create output directory (add _merge suffix)
    merged_dir="${dir}_merge"
    mkdir -p "$merged_dir"

    echo "Merging files in $dir..."

    # run with GNU Parallel
    # -type f: target all files in the directory
    find "$dir" -maxdepth 1 -type f | \
    parallel -j 100 --progress "merge_sd_features {} $merged_dir"

    echo "Finished $dir -> $merged_dir"
done

echo "All merge operations completed!"


## 5. Compute total SD length per sample (statistics)

echo "Calculating total lengths for merged SD files..."

# process Intra results
OUT_INTRA="SD_intra_length.txt"
> "$OUT_INTRA" # reset existing file
find "SD_intra_map_filter1_filter2_merge" -maxdepth 1 -type f | sort | while read -r file; do
    fname=$(basename "$file")
    # sum of column 3 (End) - column 2 (Start)
    total_len=$(awk '{sum += ($3 - $2)} END {print sum+0}' "$file")
    echo -e "$fname\t$total_len" >> "$OUT_INTRA"
done

# process Inter results
OUT_INTER="SD_inter_length.txt"
> "$OUT_INTER" # reset existing file
find "SD_inter_map_filter1_filter2_merge" -maxdepth 1 -type f | sort | while read -r file; do
    fname=$(basename "$file")
    total_len=$(awk '{sum += ($3 - $2)} END {print sum+0}' "$file")
    echo -e "$fname\t$total_len" >> "$OUT_INTER"
done

echo "---------------------------------------------------------"
echo "Success! Final statistics saved to:"
echo "  - $OUT_INTRA"
echo "  - $OUT_INTER"
echo "---------------------------------------------------------"


## 6. Compute per-locus SD frequency across samples (bedtools multiinter)
# conda activate biser
set -euo pipefail

mkdir -p SD_frequency

process_multiinter() {
    local in_dir="$1"
    local out_file="$2"

    mapfile -t files < <(find "$in_dir" -maxdepth 1 -type f ! -name '*.T2T' | sort)

    if [ "${#files[@]}" -eq 0 ]; then
        echo "No input files in $in_dir" >&2
        : > "$out_file"
        return
    fi

    # sample name = basename
    names=()
    for f in "${files[@]}"; do
        names+=("$(basename "$f")")
    done

    bedtools multiinter -i "${files[@]}" -names "${names[@]}" \
    | awk 'BEGIN{OFS="\t"} $4>0 {print $1,$2,$3,$4,$5}' \
    > "$out_file"
}

process_multiinter "SD_intra_map_filter1_filter2_merge" "SD_frequency/intra_coverage_with_filename.bedgraph"
process_multiinter "SD_inter_map_filter1_filter2_merge" "SD_frequency/inter_coverage_with_filename.bedgraph"
