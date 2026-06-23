#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# =============================================================================
# Extract gene sequences
# =============================================================================

# Extract gene sequences with names added
bedtools getfasta -fi "$REF_GENOME" -bed "$GENE_BED" -fo "$GENE_FA" -name


# =============================================================================
# Map genes against each genome
# =============================================================================

# Create output directory (skip if it already exists)
mkdir -p gene_map

# Iterate over all .fa files in the genomes directory
for genome_file in "$GENOMES_DIR"/*.fa; do
    # Strip path and extension (.fa) to get the base name
    base_name=$(basename "$genome_file" .fa)

    echo "Processing ${genome_file}..."

    # Run minimap2
    minimap2 -cx map-ont -f 5000 -k15 -w10 -p 0.05 -N 200 -m200 -s200 -z10000 --secondary=yes --eqx -t 140 "$genome_file" "$GENE_FA" > "gene_map/${base_name}.paf"

    echo "Finished processing. Output saved to map/${base_name}.paf"
    echo "---------------------------------"
done

# Faster version using parallel.
# Get the list of all .fa files in the genomes directory
#find "$GENOMES_DIR" -type f -name "*.fa" | parallel -j "$JOBS" '
#    # Strip path and extension (.fa) to get the base name
#    base_name=$(basename {} .fa)
#    echo "Processing {}..."
#    # Run minimap2
#    minimap2 -cx map-ont -f 5000 -k15 -w10 -p 0.05 -N 200 -m200 -s200 -z10000 --secondary=yes --eqx -t 1 {} "$GENE_FA" > gene_map/${base_name}.paf
#    echo "Finished processing. Output saved to gene_map/${base_name}.paf"
#    echo "---------------------------------"
#'



echo "All jobs completed."


# =============================================================================
# Fix gene IDs in the GFF
# =============================================================================

# There is an ID problem, so re-assign IDs with agat and then build a db with gffutils.
# For some unknown reason, almost all pseudogenes are removed during ID fixation.
agat_sp_manage_IDs.pl --gff "$GENE_GFF3" -o tmp_IDfixed_genes.gff


# =============================================================================
# Build GFF DB and first-pass gene filtering
# =============================================================================

python3 "$SCRIPT_DIR/05_gene_filter.py" filter


# =============================================================================
# Second-pass gene filtering (keep genes overlapping SDs)
# =============================================================================

# Add position info to the gene names in the BED file.
awk '{OFS="\t"; print $1,$2,$3,$4"::"$1":"$2"-"$3}' tmp_1st_filtered_genes.bed  | sort -k1,1 -k2,2n > tmp_1st_filtered_genes_modified.bed

# Keep only genes overlapping SDs.
cat SD_frequency/inter_coverage_with_filename.bedgraph  SD_frequency/intra_coverage_with_filename.bedgraph | sort -k1,1 -k2,2n | bedtools intersect -a tmp_1st_filtered_genes_modified.bed -b - -wa -wb | awk '{OFS="\t"; print $1,$2,$3,$4,$5,$6,$7}' > tmp_SD_overlapped_gene.bed
awk '{print $4}' tmp_SD_overlapped_gene.bed | sort | uniq > tmp_SD_overlapped_gene


# =============================================================================
# PAF filter 1 (coverage/identity + SD-overlapping gene list)
# =============================================================================

# 1. Setup and directory preparation
input_dir="gene_map"
output_dir="gene_map_filtered1"
query_list_file="tmp_SD_overlapped_gene"

mkdir -p "$output_dir"

# 2. Per-file filtering function
filter_paf_file() {
    local input_file="$1"
    local output_dir="$2"
    local query_file="$3"

    local filename=$(basename "$input_file")
    local output_file="$output_dir/$filename"

    # awk logic
    awk -F'\t' -v query_file="$query_file" '
    BEGIN {
        min_cov=0.60; min_id=0.90;
        # Load query_list_file into memory (queries array)
        while ((getline line < query_file) > 0) {
            if (line != "") queries[line] = 1;
        }
        close(query_file);
    }
    {
        # Validity check and skip
        if (NF < 11 || $0 ~ /^#/ || $0 ~ /^\s*$/) next;

        qlen = $2 + 0;
        qstart = $3 + 0;
        qend = $4 + 0;
        matches = $10 + 0;
        alen = $11 + 0;

        if (qlen > 0 && alen > 0) {
            cov = (qend - qstart) / qlen;
            id = matches / alen;
            # Conditions: in list, coverage > 0.60, identity > 0.90
            if ($1 in queries && cov > min_cov && id > min_id) {
                print $0;
            }
        }
    }' "$input_file" > "$output_file"
}

# Export the function so it can be used in subshells
export -f filter_paf_file

echo ">>> Starting parallel processing for PAF files..."

#

# 3. Run GNU Parallel
find "$input_dir" -name "*.paf" | \
parallel -j "$JOBS" --progress "filter_paf_file {} $output_dir $query_list_file"

echo ">>> All files processed successfully."


# =============================================================================
# Convert contig-level repeat BEDs to chromosome level
# =============================================================================

# 1. Create symlinks to the AGP files.
agp_input_path="$AGP_INPUT_PATH"
agp_output_dir="agpFiles"

# Create output directory (ignore if it already exists)
mkdir -p "$agp_output_dir"

# Iterate over all subdirectories under agp_input_path
for subdir in "$agp_input_path"/*; do
    if [ -d "$subdir" ]; then  # only process directories
        base_subdir=$(basename "$subdir")

        # Exclude directories (T2T) containing "hifiasm-hic-ulk"
        if [[ "$base_subdir" == *"hifiasm-hic-ulk"* ]]; then
            echo "Skipping $base_subdir (contains 'hifiasm-hic-ulk')"
            continue
        fi

        agp_file="$subdir/ragtag.scaffold.agp"
        if [ -f "$agp_file" ]; then
            # Parse the directory name
            if [[ "$base_subdir" =~ ^([A-Z0-9]+)\.(1|2)\. ]]; then
                # HG00001.1.masked format
                prefix="${BASH_REMATCH[1]}"
                hap_num="${BASH_REMATCH[2]}"
                if [ "$hap_num" == "1" ]; then
                    hap="hap1"
                else
                    hap="hap2"
                fi
                link_name="${prefix}.${hap}.agp"
            elif [[ "$base_subdir" =~ ^([A-Z0-9]+)\.(hap1|hap2)\. ]]; then
                # KPPD001.hap1.*.masked format
                prefix="${BASH_REMATCH[1]}"
                hap="${BASH_REMATCH[2]}"
                link_name="${prefix}.${hap}.agp"
            else
                echo "Skipping invalid dir format: $base_subdir"
                continue
            fi

            # Create symbolic link (use absolute path)
            ln -s "$(realpath "$agp_file")" "$agp_output_dir/$link_name"
            echo "Created link: $agp_output_dir/$link_name -> $agp_file"
        fi
    fi
done

echo "All valid links for agp files created."




# 2. Create symlinks to the repeat-region BED files. Stored in repeat_ctg.
bed_input_path="$REPEAT_INPUT_PATH"
bed_output_dir="repeat_ctg"

# Create output directory (ignore if it already exists)
mkdir -p "$bed_output_dir"

# Iterate over all subdirectories under bed_input_path
for subdir in "$bed_input_path"/*; do
    if [ -d "$subdir" ]; then  # only process directories
        base_subdir=$(basename "$subdir")

        # Exclude subdirectories whose name does not start with "mask"
        if [[ "$base_subdir" != mask* ]]; then
            echo "Skipping $base_subdir (does not start with 'mask')"
            continue
        fi

        # Exclude directories containing "T2T" or "CHM"
        if [[ "$base_subdir" == *T2T* || "$base_subdir" == *CHM* ]]; then
            echo "Skipping $base_subdir (contains 'T2T' or 'CHM')"
            continue
        fi

        bed_subdir="$subdir/bed_files"
        if [ -d "$bed_subdir" ]; then
            for bed_file in "$bed_subdir"/*.bed; do
                if [ -f "$bed_file" ]; then
                    filename=$(basename "$bed_file")
                    base_name="${filename%.bed}"

                    # Parse the file name
                    if [[ "$base_name" =~ ^([A-Z0-9]+)\.(1|2)$ ]]; then
                        # HG00001.1.bed format
                        prefix="${BASH_REMATCH[1]}"
                        hap_num="${BASH_REMATCH[2]}"
                        if [ "$hap_num" == "1" ]; then
                            hap="hap1"
                        else
                            hap="hap2"
                        fi
                        link_name="${prefix}.${hap}.bed"
                    elif [[ "$base_name" =~ ^([A-Z0-9]+)\.(hap1|hap2)\. ]]; then
                        # KPPD001.hap1.*.*.bed format
                        prefix="${BASH_REMATCH[1]}"
                        hap="${BASH_REMATCH[2]}"
                        link_name="${prefix}.${hap}.bed"
                    else
                        echo "Skipping invalid file format: $filename"
                        continue
                    fi

                    # Create symbolic link (use absolute path)
                    ln -s "$(realpath "$bed_file")" "$bed_output_dir/$link_name"
                    echo "Created link: $bed_output_dir/$link_name -> $bed_file"
                fi
            done
        fi
    fi
done

echo "All valid links for bed files created."


# 3. Convert contig-level BED files to chromosome-level. Stored in repeat_chr.
ctg_bed_dir="repeat_ctg"
agp_dir="agpFiles"
chr_bed_dir="repeat_chr"

# Create output directory (ignore if it already exists)
mkdir -p "$chr_bed_dir"

# Iterate over all .bed files in repeat_ctg
for bed_file in "$ctg_bed_dir"/*.bed; do
    if [ -f "$bed_file" ]; then
        filename=$(basename "$bed_file")
        base_name="${filename%.bed}"  # e.g., HG00001.hap1

        # Find the corresponding AGP file
        agp_file="$agp_dir/${base_name}.agp"
        if [ ! -f "$agp_file" ]; then
            echo "Skipping $filename: Corresponding AGP file not found."
            continue
        fi

        output_file="$chr_bed_dir/$filename"

        echo "Processing $base_name: $bed_file and $agp_file -> $output_file"

        # Use agptools to convert the ctg-level repeat bed file to chr level.
        agptools transform "$bed_file" "$agp_file" | sort -k1,1 -k2,2n | bedtools merge -i - | sed 's/_RagTag//g' > "$output_file"

        echo "Completed: $output_file"
    fi
done

echo "All files processed."

# Handle CHM13Y separately.
mkdir -p tmp_bed
cp "$REPEAT_INPUT_PATH/mask_fasta_CHM13Y/bed_files/CHM13Y.chrY.bed" tmp_bed/CHM13Y.chrY.bed
cp "$REPEAT_INPUT_PATH/mask_fasta_CHM13Y/CHM13Y_exceptY/CHM13Y.exceptY.bed" tmp_bed/CHM13Y.exceptY.bed
awk '$1!="chrY"{print $0}' tmp_bed/CHM13Y.exceptY.bed > tmp_bed/CHM13Y.real_exceptY.bed
cat tmp_bed/CHM13Y.real_exceptY.bed tmp_bed/CHM13Y.chrY.bed | sort -k1,1 -k2,2n | bedtools merge -i - > repeat_chr/CHM13Y.bed


# =============================================================================
# PAF filter 2 (repeat-overlap percentage)
# =============================================================================

# --- Settings ---
# Directory containing input PAF files
PAF_DIR="gene_map_filtered1"
# Directory containing input BED files (repeat-region BED files).
BED_DIR="repeat_chr"
# Directory to store result files
OUTPUT_DIR="gene_map_filtered2"
# Number of jobs to run concurrently (0 uses the number of CPU cores)
NUM_JOBS=100

# --- Script start ---

# Create result directory if it does not exist
mkdir -p "$OUTPUT_DIR"

# --------------------------------------------------
# Function to process a single sample
# --------------------------------------------------
process_sample() {
    PAF_FILE="$1" # first argument is the PAF file path

    # Get base name (filename without .paf extension)
    BASENAME=$(basename "$PAF_FILE" .paf)

    # Build the corresponding BED file path using basename
    BED_FILE="$BED_DIR/$BASENAME.bed"

    # Build the final result file path
    OUTPUT_PAF="$OUTPUT_DIR/$BASENAME.paf"

    # Check whether the corresponding BED file exists
    if [ ! -f "$BED_FILE" ]; then
        echo "Warning: BED file ('$BED_FILE') for '$PAF_FILE' not found. Skipping."
        return # end the function
    fi

    # Include basename in temp file names to avoid collisions when running many scripts concurrently
    TEMP_BED_0BASED="temp_${BASENAME}_bed_0based.bed"
    TEMP_PAF_BED="temp_${BASENAME}_paf.bed"
    TEMP_INTERSECT="temp_${BASENAME}_intersect.bed"

    # 1. Convert the BED file to 0-based
    awk -F'\t' '{print $1"\t"$2-1"\t"$3"\t"$1":"$2"-"$3}' "$BED_FILE" > "$TEMP_BED_0BASED"

    # 2. Extract target regions from the PAF file in BED format
    awk -F'\t' '{print $6"\t"$8"\t"$9"\t"$1":"$3"-"$4":"$6":"$8"-"$9}' "$PAF_FILE" > "$TEMP_PAF_BED"

    # 3. Compute overlaps with bedtools intersect
    bedtools intersect -a "$TEMP_PAF_BED" -b "$TEMP_BED_0BASED" -wo > "$TEMP_INTERSECT"

    # 4. Compute overlap ratio and modify the PAF file
    awk -F'\t' '
        BEGIN {OFS="\t"}
        NR==FNR {key=$4; overlap[key]+=$NF; next}
        {
            key=$1":"$3"-"$4":"$6":"$8"-"$9; len=$9-$8; percent=0
            if (key in overlap && len > 0) {percent=(overlap[key]/len)*100}
            percent_str=sprintf("%.2f", percent)
            for (i=1; i<=12; i++) {printf "%s\t", $i}
            printf "%s", percent_str
            for (i=13; i<=NF; i++) {printf "\t%s", $i}
            printf "\n"
        }
    ' "$TEMP_INTERSECT" "$PAF_FILE" > "$OUTPUT_PAF"

    # 5. Remove temporary files
    rm "$TEMP_PAF_BED" "$TEMP_BED_0BASED" "$TEMP_INTERSECT"

    echo "Done: $OUTPUT_PAF"
}

# --------------------------------------------------
# Run the function in parallel
# --------------------------------------------------

# Export the function and variables so parallel can use them
export -f process_sample
export PAF_DIR BED_DIR OUTPUT_DIR

# Find .paf files in PAF_DIR, build a list, and pass each file to process_sample in parallel
# The --bar option shows a visual progress bar.
find "$PAF_DIR" -maxdepth 1 -name "*.paf" | parallel -j "$NUM_JOBS" --bar process_sample {}

echo "All parallel jobs completed."
