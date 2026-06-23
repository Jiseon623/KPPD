#!/bin/bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

## 1. Index all sample FASTAs with samtools faidx
# conda activate biser

INPUT_LIST="$SAMPLE_LIST"
MAX_JOBS="$JOBS"  # set to ~100 of the 127 cores to account for I/O bottleneck

# Run samtools faidx via GNU Parallel
# -j: number of concurrent jobs
# --progress: show progress
cat "$INPUT_LIST" | parallel -j "$MAX_JOBS" --progress "samtools faidx {}"

echo "All FASTA indexing jobs are complete."



## 2. Detect SDs with SEDEF
# (Some samples error on the Y chromosome. In those cases, exclude chrY from the whole sample.)
# SEDEF
# Warning: as per WGAC, when calculating the similarity and error rates (fields score, fracMatch, fracMatchIndel and filter_score)\
# SEDEF counts a gap as a single error (so the hypothetical alignment of A-----GC and AT-----C will have error 4 and NOT 8).\
# This might lead to SDs with rather large gap contents. For more filtering, consult comment field that provides the percentage of match/mismatch and gap bases.
# Please note that sedef.sh depends on Samtools and GNU Parallel. If you want to experiment with different parameters, run "sedef help" for parameter documentation.

# SEDEF path setup (important!)
export PATH="$PATH:$SEDEF_DIR"

# Settings
BASE_OUT_DIR="./SD_raw_sedef"
JOBS=8                      # number of samples to run concurrently
THREADS_PER_JOB="$SEDEF_THREADS"  # cores used inside sedef.sh (-j)

mkdir -p "$BASE_OUT_DIR"

# Run with GNU Parallel
# {/.} : filename only, without path and extension (e.g. /data/genome1.hap1.fa -> genome1.hap1)
# Used to create a per-sample output folder.

cat "$INPUT_LIST" | parallel -j "$JOBS" --progress \
    "SAMPLE_NAME={/.}; \
     OUT_PATH=$BASE_OUT_DIR/\$SAMPLE_NAME; \
     $SEDEF_DIR/sedef.sh -o \$OUT_PATH -j $THREADS_PER_JOB {}"

echo "All SEDEF analyses are complete."


## 3. Preprocess and filter raw SDs (composite filter, intra/inter split, locus split, autosomes)
# conda activate biser

# Create all required directories
mkdir -p SD_filter1 SD_intra SD_inter SD_intra_locus SD_inter_locus SD_intra_locus_chrA SD_inter_locus_chrA

# Per-sample processing function for parallelization
process_sd() {
    LINK=$1
    # 1. Resolve the symbolic link to the real file's absolute path
    FILE=$(readlink -f "$LINK")
    FILENAME=$(basename "$LINK")
#    FILE=$1
#    FILENAME=$(basename "$FILE")

    # Check the source file actually exists (for debugging)
    if [ ! -s "$FILE" ]; then
        echo "Warning: $LINK is broken or target file is empty ($FILE)" >&2
        return
    fi

    # --- Step 1: Composite filtering (SD_filter1) ---
    # $1:chr1, $2:start1, $3:end1, $4:chr2, $5:start2, $6:end2
    # $12:aln_len, $21:fracMatch, $22:fracMatchIndel

    awk -v OFS="\t" '
    BEGIN {
        # regex for chr1~22 and chrX
        target = "^chr([1-9]|1[0-9]|2[0-2]|X)$"
    }
    {
        # 1) chromosome range filter
        if (!($1 ~ target && $4 ~ target)) next;

        # 2) length and identity filter
        if ($12 < 1000 || $21 < 0.90 || $22 < 0.65) next;

        # 3) remove self-overlaps with reciprocal overlap < 10%
        if ($1 == $4) {
            len1 = $3 - $2; len2 = $6 - $5;
            if (len1 <= 0 || len2 <= 0) next; # remove invalid lines with zero-length interval.
            ovl = (($3 < $6 ? $3 : $6) - ($2 > $5 ? $2 : $5));
            if (ovl < 0) ovl = 0;
            # remove if reciprocal overlap (= min(ovl/len1, ovl/len2)) >= 10%. i.e. remove if >=10% of the longer interval overlaps.
            recip = (ovl/len1 < ovl/len2 ? ovl/len1 : ovl/len2);
            if (recip >= 0.10) next;
        }
        print $0;
    }' "$FILE" > "SD_filter1/$FILENAME"

    # --- Step 2: split into Intra/Inter ---
    awk -v OFS="\t" '$1 == $4' "SD_filter1/$FILENAME" > "SD_intra/$FILENAME"
    awk -v OFS="\t" '$1 != $4' "SD_filter1/$FILENAME" > "SD_inter/$FILENAME"

    # --- Step 3: split loci and sort (separate Mate1, Mate2) ---
    # To later filter interchromosomal SDs by chromosome number after mapping to the reference genome,
    # it is better to keep the mate info in column 4, as in
    # awk -v OFS="\t" '{print $1,$2,$3,$1":"$2"-"$3"__"$4":"$5"-"$6; print $4,$5,$6,$4":"$5"-"$6"__"$1":"$2"-"$3}' "SD_${TYPE}/$FILENAME".
    # It is also better to use the column-4 value as the sequence name when extracting sequences.
    for TYPE in intra inter; do
        awk -v OFS="\t" '{print $1,$2,$3,$1":"$2"-"$3"__"$4":"$5"-"$6; print $4,$5,$6,$4":"$5"-"$6"__"$1":"$2"-"$3}' "SD_${TYPE}/$FILENAME" | \
        sort -k1,1 -k2,2n -k3,3n | uniq > "SD_${TYPE}_locus/$FILENAME"
    done

    # --- Step 4: keep only autosomal (chr1~22) loci ---
    for TYPE in intra inter; do
        awk -v OFS="\t" '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/' "SD_${TYPE}_locus/$FILENAME" > "SD_${TYPE}_locus_chrA/$FILENAME"
    done
}

export -f process_sd

# Run with GNU Parallel (process 90 samples concurrently)
# Operate on all symbolic-link files within SD_raw_total.
find SD_raw_total -maxdepth 1 -type l | parallel -j 90 process_sd {}

echo "All filtering and analysis steps are complete!"


## 4. Detect assembly gaps (N-stretches) and extend them by 10kb
# conda activate basicGenomics

# dependency checks
if ! command -v seqtk &> /dev/null; then
    echo "Error: seqtk is not installed. Please install seqtk."
    exit 1
fi
if ! command -v samtools &> /dev/null; then
    echo "Error: samtools is not installed. Please install samtools."
    exit 1
fi
if ! command -v parallel &> /dev/null; then
    echo "Error: parallel is not installed. Please install parallel."
    exit 1
fi

FASTA_DIR="$GENOMES_DIR"
OUTPUT_DIR="$GAP_DIR"
mkdir -p "$OUTPUT_DIR"

# function to process a single FASTA file
process_fasta() {
    symlink_file="$1"
    fasta_file="$2"
    base_name=$(basename "$symlink_file" | sed 's/\.\(fasta\|fa\)//')
    output_bed="$OUTPUT_DIR/${base_name}_gap.bed"
    output_extended_bed="$OUTPUT_DIR/${base_name}_gap_10kb.bed"

    # parse FASTA with seqtk and extract runs of consecutive N (= gap start/end) with awk
    seqtk seq -A "$fasta_file" | awk '
    BEGIN { start=-1; end=-1; }
    /^>/ { chrom=substr($0, 2); next; }
    {
        for (i=1; i<=length($0); i++) {
            c=substr($0, i, 1);
            if (c == "N" || c == "n") {
                if (start == -1) start=i-1;
                end=i;
            } else {
                if (start != -1) {
                    print chrom "\t" start "\t" end;
                    start=-1; end=-1;
                }
            }
        }
    }
    END {
        if (start != -1) {
            print chrom "\t" start "\t" end;
        }
    }' > "$output_bed"

# compute start-10kb, end+10kb. extend the gap by 10kb on each side.
    # create index with samtools faidx
#    samtools faidx "$symlink_file"
    fai_file="${symlink_file}.fai"

    # read the .fai file and process per-chromosome lengths with awk
    awk -v fai_file="$fai_file" '
    BEGIN {
        # read per-chromosome lengths from the .fai file
        while (getline < fai_file) {
            chrom_lengths[$1] = $2;
        }
        close(fai_file);
    }
    {
        chrom=$1; start=$2; end=$3;
        # process all chromosomes and contigs
        new_start=start-10000; new_end=end+10000;
        # check sequence boundaries
        if (new_start < 0) new_start=0;
        seq_len = chrom_lengths[chrom];
        if (new_end > seq_len) new_end=seq_len;
        print chrom "\t" new_start "\t" new_end;
    }' "$output_bed" > "$output_extended_bed"

    # delete fai file
#    rm "$fai_file"
}

export -f process_fasta
export OUTPUT_DIR

# process FASTA files in parallel. case where symbolic links are present.
find "$FASTA_DIR" -type l \( -name "*.fasta" -o -name "*.fa" \) -exec sh -c 'printf "%s\n" "{} $(readlink -f {})"' \; | parallel -j "$(nproc)" --colsep ' ' process_fasta {1} {2}

echo "Processing complete. BED files are in $OUTPUT_DIR"


## 5. Filter SD loci against gap regions
# conda activate biser

# 1. directory paths
INTRA_DIR="SD_intra_locus_chrA"
INTER_DIR="SD_inter_locus_chrA"
GAP_DIR="$GAP_DIR"
INTRA_OUT_DIR="SD_intra_locus_chrA_gapFilter"
INTER_OUT_DIR="SD_inter_locus_chrA_gapFilter"

# create output directories
mkdir -p "$INTRA_OUT_DIR" "$INTER_OUT_DIR"

# 2. per-sample processing function
process_sample() {
    sample="$1"

    # input file paths (use as-is if saved without extension in the previous step)
    intra_bed="$INTRA_DIR/$sample"
    inter_bed="$INTER_DIR/$sample"
    gap_bed="$GAP_DIR/${sample}_gap_10kb.bed"

    # output file paths (same name as the input file)
    intra_out="$INTRA_OUT_DIR/$sample"
    inter_out="$INTER_OUT_DIR/$sample"

    # check gap_bed file exists
    if [ ! -f "$gap_bed" ]; then
        echo "Error: gap_bed file $gap_bed not found for sample $sample"
        return
    fi

    # --- process SD_intra_locus_chrA ---
    if [ -f "$intra_bed" ]; then
        if [ -s "$intra_bed" ]; then
            # -v option: keep only SD regions that do NOT overlap gap regions (unique)
            bedtools intersect -v -a "$intra_bed" -b "$gap_bed" > "$intra_out"
        else
            touch "$intra_out"
        fi
    fi

    # --- process SD_inter_locus_chrA ---
    if [ -f "$inter_bed" ]; then
        if [ -s "$inter_bed" ]; then
            bedtools intersect -v -a "$inter_bed" -b "$gap_bed" > "$inter_out"
        else
            touch "$inter_out"
        fi
    fi

    echo "Sample ${sample}: Gap filtering complete."
}

export -f process_sample
export INTRA_DIR INTER_DIR GAP_DIR INTRA_OUT_DIR INTER_OUT_DIR

# 3. extract sample name list
# assumes the filename itself is the sample name.
samples=$(find "$INTRA_DIR" -maxdepth 1 -type f | xargs -n 1 basename)

# 4. run 90 jobs in parallel with GNU Parallel
echo "$samples" | parallel -j 90 process_sample {}

echo "----------------------------------------------------"
echo "All processing is complete."
echo "Output locations:"
echo "  - Intra: $INTRA_OUT_DIR"
echo "  - Inter: $INTER_OUT_DIR"
