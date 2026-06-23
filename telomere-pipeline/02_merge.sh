#!/bin/bash
# =============================================================================
# 02_merge.sh — turn the per-sample *.tel files into one combined CSV.
# =============================================================================
# It loops over the CATEGORIES defined in
# config.sh, derives a clean sample name for every *.tel file, annotates each
# telomere with its arm (left/right) and a T2T flag, and appends everything to
# a single output CSV (OUTPUT_CSV).
#
# Output columns:  sample, chromosome, arm(left/right), telomere_length, T2T_flag
set -euo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

TMP_TEL="tmp.tel"          # intermediate, full-column table
: > "$TMP_TEL"             # truncate / create

# -----------------------------------------------------------------------------
# derive_name: compute the sample name to write into the CSV for one .tel file.
#   $1 = path to the .tel file
#   $2 = mode (substring | hprc)
#   $3,$4,$5 = mode-specific arguments (see config.sh)
# -----------------------------------------------------------------------------
derive_name() {
    local path="$1" mode="$2" a1="${3:-}" a2="${4:-}" a3="${5:-}"
    local fn=""
    case "$mode" in
        substring)
            local base; base="$(basename "$path" .tel)"
            fn="${base:$a1:$a2}$a3"
            ;;
        hprc)
            local ref_sample="$a1" ref_strip="$a2" scaf_strip="$a3"
            if [[ "$(basename "$path")" == "${ref_sample}${ref_strip}" ]]; then
                # Reference assembly: strip the reference suffix only.
                fn="$(basename "$path" "$ref_strip")"
            else
                # Sample assembly: <prefix>.<hap> -> <prefix>.hap<hap>
                local base prefix hap
                base="$(basename "$path" "$scaf_strip")"
                prefix="$(echo "$base" | cut -d'.' -f1)"
                hap="$(echo "$base" | cut -d'.' -f2)"
                fn="${prefix}.hap${hap}"
            fi
            ;;
        *)
            echo "Unknown naming mode: $mode" >&2; exit 1 ;;
    esac
    printf '%s' "$fn"
}

# -----------------------------------------------------------------------------
# The awk program below is shared by every category. It reads a seqtk-telo file
# (tab-separated) and emits rows annotated with arm and T2T flag.
# A chromosome that has telomeres on consecutive lines (both arms) is flagged
# T2T (=1) on both of those lines.
# -----------------------------------------------------------------------------
read -r -d '' AWK_PROG <<'AWK' || true
BEGIN { FS="\t"; OFS="," }
{
    direction = ($2 <= thresh) ? "left" : "right"
    if (NR > 1 && $1 == prev_chrom) {
        lines[NR-1] = prev_line "\t" direction_prev "\t1"
        lines[NR]   = $0 "\t" direction "\t1"
    } else {
        lines[NR]   = $0 "\t" direction "\t0"
    }
    prev_chrom = $1
    prev_line  = $0
    direction_prev = direction
}
END {
    for (i = 1; i <= NR; i++) {
        split(lines[i], f, "\t")
        # sample, chromosome, arm, start_pos, telomere_length, T2T_flag
        print fname, f[1], f[5], f[2], f[3]-f[2], f[6]
    }
}
AWK

# -----------------------------------------------------------------------------
# Main loop: process each category.
# -----------------------------------------------------------------------------
for record in "${CATEGORIES[@]}"; do
    IFS='|' read -r name globs mode a1 a2 a3 <<< "$record"
    echo "Processing category: $name"

    # Split the space-separated glob patterns into an array without letting the
    # shell expand them here (set -f); they are expanded against TELO_DIR below.
    set -f
    # shellcheck disable=SC2206
    patterns=($globs)
    set +f

    for g in "${patterns[@]}"; do
        for SAMPLE in "$TELO_DIR"/$g; do
            [[ -e "$SAMPLE" ]] || continue
            fname="$(derive_name "$SAMPLE" "$mode" "$a1" "$a2" "$a3")"
            awk -v thresh="$THRESHOLD" -v fname="$fname" "$AWK_PROG" "$SAMPLE" >> "$TMP_TEL"
        done
    done
done

# -----------------------------------------------------------------------------
# Sanity check: print the most extreme left/right telomere START positions so
# you can confirm THRESHOLD is splitting the arms correctly. TMP_TEL still has
# the start position in column 4 here (it is dropped from the final CSV).
# -----------------------------------------------------------------------------
awk -F',' '$3 == "left"  {print $3","$4}' "$TMP_TEL" | sort -t',' -k2,2nr | head -n 10 >  check_threshold
awk -F',' '$3 == "right" {print $3","$4}' "$TMP_TEL" | sort -t',' -k2,2n  | head -n 10 >> check_threshold

# Final combined CSV: sample, chromosome, arm, length, T2T_flag (start dropped).
awk -F',' '{OFS=","; print $1, $2, $3, $5, $6}' "$TMP_TEL" > "$OUTPUT_CSV"
rm -f "$TMP_TEL"

echo "Combined CSV written to $OUTPUT_CSV"
