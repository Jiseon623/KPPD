#!/bin/bash
# =============================================================================
# 01_ragtag.sh — scaffold each assembly against the reference with RagTag.
# =============================================================================
# For every sample listed in SAMPLE_LIST this runs `ragtag.py scaffold`, strips
# the "_RagTag" suffix RagTag adds to scaffolded sequence names, and links the
# result into SCAFFOLD_DIR.
#
# Requires ragtag.py and seqkit on PATH (e.g. conda activate basicGenomics).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

mkdir -p "$RAGTAG_OUT" "$SCAFFOLD_DIR"

while read -r SAMPLE; do
    base="${SAMPLE%.$FASTA_EXT}"

    # Scaffold the assembly against the reference.
    ragtag.py scaffold -t "$THREADS" --aligner "$ALIGNER" \
        -o "$RAGTAG_OUT/$base" "$REF" "$CTG_DIR/$SAMPLE"

    # Remove the "_RagTag" suffix from scaffolded sequence names.
    scaf="$RAGTAG_OUT/$base/ragtag.scaffold.fasta"
    seqkit replace -p "_RagTag" -r "" "$scaf" -o tmp -j "$THREADS"
    mv tmp "$scaf"

    # Expose the scaffolded FASTA under SCAFFOLD_DIR.
    ln -s "$PWD/$scaf" "$SCAFFOLD_DIR/$base.scaffold.fa"
done < "$SAMPLE_LIST"

mkdir -p DONE
echo "Scaffolding complete. Output in $SCAFFOLD_DIR/"
