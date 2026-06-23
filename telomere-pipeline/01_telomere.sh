#!/bin/bash
# =============================================================================
# 01_telomere.sh — run `seqtk telo` on every linked FASTA to call telomeres.
# =============================================================================
# Produces one <sample>.tel file per input FASTA inside TELO_DIR.
# Requires seqtk (with the `telo` subcommand) on PATH or set via SEQTK.
#   e.g.  conda activate basicGenomics
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# Build the list of linked FASTA files.
ls -1 "$SCAFFOLD_DIR" > "$SAMPLE_LIST"

mkdir -p "$TELO_DIR"

while read -r SAMPLE; do
    out="${SAMPLE%.$FASTA_EXT}.tel"
    "$SEQTK" telo "$SCAFFOLD_DIR/$SAMPLE" > "$TELO_DIR/$out"
done < "$SAMPLE_LIST"

echo "Telomere calls written to $TELO_DIR/"
