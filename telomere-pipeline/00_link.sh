#!/bin/bash
# =============================================================================
# 00_link.sh — symlink the scaffold (assembly) FASTAs and the reference FASTA
#              into a single working directory (SCAFFOLD_DIR).
# =============================================================================
# Settings come from config.sh. Edit DIR_SCAFFOLDS and REF there before running.
set -euo pipefail

# Load configuration (located next to this script).
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

mkdir -p "$SCAFFOLD_DIR"

# Link every sample scaffold FASTA, then the reference.
ln -s "$DIR_SCAFFOLDS"/*."$FASTA_EXT" "$SCAFFOLD_DIR"/
ln -s "$REF" "$SCAFFOLD_DIR"/

echo "Linked scaffolds and reference into $SCAFFOLD_DIR/"
