#!/bin/bash
# =============================================================================
# 00_link.sh — symlink the reference and the input contig FASTAs into a single
#              working directory, then build the sample list.
# =============================================================================
# Settings come from config.sh. Edit REF and SAMPLE_SOURCES there before running.
set -euo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

# Link the reference into the working directory.
ln -s "$REF" .

# Link the selected contig FASTAs from each source into CTG_DIR.
mkdir -p "$CTG_DIR"
for record in "${SAMPLE_SOURCES[@]}"; do
    IFS='|' read -r name dir globs <<< "$record"
    echo "Linking from: $name ($dir)"

    # Split the space-separated globs without expanding them here (set -f);
    # they are expanded against the source directory below.
    set -f
    # shellcheck disable=SC2206
    patterns=($globs)
    set +f

    for g in "${patterns[@]}"; do
        for f in "$dir"/$g; do
            [[ -e "$f" ]] || continue
            ln -s "$f" "$CTG_DIR"/
        done
    done
done

# Build the sample list from the linked files.
ls -1 "$CTG_DIR" > "$SAMPLE_LIST"
echo "Sample list written to $SAMPLE_LIST"
