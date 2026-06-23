#!/bin/bash
# =============================================================================
# run_all.sh — run the scaffolding pipeline end to end.
# =============================================================================
# Edit config.sh first, then run this script. Requires ragtag.py and seqkit.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "== 00: link inputs =="          ; bash 00_link.sh
echo "== 01: scaffold with RagTag ==" ; bash 01_ragtag.sh
echo "All done."
