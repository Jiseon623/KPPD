#!/bin/bash
# =============================================================================
# run_all.sh — run the full telomere pipeline end to end.
# =============================================================================
# Edit config.sh (and optionally config.py) first, then run this script.
# Steps 00 and 01 require seqtk; the Python steps require Python 3 + the
# packages in requirements.txt.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

PY="${PYTHON:-python3}"

echo "== 00: link FASTAs =="          ; bash 00_link.sh
echo "== 01: call telomeres =="       ; bash 01_telomere.sh
echo "== 02: merge to CSV =="         ; bash 02_merge.sh
echo "== 03: pair per chromosome =="  ; "$PY" 03_pair.py
echo "== 04: plot =="                 ; "$PY" 04_plot.py
echo "== 05: ratio =="                ; "$PY" 05_ratio.py
echo "== 06: summary =="              ; "$PY" 06_summary.py
echo "All done."
