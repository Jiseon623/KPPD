#!/bin/bash
# =============================================================================
# run_all.sh — run the core processing chain of the SD pipeline in order.
# =============================================================================
# Edit config.sh first. This runs the main bash phase scripts (which internally
# call the required Python sub-steps). Visualization / statistics steps and the
# steps that need manual gene selection are listed at the bottom as OPTIONAL and
# are left commented out — run them individually as needed.
#
# Requires the external tools listed in README.md (samtools, bedtools, minimap2,
# seqtk, GNU parallel, SEDEF, AGAT, AUGUSTUS, gffread, CPC2, muscle, clustalo,
# bioawk, agptools) plus Python and R packages.
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "== Phase 1: SD detection & preprocessing =="; bash 01_sd_detection_preprocessing.sh
echo "== Phase 2: SD mapping & filtering =="      ; bash 02_sd_mapping_filtering.sh
echo "== Phase 4: per-sample SD + liftover =="    ; bash 04_sd_liftover.sh
echo "== Phase 5: gene mapping & filtering =="    ; bash 05_gene_mapping_filtering.sh
echo "== Phase 6: gene copy number =="            ; bash 06_gene_cn.sh
echo "== Phase 9: haplotype-level gene CN =="     ; bash 09_gene_cn_hap.sh
echo "Core chain done."

# --- OPTIONAL: visualization & statistics (run individually as needed) -------
# Rscript 03_sd_karyoplot.R
# bash    03_sd_stats.sh
# python  03_sd_plots.py boxplot
# python  03_sd_plots.py stacked-bar
# python  05_gene_filter.py repeat-histo
# python  06_gene_cn.py zero-histo
# python  06_gene_cn.py cv-histo
# python  06_gene_cn.py cv-group
# python  06_gene_cn.py kpp-hprc-histo
# Rscript 06_gene_cn_karyoplot.R
# python  09_gene_cn_hap.py dist

# --- OPTIONAL: ORF / coding-capacity / alignment (need manual gene selection) -
# bash    07_orf_analysis.sh
# python  07_pseudogene.py
# bash    08_sequence_alignment.sh
