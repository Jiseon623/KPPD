#!/bin/bash
# =============================================================================
# config.sh — central configuration for the shell steps of the telomere pipeline
# =============================================================================
# Edit the variables in this file to match your environment. Every shell script
# (00_link.sh, 01_telomere.sh, 02_merge.sh) reads its settings from here, so you
# normally only need to change this one file.
#
# This file is meant to be *sourced*, not executed:  source config.sh
# -----------------------------------------------------------------------------

# --- Input data --------------------------------------------------------------
# Directory that holds the per-sample scaffold (assembly) FASTA files (*.fa).
DIR_SCAFFOLDS="/path/to/scaffold_files"            # TODO: change me

# Reference FASTA used for comparison (e.g. the CHM13Y reference assembly).
REF="/path/to/reference/CHM13Y.masked.fa"          # TODO: change me

# Extension of the scaffold FASTA files that get linked into SCAFFOLD_DIR.
FASTA_EXT="fa"

# --- Working directories / files (relative to where you run the scripts) -----
SCAFFOLD_DIR="scaffoldFiles"     # symlinks created by 00_link.sh
SAMPLE_LIST="sampleList.txt"     # list of linked FASTA files (01_telomere.sh)
TELO_DIR="telo_output"           # per-sample seqtk-telo output (*.tel)
OUTPUT_CSV="tmp.csv"             # combined CSV produced by 02_merge.sh

# Path/name of the seqtk binary (must support the `telo` subcommand).
SEQTK="seqtk"

# --- Telomere-calling parameters ---------------------------------------------
# A telomere whose start position is <= THRESHOLD is treated as being on the
# LEFT (p) arm of the chromosome; otherwise it is treated as RIGHT (q).
THRESHOLD=100

# --- Sample categories -------------------------------------------------------
# The merge step groups the *.tel files into categories defined below.
# Each record is pipe-delimited:
#
#   name | glob(s) | mode | arg1 | arg2 | arg3
#
#   name     Category name (used only for logging).
#   glob(s)  One or more shell globs (space-separated) matched inside TELO_DIR.
#   mode     How to derive the sample name printed into the CSV:
#              substring  -> take a fixed slice of the basename (no .tel)
#                            arg1=start  arg2=length  arg3=suffix
#              hprc       -> special HPRC / reference naming
#                            arg1=reference sample name (e.g. CHM13Y)
#                            arg2=reference filename suffix to strip
#                            arg3=scaffold filename suffix to strip
#
# To analyse your own data, edit / add / remove records below.
CATEGORIES=(
  "HPRC_CHM13Y|C* H* N*|hprc|CHM13Y|.masked.tel|masked.scaffold.tel"
  "KPP|*.hifiasm.* *.hifiasm-hic.*|substring|0|12|"
  "KPPT2T|*.hifiasm-hic-ulk.*|substring|0|12|.T2T"
)
