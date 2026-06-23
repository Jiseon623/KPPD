#!/bin/bash
# =============================================================================
# config.sh — central configuration for the scaffolding pipeline.
# =============================================================================
# Edit the variables below to match your environment. Both shell scripts
# (00_link.sh, 01_ragtag.sh) read their settings from here, so you normally only
# need to change this one file.
#
# This file is meant to be *sourced*, not executed:  source config.sh
# -----------------------------------------------------------------------------

# --- Reference ---------------------------------------------------------------
# Reference FASTA the assemblies are scaffolded against (e.g. CHM13Y).
REF="/path/to/reference/CHM13Y.masked.fa"          # TODO: change me

# --- Working directories / files (relative to where you run the scripts) -----
CTG_DIR="ctgFiles"            # symlinked input contig FASTAs (00_link.sh)
SAMPLE_LIST="sampleList.txt"  # list of input FASTAs (00_link.sh)
RAGTAG_OUT="ragtag_output"    # per-sample RagTag output (01_ragtag.sh)
SCAFFOLD_DIR="scaffoldFiles"  # final scaffolded FASTAs (pipeline output)

# Extension of the input FASTA files.
FASTA_EXT="fa"

# --- RagTag / minimap2 settings ----------------------------------------------
THREADS=100
ALIGNER="minimap2"

# --- Input sample sources ----------------------------------------------------
# Contig FASTAs are linked into CTG_DIR from one or more source directories.
# Each record is pipe-delimited:
#
#   name | directory | glob(s)
#
#   name        Label for the source (used only for logging).
#   directory   Directory that holds the contig FASTAs.
#   glob(s)     One or more space-separated patterns selecting files to link.
#
# Edit / add / remove records to match your own data.
SAMPLE_SOURCES=(
  "HPRC|/path/to/mask_fasta_HPRC/output_files|HG* NA*"     # TODO
  "KPP|/path/to/mask_fasta_KPP/output_files|KPPD*"         # TODO
  "HPRC_2|/path/to/mask_fasta_HPRC_2/output_files|NA*"     # TODO
  "KPPT2T|/path/to/mask_fasta_KPPT2T/output_files|KPPD*"   # TODO
)
