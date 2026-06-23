#!/bin/bash
# =============================================================================
# config.sh — central configuration for the segmental-duplication (SD) pipeline.
# =============================================================================
# Edit the variables below to match your environment. Every shell step sources
# this file, so for the bash scripts you normally only edit this one file.
# (The Python and R scripts take their paths as command-line arguments, with
# defaults matching the values here.)
#
# This file is meant to be *sourced*, not executed:  source config.sh
# -----------------------------------------------------------------------------

# --- External tool locations -------------------------------------------------
# Most tools are expected on PATH (samtools, bedtools, minimap2, seqtk, bioawk,
# parallel, muscle, clustalo, augustus, agat_*.pl, agptools, gffutils). Set the
# entries below to absolute paths if the tools are not on PATH.
SEDEF_DIR="/path/to/sedef"                 # TODO: directory containing sedef.sh
GFFREAD="gffread"                          # or /path/to/gffread-x.y.z/gffread
CPC2="/path/to/CPC2_standalone/bin/CPC2.py"# TODO: CPC2.py for coding-potential
AUGUSTUS_SPECIES="human"                   # AUGUSTUS species model

# --- Reference files ---------------------------------------------------------
# Reference assembly and its index.
REF_GENOME="genomes/CHM13Y.fa"             # reference FASTA
REF_FAI="${REF_GENOME}.fai"                # samtools faidx index
# Cytoband file for karyoplots.
CYTOBANDS="chm13v2.0_cytobands_allchrs.bed"
# Gene annotation derived from the reference.
GENE_GFF3="chm13v2.0_RefSeq_Liftoff_v5.2.gff3"
GENE_BED="chm13v2.0_RefSeq_Liftoff_v5.2.gene.bed"
GENE_FA="chm13v2.0_RefSeq_Liftoff_v5.2.gene.fa"
GENE_STRAND_BED="chm13v2.0_RefSeq_Liftoff_v5.2.gene.strand.bed"

# --- Input directories -------------------------------------------------------
# Per-sample assembly FASTAs to analyse (one *.fa per haplotype/sample).
GENOMES_DIR="genomes"
# AGP files from the scaffolding step (RagTag output), used for liftover.
AGP_INPUT_PATH="/path/to/ragtag_output"    # TODO
# Repeat-masking BED files (per contig), used to filter repeat-rich regions.
REPEAT_INPUT_PATH="/path/to/repeatmasking" # TODO
# Gap (N-stretch) BED produced in phase 1.
GAP_DIR="gap_10kb_bed"
# Sample lists.
SAMPLE_LIST="file_list.txt"                # list of assembly FASTAs (phase 1)
SAMPLE_POP="sample_with_pop"               # sample -> population mapping

# --- Compute -----------------------------------------------------------------
JOBS=100            # number of parallel jobs (GNU Parallel -j)
SEDEF_THREADS=15    # cores per sedef job (sedef.sh -j)
