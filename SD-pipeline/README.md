# Segmental Duplication (SD) analysis pipeline

A configurable pipeline for detecting segmental duplications in genome
assemblies, computing population-level SD frequency, and analysing gene copy
number within SDs (including ORF/coding-capacity and haplotype-level analyses).

The original per-step scripts have been consolidated by phase: each phase is one
file per language (bash / Python / R). All environment-specific paths live in a
single `config.sh`, so for the shell steps you normally edit only that file.
Python and R scripts take their paths as command-line arguments, with defaults
matching the project.

## Phases and files

| Phase | File(s) | What it does |
|-------|---------|--------------|
| 1 | `01_sd_detection_preprocessing.sh` | Index assemblies, detect SDs with SEDEF, filter raw calls, detect gaps (N-stretches), gap-filter SD loci |
| 2 | `02_sd_mapping_filtering.sh` | Map SD sequences to the reference (minimap2), filter by coverage/identity and repeat/centromere content, merge per sample, compute total length and per-position frequency |
| 3 | `03_sd_stats.sh`, `03_sd_plots.py`, `03_sd_karyoplot.R` | SD statistics, Korean-specific and KPP-vs-HPRC stratification, population box plots and stacked bars, karyotype heatmaps |
| 4 | `04_sd_liftover.sh`, `04_scaffold_to_contig.py` | Extract per-sample SD coordinates and lift them from scaffold to contig level (via AGP) |
| 5 | `05_gene_mapping_filtering.sh`, `05_gene_filter.py` | Extract and map reference genes, fix GFF IDs, filter genes (coding/multi-exon/CDS length), filter alignments by coverage/identity/repeat content |
| 6 | `06_gene_cn.sh`, `06_gene_cn.py`, `06_gene_cn_karyoplot.R` | Group paralogous genes, count copies per sample, combine into a copy-number table, compute CV, group/visualise variable genes |
| 7 | `07_orf_analysis.sh`, `07_pseudogene.py` | AUGUSTUS ORF prediction and CPC2 coding-capacity on high-CN genes; identify processed pseudogenes |
| 8 | `08_sequence_alignment.sh` | Collate and align protein (MUSCLE) and genic DNA (Clustal Omega) sequences |
| 9 | `09_gene_cn_hap.sh`, `09_gene_cn_hap.py` | Haplotype-aware repeat of the gene copy-number analysis |

Python files that bundle several steps expose them as subcommands, e.g.
`python 06_gene_cn.py cv-histo`. Run `python <file>.py --help` to list them.

## Requirements

Command-line tools (on PATH unless set in `config.sh`):
SEDEF, samtools, bedtools, minimap2, seqtk, bioawk, GNU parallel, AGAT
(`agat_*.pl`), agptools, AUGUSTUS, gffread, CPC2, MUSCLE, Clustal Omega.

Python 3 packages: pandas, numpy, matplotlib, seaborn, scipy, gffutils.

R packages: karyoploteR, GenomicRanges, data.table, RColorBrewer.

This pipeline consumes the scaffolded assemblies and AGP files produced by an
upstream RagTag scaffolding step, and repeat-masking BED files from an upstream
masking step; point `AGP_INPUT_PATH` and `REPEAT_INPUT_PATH` at those outputs.

## Configuration

Edit `config.sh`. Key variables:

- Tools: `SEDEF_DIR`, `GFFREAD`, `CPC2`, `AUGUSTUS_SPECIES`.
- Reference: `REF_GENOME`, `REF_FAI`, `CYTOBANDS`, `GENE_GFF3`, `GENE_BED`,
  `GENE_FA`, `GENE_STRAND_BED`.
- Inputs: `GENOMES_DIR`, `AGP_INPUT_PATH`, `REPEAT_INPUT_PATH`, `GAP_DIR`,
  `SAMPLE_LIST`, `SAMPLE_POP`.
- Compute: `JOBS`, `SEDEF_THREADS`.

## Running

Edit `config.sh`, then run the core processing chain:

```bash
bash run_all.sh
```

`run_all.sh` runs the main bash phases (which call the needed Python sub-steps)
in order. Visualization, statistics, and the ORF/alignment steps that require
manual gene selection are listed (commented) at the bottom of `run_all.sh`; run
them individually as needed. Recommended full order:

```bash
bash    01_sd_detection_preprocessing.sh
bash    02_sd_mapping_filtering.sh
Rscript 03_sd_karyoplot.R              # optional
bash    03_sd_stats.sh                 # optional
python  03_sd_plots.py boxplot         # optional
python  03_sd_plots.py stacked-bar     # optional
bash    04_sd_liftover.sh
bash    05_gene_mapping_filtering.sh
python  05_gene_filter.py repeat-histo # optional QC
bash    06_gene_cn.sh
python  06_gene_cn.py cv-histo         # optional plots
python  06_gene_cn.py cv-group
python  06_gene_cn.py kpp-hprc-histo
Rscript 06_gene_cn_karyoplot.R         # optional
bash    07_orf_analysis.sh             # high-CN genes (manual selection)
python  07_pseudogene.py
bash    08_sequence_alignment.sh
bash    09_gene_cn_hap.sh
python  09_gene_cn_hap.py dist         # optional plot
```

## Notes

- Some thread counts (`-j`) were tuned per step in the original workflow and are
  kept as-is; `JOBS` / `SEDEF_THREADS` in `config.sh` cover the main ones.
- Phase 7 (ORF analysis) operates on a manually chosen set of high-copy-number
  genes; review and adjust the gene list before running it.

## Citation and method adaptation

Parts of this workflow were developed based on methodological concepts described in:

Vollger, Mitchell R., et al. "Segmental duplications and their variation in a complete human genome." Science 376.6588 (2022): eabj6965.
Jeong, Hyeonsoo, et al. "Structural polymorphism and diversity of human segmental duplications." Nature genetics 57.2 (2025): 390-401.
