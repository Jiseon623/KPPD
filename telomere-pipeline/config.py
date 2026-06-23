"""
config.py — default settings for the Python steps of the telomere pipeline.

Every Python script imports its defaults from here, and each one also accepts
command-line arguments so you can override any path without editing this file.
Edit the values below to change the project-wide defaults.

The grouping rules below drive the colours and markers in the plot.
"""

# --- File names shared across steps ------------------------------------------
# Combined CSV produced by 02_merge.sh.
MERGED_CSV = "tmp.csv"
# Per-chromosome paired table produced by 03_pair.py.
PAIRED_CSV = "telomere.csv"
# Input used by 06_summary.py. See the README note: this defaults to a separate
# file name kept from the original workflow; point it at PAIRED_CSV if you did
# not create a chr-only file.
SUMMARY_INPUT_CSV = "telomere_chr.csv"
SUMMARY_OUTPUT_CSV = "telomere_summary.csv"
# Output prefix for the plot (".png" and ".pdf" are appended).
PLOT_PREFIX = "telomere_violin_separated_with_arrowheads"

# --- Chromosome classification (used by 06_summary.py) -----------------------
# metacentric / submetacentric chromosomes
NONACRO = ["chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
           "chr9", "chr10", "chr11", "chr12", "chr16", "chr17", "chr18",
           "chr19", "chr20"]
# acrocentric chromosomes
ACRO = ["chr13", "chr14", "chr15", "chr21", "chr22"]
# sex chromosomes
SEX = ["chrX", "chrY"]

# --- Plot grouping--------------------------------
# Visual styles for the two display groups.
GROUP_STYLES = {
    "black": {"face": "#F2CCCC", "edge": "#C00000", "point": "#C00000"},
    "red":   {"face": "#D2DCEF", "edge": "#1F4E9E", "point": "#1F4E9E"},
}


def classify_group(sample):
    """Map a sample name to a display group, or None to exclude it.

    black = HPRC + CHM13Y  (sample names starting with C, H or N)
    red   = KPP  + KPPT2T  (K... names ending in T, 1 or 2)
    """
    if sample.startswith(("C", "H", "N")):
        return "black"
    if sample.startswith("K") and sample.endswith(("T", "1", "2")):
        return "red"
    return None


def is_arrowhead(sample, group):
    """Whether to draw the filled arrowhead marker that highlights a subset.

    black group -> CHM13Y only   (names starting with C)
    red   group -> KPPT2T only   (K... names ending in T)
    """
    if group == "black":
        return sample.startswith("C")
    if group == "red":
        return sample.startswith("K") and sample.endswith("T")
    return False


# Legend entries: (label, group, marker_style) where marker_style is
# "open" (hollow circle) or "filled" (solid arrowhead).
LEGEND = [
    ("HPRC + CHM13Y", "black", "open"),
    ("CHM13Y only",   "black", "filled"),
    ("KPP + KPPT2T",  "red",   "open"),
    ("KPPT2T only",   "red",   "filled"),
]
