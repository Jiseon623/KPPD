# conda activate Rplot_chr

# Load required packages
library(karyoploteR)
library(GenomicRanges)
library(data.table)
library(RColorBrewer)

# Input/output paths (edit to match your environment)
REF_FAI <- "CHM13Y.fa.fai"
CYTOBANDS <- "chm13v2.0_cytobands_allchrs.bed"
GENE_CV_GROUPED <- "gene_copy_number_variation/combined_gene_copy_number_filtered_cv_grouped.csv"
OUTPUT_PDF <- "gene_copy_number_variation/combined_gene_copy_number_filtered_cv_grouped_new.pdf"
WARN_LOG <- "karyoplot_warnings.log"

# 1. Load custom genome (CHM13Y.fa.fai)
fai <- fread(REF_FAI, select = c(1, 2), col.names = c("chr", "length"))
fai <- fai[chr %in% paste0("chr", 1:22)] # chr1~chr22 only
custom_genome <- toGRanges(data.frame(chr = fai$chr, start = 1, end = fai$length))
rm(fai)
gc()

# 2. Load and process cytobands
stain_colors <- list(
  "gneg" = "white",
  "gpos25" = "grey75",
  "gpos50" = "grey50",
  "gpos75" = "grey25",
  "gpos100" = "black",
  "acen" = "red",
  "gvar" = "purple",
  "stalk" = "#00FF00"
)
cytobands <- fread(CYTOBANDS,
                   select = c(1, 2, 3, 5),
                   col.names = c("chr", "start", "end", "stain"))
cytobands$color <- unlist(stain_colors[cytobands$stain])
cytobands$color[is.na(cytobands$color)] <- "grey"
cytobands_gr <- GRanges(seqnames = cytobands$chr,
                        ranges = IRanges(start = cytobands$start + 1, end = cytobands$end),
                        stain = cytobands$stain,
                        color = cytobands$color)
rm(cytobands)
gc()

# 3. Read input CSV file
gene_data <- read.csv(GENE_CV_GROUPED, stringsAsFactors = FALSE)

# Split by group
group_zero <- gene_data[gene_data$Group == "Zero", ]
group_low <- gene_data[gene_data$Group == "Low", ]
group_high <- gene_data[gene_data$Group == "High", ]

# Convert to GenomicRanges objects
gr_zero <- makeGRangesFromDataFrame(group_zero, keep.extra.columns = FALSE)
gr_low <- makeGRangesFromDataFrame(group_low, keep.extra.columns = FALSE)
gr_high <- makeGRangesFromDataFrame(group_high, keep.extra.columns = FALSE)

head(gr_zero)
head(gr_low)
head(gr_high)

length(gr_zero)
length(gr_low)
length(gr_high)

# 4. Generate plot
# Plot parameter setup
pp <- getDefaultPlotParams(plot.type = 1)
pp$data1outmargin <- 60 # margin; controls how close the position values below the chromosome sit to the ideogram.
pp$ideogramheight <- 10
pp$plotbg <- "white"

# Save as PDF
cairo_pdf(OUTPUT_PDF, width = 12, height = 18)

# Check for and close any existing sink connections
while (sink.number() > 0) sink(file = NULL)

# Set up the output log file
sink(WARN_LOG, append = FALSE)

# Create the plot with karyoploteR
kp <- plotKaryotype(genome = custom_genome, chromosomes = paste0("chr", 1:22),
                    plot.params = pp, ideogram.plotter = NULL)

# Cytoband regions
tryCatch({
  kpPlotRegions(kp, data = cytobands_gr, col = cytobands_gr$color, border = NA,
                r0 = -0.1, r1 = 0.1, layer.margin = 0.01)
}, warning = function(w) cat("Cytobands warning:", conditionMessage(w), "\n"))

# Chromosome border lines
tryCatch({
  kpPlotRegions(kp, data = custom_genome, col = NA, border = "black", lwd = 0.5,
                r0 = -0.1, r1 = 0.1)
}, warning = function(w) cat("Border warning:", conditionMessage(w), "\n"))

# Chromosome number labels
kpAddCytobandLabels(kp, labels = paste0("chr", 1:22), srt = 90, cex = 0.8,
                    side = "left", r0 = -0.15)

# 10Mb ticks (closer to the chromosome)
tryCatch({
  kpAddBaseNumbers(kp, tick.dist = 10000000, tick.len = 0.3,
                   minor.tick.dist = 5000000, minor.tick.len = 0.15,
                   cex = 0.6, digits = 1, units = "Mb")   ##,
#                   r0 = -0.15, r1 = -0.05)
}, warning = function(w) cat("Base numbers warning:", conditionMessage(w), "\n"))

# Density plots (shifted above the chromosome, density computed over 1Mb windows)
kpPlotDensity(kp, data = gr_zero, col = "#FFFFFF", r0 = 0.15, r1 = 0.43, window.size = 1e6, data.panel=1) #, ymax=10)
kpAxis(kp, r0 = 0.15, r1 = 0.43, data.panel=1, cex = 0.6, labels = NA) #, ymin=0, ymax=10)
kpPlotDensity(kp, data = gr_low, col = "#808080", r0 = 0.48, r1 = 0.76, window.size = 1e6, data.panel=1) #, ymax=40)
kpAxis(kp, r0 = 0.48, r1 = 0.76, data.panel=1, cex = 0.6, labels = NA) #, ymin=0, ymax=40)
kpPlotDensity(kp, data = gr_high, col = "#000000", r0 = 0.81, r1 = 1.09, window.size = 1e6, data.panel=1) #, ymax=40)
kpAxis(kp, r0 = 0.81, r1 = 1.09, data.panel=1, cex = 0.6, labels = NA) #, ymin=0, ymax=40)

# Add legends
# Cytoband stain legend
legend_cytoband_pos <- legend(x = "bottomright", inset = c(0.051, 0.05), title = "Cytoband Stain",
                              fill = unlist(stain_colors),
                              legend = names(stain_colors),
                              cex = 0.8, bty = "n", horiz = FALSE)$rect

# Per-group density plot legend
legend_y_start_group <- legend_cytoband_pos$top - (legend_cytoband_pos$h / par("usr")[4]) - 0.05
legend(x = "bottomright", y = legend_y_start_group, title = "Group",
       legend = c("High (9 < CV)", "Low (0 < CV <= 9)", "Zero (CV = 0)"),
       fill = c("#000000", "#808080", "#FFFFFF"),
       cex = 0.8, bty = "n", horiz = FALSE)

# Close PDF device and log
dev.off()
sink()
