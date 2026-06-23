# conda activate Rplot_chr

# =============================================================================
# Input file paths
# =============================================================================

# --- Section 1: SD karyoplot (all samples) ---
REF_FAI <- "CHM13Y.fa.fai"
CYTOBANDS <- "chm13v2.0_cytobands_allchrs.bed"
SD_INTER_BEDGRAPH <- "SD_frequency/inter_coverage_with_filename.bedgraph"
SD_INTRA_BEDGRAPH <- "SD_frequency/intra_coverage_with_filename.bedgraph"
SD_OUTPUT_PDF <- "SD_frequency/combined_karyoplot_heatmap_new.pdf"

# --- Section 2: Korean-specific SD karyoplot ---
KS_REF_FAI <- "CHM13Y.fa.fai"
KS_CYTOBANDS <- "chm13v2.0_cytobands_allchrs.bed"
KS_INTER_BEDGRAPH <- "SD_Korean_specific/inter_coverage_with_filename.bedgraph"
KS_INTRA_BEDGRAPH <- "SD_Korean_specific/intra_coverage_with_filename.bedgraph"
KS_OUTPUT_PDF <- "SD_Korean_specific/Korean_specific_combined_karyoplot_heatmap.pdf"


# =============================================================================
# Section 1: SD karyoplot (all samples)
# =============================================================================

# Load required packages
library(karyoploteR)
library(GenomicRanges)
library(data.table)
library(RColorBrewer)

# Function to check memory usage
monitor_memory <- function(step) {
  mem <- system("free -m", intern = TRUE)
  cat(sprintf("Memory usage at %s:\n%s\n", step, mem[2]))
}

# Print warnings immediately
options(warn = 1)

# 1. Load genome file (CHM13Y.fa.fai)
monitor_memory("Before loading genome")
fai <- fread(REF_FAI, select = c(1, 2), col.names = c("chr", "length"))
fai <- fai[chr %in% paste0("chr", 1:22)] # chr1~chr22 only
custom_genome <- toGRanges(data.frame(chr = fai$chr, start = 1, end = fai$length))
rm(fai)
gc()
monitor_memory("After loading genome")

# 2. Create color palettes
color_gradient_inter <- colorRampPalette(c("grey", "#000000"))(100)
color_gradient_intra <- colorRampPalette(c("grey", "#000000"))(100)

# Color mapping by cytoband stain value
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

# 3. Load and process BedGraph and additional data
# Inter BedGraph
monitor_memory("Before loading Inter")
inter_bedgraph <- fread(SD_INTER_BEDGRAPH,
                        select = c(1, 2, 3, 4),
                        col.names = c("chr", "start", "end", "depth"))
inter_bedgraph <- inter_bedgraph[chr %in% paste0("chr", 1:22)]
inter_gr <- GRanges(seqnames = inter_bedgraph$chr,
                    ranges = IRanges(start = inter_bedgraph$start + 1, end = inter_bedgraph$end),
                    depth = inter_bedgraph$depth)
# Validate data
cat("Inter GRanges check: NA in depth?", any(is.na(inter_gr$depth)), "\n")
rm(inter_bedgraph)
gc()
monitor_memory("After loading Inter")

# Intra BedGraph
monitor_memory("Before loading Intra")
intra_bedgraph <- fread(SD_INTRA_BEDGRAPH,
                        select = c(1, 2, 3, 4),
                        col.names = c("chr", "start", "end", "depth"))
intra_bedgraph <- intra_bedgraph[chr %in% paste0("chr", 1:22)]
intra_gr <- GRanges(seqnames = intra_bedgraph$chr,
                    ranges = IRanges(start = intra_bedgraph$start + 1, end = intra_bedgraph$end),
                    depth = intra_bedgraph$depth)
# Validate data
cat("Intra GRanges check: NA in depth?", any(is.na(intra_gr$depth)), "\n")
rm(intra_bedgraph)
gc()
monitor_memory("After loading Intra")

# Load chm13v2.0_cytobands_allchrs.bed
monitor_memory("Before loading cytobands")
cytobands <- fread(CYTOBANDS,
                   select = c(1, 2, 3, 5),
                   col.names = c("chr", "start", "end", "stain"))
# Validate stain values and map colors
cytobands$color <- unlist(stain_colors[cytobands$stain])
cytobands$color[is.na(cytobands$color)] <- "grey"
cytobands_gr <- GRanges(seqnames = cytobands$chr,
                        ranges = IRanges(start = cytobands$start + 1, end = cytobands$end),
                        stain = cytobands$stain,
                        color = cytobands$color)
# Debug cytobands data
cat("Unique stain values:", unique(cytobands$stain), "\n")
cat("Color assignment check:", head(cytobands$color), "\n")
rm(cytobands)
gc()
monitor_memory("After loading cytobands")

# 4. Generate the plot
# Set plot parameters
pp <- getDefaultPlotParams(plot.type = 1)
pp$data1outmargin <- 15 # reduce margins to minimize top/bottom whitespace
pp$ideogramheight <- 50 # keep thickness
pp$plotbg <- "white"
#pp$ideogramlabels.cex <- 2.0 # chromosome-number label font size.
#pp$leftmargin <- 0.2
#pp$topmargin <- 0.05 # reduce top margin
#pp$bottommargin <- 0.25 # reduce bottom margin
#pp$ideogramend <- 0.9

# Set up the output log file. labels.plotter = NULL means chromosome numbers will be added separately later.
sink("karyoplot_warnings.log", append = FALSE)
pdf(SD_OUTPUT_PDF, width = 12, height = 15)
kp <- plotKaryotype(genome = custom_genome, chromosomes = paste0("chr", 1:22),
                    plot.params = pp, ideogram.plotter = NULL, labels.plotter = NULL)

# cytobands regions
tryCatch({
  kpPlotRegions(kp, data = cytobands_gr, col = cytobands_gr$color, border = NA,
                r0 = -0.1, r1 = 0.1, layer.margin = 0.01)
}, warning = function(w) cat("Cytobands warning:", conditionMessage(w), "\n"))

# Chromosome border lines
tryCatch({
  kpPlotRegions(kp, data = custom_genome, col = NA, border = "black", lwd = 0.5,
                r0 = -0.1, r1 = 0.1)
}, warning = function(w) cat("Border warning:", conditionMessage(w), "\n"))

# Inter heatmap (above chromosome, spaced)
tryCatch({
  kpHeatmap(kp, data = inter_gr, y = inter_gr$depth, colors = color_gradient_inter,
            r0 = 0.15, r1 = 0.3) # below chromosome, with spacing
}, warning = function(w) cat("Inter heatmap warning:", conditionMessage(w), "\n"))
## Add a black border (box) around the heatmap
#kpRect(kp, chr = kp$chromosomes, x0 = 1, x1 = as.numeric(kp$chromosome.lengths[kp$chromosomes]), y0 = 0, y1 = 1, r0 = 0.15, r1 = 0.3, col = NA, border = "black")

# Intra heatmap (below chromosome, spaced)
tryCatch({
  kpHeatmap(kp, data = intra_gr, y = intra_gr$depth, colors = color_gradient_intra,
            r0 = -0.3, r1 = -0.15) # above chromosome, with spacing
}, warning = function(w) cat("Intra heatmap warning:", conditionMessage(w), "\n"))
## Add a black border (box) around the heatmap
#kpRect(kp, chr = kp$chromosomes, x0 = 1, x1 = as.numeric(kp$chromosome.lengths[kp$chromosomes]), y0 = 0, y1 = 1, r0 = -0.3, r1 = -0.15, col = NA, border = "black")


# Chromosome-number labels
kpText(kp,
       chr = paste0("chr", 1:22),
       x = 0,               # chromosome start point
       y = 0.5,             # exact center of chromosome thickness
       labels = paste0("chr", 1:22),
       cex = 1.5,           # now it will really get bigger.
       pos = 2,             # place text to the left of the point
       offset = 2,          # distance to shift left (larger number moves further left)
       data.panel = "ideogram",
       xpd = TRUE)          # allow drawing outside the region

# 10Mb ticks
tryCatch({
  kpAddBaseNumbers(kp, tick.dist = 10000000, tick.len = 0.3,
                   minor.tick.dist = 5000000, minor.tick.len = 0.15,
                   cex = 0.9, digits = 1, units = "Mb")
}, warning = function(w) cat("Base numbers warning:", conditionMessage(w), "\n"))

# Add legend

# Cytoband Stain legend (unchanged)
# Place the cytoband legend first to make room for the heatmap legend below it.
legend_cytoband_pos <- legend(x = "bottomright", inset = c(0.05, 0.04), title = "Cytoband Stain",
                               fill = unlist(stain_colors),
                               legend = names(stain_colors),
                               cex = 1.2, bty = "n", horiz = FALSE)$rect

# Compute the Y coordinate to place the heatmap legend right below the cytoband legend.
# legend_cytoband_pos$top is the top y of the cytoband legend, $h is its height.
# Since relative plot coordinates are used, add about 0.05 of spacing.
legend_y_start_heatmap <- legend_cytoband_pos$top - (legend_cytoband_pos$h / par("usr")[4]) - 0.05 # below cytoband + a little spacing

# Set the heatmap legend width and height (half of the originals)
legend_width_heatmap <- 0.15 # originally 0.2, so half
legend_height_heatmap <- 0.01 # originally 0.015, so half

# Heatmap legend
  min_inter_depth <- min(inter_gr$depth, na.rm = TRUE)
  max_inter_depth <- max(inter_gr$depth, na.rm = TRUE)
  inter_legend_values <- seq(min_inter_depth, max_inter_depth, length.out = 100)
  inter_legend_colors <- color_gradient_inter[cut(inter_legend_values, breaks = 100, labels = FALSE, include.lowest = TRUE)]

  # The X position can be adjusted to align with the cytoband legend. Here it is computed for right alignment.
  legend_x_right_align <- par("usr")[2] - 0.05 # 0.05 inside the right margin of the plot
  legend_x_inter <- legend_x_right_align - legend_width_heatmap

  rasterImage(as.raster(matrix(inter_legend_colors, nrow=1)),
              xleft = legend_x_inter, ybottom = legend_y_start_heatmap,
              xright = legend_x_inter + legend_width_heatmap, ytop = legend_y_start_heatmap + legend_height_heatmap,
              xpd = TRUE)

  text(x = legend_x_inter, y = legend_y_start_heatmap - 0.005, labels = round(min_inter_depth, 1), adj = c(0, 1), cex = 0.9, xpd = TRUE)
  text(x = legend_x_inter + legend_width_heatmap, y = legend_y_start_heatmap - 0.005, labels = round(max_inter_depth, 1), adj = c(1, 1), cex = 0.9, xpd = TRUE)
  text(x = legend_x_inter + legend_width_heatmap / 2, y = legend_y_start_heatmap + legend_height_heatmap + 0.005, labels = "SD frequency", adj = c(0.5, 0), cex = 1.05, xpd = TRUE)

# Not used, so omitted.
## Intra heatmap legend (placed below the inter legend)
#  min_intra_depth <- min(intra_gr$depth, na.rm = TRUE)
#  max_intra_depth <- max(intra_gr$depth, na.rm = TRUE)
#  intra_legend_values <- seq(min_intra_depth, max_intra_depth, length.out = 100)
#  intra_legend_colors <- color_gradient_intra[cut(intra_legend_values, breaks = 100, labels = FALSE, include.lowest = TRUE)]

#  # Compute the intra legend y position below the inter legend with extra spacing
#  legend_y_intra <- legend_y_start_heatmap - legend_height_heatmap - 0.03 # below inter legend + a little spacing

#  rasterImage(as.raster(matrix(intra_legend_colors, nrow=1)),
#              xleft = legend_x_inter, ybottom = legend_y_intra, # same x position as the inter legend
#              xright = legend_x_inter + legend_width_heatmap, ytop = legend_y_intra + legend_height_heatmap,
#              xpd = TRUE)

#  text(x = legend_x_inter, y = legend_y_intra - 0.005, labels = round(min_intra_depth, 1), adj = c(0, 1), cex = 0.6, xpd = TRUE)
#  text(x = legend_x_inter + legend_width_heatmap, y = legend_y_intra - 0.005, labels = round(max_intra_depth, 1), adj = c(1, 1), cex = 0.6, xpd = TRUE)
#  text(x = legend_x_inter + legend_width_heatmap / 2, y = legend_y_intra + legend_height_heatmap + 0.005, labels = "Intra Depth", adj = c(0.5, 0), cex = 0.7, xpd = TRUE)



# Close the device and the log
dev.off()
sink()

# Clean up memory
rm(inter_gr, intra_gr, cytobands_gr)
gc()
monitor_memory("End of script")


# =============================================================================
# Section 2: Korean-specific SD karyoplot
# =============================================================================

# Load required packages
library(karyoploteR)
library(GenomicRanges)
library(data.table)
library(RColorBrewer)

# Function to check memory usage
monitor_memory <- function(step) {
  mem <- system("free -m", intern = TRUE)
  cat(sprintf("Memory usage at %s:\n%s\n", step, mem[2]))
}

# Print warnings immediately
options(warn = 1)

# 1. Load genome file (CHM13Y.fa.fai)
monitor_memory("Before loading genome")
fai <- fread(KS_REF_FAI, select = c(1, 2), col.names = c("chr", "length"))
fai <- fai[chr %in% paste0("chr", 1:22)] # chr1~chr22 only
custom_genome <- toGRanges(data.frame(chr = fai$chr, start = 1, end = fai$length))
rm(fai)
gc()
monitor_memory("After loading genome")

# 2. Create color palettes
color_gradient_inter <- colorRampPalette(c("grey", "#000000"))(100)
color_gradient_intra <- colorRampPalette(c("grey", "#000000"))(100)

# Color mapping by cytoband stain value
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

# 3. Load and process BedGraph and additional data
# Inter BedGraph
monitor_memory("Before loading Inter")
inter_bedgraph <- fread(KS_INTER_BEDGRAPH,
                        select = c(1, 2, 3, 4),
                        col.names = c("chr", "start", "end", "depth"))
inter_bedgraph <- inter_bedgraph[chr %in% paste0("chr", 1:22)]
inter_gr <- GRanges(seqnames = inter_bedgraph$chr,
                    ranges = IRanges(start = inter_bedgraph$start + 1, end = inter_bedgraph$end),
                    depth = inter_bedgraph$depth)
# Validate data
cat("Inter GRanges check: NA in depth?", any(is.na(inter_gr$depth)), "\n")
rm(inter_bedgraph)
gc()
monitor_memory("After loading Inter")

# Intra BedGraph
monitor_memory("Before loading Intra")
intra_bedgraph <- fread(KS_INTRA_BEDGRAPH,
                        select = c(1, 2, 3, 4),
                        col.names = c("chr", "start", "end", "depth"))
intra_bedgraph <- intra_bedgraph[chr %in% paste0("chr", 1:22)]
intra_gr <- GRanges(seqnames = intra_bedgraph$chr,
                    ranges = IRanges(start = intra_bedgraph$start + 1, end = intra_bedgraph$end),
                    depth = intra_bedgraph$depth)
# Validate data
cat("Intra GRanges check: NA in depth?", any(is.na(intra_gr$depth)), "\n")
rm(intra_bedgraph)
gc()
monitor_memory("After loading Intra")

# Load chm13v2.0_cytobands_allchrs.bed
monitor_memory("Before loading cytobands")
cytobands <- fread(KS_CYTOBANDS,
                   select = c(1, 2, 3, 5),
                   col.names = c("chr", "start", "end", "stain"))
# Validate stain values and map colors
cytobands$color <- unlist(stain_colors[cytobands$stain])
cytobands$color[is.na(cytobands$color)] <- "grey"
cytobands_gr <- GRanges(seqnames = cytobands$chr,
                        ranges = IRanges(start = cytobands$start + 1, end = cytobands$end),
                        stain = cytobands$stain,
                        color = cytobands$color)
# Debug cytobands data
cat("Unique stain values:", unique(cytobands$stain), "\n")
cat("Color assignment check:", head(cytobands$color), "\n")
rm(cytobands)
gc()
monitor_memory("After loading cytobands")

# 4. Generate the plot
# Set plot parameters
pp <- getDefaultPlotParams(plot.type = 1)
pp$data1outmargin <- 15 # reduce margins to minimize top/bottom whitespace
pp$ideogramheight <- 50 # keep thickness
pp$plotbg <- "white"
#pp$topmargin <- 0.05 # reduce top margin
#pp$bottommargin <- 0.25 # reduce bottom margin
#pp$ideogramend <- 0.9

# Set up the output log file
sink("karyoplot_warnings.log", append = FALSE)
pdf(KS_OUTPUT_PDF, width = 12, height = 15)
kp <- plotKaryotype(genome = custom_genome, chromosomes = paste0("chr", 1:22),
                    plot.params = pp, ideogram.plotter = NULL)

# cytobands regions
tryCatch({
  kpPlotRegions(kp, data = cytobands_gr, col = cytobands_gr$color, border = NA,
                r0 = -0.1, r1 = 0.1, layer.margin = 0.01)
}, warning = function(w) cat("Cytobands warning:", conditionMessage(w), "\n"))

# Chromosome border lines
tryCatch({
  kpPlotRegions(kp, data = custom_genome, col = NA, border = "black", lwd = 0.5,
                r0 = -0.1, r1 = 0.1)
}, warning = function(w) cat("Border warning:", conditionMessage(w), "\n"))

# Inter heatmap (above chromosome, spaced)
tryCatch({
  kpHeatmap(kp, data = inter_gr, y = inter_gr$depth, colors = color_gradient_inter,
            r0 = 0.15, r1 = 0.3) # below chromosome, with spacing
}, warning = function(w) cat("Inter heatmap warning:", conditionMessage(w), "\n"))

# Intra heatmap (below chromosome, spaced)
tryCatch({
  kpHeatmap(kp, data = intra_gr, y = intra_gr$depth, colors = color_gradient_intra,
            r0 = -0.3, r1 = -0.15) # above chromosome, with spacing
}, warning = function(w) cat("Intra heatmap warning:", conditionMessage(w), "\n"))

# Chromosome-number labels
kpAddCytobandLabels(kp, labels = paste0("chr", 1:22), srt = 90, cex = 0.8,
                    side = "left", r0 = -0.15)

# 10Mb ticks
tryCatch({
  kpAddBaseNumbers(kp, tick.dist = 10000000, tick.len = 0.3,
                   minor.tick.dist = 5000000, minor.tick.len = 0.15,
                   cex = 0.6, digits = 1, units = "Mb")
}, warning = function(w) cat("Base numbers warning:", conditionMessage(w), "\n"))

# Add legend

# Cytoband Stain legend (unchanged)
# Place the cytoband legend first to make room for the heatmap legend below it.
legend_cytoband_pos <- legend(x = "bottomright", inset = c(0.05, 0.05), title = "Cytoband Stain",
                               fill = unlist(stain_colors),
                               legend = names(stain_colors),
                               cex = 0.8, bty = "n", horiz = FALSE)$rect

# Compute the Y coordinate to place the heatmap legend right below the cytoband legend.
# legend_cytoband_pos$top is the top y of the cytoband legend, $h is its height.
# Since relative plot coordinates are used, add about 0.05 of spacing.
legend_y_start_heatmap <- legend_cytoband_pos$top - (legend_cytoband_pos$h / par("usr")[4]) - 0.05 # below cytoband + a little spacing

# Set the heatmap legend width and height (half of the originals)
legend_width_heatmap <- 0.15 # originally 0.2, so half
legend_height_heatmap <- 0.01 # originally 0.015, so half

# Inter heatmap legend
  min_inter_depth <- min(inter_gr$depth, na.rm = TRUE)
  max_inter_depth <- max(inter_gr$depth, na.rm = TRUE)
  inter_legend_values <- seq(min_inter_depth, max_inter_depth, length.out = 100)
  inter_legend_colors <- color_gradient_inter[cut(inter_legend_values, breaks = 100, labels = FALSE, include.lowest = TRUE)]

  # The X position can be adjusted to align with the cytoband legend. Here it is computed for right alignment.
  legend_x_right_align <- par("usr")[2] - 0.05 # 0.05 inside the right margin of the plot
  legend_x_inter <- legend_x_right_align - legend_width_heatmap

  rasterImage(as.raster(matrix(inter_legend_colors, nrow=1)),
              xleft = legend_x_inter, ybottom = legend_y_start_heatmap,
              xright = legend_x_inter + legend_width_heatmap, ytop = legend_y_start_heatmap + legend_height_heatmap,
              xpd = TRUE)

  text(x = legend_x_inter, y = legend_y_start_heatmap - 0.005, labels = round(min_inter_depth, 1), adj = c(0, 1), cex = 0.6, xpd = TRUE)
  text(x = legend_x_inter + legend_width_heatmap, y = legend_y_start_heatmap - 0.005, labels = round(max_inter_depth, 1), adj = c(1, 1), cex = 0.6, xpd = TRUE)
  text(x = legend_x_inter + legend_width_heatmap / 2, y = legend_y_start_heatmap + legend_height_heatmap + 0.005, labels = "Interchromosomal SD frequency", adj = c(0.5, 0), cex = 0.7, xpd = TRUE)


# Intra heatmap legend (placed below the inter legend)
  min_intra_depth <- min(intra_gr$depth, na.rm = TRUE)
  max_intra_depth <- max(intra_gr$depth, na.rm = TRUE)
  intra_legend_values <- seq(min_intra_depth, max_intra_depth, length.out = 100)
  intra_legend_colors <- color_gradient_intra[cut(intra_legend_values, breaks = 100, labels = FALSE, include.lowest = TRUE)]

  # Compute the intra legend y position below the inter legend with extra spacing
  legend_y_intra <- legend_y_start_heatmap - legend_height_heatmap - 0.03 # below inter legend + a little spacing

  rasterImage(as.raster(matrix(intra_legend_colors, nrow=1)),
              xleft = legend_x_inter, ybottom = legend_y_intra, # same x position as the inter legend
              xright = legend_x_inter + legend_width_heatmap, ytop = legend_y_intra + legend_height_heatmap,
              xpd = TRUE)

  text(x = legend_x_inter, y = legend_y_intra - 0.005, labels = round(min_intra_depth, 1), adj = c(0, 1), cex = 0.6, xpd = TRUE)
  text(x = legend_x_inter + legend_width_heatmap, y = legend_y_intra - 0.005, labels = round(max_intra_depth, 1), adj = c(1, 1), cex = 0.6, xpd = TRUE)
  text(x = legend_x_inter + legend_width_heatmap / 2, y = legend_y_intra + legend_height_heatmap + 0.005, labels = "Intrachromosomal SD frequency", adj = c(0.5, 0), cex = 0.7, xpd = TRUE)



# Close the device and the log
dev.off()
sink()

# Clean up memory
rm(inter_gr, intra_gr, cytobands_gr)
gc()
monitor_memory("End of script")
