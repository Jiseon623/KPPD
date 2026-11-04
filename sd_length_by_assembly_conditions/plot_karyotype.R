#!/usr/bin/env Rscript
# mamba activate sd_diff
#
# plot_karyotype.R — sd_diff.py 결과(gained / lost BED)를 CHM13 ideogram 위에 그린다 (karyoploteR).
#
# 그림 1 (per_sample)   : comparison 하나에 대해 4 샘플의 gained(빨강) / lost(파랑) 을 샘플별 트랙으로.
#                          같은 자리에 빨간 막대가 4줄 다 있으면 "위치가 정해진" gained.
# 그림 2 (per_condition): 샘플 간 공통(>=N 샘플) gained 를 comparison 별 트랙으로 → depth 효과와
#                          HiC 효과가 같은 자리에 있는지 눈으로 비교.
# 배경 트랙              : 30x 에서 이미 SD 로 불린 영역(support >= k)의 밀도 → gained 가 기존 SD
#                          근처(경계 확장)인지, 전혀 새로운 자리인지 보인다.
#
# 사용:
#   Rscript plot_karyotype.R --outdir sd_diff_intra --prefix intra \
#           --genome chm13v2.0.chrom.sizes --control 30x \
#           --compare 30x_hic,40x,40x_hic,50x,50x_hic \
#           --samples KPPD129,KPPD130,KPPD131,KPPD132 [--min-samples 4] [--chrs chr1,chr2]
#
# genome 파일: chrom<TAB>length (fai 도 됨). CHM13 은 karyoploteR 내장 genome 이 아니므로
# GRanges 로 직접 만든다. cytoband 는 없으므로 ideogram 은 단색.

suppressPackageStartupMessages({
  library(optparse)
  library(GenomicRanges)
  library(karyoploteR)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--outdir", type = "character", help = "sd_diff.py --out 디렉토리"),
  make_option("--prefix", type = "character", default = "intra", help = "sd_diff.py --sd-type"),
  make_option("--genome", type = "character", help = "chrom sizes (chrom<TAB>length)"),
  make_option("--control", type = "character", default = "30x"),
  make_option("--compare", type = "character", default = "30x_hic,40x,40x_hic,50x,50x_hic"),
  make_option("--samples", type = "character", default = "KPPD129,KPPD130,KPPD131,KPPD132"),
  make_option("--min-samples", type = "integer", default = 4, dest = "min_samples", help = "샘플 간 공통 기준 (기본 4 = 전원)"),
  make_option("--k-call", type = "integer", default = 2, dest = "k_call",
              help = "배경 트랙: control support >= 이 값인 영역"),
  make_option("--chrs", type = "character", default = NULL, help = "그릴 chrom 목록 (콤마). 기본: genome 파일 순서 전체"),
  make_option("--min-len", type = "integer", default = 0, dest = "min_len", help = "이 길이 미만 영역은 그리지 않음"),
  make_option("--gained-only", action = "store_true", default = FALSE, dest = "gained_only",
              help = "lost 는 그리지 않고 gained 만 (트랙 전체 높이를 gained 에 사용)"),
  make_option("--skip-shared", action = "store_true", default = FALSE, dest = "skip_shared",
              help = "샘플 간 공통 그림(그림 2) 생략 (sd_diff.py --no-shared 로 돌린 경우)")
)))
stopifnot(!is.null(opt$outdir), !is.null(opt$genome))

compare <- strsplit(opt$compare, ",")[[1]]
samples <- strsplit(opt$samples, ",")[[1]]
figdir <- file.path(opt$outdir, "figures")
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# ---- genome (GRanges of chromosome lengths) --------------------------------
gsz <- read.table(opt$genome, sep = "\t", stringsAsFactors = FALSE)[, 1:2]
colnames(gsz) <- c("chr", "len")
if (!is.null(opt$chrs)) gsz <- gsz[gsz$chr %in% strsplit(opt$chrs, ",")[[1]], ]
genome_gr <- GRanges(gsz$chr, IRanges(1, gsz$len))
seqlevels(genome_gr) <- gsz$chr

# ---- BED reader (없거나 비어 있으면 빈 GRanges) ----------------------------
read_bed <- function(path, min_len = 0) {
  if (!file.exists(path) || file.info(path)$size == 0) return(GRanges())
  d <- read.table(path, sep = "\t", stringsAsFactors = FALSE, comment.char = "#")
  gr <- GRanges(d[, 1], IRanges(d[, 2] + 1, d[, 3]))          # BED 0-based → 1-based
  if (ncol(d) >= 4) mcols(gr)$score <- d[, 4]
  gr <- gr[width(gr) >= min_len]
  gr[seqnames(gr) %in% seqlevels(genome_gr)]
}

# 배경: control 조건에서 support >= k_call 인 SD (샘플 합집합)
ctrl_sd <- do.call(c, lapply(samples, function(s) {
  gr <- read_bed(file.path(opt$outdir, "support", sprintf("%s.%s.%s.support.bed", opt$prefix, s, opt$control)))
  if (length(gr) && !is.null(mcols(gr)$score)) gr[mcols(gr)$score >= opt$k_call] else gr
}))
ctrl_sd <- reduce(ctrl_sd)

pp <- getDefaultPlotParams(plot.type = 1)
pp$data1height <- 400; pp$ideogramheight <- 20; pp$topmargin <- 60; pp$leftmargin <- 0.12

# ---- 그림 1: comparison 별, 샘플 트랙 ---------------------------------------
for (cmp in compare) {
  pdf(file.path(figdir, sprintf("%s.karyo.%s_vs_%s.per_sample.pdf", opt$prefix, opt$control, cmp)),
      width = 14, height = 2 + 0.5 * length(gsz$chr))
  kp <- plotKaryotype(genome = genome_gr, plot.type = 1, plot.params = pp,
                      main = if (opt$gained_only)
                               sprintf("%s SD gained in %s relative to %s  (red = gained, grey = %s SD density)",
                                       opt$prefix, cmp, opt$control, opt$control)
                             else sprintf("%s SD: %s vs %s  (red = gained, blue = lost, grey = %s SD density)",
                                          opt$prefix, opt$control, cmp, opt$control), cex = 0.8)
  kpAddBaseNumbers(kp, tick.dist = 20e6, cex = 0.5)
  n <- length(samples)
  # 위쪽 20%: 배경 SD 밀도
  kpPlotDensity(kp, data = ctrl_sd, r0 = 0.82, r1 = 1.0, col = "#d0d0d0", border = NA, window.size = 1e6)
  kpAddLabels(kp, labels = paste0(opt$control, " SD"), r0 = 0.82, r1 = 1.0, cex = 0.5, label.margin = 0.01)
  for (i in seq_along(samples)) {
    s <- samples[i]
    r0 <- (i - 1) / n * 0.8; r1 <- i / n * 0.8
    g <- read_bed(file.path(opt$outdir, "diff", sprintf("%s.%s.%s_vs_%s.gained.bed", opt$prefix, s, opt$control, cmp)), opt$min_len)
    l <- read_bed(file.path(opt$outdir, "diff", sprintf("%s.%s.%s_vs_%s.lost.bed", opt$prefix, s, opt$control, cmp)), opt$min_len)
    if (opt$gained_only) {
      # gained 만: 트랙 전체 높이 사용
      if (length(g)) kpPlotRegions(kp, data = g, r0 = r0 + 0.01, r1 = r1 - 0.01, col = "#c0392b", border = "#c0392b")
    } else {
      # 한 트랙을 위/아래로 나눠 gained 는 위 절반, lost 는 아래 절반
      if (length(g)) kpPlotRegions(kp, data = g, r0 = r0 + (r1 - r0) / 2, r1 = r1 - 0.01, col = "#c0392b", border = "#c0392b")
      if (length(l)) kpPlotRegions(kp, data = l, r0 = r0 + 0.01, r1 = r0 + (r1 - r0) / 2, col = "#2a78d6", border = "#2a78d6")
    }
    kpAddLabels(kp, labels = s, r0 = r0, r1 = r1, cex = 0.6, label.margin = 0.01)
    kpAbline(kp, h = r0, col = "#eeeeee", r0 = 0, r1 = 1)
  }
  dev.off()
}

# ---- 그림 2: 샘플 간 공통(>= min_samples) gained / lost 를 comparison 트랙으로 ----------
for (direction in if (opt$skip_shared) character(0) else c("gained", "gained_strict", "lost", "1to2", "1to2_slop")) {
  pdf(file.path(figdir, sprintf("%s.karyo.shared_ge%d.%s.pdf", opt$prefix, opt$min_samples, direction)),
      width = 14, height = 2 + 0.5 * length(gsz$chr))
  kp <- plotKaryotype(genome = genome_gr, plot.type = 1, plot.params = pp,
                      main = sprintf("%s SD %s in >= %d samples, by comparison (vs %s)",
                                     opt$prefix, direction, opt$min_samples, opt$control), cex = 0.8)
  kpAddBaseNumbers(kp, tick.dist = 20e6, cex = 0.5)
  kpPlotDensity(kp, data = ctrl_sd, r0 = 0.82, r1 = 1.0, col = "#d0d0d0", border = NA, window.size = 1e6)
  kpAddLabels(kp, labels = paste0(opt$control, " SD"), r0 = 0.82, r1 = 1.0, cex = 0.5, label.margin = 0.01)
  n <- length(compare)
  col <- if (startsWith(direction, "gained")) "#c0392b" else if (startsWith(direction, "1to2")) "#5b2a86" else "#2a78d6"
  for (i in seq_along(compare)) {
    cmp <- compare[i]
    r0 <- (i - 1) / n * 0.8; r1 <- i / n * 0.8
    gr <- read_bed(file.path(opt$outdir, "shared", sprintf("%s.%s_vs_%s.%s.ge%d.bed",
                                                           opt$prefix, opt$control, cmp, direction, opt$min_samples)), opt$min_len)
    if (length(gr)) kpPlotRegions(kp, data = gr, r0 = r0 + 0.01, r1 = r1 - 0.01, col = col, border = col)
    kpAddLabels(kp, labels = cmp, r0 = r0, r1 = r1, cex = 0.6, label.margin = 0.01)
    kpAbline(kp, h = r0, col = "#eeeeee", r0 = 0, r1 = 1)
  }
  dev.off()
}
# ---- 그림 3: detection profile (both / hic_only / depth_only / synergy) 를 샘플 트랙으로 ----
prof_col <- c(both = "#7b3294", hic_only = "#c0392b", depth_only = "#2a78d6", synergy = "#eda100")
prof_files <- file.path(opt$outdir, "profile", sprintf("%s.%s.profile.bed", opt$prefix, samples))
if (!opt$skip_shared && any(file.exists(prof_files))) {
  pdf(file.path(figdir, sprintf("%s.karyo.profile.pdf", opt$prefix)), width = 14, height = 2 + 0.5 * length(gsz$chr))
  kp <- plotKaryotype(genome = genome_gr, plot.type = 1, plot.params = pp,
                      main = sprintf("%s SD not in %s: purple = both (HiC ~ depth), red = HiC only, blue = depth only, orange = synergy",
                                     opt$prefix, opt$control), cex = 0.8)
  kpAddBaseNumbers(kp, tick.dist = 20e6, cex = 0.5)
  kpPlotDensity(kp, data = ctrl_sd, r0 = 0.82, r1 = 1.0, col = "#d0d0d0", border = NA, window.size = 1e6)
  kpAddLabels(kp, labels = paste0(opt$control, " SD"), r0 = 0.82, r1 = 1.0, cex = 0.5, label.margin = 0.01)
  n <- length(samples)
  for (i in seq_along(samples)) {
    r0 <- (i - 1) / n * 0.8; r1 <- i / n * 0.8
    gr <- read_bed(prof_files[i], opt$min_len)
    if (length(gr) && !is.null(mcols(gr)$score)) {
      cats <- names(prof_col); h <- (r1 - r0 - 0.02) / length(cats)
      for (j in seq_along(cats)) {                       # 범주마다 얇은 줄 하나씩
        g <- gr[mcols(gr)$score == cats[j]]
        if (length(g)) kpPlotRegions(kp, data = g, r0 = r0 + 0.01 + (j - 1) * h, r1 = r0 + 0.01 + j * h,
                                     col = prof_col[j], border = prof_col[j])
      }
    }
    kpAddLabels(kp, labels = samples[i], r0 = r0, r1 = r1, cex = 0.6, label.margin = 0.01)
    kpAbline(kp, h = r0, col = "#eeeeee", r0 = 0, r1 = 1)
  }
  dev.off()
}
# ---- 그림 4: hap 상태 전이 ---------------------------------------------------------
# 샘플마다 3 줄:  (위) 30x 의 hap 상태  (가운데) 비교군의 hap 상태  (아래) 1->2 전이 (빨강) + 0->2 (주황)
#   hap 상태 색: 연보라 = 한쪽 hap 에만 SD, 진보라 = 두 hap 모두 SD
#   → 위 줄에서 연보라였던 자리가 가운데 줄에서 진보라로 바뀌고, 아래 줄에 빨간 표시가 붙으면
#     "한쪽 hap 에만 있던 SD 가 두 hap 모두에서 조립됐다" 는 것이 그 자리에서 직접 보인다.
state_col <- c("1" = "#c9b3e0", "2" = "#5b2a86")
trans_col <- c("1->2" = "#c0392b", "0->2" = "#e67e22")
read_hapstate <- function(path) {                      # 4열 = state 문자열
  gr <- read_bed(path, opt$min_len)
  if (length(gr) && !is.null(mcols(gr)$score)) mcols(gr)$score <- as.character(mcols(gr)$score)
  gr
}
for (cmp in compare) {
  hs_files <- file.path(opt$outdir, "hapstate", sprintf("%s.%s.%s.hapstate.bed", opt$prefix, samples, cmp))
  if (!any(file.exists(hs_files))) next
  pdf(file.path(figdir, sprintf("%s.karyo.hapstate.%s_vs_%s.pdf", opt$prefix, opt$control, cmp)),
      width = 14, height = 2.5 + 0.6 * length(gsz$chr))
  kp <- plotKaryotype(genome = genome_gr, plot.type = 1, plot.params = pp,
                      main = sprintf("%s SD haplotype state: %s (top) -> %s (middle); bottom: 1->2 red, 0->2 orange.  light = one hap, dark = both haps",
                                     opt$prefix, opt$control, cmp), cex = 0.75)
  kpAddBaseNumbers(kp, tick.dist = 20e6, cex = 0.5)
  n <- length(samples)
  for (i in seq_along(samples)) {
    s <- samples[i]
    r0 <- (i - 1) / n; r1 <- i / n; h <- (r1 - r0 - 0.02) / 3
    ctrl <- read_hapstate(file.path(opt$outdir, "hapstate", sprintf("%s.%s.%s.hapstate.bed", opt$prefix, s, opt$control)))
    cmpg <- read_hapstate(file.path(opt$outdir, "hapstate", sprintf("%s.%s.%s.hapstate.bed", opt$prefix, s, cmp)))
    tr   <- read_hapstate(file.path(opt$outdir, "hapstate", sprintf("%s.%s.%s_vs_%s.transition.bed", opt$prefix, s, opt$control, cmp)))
    # 아래 줄: 전이
    for (k in names(trans_col)) {
      g <- tr[mcols(tr)$score == k]
      if (length(g)) kpPlotRegions(kp, data = g, r0 = r0 + 0.01, r1 = r0 + 0.01 + h, col = trans_col[k], border = trans_col[k])
    }
    # 가운데 줄: 비교군 상태, 위 줄: 30x 상태 (state 1 을 먼저 그리고 2 를 덮어 그림)
    for (k in c("1", "2")) {
      g <- cmpg[mcols(cmpg)$score == k]
      if (length(g)) kpPlotRegions(kp, data = g, r0 = r0 + 0.01 + h, r1 = r0 + 0.01 + 2 * h, col = state_col[k], border = state_col[k])
      g <- ctrl[mcols(ctrl)$score == k]
      if (length(g)) kpPlotRegions(kp, data = g, r0 = r0 + 0.01 + 2 * h, r1 = r1 - 0.01, col = state_col[k], border = state_col[k])
    }
    kpAddLabels(kp, labels = s, r0 = r0, r1 = r1, cex = 0.6, label.margin = 0.01)
    for (j in 1:3)                                    # 줄 이름 (아래부터 1->2, 비교군, 30x)
      kpAddLabels(kp, labels = c("1->2", cmp, opt$control)[j], r0 = r0 + 0.01 + (j - 1) * h, r1 = r0 + 0.01 + j * h,
                  cex = 0.35, label.margin = 0.05)
    kpAbline(kp, h = r0, col = "#eeeeee", r0 = 0, r1 = 1)
  }
  dev.off()
}
cat("saved karyotype plots to", figdir, "\n")
