suppressPackageStartupMessages({library(lidR); library(terra); library(data.table); library(sf)})
argv <- commandArgs(trailingOnly = FALSE)
script_file <- sub('^--file=', '', grep('^--file=', argv, value = TRUE)[1L])
source(file.path(dirname(normalizePath(script_file)), 'RasterCommon.R'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop('Usage: VerticalStructureMetrics.R <input_folder> <output_folder> <max_height_file> <prefix> <grid_dir>')
input_folder <- args[1]; output_folder <- args[2]; maxheight_file <- args[3]; prefix <- args[4]
grid <- wc_load_grid(args[5]); dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
hglobal <- as.numeric(readLines(maxheight_file, warn = FALSE)[1]); if (!is.finite(hglobal) || hglobal < 0) stop('Invalid global canopy-height reference')
pts <- wc_las_points(input_folder, grid, nonground_over_1 = FALSE)
# The vertical structure domain includes non-ground vegetation down to Z=0.
# H/ENL/VCI: [0, site TCH]; UCI: [0, 3 m]; NRD: [0, 3 m).
# Out-of-domain points are removed BEFORE evaluating a metric.
shannon_metrics <- function(z, upper, bin_width = 1) {
  z <- z[is.finite(z) & z >= 0 & z <= upper]
  if (!length(z) || upper < 2 * bin_width) return(c(H = NA_real_, ENL1 = NA_real_, ENL2 = NA_real_))
  nbin <- as.integer(ceiling(upper / bin_width))
  idx <- pmin(nbin, as.integer(floor(z / bin_width)) + 1L)
  n <- tabulate(idx, nbins = nbin)
  p <- n[n > 0] / sum(n)
  H <- -sum(p * log(p))
  c(H = H, ENL1 = exp(H), ENL2 = 1 / sum(p ^ 2))
}
safe_vci <- function(z, upper, bin_width) {
  z <- z[is.finite(z) & z >= 0 & z <= upper]
  if (length(z) < 2L || !is.finite(upper) || upper <= bin_width) return(NA_real_)
  tryCatch(as.numeric(lidR::VCI(z, upper, by = bin_width)), error = function(e) NA_real_)
}
nrd <- function(z) {
  z <- z[is.finite(z) & z >= 0 & z < 3]
  if (!length(z)) return(NA_real_)
  sum(z >= 0.5) / length(z)
}
if (nrow(pts)) {
  stat <- pts[, {
    s <- shannon_metrics(Z, hglobal)
    list(H = unname(s['H']), ENL1 = unname(s['ENL1']), ENL2 = unname(s['ENL2']),
         VCI = safe_vci(Z, hglobal, 1), UCI = safe_vci(Z, 3, 0.4), NRD = nrd(Z))
  }, by = cell]
} else stat <- data.table(cell = integer(), H = numeric(), ENL1 = numeric(), ENL2 = numeric(), VCI = numeric(), UCI = numeric(), NRD = numeric())
# ENL1, VCI, H, ENL2 deliberately retain missing cells; UCI and NRD use NA->0.
fill <- c(H = NA_real_, ENL1 = NA_real_, ENL2 = NA_real_, VCI = NA_real_, UCI = 0, NRD = 0)
outputs <- list()
for (metric in names(fill)) {
  r <- wc_save_metric(grid, stat$cell, stat[[metric]], file.path(output_folder, paste0(prefix, '_', metric, '.tif')), fill[[metric]], metric)
  outputs[[metric]] <- r
  wc_png(r, file.path(output_folder, paste0(prefix, '_', metric, '.png')), metric)
}
# All spatial summary statistics come from the SAME buffered, final TIFF grid.
summary <- as.data.frame(lapply(outputs, wc_mean), check.names = FALSE)
utils::write.table(summary, file.path(output_folder, paste0(prefix, '_vertical_structure_metrics.txt')), row.names = FALSE, quote = FALSE, sep = '\t')
cat('[VERTICAL] H,ENL1,ENL2,VCI domain [0,', hglobal, '], UCI [0,3], NRD [0,3); Classification!=2; only UCI/NRD NA->0\n', sep = '')
