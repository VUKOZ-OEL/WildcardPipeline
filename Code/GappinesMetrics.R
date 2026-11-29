suppressPackageStartupMessages({library(lidR); library(terra); library(data.table); library(sf)})
argv <- commandArgs(trailingOnly = FALSE)
script_file <- sub('^--file=', '', grep('^--file=', argv, value = TRUE)[1L])
source(file.path(dirname(normalizePath(script_file)), 'RasterCommon.R'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) stop('Usage: GappinesMetrics.R <input_folder> <output_folder> <max_height_file> <prefix> <nOfElements> <grid_dir>')
input_folder <- args[1]; output_folder <- args[2]; maxheight_file <- args[3]; prefix <- args[4]
if (!grepl('^[0-9]+$', args[5])) stop('nOfElements must be a positive integer')
min_points <- as.integer(args[5]); if (is.na(min_points) || min_points < 1L) stop('Invalid nOfElements')
grid <- wc_load_grid(args[6]); dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
max_height <- as.numeric(readLines(maxheight_file, warn = FALSE)[1]); if (!is.finite(max_height)) stop('Invalid max height reference')
threshold_gap <- max_height * 0.25
pts <- wc_las_points(input_folder, grid, nonground_over_1 = TRUE)
# A zero is placed only where the existing definition recognizes enough points;
# all other buffered polygon cells (including no-return columns) are gap=1.
non_gap_by_points <- function(points, threshold, min_count) {
  x <- points[Z > threshold, .N, by = cell]
  x[N >= min_count, .(cell, metric = 0)]
}
non_gap_by_voxels <- function(points, threshold, min_count) {
  x <- points[Z > threshold, .(n = .N), by = .(cell, layer = floor(Z))]
  unique(x[n >= min_count, .(cell)])[, metric := 0]
}
if (nrow(pts)) {
  deep_point <- non_gap_by_points(pts, 1, min_points)
  gap_point <- non_gap_by_points(pts, threshold_gap, min_points)
  deep_vox <- non_gap_by_voxels(pts, 1, min_points)
  gap_vox <- non_gap_by_voxels(pts, threshold_gap, min_points)
} else {
  blank <- data.table(cell = integer(), metric = numeric())
  deep_point <- gap_point <- deep_vox <- gap_vox <- blank
}
products <- list(DeepGapFraction_voxels = deep_vox, GapFraction_voxels = gap_vox,
                 DeepGapFraction_points = deep_point, GapFraction_points = gap_point)
percent <- list()
for (suffix in names(products)) {
  p <- products[[suffix]]
  r <- wc_save_metric(grid, p$cell, p$metric, file.path(output_folder, paste0(prefix, '_', suffix, '.tif')), 1, suffix)
  vals <- terra::values(r, mat = FALSE); vals <- vals[is.finite(vals)]
  if (!length(vals) || any(!vals %in% c(0, 1))) stop('Non-binary or empty gap raster: ', suffix)
  percent[[paste0(suffix, '_percent')]] <- round(100 * mean(vals), 2)
  wc_png(r, file.path(output_folder, paste0(prefix, '_', suffix, '.png')), suffix, limits = c(0, 1))
}
summary <- as.data.frame(percent, check.names = FALSE)
utils::write.table(summary, file.path(output_folder, paste0(prefix, '_gappines_metrics.txt')), row.names = FALSE, quote = FALSE, sep = '\t')
cat('[GAP] DeepGap=Z>1m, GapFraction=Z>0.25*siteTCH, input NGP=Classification!=2 & Z>1m; point/voxel definitions unchanged; core cells=', grid$n, '\n', sep = '')
