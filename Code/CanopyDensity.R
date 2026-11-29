suppressPackageStartupMessages({library(lidR); library(terra); library(data.table); library(sf)})
argv <- commandArgs(trailingOnly = FALSE)
script_file <- sub('^--file=', '', grep('^--file=', argv, value = TRUE)[1L])
source(file.path(dirname(normalizePath(script_file)), 'RasterCommon.R'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop('Usage: CanopyDensity.R <input_folder> <output_folder> <max_height_file> <prefix> <grid_dir>')
input_folder <- args[1]; output_folder <- args[2]; maxheight_file <- args[3]; prefix <- args[4]
grid <- wc_load_grid(args[5]); dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
height <- as.numeric(readLines(maxheight_file, warn = FALSE)[1]); if (!is.finite(height)) stop('Invalid max height reference')
pts <- wc_las_points(input_folder, grid, nonground_over_1 = TRUE)
if (nrow(pts)) {
  counts <- pts[, .(density = .N), by = cell]
  pts[, layer := floor(Z)]
  occupied_voxels <- pts[, .(n = .N), by = .(cell, layer)]
  # Preserve original scientific definition: SD across POPULATED voxels only.
  rugosity <- occupied_voxels[, .(rugosity = if (.N > 1L) stats::sd(n) else NA_real_), by = cell]
} else {
  counts <- data.table(cell = integer(), density = numeric())
  rugosity <- data.table(cell = integer(), rugosity = numeric())
}
r_den <- wc_save_metric(grid, counts$cell, counts$density, file.path(output_folder, paste0(prefix, '_CanopyDensity.tif')), 0, 'CanopyDensity')
r_rug <- wc_save_metric(grid, rugosity$cell, rugosity$rugosity, file.path(output_folder, paste0(prefix, '_CanopyRugosity.tif')), 0, 'CanopyRugosity')
# Clumping index remains a text-only active metric; operate on the canonical
# zero-filled top canopy raster so empty cells count as valid core pixels.
chm_top <- wc_read_tif(file.path(output_folder, paste0(prefix, '_TopCanopyHeight.tif')), grid$crs_authority)
hv <- terra::values(chm_top, mat = FALSE); hv <- hv[is.finite(hv)]
clumping <- NA_real_
if (length(hv) && height > 0) {
  gaps <- vapply(seq(0, height, by = 1), function(h) mean(hv < h), numeric(1))
  gaps <- gaps[is.finite(gaps) & gaps > 0]
  if (length(gaps)) clumping <- log(mean(gaps)) / mean(log(gaps))
}
summary <- data.frame(AvgClumpingIndex = clumping, AvgCanopyDensity = wc_mean(r_den), CanopyRugosity = wc_mean(r_rug))
utils::write.table(summary, file.path(output_folder, paste0(prefix, '_CanopyDensityMetrics.txt')), row.names = FALSE, quote = FALSE, sep = '\t')
wc_png(r_den, file.path(output_folder, paste0(prefix, '_CanopyDensity.png')), 'Canopy Density (points / m2)')
wc_png(r_rug, file.path(output_folder, paste0(prefix, '_CanopyRugosity.png')), 'Canopy Rugosity (populated 1m voxel counts)')
