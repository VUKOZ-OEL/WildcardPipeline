suppressPackageStartupMessages({library(lidR); library(terra); library(data.table); library(sf)})
argv <- commandArgs(trailingOnly = FALSE)
script_file <- sub('^--file=', '', grep('^--file=', argv, value = TRUE)[1L])
source(file.path(dirname(normalizePath(script_file)), 'RasterCommon.R'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) stop('Usage: CanopyVolumeMetrics.R <input_folder> <output_folder> <max_height_file> <prefix> <nOfElements> <grid_dir>')
input_folder <- args[1]; output_folder <- args[2]; maxheight_file <- args[3]; prefix <- args[4]
if (!grepl('^[0-9]+$', args[5])) stop('nOfElements must be a positive integer')
min_points <- as.integer(args[5]); if (is.na(min_points) || min_points < 1L) stop('Invalid nOfElements')
grid <- wc_load_grid(args[6]); dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
height <- as.numeric(readLines(maxheight_file, warn = FALSE)[1]); if (!is.finite(height)) stop('Invalid site height reference')
pts <- wc_las_points(input_folder, grid, nonground_over_1 = TRUE)
if (nrow(pts)) {
  pts[, layer := floor(Z)]
  vox <- pts[, .(n = .N), by = .(cell, layer)]
  full <- vox[n >= min_points, .(full_voxels = .N), by = cell]
  local <- vox[, .(local_layers = as.integer(max(layer) + 1L)), by = cell]
  stat <- merge(local, full, by = 'cell', all.x = TRUE, sort = FALSE)
  stat[is.na(full_voxels), full_voxels := 0L]
  stat[, relative_local := ifelse(local_layers > 0L, pmin(100, full_voxels * 100 / local_layers), 0)]
} else stat <- data.table(cell = integer(), local_layers = integer(), full_voxels = integer(), relative_local = numeric())
# Missing cells and columns without a full voxel are explicitly zero.
r_occ <- wc_save_metric(grid, stat$cell, stat$full_voxels, file.path(output_folder, paste0(prefix, '_CanopyOccupancy.tif')), 0, 'CanopyOccupancy')
r_rel <- wc_save_metric(grid, stat$cell, stat$relative_local, file.path(output_folder, paste0(prefix, '_RelativeLocalOccupancy.tif')), 0, 'RelativeLocalOccupancy')
summary <- data.frame(AvgCanopyOccupancy = wc_mean(r_occ), AvgRelativeLocalOccupancy = wc_mean(r_rel))
utils::write.table(summary, file.path(output_folder, paste0(prefix, '_CanopyVolumeMetrics.txt')), row.names = FALSE, quote = FALSE, sep = '\t')
wc_png(r_occ, file.path(output_folder, paste0(prefix, '_CanopyOccupancy.png')), 'Canopy Occupancy (full voxels / column)')
wc_png(r_rel, file.path(output_folder, paste0(prefix, '_RelativeLocalOccupancy.png')), 'Relative Local Occupancy (%)', limits = c(0, 100))
cat('[OCCUPANCY] min_points=', min_points, ', local denominator=highest POPULATED 1m layer (floor(maxZ)+1)\n', sep = '')
