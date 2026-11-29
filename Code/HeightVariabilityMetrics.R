suppressPackageStartupMessages({library(lidR); library(terra); library(raster); library(data.table); library(sf)})
argv <- commandArgs(trailingOnly = FALSE)
script_file <- sub('^--file=', '', grep('^--file=', argv, value = TRUE)[1L])
source(file.path(dirname(normalizePath(script_file)), 'RasterCommon.R'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop('Usage: HeightVariabilityMetrics.R <input_folder> <output_folder> <prefix> <max_height_file> <grid_dir>')
input_folder <- args[1]; output_folder <- args[2]; prefix <- args[3]; maxheight_file <- args[4]
grid <- wc_load_grid(args[5]); dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
maxheight <- as.numeric(readLines(maxheight_file, warn = FALSE)[1]); if (!is.finite(maxheight)) stop('Invalid site height reference')
pts <- wc_las_points(input_folder, grid, nonground_over_1 = TRUE)
cv <- function(z) {if (length(z) < 2L || mean(z) <= 0) return(NA_real_); stats::sd(z) / mean(z)}
stat <- if (nrow(pts)) pts[, .(top = wc_quantile98(Z), avg = mean(Z), cov = cv(Z)), by = cell] else data.table(cell = integer(), top = numeric(), avg = numeric(), cov = numeric())
r_top <- wc_save_metric(grid, stat$cell, stat$top, file.path(output_folder, paste0(prefix, '_TopCanopyHeight.tif')), 0, 'TopCanopyHeight')
r_avg <- wc_save_metric(grid, stat$cell, stat$avg, file.path(output_folder, paste0(prefix, '_MeanCanopyHeight.tif')), 0, 'MeanCanopyHeight')
r_cov <- wc_save_metric(grid, stat$cell, stat$cov, file.path(output_folder, paste0(prefix, '_CanopyHeightCoV.tif')), 0, 'CanopyHeightCoV')
# The saved 1 m CHM is the authoritative p2r() surface for RumpleIndex.
chm_path <- file.path(output_folder, 'CHM.tif')
if (!file.exists(chm_path)) stop('CHM.tif not found for RumpleIndex: ', chm_path)
chm <- raster::raster(wc_read_tif(chm_path, grid$crs_authority))
rumple <- if (any(is.finite(raster::values(chm)))) tryCatch(lidR::rumple_index(chm, na.rm = TRUE), error = function(e) {warning('RumpleIndex failed: ', conditionMessage(e)); NA_real_}) else NA_real_
values_top <- terra::values(r_top, mat = FALSE)
top_canopy_rugosity <- stats::sd(values_top[is.finite(values_top)])
summary <- data.frame(MaxCanopyHeight = maxheight,
                      '98thPercentileMaxHeight' = wc_quantile98(pts$Z),
                      RumpleIndex = rumple, TopCanopyRugosity = top_canopy_rugosity,
                      AvgTopCanopyHeight = wc_mean(r_top), AvgMeanCanopyHeight = wc_mean(r_avg),
                      AvgCanopyHeightCoV = wc_mean(r_cov), check.names = FALSE)
utils::write.table(summary, file.path(output_folder, paste0(prefix, '_HeightVariabilityMetrics.txt')), row.names = FALSE, quote = FALSE, sep = '\t')
grDevices::png(file.path(output_folder, paste0(prefix, '_TopCanopyHeight_hist.png')), width = 1000, height = 800)
graphics::hist(terra::values(r_top, mat = FALSE)[grid$permitted], main = 'Top Canopy Height Histogram', xlab = 'Height (m)')
grDevices::dev.off()
wc_png(r_top, file.path(output_folder, paste0(prefix, '_TopCanopyHeight.png')), 'Top Canopy Height (m)')
wc_png(r_avg, file.path(output_folder, paste0(prefix, '_MeanCanopyHeight.png')), 'Mean Canopy Height (m)')
wc_png(r_cov, file.path(output_folder, paste0(prefix, '_CanopyHeightCoV.png')), 'Canopy Height CoV')
cat('[HEIGHT] Site-wide point Q98 (after boundary exclusion): ', summary[['98thPercentileMaxHeight']], '\n', sep = '')
