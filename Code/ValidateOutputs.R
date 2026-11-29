# Hard-stop QA on every production run, with header/coverage audit CSVs.
suppressPackageStartupMessages({library(terra); library(sf); library(lidR)})
argv <- commandArgs(trailingOnly = FALSE)
script_file <- sub('^--file=', '', grep('^--file=', argv, value = TRUE)[1L])
source(file.path(dirname(normalizePath(script_file)), 'RasterCommon.R'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) stop('Usage: ValidateOutputs.R <results_dir> <processed_dir> <grid_dir> <prefix> <nOfElements> <voxel_size> <height_cutoff_or_empty>')
result_dir <- args[1]; processed_dir <- args[2]; grid_dir <- args[3]
prefix <- args[4]; n_elements <- args[5]; voxel <- args[6]; height_cutoff <- args[7]
ref1 <- wc_load_grid(grid_dir, 1)
ref05 <- wc_load_grid(grid_dir, 0.5)
zero_fill <- c('TopCanopyHeight', 'MeanCanopyHeight', 'CanopyHeightCoV', 'CanopyDensity', 'CanopyRugosity', 'CanopyOccupancy', 'RelativeLocalOccupancy', 'UCI', 'NRD')
gap_fill <- c('GapFraction_points', 'GapFraction_voxels', 'DeepGapFraction_points', 'DeepGapFraction_voxels')
na_preserved <- c('H', 'ENL1', 'ENL2', 'VCI', 'CHM', 'CHM_05')
metric_names <- c(zero_fill, gap_fill, na_preserved)
dtm_names <- c('DTM', 'DTM_05')
stopifnot(length(metric_names) + length(dtm_names) == 21L)
expected_paths <- c(file.path(result_dir, paste0(prefix, '_', setdiff(metric_names, c('CHM', 'CHM_05')), '.tif')),
                    file.path(result_dir, c('CHM.tif', 'CHM_05.tif', 'DTM.tif', 'DTM_05.tif')))
missing <- expected_paths[!file.exists(expected_paths)]
if (length(missing)) stop('Missing required production raster(s): ', paste(basename(missing), collapse = ', '))
extra <- setdiff(list.files(result_dir, pattern = '\\.tif$', full.names = TRUE, ignore.case = TRUE), expected_paths)
if (length(extra)) stop('Unexpected/stale TIFF(s) in fresh output directory: ', paste(basename(extra), collapse = ', '))

same_geometry <- function(a, b) {
  if (terra::nrow(a) != terra::nrow(b) || terra::ncol(a) != terra::ncol(b)) return(FALSE)
  if (any(abs(terra::res(a) - terra::res(b)) > 1e-7)) return(FALSE)
  if (any(abs(c(terra::xmin(a), terra::xmax(a), terra::ymin(a), terra::ymax(a)) -
              c(terra::xmin(b), terra::xmax(b), terra::ymin(b), terra::ymax(b))) > 1e-6)) return(FALSE)
  a_crs <- wc_crs_from_terra(a)
  b_crs <- wc_crs_from_terra(b)
  (wc_crs_missing(a_crs) && wc_crs_missing(b_crs)) || (!wc_crs_missing(a_crs) && !wc_crs_missing(b_crs) && isTRUE(a_crs == b_crs))
}

rows <- list()
for (path in expected_paths) {
  suffix <- if (basename(path) %in% c('DTM.tif', 'DTM_05.tif', 'CHM.tif', 'CHM_05.tif')) tools::file_path_sans_ext(basename(path)) else {
    stem <- paste0(prefix, '_')
    substring(tools::file_path_sans_ext(basename(path)), nchar(stem) + 1L)
  }
  grid <- if (suffix %in% c('DTM_05', 'CHM_05')) ref05 else ref1
  r <- wc_read_tif(path, grid$crs_authority)
  if (terra::nlyr(r) != 1L) stop('Not a single band GeoTIFF: ', basename(path))
  if (!same_geometry(r, grid$raster)) stop('CRS/grid/alignment mismatch: ', basename(path))
  val <- terra::values(r, mat = FALSE)
  if (!suffix %in% dtm_names && any(is.finite(val[!grid$permitted]))) stop('Finite pixel in excluded polygon boundary/outside: ', basename(path))
  if (suffix %in% c(zero_fill, gap_fill) && any(!is.finite(val[grid$permitted]))) stop('Unfilled NA/NaN in active polygon core: ', basename(path))
  if (suffix %in% gap_fill && any(!val[grid$permitted] %in% c(0, 1))) stop('Gap raster not binary: ', basename(path))
  if (suffix == 'RelativeLocalOccupancy' && any(val[grid$permitted] < 0 | val[grid$permitted] > 100)) stop('Invalid relative local occupancy')
  if (suffix == 'CanopyOccupancy' && any(val[grid$permitted] < 0 | abs(val[grid$permitted] - round(val[grid$permitted])) > 1e-4)) stop('Invalid voxel count')
  if (suffix %in% c('CHM', 'CHM_05') && any(val[is.finite(val)] < -1e-5)) stop('CHM contains a negative normalized canopy height: ', basename(path))
  if (suffix %in% c('UCI', 'VCI', 'NRD') && any(val[is.finite(val)] < -1e-5 | val[is.finite(val)] > 1.00001)) stop('Value outside [0,1]: ', suffix)
  valid <- val[is.finite(val)]
  data_type <- terra::datatype(r)
  if (!identical(data_type, 'FLT4S')) stop('Unexpected GeoTIFF datatype; expected Float32: ', basename(path), ' = ', data_type)
  rows[[length(rows) + 1L]] <- data.frame(
    Raster = basename(path), Metric = suffix, Resolution_X = terra::res(r)[1L], Resolution_Y = terra::res(r)[2L],
    Rows = terra::nrow(r), Columns = terra::ncol(r), XMin = terra::xmin(r), XMax = terra::xmax(r),
    YMin = terra::ymin(r), YMax = terra::ymax(r),
    CRS = wc_crs_label(wc_crs_from_terra(r)),
    CRS_WKT = if (identical(grid$crs_authority, 'LOCAL')) '' else terra::crs(r), DataType = data_type, NoData_Flag = paste(terra::NAflag(r), collapse = ';'),
    Inside_Core_Cells = grid$n, Core_Valid_Cells = sum(is.finite(val[grid$permitted])),
    Core_NA_Cells = sum(!is.finite(val[grid$permitted])), Outside_Finite_Cells = sum(is.finite(val[!grid$permitted])),
    Min = if (length(valid)) min(valid) else NA_real_, Max = if (length(valid)) max(valid) else NA_real_,
    Mean_Valid = if (length(valid)) mean(valid) else NA_real_, stringsAsFactors = FALSE
  )
  cat('[QA PASS] ', basename(path), ' | core valid=', sum(is.finite(val[grid$permitted])), '/', grid$n,
      ' | resolution=', paste(terra::res(r), collapse = 'x'), ' | CRS=', rows[[length(rows)]]$CRS, '\n', sep = '')
}

# Raster gap percentage must reproduce the published TXT summary (2dp rounding).
gap_txt <- file.path(result_dir, paste0(prefix, '_gappines_metrics.txt'))
if (!file.exists(gap_txt)) stop('Gap summary TXT was not created')
gap_summary <- utils::read.table(gap_txt, header = TRUE, sep = '', check.names = FALSE)
if (nrow(gap_summary) != 1L) stop('Gap summary must have exactly one row')
for (key in gap_fill) {
  percent_name <- paste0(key, '_percent')
  if (!percent_name %in% names(gap_summary)) stop('Gap summary missing ', percent_name)
  p <- file.path(result_dir, paste0(prefix, '_', key, '.tif'))
  rv <- terra::values(terra::rast(p), mat = FALSE)
  actual <- round(100 * mean(rv[ref1$permitted]), 2)
  if (!is.finite(actual) || abs(actual - as.numeric(gap_summary[[percent_name]][1])) > 0.011) stop('Gap TXT/raster discrepancy for ', key)
}

# Scientific consistency: full voxel condition implies point-count condition,
# and full voxels need at least nOfElements point returns each.
for (kind in c('GapFraction', 'DeepGapFraction')) {
  get_values <- function(which) terra::values(terra::rast(file.path(result_dir, paste0(prefix, '_', kind, '_', which, '.tif'))), mat = FALSE)
  point_gap <- get_values('points')[ref1$permitted]
  voxel_gap <- get_values('voxels')[ref1$permitted]
  if (any(point_gap > voxel_gap)) stop('Gap invariance violated: point-gap exceeds voxel-gap for ', kind)
}
n_min <- suppressWarnings(as.integer(n_elements))
if (!is.finite(n_min) || n_min < 1L) stop('Invalid QA nOfElements')
density_values <- terra::values(terra::rast(file.path(result_dir, paste0(prefix, '_CanopyDensity.tif'))), mat = FALSE)[ref1$permitted]
occupancy_values <- terra::values(terra::rast(file.path(result_dir, paste0(prefix, '_CanopyOccupancy.tif'))), mat = FALSE)[ref1$permitted]
if (any(occupancy_values * n_min > density_values + 1e-4)) stop('Occupancy/CanopyDensity point-count conservation violated')
cat('[QA PASS] Voxel-gap/point-gap relation and occupancy-point-count conservation.\n')

# Verify output LAZ exists and its CRS matches the source grid (not just DTM).
clouds <- list.files(processed_dir, pattern = '\\.(las|laz)$', full.names = TRUE, ignore.case = TRUE)
if (length(clouds) != 1L) stop('Expected exactly one final normalized LAS/LAZ in Processed, got ', length(clouds))
if (file.info(clouds)$size <= 0) stop('Normalized LAS/LAZ is empty')
normalized_header <- lidR::readLASheader(clouds[[1L]])
normalized_crs <- tryCatch(sf::st_crs(normalized_header), error = function(e) sf::NA_crs_)
reference_crs <- wc_crs_from_terra(ref1$raster)
if (wc_crs_missing(normalized_crs) != wc_crs_missing(reference_crs)) stop('Normalized LAS CRS presence differs from final GeoTIFF CRS')
if (!wc_crs_missing(normalized_crs) && !isTRUE(normalized_crs == reference_crs)) stop('Normalized LAS CRS differs from final GeoTIFF CRS')
# WILDCARD_MANUAL_EPSG_PATCH_V1: assert that all 21 output grids and processed LAZ use the requested override.
manual_epsg_qa <- trimws(Sys.getenv("WILDCARD_MANUAL_EPSG", ""))
if (nzchar(manual_epsg_qa)) {
  required_crs <- sf::st_crs(manual_epsg_qa)
  if (wc_crs_missing(reference_crs) || !isTRUE(reference_crs == required_crs)) {
    stop("MANUAL_EPSG=", manual_epsg_qa, " does not match 1m/0.5m raster CRS: ", wc_crs_label(reference_crs))
  }
  if (wc_crs_missing(normalized_crs) || !isTRUE(normalized_crs == required_crs)) {
    stop("MANUAL_EPSG=", manual_epsg_qa, " does not match processed LAS CRS: ", wc_crs_label(normalized_crs))
  }
  cat("[QA PASS] MANUAL_EPSG=", manual_epsg_qa, " applies to all 21 rasters and the processed LAS\n", sep = "")
}
cat('[QA PASS] Processed LAS CRS: ', wc_crs_label(normalized_crs), '\n', sep = '')
result <- do.call(rbind, rows)
utils::write.csv(result, file.path(result_dir, 'raster_metadata.csv'), row.names = FALSE, na = '')
params <- data.frame(Parameter = c('Source_preprocessed_LAS', 'Polygon_inward_buffer_m', 'Buffered_cell_inclusion', 'Deep_gap_threshold_m',
                                   'NGP_threshold_m', 'Vertical_structure_min_height_m', 'nOfElements', 'Homogenization_voxel',
                                   'Max_normalized_height', 'Grid_1m_core_cells', 'Grid_05m_core_cells', 'Zero_fill_metrics',
                                   'One_fill_gap_metrics', 'NA_preserved_metrics', 'DTM_boundary_exception', 'Raster_dtype', 'Raster_nodata',
                                   'Raster_compression', 'Source_CRS_authority'),
                     Value = c(basename(clouds), '1', 'Pixel centre inside inward-buffered polygon', '1', '1', '0', n_elements, voxel,
                               if (nzchar(height_cutoff)) height_cutoff else 'disabled', as.character(ref1$n), as.character(ref05$n),
                               paste(zero_fill, collapse = ','), paste(gap_fill, collapse = ','), paste(na_preserved, collapse = ','),
                               'DTM.tif and DTM_05.tif unbuffered', 'Float32', '-9999', 'LZW', ref1$crs_authority), stringsAsFactors = FALSE)
utils::write.table(params, file.path(result_dir, 'processing_parameters.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
cat('[QA SUCCESS] Verified 21 required GeoTIFFs, grid geometry, CRS, core masks, NoData conventions, raster/gap summaries.\n')
