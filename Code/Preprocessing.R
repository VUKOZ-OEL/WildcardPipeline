suppressPackageStartupMessages({
  library(lidR)
  library(raster)
  library(terra)
  library(ggplot2)
  library(sf)      # for polygon handling
})

terra::terraOptions(overwrite = TRUE)

main <- function() {
script_arg <- grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)[1L]
source(file.path(dirname(normalizePath(sub('^--file=', '', script_arg))), 'RasterCommon.R'), local = TRUE)

# ---------- Pin native/OpenMP threads ----------
Sys.setenv(
  OMP_NUM_THREADS      = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS      = "1",
  BLIS_NUM_THREADS     = "1",
  OMP_WAIT_POLICY      = "PASSIVE"
)
if (utils::packageVersion("lidR") >= "2.1.0") {
  try(lidR::set_lidr_threads(1L), silent = TRUE)
}

# ---------- Force sequential chunk processing if {future} exists ----------
.old_plan <- NULL
if (requireNamespace("future", quietly = TRUE)) {
  .old_plan <- future::plan()
  future::plan("sequential")
}
.onexit_future <- function() {
  if (!is.null(.old_plan)) try(future::plan(.old_plan), silent = TRUE)
}
on.exit(.onexit_future(), add = TRUE)

# ---------- Memory logger (RSS + R heap) ----------
.memlog <- data.frame(step = character(), rss_MiB = numeric(), r_MiB = numeric(), stringsAsFactors = FALSE)
.as_mb  <- function(x) if (is.na(x)) "NA" else sprintf("%.2f", x)
.mem_used <- function() {
  rss <- NA_real_
  if (file.exists("/proc/self/status")) {
    ln <- grep("^VmRSS:", readLines("/proc/self/status"), value = TRUE)
    if (length(ln)) {
      kb <- suppressWarnings(as.numeric(gsub("[^0-9]", "", ln[1])))
      if (!is.na(kb)) rss <- kb / 1024
    }
  }
  r <- NA_real_
  if (requireNamespace("lobstr", quietly = TRUE)) r <- as.numeric(lobstr::mem_used()) / (1024^2)
  list(rss = rss, r = r)
}
.mem_snap <- function(step) {
  step <- gsub("[\t\r\n]", " ", as.character(step))
  gc()
  u <- tryCatch(.mem_used(), error = function(e) list(rss = NA_real_, r = NA_real_))
  .memlog <<- rbind(.memlog, data.frame(step = step, rss_MiB = u$rss, r_MiB = u$r))
  cat(sprintf("[MEM]\tstep=%s\trss_MiB=%s\tr_MiB=%s\n", step, .as_mb(u$rss), .as_mb(u$r)))
  flush(stdout())
}
dump_memlog <- function() {
  if (exists(".memlog", inherits = FALSE) && nrow(.memlog)) {
    cat("\n===== MEM SUMMARY =====\n")
    write.table(.memlog, file = stdout(), sep = "\t", row.names = FALSE, quote = FALSE)
    cat("=======================\n")
    flush(stdout())
  }
}
on.exit(dump_memlog(), add = TRUE)

# also dump last warnings at end
on.exit({
  ws <- warnings()
  if (!is.null(ws)) {
    cat("\n===== LAST WARNINGS (max 50) =====\n")
    print(utils::tail(ws, 50))
    cat("===================================\n")
  }
}, add = TRUE)

# Set unique chunk-raster output template per product
set_raster_chunk_output <- function(ctg, out_dir, prefix) {
  if (dir.exists(out_dir)) unlink(out_dir, recursive = TRUE, force = TRUE)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  lidR::opt_output_files(ctg) <- file.path(out_dir, paste0(prefix, "_{XLEFT}_{YBOTTOM}_{ID}"))
  ctg
}


# ---------- Args ----------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) stop('Usage: Preprocessing.R <input_folder> <processed_folder> <results_folder> <polygon.shp> <max_height_or_empty> <grid_dir> <original_source_file>')
las_folder_path <- args[1]
processed_folder_path <- args[2]
results_folder_path <- args[3]
polygon_file <- args[4]
max_normalized_height_arg <- trimws(args[5])
grid_dir <- args[6]
original_source_file <- args[7]
if (!file.exists(polygon_file) || !file.exists(original_source_file)) stop('Polygon or original source LAS/LAZ is missing')
use_polygon <- TRUE
local_mode <- FALSE  # Updated from the source LAS before first spatial operation.
crs_code <- sf::NA_crs_
# WILDCARD_MANUAL_EPSG_PATCH_V1: CRS selected in Run.sh; metadata assignment only.
manual_epsg <- trimws(Sys.getenv("WILDCARD_MANUAL_EPSG", ""))
manual_override <- nzchar(manual_epsg)
manual_crs <- if (manual_override) sf::st_crs(manual_epsg) else sf::NA_crs_
if (manual_override && is.na(manual_crs)) stop("Invalid MANUAL_EPSG: ", manual_epsg)

# The extra 20 m exist ONLY for ground classification and construction of the
# normalization DTM. It is not part of the scientific plot or the final LAZ.
TERRAIN_CONTEXT_BUFFER_M <- suppressWarnings(as.numeric(Sys.getenv('TERRAIN_CONTEXT_BUFFER_M', '20')))
if (length(TERRAIN_CONTEXT_BUFFER_M) != 1L || !is.finite(TERRAIN_CONTEXT_BUFFER_M) ||
    TERRAIN_CONTEXT_BUFFER_M < 0) stop('TERRAIN_CONTEXT_BUFFER_M must be a finite, non-negative distance in metres')
cat(sprintf('[TERRAIN CONTEXT] Pre-classification polygon expansion = %.3f m; scientific plot remains unbuffered and original\n', TERRAIN_CONTEXT_BUFFER_M))

max_normalized_height <- NA_real_
if (nzchar(max_normalized_height_arg)) {
  max_normalized_height <- suppressWarnings(as.numeric(max_normalized_height_arg))
  if (length(max_normalized_height) != 1L ||
      !is.finite(max_normalized_height) ||
      max_normalized_height < 0) {
    stop(
      "max_normalized_height must be empty or a finite non-negative number; got: ",
      max_normalized_height_arg
    )
  }
}

if (manual_override) {
  cat("[CRS OVERRIDE] Authoritative run CRS: ", wc_crs_label(manual_crs), ". Source XYZ will NOT be reprojected.\n", sep = "")
} else {
  cat('CRS policy: source LAS/LAZ CRS; missing LAS CRS -> LOCAL unreferenced XY. No manual fallback.\n')
}
if (is.na(max_normalized_height)) cat('Max normalized height: disabled\n') else cat('Max normalized height: ', max_normalized_height, ' metres\n', sep = '')

dir.create(processed_folder_path, showWarnings = FALSE, recursive = TRUE)
dir.create(results_folder_path, showWarnings = FALSE, recursive = TRUE)
.mem_snap('Setup complete')

# Record full public header blocks, as well as CRS labels, in the pipeline log.
log_header <- function(path, label) {
  header <- lidR::readLASheader(path)
  cat('[LAS HEADER START] ', label, ': ', path, '\n', sep = '')
  # Log the entire LASheader object as well as the public header/VLR sections:
  # this preserves a diagnostic record of any available additional header slots.
  cat('[LAS HEADER FULL OBJECT] ', label, '\n', sep = '')
  cat(paste(capture.output(str(header, max.level = 8)), collapse = '\n'), '\n')
  cat('[LAS PUBLIC HEADER BLOCK] ', label, '\n', sep = '')
  cat(paste(capture.output(str(header@PHB, max.level = 6)), collapse = '\n'), '\n')
  cat('[LAS VLR START] ', label, '\n', sep = '')
  cat(paste(capture.output(str(header@VLR, max.level = 5)), collapse = '\n'), '\n')
  cat('[LAS HEADER END] ', label, '\n', sep = '')
  crs <- tryCatch(sf::st_crs(header), error = function(e) sf::NA_crs_)
  cat('[LAS CRS] ', label, ': ', wc_crs_label(crs), '\n', sep = '')
  crs
}
if (manual_override) {
  # The original LAS/LAZ may exceed the old R header reader limits. Never
  # interpret a failed source header read as a missing CRS in override mode.
  # PDAL logs original metadata during homogenization separately.
  cat("[LAS CRS OVERRIDE] Bypassing original-source R header read; source is ", basename(original_source_file), "\n", sep = "")
  raw_header_crs <- manual_crs
} else {
  raw_header_crs <- log_header(original_source_file, 'SOURCE')
}

# Preserve the authoritative source LAS CRS across clip/classify/normalize/retile.
# These operations alter classification or Z, NEVER horizontal numeric coordinates.
# A CRS assignment below is metadata restoration, NOT reprojection.
check_las_crs_checkpoint <- function(path, expected, stage) {
  actual <- tryCatch(sf::st_crs(lidR::readLASheader(path)), error = function(e) {
    stop('[CRS CHECK] Could not inspect LAS header at ', stage, ': ', conditionMessage(e))
  })
  cat('[CRS CHECK] ', stage, ': expected=', wc_crs_label(expected),
      '; actual=', wc_crs_label(actual), '\n', sep = '')
  if (wc_crs_missing(expected)) {
    if (!wc_crs_missing(actual)) stop('[CRS CHECK] LOCAL LAS unexpectedly acquired a projected CRS at ', stage)
  } else if (wc_crs_missing(actual) || !isTRUE(actual == expected)) {
    stop('[CRS CHECK] LAS CRS metadata changed at ', stage, ': expected ',
         wc_crs_label(expected), '; actual ', wc_crs_label(actual),
         '. No coordinate transformation was applied; inspect lidR LAS header writing. ',
         'In particular EPSG:6708 and EPSG:7792 differ in axis order.')
  }
  invisible(TRUE)
}

# ---------- Pick first LAS/LAZ ----------
las_files <- list.files(las_folder_path, pattern = "\\.(las|laz)$", full.names = TRUE)
if (!length(las_files)) stop("No LAS/LAZ in: ", las_folder_path)
las_file  <- las_files[1]
base_name <- basename(las_file)
stem      <- tools::file_path_sans_ext(base_name)
ext       <- tolower(tools::file_ext(base_name))
write_laz <- (ext == "laz")
.mem_snap(paste("Processing file:", las_file))

# ---------- Work dirs + raster tmpdir ----------
work_dir  <- file.path(results_folder_path, ".work", stem)
RESUME    <- as.integer(Sys.getenv("RESUME", "1"))
if (RESUME == 0L && dir.exists(work_dir)) unlink(work_dir, recursive = TRUE, force = TRUE)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
class_dir <- file.path(work_dir, "class")
class_plot_dir <- file.path(work_dir, "class_plot")
norm_dir  <- file.path(work_dir, "norm")
dir.create(class_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(class_plot_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(norm_dir,  showWarnings = FALSE, recursive = TRUE)

run_tag <- paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_", as.integer(Sys.getpid()))
tmpdir  <- file.path(work_dir, paste0("raster_tmp_", run_tag))
dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
raster::rasterOptions(tmpdir = tmpdir, overwrite = TRUE, progress = "text")
.mem_snap(paste("Raster tmpdir:", tmpdir))

cleanup_temp_outputs <- function() {
  if (exists("work_dir") && dir.exists(work_dir)) {
    try(unlink(work_dir, recursive = TRUE, force = TRUE), silent = TRUE)
  }
  if (exists("work_dir")) {
    work_parent <- dirname(work_dir)
    if (dir.exists(work_parent) && length(list.files(work_parent, all.files = FALSE)) == 0L) {
      try(unlink(work_parent, recursive = TRUE, force = TRUE), silent = TRUE)
    }
  }
  if (exists("processed_folder_path") && exists("stem")) {
    leftovers <- Sys.glob(file.path(processed_folder_path, paste0(stem, "_merged*")))
    if (length(leftovers)) {
      try(unlink(leftovers, recursive = TRUE, force = TRUE), silent = TRUE)
    }
  }
  if (exists("results_folder_path")) {
    norm_dtm_tmp <- file.path(results_folder_path, "DTM_unmasked_for_normalization.tif")
    if (file.exists(norm_dtm_tmp)) {
      try(unlink(norm_dtm_tmp, force = TRUE), silent = TRUE)
    }
  }
}
on.exit(cleanup_temp_outputs(), add = TRUE)

build_plot_mask <- function(template_raster, polygon_path, las_crs) {
  polygon <- sf::st_read(polygon_path, quiet = TRUE)
  polygon <- sf::st_make_valid(sf::st_zm(polygon, drop = TRUE, what = 'ZM'))
  polygon <- wc_align_polygon_crs(polygon, las_crs, 'DTM footprint polygon')
  polygon <- sf::st_union(polygon)
  # DTM, including its 0.5m derivative, gets the ORIGINAL, UNBUFFERED plot.
  raster::rasterize(methods::as(polygon, 'Spatial'), template_raster, field = 1, background = NA)
}

format_crs_for_log <- function(crs_obj) {
  if (is.null(crs_obj) || is.na(crs_obj)) return("NA")
  epsg <- tryCatch(crs_obj$epsg, error = function(e) NA_integer_)
  input <- tryCatch(crs_obj$input, error = function(e) NA_character_)
  wkt <- tryCatch(crs_obj$wkt, error = function(e) NA_character_)

  parts <- character(0)
  if (!is.na(epsg)) parts <- c(parts, paste0("EPSG:", epsg))
  if (!is.na(input) && nzchar(input)) parts <- c(parts, paste0("input=", input))
  if (!length(parts) && !is.na(wkt) && nzchar(wkt)) parts <- c(parts, paste0("wkt=", substr(wkt, 1, 160)))
  if (!length(parts)) return("NA")
  paste(parts, collapse = "; ")
}

log_bbox <- function(label, xmin, xmax, ymin, ymax) {
  .mem_snap(sprintf(
    "%s bbox: xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f",
    label, xmin, xmax, ymin, ymax
  ))
}


# ---------- Prepare two distinct spatial domains ----------
# (1) Ground classification + DTM: original plot + temporary 20 m surroundings.
# (2) Normalization, final LAZ, CHM and all metrics: ORIGINAL plot only.
# Work on the already-homogenized LAS/LAZ; never return to the raw point cloud.
if (use_polygon) {
  .mem_snap("Terrain context: reading homogenized LAS and original polygon")
  las_full <- readLAS(las_file)
  if (is.null(las_full) || lidR::is.empty(las_full)) stop('Homogenized LAS is empty before clipping: ', las_file)
  log_header(las_file, 'HOMOGENIZED')
  las_crs_obj <- tryCatch(lidR::st_crs(las_full), error = function(e) NULL)
  if (manual_override) {
    if (wc_crs_missing(las_crs_obj) || !isTRUE(las_crs_obj == manual_crs)) {
      stop("[CRS OVERRIDE] Homogenized LAS CRS does not match MANUAL_EPSG=", manual_epsg,
           "; actual=", wc_crs_label(las_crs_obj),
           ". Verify that the homogenization step used override_srs and a_srs.")
    }
    lidR::st_crs(las_full) <- manual_crs
    las_crs_obj <- manual_crs
    .mem_snap(paste("[CRS OVERRIDE] Using authoritative", manual_epsg, "for polygon transformation, DTM and raster grids"))
  }
  poly <- sf::st_read(polygon_file, quiet = TRUE)
  local_mode <- wc_crs_missing(las_crs_obj)
  if (local_mode) {
    .mem_snap('Source LAS has no usable CRS: LOCAL coordinates with no CRS metadata')
    if (!wc_crs_missing(raw_header_crs)) stop('Source LAS header has a CRS but homogenized LAS lost it; check PDAL metadata forwarding')
  } else {
    .mem_snap(paste('Terrain context: LAS CRS:', wc_crs_label(las_crs_obj)))
    if (wc_crs_missing(raw_header_crs)) stop('Homogenized LAS gained a CRS absent from original source')
    if (!isTRUE(raw_header_crs == las_crs_obj)) stop('CRS changed between source and homogenized LAS')
  }
  poly <- wc_align_polygon_crs(poly, las_crs_obj, 'terrain context and plot polygon')
  wc_check_metre_xy(las_crs_obj)
  crs_code <- las_crs_obj
  poly <- sf::st_make_valid(sf::st_zm(poly, drop = TRUE, what = 'ZM'))
  poly <- suppressWarnings(sf::st_union(poly))
  if (all(sf::st_is_empty(poly))) stop('Plot polygon is empty after geometry repair')
  poly_bb <- sf::st_bbox(poly)
  las_xr <- range(las_full@data$X, na.rm = TRUE)
  las_yr <- range(las_full@data$Y, na.rm = TRUE)
  log_bbox('Terrain context: homogenized LAS', las_xr[1], las_xr[2], las_yr[1], las_yr[2])
  log_bbox('Terrain context: scientific plot', poly_bb['xmin'], poly_bb['xmax'], poly_bb['ymin'], poly_bb['ymax'])
  margins <- c(west = as.numeric(poly_bb['xmin']) - las_xr[1], east = las_xr[2] - as.numeric(poly_bb['xmax']),
               south = as.numeric(poly_bb['ymin']) - las_yr[1], north = las_yr[2] - as.numeric(poly_bb['ymax']))
  cat(sprintf('[TERRAIN CONTEXT] Approximate LAS bbox margins (W/E/S/N) = %.2f/%.2f/%.2f/%.2f m (requested %.2f m)\n',
              margins['west'], margins['east'], margins['south'], margins['north'], TERRAIN_CONTEXT_BUFFER_M))
  if (any(margins < TERRAIN_CONTEXT_BUFFER_M - 0.01))
    cat('[TERRAIN CONTEXT WARN] Homogenized LAS bbox does not cover the complete requested margin in every direction; use available data only\n')

  terrain_poly <- if (TERRAIN_CONTEXT_BUFFER_M > 0) sf::st_buffer(poly, dist = TERRAIN_CONTEXT_BUFFER_M) else poly
  terrain_poly <- sf::st_make_valid(terrain_poly)
  if (all(sf::st_is_empty(terrain_poly))) stop('Temporary terrain-context polygon is empty')
  .mem_snap('Terrain context: clipping homogenized LAS to buffered ground-processing polygon')
  las_context <- lidR::clip_roi(las_full, terrain_poly)
  if (is.list(las_context)) las_context <- do.call(rbind, las_context)
  if (is.null(las_context) || lidR::is.empty(las_context))
    stop('No homogenized points in buffered terrain context; check polygon overlap and CRS')
  rm(las_full); gc()

  # Apply the original pre-terrain SOR settings, but BEFORE clipping to plot.
  .mem_snap('Step 0: pre-terrain SOR on temporary terrain context start')
  before_noise <- lidR::npoints(las_context)
  las_context <- lidR::classify_noise(las_context, algorithm = lidR::sor(k = 15, m = 5))
  las_context <- lidR::filter_poi(las_context, Classification != LASNOISE)
  if (is.null(las_context) || lidR::is.empty(las_context)) stop('Pre-terrain SOR removed every terrain-context point')
  .mem_snap(sprintf('Step 0: terrain-context SOR removed %d points, retained %d',
                    before_noise - lidR::npoints(las_context), lidR::npoints(las_context)))

  # The plot reference is used only for plot-only normalization coverage checks.
  # Ground labels will come from the buffered CSF output, clipped AFTER CSF.
  las_plot <- lidR::clip_roi(las_context, poly)
  if (is.list(las_plot)) las_plot <- do.call(rbind, las_plot)
  if (is.null(las_plot) || lidR::is.empty(las_plot)) stop('No points in original plot after terrain-context SOR')
  plot_reference_n <- lidR::npoints(las_plot)
  clipped_file <- file.path(work_dir, paste0(stem, '_clipped.', ext))
  writeLAS(las_plot, clipped_file)
  check_las_crs_checkpoint(clipped_file, las_crs_obj, 'plot reference after context SOR')

  # This file contains the complete AVAILABLE 20 m surroundings for CSF/DTM.
  terrain_context_file <- file.path(work_dir, paste0(stem, '_terrain_context.', ext))
  writeLAS(las_context, terrain_context_file)
  check_las_crs_checkpoint(terrain_context_file, las_crs_obj, 'terrain context after SOR')
  cat(sprintf('[TERRAIN CONTEXT] After SOR: context=%d points; original plot=%d points; plot-only final output required\n',
              lidR::npoints(las_context), plot_reference_n))
  rm(las_context, las_plot); gc()

  las_file <- clipped_file
  .mem_snap(paste('Terrain context: classification source:', terrain_context_file))
  .mem_snap(paste('Terrain context: plot-only reference:', las_file))
}

# ---------- Tunables (env overrides) ----------
CLASS_CHUNK_M  <- as.numeric(Sys.getenv("CLASS_CHUNK_M",  "300"))
CLASS_BUFFER_M <- as.numeric(Sys.getenv("CLASS_BUFFER_M", "60"))    #30
NORM_CHUNK_M   <- as.numeric(Sys.getenv("NORM_CHUNK_M",   "40"))    #80
NORM_BUFFER_M  <- as.numeric(Sys.getenv("NORM_BUFFER_M",  "10"))    #2
CHM_CHUNK_M    <- as.numeric(Sys.getenv("CHM_CHUNK_M",    "300"))
CHM_BUFFER_M   <- as.numeric(Sys.getenv("CHM_BUFFER_M",   "30"))
NORM_LAZ       <- as.integer(Sys.getenv("NORM_LAZ", "0"))       # 0=LAS (faster), 1=LAZ
DTM_FILL_NA    <- as.integer(Sys.getenv("DTM_FILL_NA", "1"))    # 1=fill isolated NAs
COVERAGE_OK    <- as.numeric(Sys.getenv("COVERAGE_OK", "0.98")) # min coverage to reuse/accept
FORCE_REMERGE  <- as.integer(Sys.getenv("FORCE_REMERGE", "1"))  # manual override for final merge

.mem_snap(sprintf(
  "Chunk params: CLASS=%dm/%dm  NORM=%dm/%dm  CHM=%dm/%dm  NORM_LAZ=%d  FORCE_REMERGE=%d",
  CLASS_CHUNK_M, CLASS_BUFFER_M, NORM_CHUNK_M, NORM_BUFFER_M, CHM_CHUNK_M, CHM_BUFFER_M, NORM_LAZ, FORCE_REMERGE
))

# ---------- Resume helpers ----------
ensure_clean_or_resume <- function(dir, expected_row) {
  meta <- file.path(dir, "_meta.tsv")
  have <- length(list.files(dir, pattern="\\.(las|laz)$", full.names=TRUE)) > 0L
  ok <- FALSE
  if (file.exists(meta)) {
    old <- tryCatch(read.delim(meta, header=TRUE, sep="\t", stringsAsFactors=FALSE), error=function(e) NULL)
    ok <- !is.null(old) && identical(colnames(old), colnames(expected_row)) &&
      all(as.character(old[1,]) == as.character(expected_row[1,]))
  }
  if (have && !ok) {
    unlink(dir, recursive=TRUE, force=TRUE)
    dir.create(dir, recursive=TRUE, showWarnings=FALSE)
  }
  write.table(expected_row, meta, sep="\t", row.names=FALSE, quote=FALSE)
}
las_header_extent <- function(path) {
  h <- lidR::readLASheader(path)
  c(xmin=h@PHB[["Min X"]], xmax=h@PHB[["Max X"]], ymin=h@PHB[["Min Y"]], ymax=h@PHB[["Max Y"]])
}
union_extent_from_headers <- function(files) {
  if (!length(files)) return(rep(NA_real_, 4))
  e <- las_header_extent(files[[1]])
  for (f in files[-1]) {
    ef <- las_header_extent(f)
    e["xmin"] <- min(e["xmin"], ef["xmin"])
    e["xmax"] <- max(e["xmax"], ef["xmax"])
    e["ymin"] <- min(e["ymin"], ef["ymin"])
    e["ymax"] <- max(e["ymax"], ef["ymax"])
  }
  unname(e)
}
extent_area <- function(ext) (ext[2]-ext[1]) * (ext[4]-ext[3])

# Include the terrain-context policy in cache metadata, so RESUME=1 cannot
# accidentally reuse stale plot-only CSF classifications from old runs.
ensure_clean_or_resume(class_dir, data.frame(kind = 'class_context', chunk = CLASS_CHUNK_M,
                                              buffer = CLASS_BUFFER_M, terrain_context = TERRAIN_CONTEXT_BUFFER_M))
ensure_clean_or_resume(class_plot_dir, data.frame(kind = 'class_plot_after_context_CSF',
                                                   terrain_context = TERRAIN_CONTEXT_BUFFER_M, class_chunk = CLASS_CHUNK_M))
ensure_clean_or_resume(norm_dir, data.frame(kind = 'norm_after_context_CSF', chunk = NORM_CHUNK_M,
                                             buffer = NORM_BUFFER_M, terrain_context = TERRAIN_CONTEXT_BUFFER_M))

# ---------- Helper: optional DTM NA fill ----------
fill_dtm_if_needed <- function(dtm_raster, label) {
  if (DTM_FILL_NA == 1L) {
    .mem_snap(paste("Step 1:", label, "progressive fill start"))
    wins <- c(3, 5, 9, 15, 31, 61, 121)
    for (w in wins) {
      na_before <- raster::cellStats(is.na(dtm_raster), stat = "sum")
      if (is.na(na_before) || na_before == 0) break
      dtm_filled <- raster::focal(
        dtm_raster, w = matrix(1, w, w), pad = TRUE,
        fun = function(x, ...) {
          center <- x[ceiling(length(x) / 2)]
          if (!is.na(center)) return(center)
          vals <- x[!is.na(x)]
          if (!length(vals)) return(NA_real_)
          mean(vals)
        }
      )
      dtm_raster <- raster::cover(dtm_raster, dtm_filled)
      na_after <- raster::cellStats(is.na(dtm_raster), stat = "sum")
      .mem_snap(sprintf("%s fill window %dx%d: %d -> %d NA cells", label, w, w, as.integer(na_before), as.integer(na_after)))
      if (is.na(na_after) || na_after == 0 || identical(na_after, na_before)) next
    }
    na_cells <- raster::cellStats(is.na(dtm_raster), stat = "sum")
    .mem_snap(sprintf("%s NA cells after progressive fill: %d", label, as.integer(na_cells)))
    .mem_snap(paste("Step 1:", label, "progressive fill done"))
  } else {
    na_cells <- raster::cellStats(is.na(dtm_raster), stat = "sum")
    .mem_snap(sprintf("%s NA cells (no fill): %d", label, as.integer(na_cells)))
  }
  dtm_raster
}


extend_dtm_to_las_extent <- function(dtm_raster, las_path, pad) {
  src_ext <- las_header_extent(las_path)
  dtm_res <- suppressWarnings(raster::res(dtm_raster))
  pad_use <- suppressWarnings(max(c(pad, dtm_res * 2), na.rm = TRUE))
  if (!is.finite(pad_use)) pad_use <- 0

  target_ext <- raster::extent(
    src_ext[1] - pad_use,
    src_ext[2] + pad_use,
    src_ext[3] - pad_use,
    src_ext[4] + pad_use
  )

  current_ext <- raster::extent(dtm_raster)
  current_vec <- c(current_ext[1], current_ext[2], current_ext[3], current_ext[4])
  target_vec  <- c(target_ext[1],  target_ext[2],  target_ext[3],  target_ext[4])

  .mem_snap(sprintf(
    "Step 1: DTM source LAS extent for normalization: xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f pad=%.3f",
    src_ext[1], src_ext[2], src_ext[3], src_ext[4], pad_use
  ))
  .mem_snap(sprintf(
    "Step 1: DTM extent before normalization extension: xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f",
    current_vec[1], current_vec[2], current_vec[3], current_vec[4]
  ))

  needs_extension <- target_vec[1] < current_vec[1] ||
    target_vec[2] > current_vec[2] ||
    target_vec[3] < current_vec[3] ||
    target_vec[4] > current_vec[4]

  if (isTRUE(needs_extension)) {
    dtm_raster <- raster::extend(dtm_raster, target_ext, value = NA)
    extended_ext <- raster::extent(dtm_raster)
    extended_vec <- c(extended_ext[1], extended_ext[2], extended_ext[3], extended_ext[4])
    .mem_snap(sprintf(
      "Step 1: DTM extended for normalization support: xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f",
      extended_vec[1], extended_vec[2], extended_vec[3], extended_vec[4]
    ))
  } else {
    .mem_snap("Step 1: DTM already covers clipped LAS extent for normalization")
  }

  dtm_raster
}

# The analysis grid is a POLYGON grid, not a point/ground-extent grid. Extend
# the completed 1m DTM extent to the complete original polygon footprint, but
# do not interpolate into unsupported polygon regions. This guarantees that
# no-return core cells outside the LAS point extent still exist as raster cells.
extend_dtm_to_polygon_extent <- function(dtm_raster, polygon_path, las_crs) {
  p <- sf::st_read(polygon_path, quiet = TRUE)
  p <- sf::st_make_valid(sf::st_zm(p, drop = TRUE, what = 'ZM'))
  p <- wc_align_polygon_crs(p, las_crs, 'full polygon grid extent')
  bb <- sf::st_bbox(p)
  ex <- raster::extent(dtm_raster)
  target <- raster::extent(
    min(ex@xmin, as.numeric(bb['xmin'])),
    max(ex@xmax, as.numeric(bb['xmax'])),
    min(ex@ymin, as.numeric(bb['ymin'])),
    max(ex@ymax, as.numeric(bb['ymax']))
  )
  if (target@xmin < ex@xmin || target@xmax > ex@xmax ||
      target@ymin < ex@ymin || target@ymax > ex@ymax) {
    dtm_raster <- raster::extend(dtm_raster, target, value = NA_real_)
    .mem_snap('Expanded canonical 1m DTM grid to FULL polygon extent; new cells deliberately remain NA for terrain')
  }
  dtm_raster
}

# =========================================================
# STEP 1: Classify ground (CSF) & build DTM — CHUNKED
# =========================================================
# CSF receives the buffered, SOR-cleaned homogenized cloud, NOT the plot-only
# source. Retile/normalization will later use classified plot-only LAS files.
ctg <- readLAScatalog(terrain_context_file)
opt_chunk_size(ctg)        <- CLASS_CHUNK_M
opt_chunk_buffer(ctg)      <- CLASS_BUFFER_M
opt_progress(ctg)          <- TRUE
opt_laz_compression(ctg)   <- write_laz
opt_output_files(ctg)      <- file.path(class_dir, "{XLEFT}_{YBOTTOM}_{ID}")
opt_select(ctg)            <- "xyz"
.mem_snap("Step 1: catalog ready for CSF")

class_files <- list.files(class_dir, pattern="\\.(las|laz)$", full.names=TRUE)
if (length(class_files) > 0L) {
  .mem_snap("Step 1: reuse existing classified chunks (compat OK)")
  ctg_class <- readLAScatalog(class_dir)
} else {
  .mem_snap("Step 1: classify_ground(CSF) start")
  ctg_class <- classify_ground(ctg, algorithm = csf())
  gc()
  .mem_snap("Step 1: classify_ground(CSF) done")
}

# Save a plot-only copy of the CLASSIFIED returns, preserving class 2 labels.
# This deliberately happens AFTER CSF was run with the 20 m terrain context.
# Normalization and all downstream scientific calculations must never include
# temporary terrain-context points outside the original polygon.
class_context_files <- sort(list.files(class_dir, pattern = '\\.(las|laz)$', full.names = TRUE, ignore.case = TRUE))
if (!length(class_context_files)) stop('Buffered CSF produced no classified LAZ/LAS files')
class_plot_files <- sort(list.files(class_plot_dir, pattern = '\\.(las|laz)$', full.names = TRUE, ignore.case = TRUE))
if (!length(class_plot_files)) {
  .mem_snap('Step 1: clipping buffered-CSF classified returns BACK to original plot')
  plot_class_n <- 0L
  plot_ground_n <- 0L
  for (i in seq_along(class_context_files)) {
    classified_las <- lidR::readLAS(class_context_files[[i]], select = '*')
    if (is.null(classified_las) || lidR::is.empty(classified_las)) next
    classified_plot <- lidR::clip_roi(classified_las, poly)
    if (is.list(classified_plot)) classified_plot <- do.call(rbind, classified_plot)
    rm(classified_las)
    if (is.null(classified_plot) || lidR::is.empty(classified_plot)) next
    if (!'Classification' %in% names(classified_plot@data)) stop('CSF output lacks Classification column')
    plot_path <- file.path(class_plot_dir, sprintf('classified_plot_%06d.%s', i, ext))
    writeLAS(classified_plot, plot_path)
    check_las_crs_checkpoint(plot_path, las_crs_obj, 'classified plot tile')
    plot_class_n <- plot_class_n + lidR::npoints(classified_plot)
    plot_ground_n <- plot_ground_n + sum(classified_plot@data$Classification == 2L, na.rm = TRUE)
    rm(classified_plot); gc()
  }
  class_plot_files <- sort(list.files(class_plot_dir, pattern = '\\.(las|laz)$', full.names = TRUE, ignore.case = TRUE))
  if (!length(class_plot_files) || plot_class_n < 1L) stop('Buffered CSF produced no classified returns in the original plot')
  # Small LAS coordinate quantization differences at polygon boundaries are
  # possible; significant point loss between context-CSF and plot is not.
  if (abs(plot_class_n - plot_reference_n) > max(5L, 0.001 * plot_reference_n))
    stop(sprintf('Plot-only classified output has %d returns, expected approximately %d from pre-CSF plot reference; check catalog chunk coverage',
                 plot_class_n, plot_reference_n))
  cat(sprintf('[TERRAIN CONTEXT] Classified original plot: %d points, %d class-2 ground; context points excluded from science input\n',
              plot_class_n, plot_ground_n))
  .mem_snap('Step 1: classified plot-only source ready for normalization')
} else {
  .mem_snap('Step 1: reusing plot-only classified files from matching terrain-context policy')
}

# DTM from BUFFERED classified catalog (ground only), minimal attrs
opt_filter(ctg_class) <- "-keep_class 2"
opt_select(ctg_class) <- "xyz"
.mem_snap("Step 1: DTM prep (filter=ground, select=xyz)")

ctg_class <- set_raster_chunk_output(ctg_class, file.path(work_dir, "dtm1m_tiles"), "DTM1m")
.mem_snap("Step 1: grid_terrain(knnidw) start")
dtm <- grid_terrain(ctg_class, res = 1, algorithm = knnidw(k = 10, p = 2))
gc()
.mem_snap("Step 1: grid_terrain(knnidw) done")

if (local_mode) {
  raster::crs(dtm) <- NA_character_
  .mem_snap('Step 1: LOCAL source, DTM left without CRS')
} else {
  raster::crs(dtm) <- las_crs_obj$wkt
  .mem_snap(paste('Step 1: DTM CRS assigned from LAS header:', wc_crs_label(las_crs_obj)))
}

# Extend the unmasked normalization DTM to the full clipped/source LAS extent.
# grid_terrain() builds terrain support from ground points, so its raster extent can be
# slightly smaller than the clipped LAS point extent. Extending before filling prevents
# normalize_height() from seeing edge points outside the DTM raster.
dtm <- extend_dtm_to_las_extent(dtm, las_file, pad = NORM_BUFFER_M)

# Optional: small-hole and edge fill for the 1 m DTM used later
# This also fills NA cells introduced by the normalization-support extension above.
dtm <- fill_dtm_if_needed(dtm, "DTM")
# Important: extending only to point-cloud coordinates would truncate the
# polygon-valid, no-return cells that must become 0 or 1 in metric rasters.
dtm <- extend_dtm_to_polygon_extent(dtm, polygon_file, las_crs_obj)

# Build plot mask for output rasters, but DO NOT mask the DTM used for normalization.
# normalize_height() needs terrain support slightly beyond the exact plot footprint
# because chunks use buffers and edge points would otherwise fall on NA terrain.
plot_mask <- NULL
if (use_polygon) {
  .mem_snap("Step 1: building plot mask for terrain outputs")
  plot_mask <- build_plot_mask(dtm, polygon_file, las_crs_obj)
}

# Save the unmasked DTM and reopen file-backed. This unmasked DTM is used for normalization.
dtm_norm_tif <- file.path(results_folder_path, "DTM_unmasked_for_normalization.tif")
if (file.exists(dtm_norm_tif)) file.remove(dtm_norm_tif)
wc_write_tif(terra::rast(dtm), dtm_norm_tif, crs_authority = if (local_mode) 'LOCAL' else 'LAS_CRS', source_las_crs = las_crs_obj)
dtm <- raster(dtm_norm_tif)
.mem_snap(paste("Step 1: unmasked DTM for normalization written", dtm_norm_tif))

# Prepare masked DTM output for users.
dtm_out <- dtm
if (!is.null(plot_mask)) {
  dtm_out <- raster::mask(dtm_out, plot_mask)
  .mem_snap("Step 1: DTM output masked to plot footprint")
}

dtm_tif <- file.path(results_folder_path, "DTM.tif")
if (file.exists(dtm_tif)) file.remove(dtm_tif)
wc_write_tif(terra::rast(dtm_out), dtm_tif, crs_authority = if (local_mode) 'LOCAL' else 'LAS_CRS', source_las_crs = las_crs_obj)
.mem_snap(paste("Step 1: DTM written", dtm_tif))

wc_png(terra::rast(dtm_out), file.path(results_folder_path, 'DTM.png'), 'Digital Terrain Model (DTM)')
.mem_snap("Step 1: DTM preview PNG")

# ---------- Additional 0.5 m DTM (derived from masked 1 m DTM output) ----------
.mem_snap("Step 1: DTM_05 from DTM output resample start")
dtm05_template <- raster::raster(
  raster::extent(dtm_out),
  res = 0.5,
  crs = raster::crs(dtm_out)
)
dtm05 <- raster::resample(dtm_out, dtm05_template, method = "bilinear")

if (!is.null(plot_mask)) {
  plot_mask_05 <- raster::resample(plot_mask, dtm05, method = "ngb")
  dtm05 <- raster::mask(dtm05, plot_mask_05)
} else {
  dtm05 <- raster::mask(dtm05, raster::resample(dtm_out, dtm05, method = "ngb"))
}

gc()
.mem_snap("Step 1: DTM_05 from DTM output resample done")

# Save 0.5 m DTM (no further use downstream)
dtm05_tif <- file.path(results_folder_path, "DTM_05.tif")
if (file.exists(dtm05_tif)) file.remove(dtm05_tif)
wc_write_tif(terra::rast(dtm05), dtm05_tif, crs_authority = if (local_mode) 'LOCAL' else 'LAS_CRS', source_las_crs = las_crs_obj)
# This is the single authoritative, geometrically eroded plot mask for every
# final product other than DTM.tif / DTM_05.tif. It is created once and shared.
wc_create_grids(dtm_tif, polygon_file, grid_dir, las_crs_obj)
# Both LAS and raster/grid outputs must reproduce the SOURCE LAS CRS exactly.
grid_crs_checkpoint <- wc_load_grid(grid_dir, resolution = 1)
grid_actual_crs <- wc_crs_from_terra(grid_crs_checkpoint$raster)
cat('[CRS CHECK] canonical 1m grid: expected=', wc_crs_label(las_crs_obj),
    '; actual=', wc_crs_label(grid_actual_crs), '\n', sep = '')
if (local_mode) {
  if (!wc_crs_missing(grid_actual_crs)) stop('[CRS CHECK] LOCAL grid acquired an authoritative CRS')
} else if (wc_crs_missing(grid_actual_crs) || !isTRUE(grid_actual_crs == las_crs_obj)) {
  stop('[CRS CHECK] Canonical grid CRS differs from source LAS CRS: source=',
       wc_crs_label(las_crs_obj), '; grid=', wc_crs_label(grid_actual_crs))
}
# QA only: count directly supported ground cells in the SAME 1 m inward
# scientific core. An interpolated DTM cell is NOT evidence of a ground return.
# This log does not change terrain values or automatically reject sparse plots;
# a common numerical acceptance threshold requires provider-wide validation.
ground_supported_cells <- integer(0)
for (f in class_plot_files) {
  classified_plot_qa <- lidR::readLAS(f, select = 'xyc')
  if (is.null(classified_plot_qa) || lidR::is.empty(classified_plot_qa)) next
  ground_qa <- classified_plot_qa@data
  if (!'Classification' %in% names(ground_qa)) stop('Classified plot missing Classification for terrain QA')
  ground_qa <- ground_qa[!is.na(ground_qa$Classification) & ground_qa$Classification == 2L, , drop = FALSE]
  if (nrow(ground_qa)) {
    cell_ids <- terra::cellFromXY(grid_crs_checkpoint$raster, cbind(ground_qa$X, ground_qa$Y))
    cell_ids <- unique(as.integer(cell_ids[is.finite(cell_ids)]))
    ground_supported_cells <- union(ground_supported_cells, cell_ids)
  }
  rm(classified_plot_qa, ground_qa); gc()
}
ground_supported_cells <- ground_supported_cells[grid_crs_checkpoint$permitted[ground_supported_cells]]
supported_n <- length(ground_supported_cells)
supported_fraction <- supported_n / grid_crs_checkpoint$n
cat(sprintf('[TERRAIN QA] Direct class-2 ground support inside 1m analysis core: %d/%d cells (%.1f%%); classification context=%.1f m\n',
            supported_n, grid_crs_checkpoint$n, 100 * supported_fraction, TERRAIN_CONTEXT_BUFFER_M))
if (supported_fraction < 0.8)
  cat('[TERRAIN QA WARN] Fewer than 80% of core cells contain a classified ground return. This is a diagnostic flag, not an automatic rejection; inspect DTM and normalized cross-sections.\n')
rm(grid_crs_checkpoint, grid_actual_crs)

.mem_snap(paste("Step 1: DTM_05 written", dtm05_tif))

# DTM_05 preview as PNG
dtm05_png <- file.path(results_folder_path, "DTM_05.png")
wc_png(terra::rast(dtm05), dtm05_png, 'Digital Terrain Model 0.5 m (DTM_05)')
.mem_snap(paste("Step 1: DTM_05 preview PNG", dtm05_png))

# =========================================================
# STEP 2: Normalize — CHUNKED with sentinel+coverage → MERGE
# =========================================================
norm_done  <- file.path(norm_dir, "_DONE")
norm_files <- list.files(norm_dir, pattern="\\.(las|laz)$", full.names=TRUE)

need_normalize <- TRUE
if (length(norm_files) > 0L && file.exists(norm_done)) {
  src_ext <- las_header_extent(las_file)
  dst_ext <- union_extent_from_headers(norm_files)
  ar <- extent_area(dst_ext) / extent_area(src_ext)
  if (is.finite(ar) && ar >= COVERAGE_OK) {
    .mem_snap(sprintf("Step 2: reuse normalized chunks (coverage %.1f%%)", 100*ar))
    need_normalize <- FALSE
  } else {
    .mem_snap(sprintf("Step 2: normalized chunks incomplete (coverage %.1f%%) -> recomputing", 100*ar))
    unlink(norm_dir, recursive=TRUE, force=TRUE)
    dir.create(norm_dir, recursive=TRUE, showWarnings=FALSE)
  }
} else if (length(norm_files) > 0L && !file.exists(norm_done)) {
  .mem_snap("Step 2: normalized chunks present without sentinel -> recomputing")
  unlink(norm_dir, recursive=TRUE, force=TRUE)
  dir.create(norm_dir, recursive=TRUE, showWarnings=FALSE)
}

if (need_normalize) {
  .mem_snap("Step 2: normalize_height (chunked) from CSF-classified LAS tiles start")
  # CRITICAL: normalize the CSF-CLASSIFIED cloud, not the earlier clipped input.
  # Otherwise the final LAS loses ground classifications, and 'Classification != 2'
  # wrongly includes terrain in every canopy/vertical metric.
  classified_chunks <- list.files(class_plot_dir, pattern = "\\.(las|laz)$", full.names = TRUE, ignore.case = TRUE)
  if (!length(classified_chunks)) stop('No plot-only classified LAS chunks available for normalization')
  ctg_norm <- readLAScatalog(class_plot_dir)
  opt_filter(ctg_norm) <- ''
  opt_chunk_size(ctg_norm)      <- NORM_CHUNK_M
  opt_chunk_buffer(ctg_norm)    <- NORM_BUFFER_M
  opt_progress(ctg_norm)        <- TRUE
  opt_output_files(ctg_norm)    <- file.path(norm_dir, "{XLEFT}_{YBOTTOM}_{ID}")
  opt_select(ctg_norm)          <- "*"   # preserve attributes
  opt_laz_compression(ctg_norm) <- (NORM_LAZ == 1L)
  ctg_norm <- catalog_map(ctg_norm, function(l, dtm) {
    if (lidR::is.empty(l)) return(NULL)
    xr <- range(l@data$X, na.rm = TRUE)
    yr <- range(l@data$Y, na.rm = TRUE)
    .mem_snap(sprintf("Step 2 chunk bbox: xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f", xr[1], xr[2], yr[1], yr[2]))

    dtm_res <- suppressWarnings(raster::res(dtm))
    pad <- max(c(NORM_BUFFER_M, dtm_res * 2), na.rm = TRUE)
    if (!is.finite(pad)) pad <- NORM_BUFFER_M

    dtm_extent <- raster::extent(
      xr[1] - pad,
      xr[2] + pad,
      yr[1] - pad,
      yr[2] + pad
    )
    dtm_sub <- tryCatch(raster::crop(dtm, dtm_extent), error = function(e) NULL)
    if (is.null(dtm_sub) || raster::ncell(dtm_sub) == 0) {
      stop(sprintf("DTM crop is empty for padded chunk bbox xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f pad=%.3f", xr[1], xr[2], yr[1], yr[2], pad))
    }
    dtm_vals <- raster::getValues(dtm_sub)
    if (!length(dtm_vals) || all(is.na(dtm_vals))) {
      stop(sprintf("DTM crop is all NA for padded chunk bbox xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f pad=%.3f", xr[1], xr[2], yr[1], yr[2], pad))
    }

    z_dtm <- tryCatch(raster::extract(dtm, cbind(l@data$X, l@data$Y)), error = function(e) NULL)
    if (is.null(z_dtm) || !length(z_dtm)) {
      stop(sprintf("DTM point extraction failed for chunk bbox xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f", xr[1], xr[2], yr[1], yr[2]))
    }
    point_coverage <- mean(is.finite(z_dtm))
    if (!is.finite(point_coverage) || point_coverage < COVERAGE_OK) {
      stop(sprintf(
        "DTM point coverage %.1f%% for chunk bbox xmin=%.3f xmax=%.3f ymin=%.3f ymax=%.3f (< %.1f%%).",
        100 * point_coverage, xr[1], xr[2], yr[1], yr[2], 100 * COVERAGE_OK
      ))
    }

    l <- normalize_height(l, dtm)
    if (!is.null(l$Z)) {
      bad <- l$Z < 0
      if (any(bad, na.rm=TRUE)) l$Z[bad] <- 0
    }
    l
  }, dtm = dtm)
  gc()

  # Validate normalized chunk coverage against the clipped/source LAS BEFORE
  # writing the sentinel. This catches silent tile loss during catalog_map().
  norm_files_now <- list.files(norm_dir, pattern="\\.(las|laz)$", full.names=TRUE)
  if (!length(norm_files_now)) {
    stop("Normalization produced no output tiles in: ", norm_dir)
  }
  src_ext_now <- las_header_extent(las_file)
  dst_ext_now <- union_extent_from_headers(norm_files_now)
  ar_now <- extent_area(dst_ext_now) / extent_area(src_ext_now)
  if (!is.finite(ar_now) || ar_now < COVERAGE_OK) {
    stop(sprintf(
      "Normalized chunk coverage only %.1f%% of source (< %.1f%%).",
      100 * ar_now, 100 * COVERAGE_OK
    ))
  }

  # create sentinel AFTER successful validation
  file.create(norm_done)
  .mem_snap("Step 2: normalize_height (chunked) done + sentinel written")
}

# Free DTM before retile
rm(dtm); gc()
.mem_snap("Step 2: freed DTM before retile")

# ---------- MERGE normalized chunks → single site-wide file (HARDENED) ----------
final_out <- file.path(processed_folder_path, base_name)

# Optional manual override to force rebuild of the final merged file
if (FORCE_REMERGE == 1L && file.exists(final_out)) {
  .mem_snap("Step 2: FORCE_REMERGE=1 -> removing existing final_out")
  try(file.remove(final_out), silent = TRUE)
}

# Normalize tile set must exist
norm_files <- list.files(norm_dir, pattern="\\.(las|laz)$", full.names=TRUE)
if (!length(norm_files)) stop("No normalized tiles found in: ", norm_dir)

# Compute both source and normalized extents.
# Use the clipped/source LAS as the authoritative site extent so missing normalized
# edge tiles are detected instead of being treated as the expected footprint.
src_ext   <- las_header_extent(las_file)
norm_ext  <- union_extent_from_headers(norm_files)
width     <- src_ext[2] - src_ext[1]
height    <- src_ext[4] - src_ext[3]
site_area <- extent_area(src_ext)

# Decide whether we need to (re)merge
need_remerge <- TRUE
if (file.exists(final_out)) {
  fin_ext <- las_header_extent(final_out)
  ar <- extent_area(fin_ext) / site_area
  if (is.finite(ar) && ar >= COVERAGE_OK) {
    .mem_snap(sprintf("Step 2: final normalized file seems complete (coverage %.1f%%) — keeping", 100*ar))
    need_remerge <- FALSE
  } else {
    .mem_snap(sprintf("Step 2: final normalized file incomplete (coverage %.1f%%) — remerging", 100*ar))
    try(file.remove(final_out), silent = TRUE)
  }
}

if (need_remerge) {
  # Clean any stale merged_* candidates from prior runs
  old_merged <- list.files(
    processed_folder_path,
    pattern = paste0("^", stem, "_merged_.*\\.(las|laz)$"),
    full.names = TRUE
  )
  if (length(old_merged)) try(file.remove(old_merged), silent = TRUE)
  
  # We'll try a few times with progressively larger tiles if needed
  attempt <- 1L
  max_attempts <- 3L
  merged_candidates <- character(0)
  
  repeat {
    # Build a catalog from the normalized tiles
    ctg_norm2 <- readLAScatalog(norm_dir)
    opt_progress(ctg_norm2)        <- TRUE
    opt_laz_compression(ctg_norm2) <- write_laz          # match input compression for the final file
    opt_select(ctg_norm2)          <- "*"                # keep all attributes
    opt_chunk_buffer(ctg_norm2)    <- 0                  # output has no buffer
    
    # Critical bits: size > site span and align grid on the site's lower-left corner
    fudge <- c(1, 10, 100)[attempt]                      # grow margin if needed
    tile_size <- max(width, height) + fudge
    opt_chunk_size(ctg_norm2)       <- tile_size
    # If function is available, align; otherwise we still rely on a bigger tile
    try({ opt_chunk_alignment(ctg_norm2) <- c(norm_ext[1], norm_ext[3]) }, silent = TRUE)
    
    tmp_prefix <- file.path(processed_folder_path, paste0(stem, "_merged"))
    opt_output_files(ctg_norm2)     <- paste0(tmp_prefix, "_{XLEFT}_{YBOTTOM}")
    
    .mem_snap(sprintf(
      "Step 2: catalog_retile attempt %d (tile=%.3f, align=%.3f/%.3f)",
      attempt, tile_size, src_ext[1], src_ext[3]
    ))
    invisible(catalog_retile(ctg_norm2))
    gc()
    
    merged_candidates <- list.files(
      processed_folder_path,
      pattern = paste0("^", stem, "_merged_.*\\.(las|laz)$"),
      full.names = TRUE
    )
    
    if (length(merged_candidates) == 1L) break
    if (attempt >= max_attempts) {
      stop(sprintf(
        "Merge produced %d tiles after %d attempts. Increase tile size or inspect inputs.",
        length(merged_candidates), max_attempts
      ))
    }
    
    # Clean up and retry with a larger tile (and same alignment)
    if (length(merged_candidates)) try(file.remove(merged_candidates), silent = TRUE)
    attempt <- attempt + 1L
  }
  
  # Move the single merged candidate to the final destination name
  if (file.exists(final_out)) file.remove(final_out)
  if (!file.rename(merged_candidates[[1]], final_out)) stop('Could not move merged LAS to final output')
  
  # Final coverage validation against the tile set union extent
  fin_ext <- las_header_extent(final_out)
  ar2 <- extent_area(fin_ext) / site_area
  if (!is.finite(ar2) || ar2 < COVERAGE_OK) {
    stop(sprintf(
      "Final normalized file covers only %.1f%% of the site (< %.1f%%).",
      100*ar2, 100*COVERAGE_OK
    ))
  }
  .mem_snap(paste("Step 2: normalized single file ready:", final_out))
} else {
  .mem_snap(paste("Step 2: final normalized file already complete:", final_out))
}

# =========================================================
# STEP 2B: Apply optional hard height ceiling, then classify/remove noise
# =========================================================
.mem_snap("Step 2B: read normalized LAS for height/noise filtering")

las_clean <- readLAS(final_out, select = "*")
if (is.null(las_clean) || lidR::is.empty(las_clean)) {
  stop("Normalized LAS is empty before height/noise filtering: ", final_out)
}

if (!is.na(max_normalized_height)) {
  .mem_snap(sprintf(
    "Step 2B: hard normalized-height cutoff start (Z <= %.6f m)",
    max_normalized_height
  ))

  n_before_height <- lidR::npoints(las_clean)
  las_clean <- filter_poi(las_clean, is.finite(Z) & Z <= max_normalized_height)
  n_after_height <- lidR::npoints(las_clean)

  if (is.null(las_clean) || lidR::is.empty(las_clean)) {
    stop(sprintf(
      "Hard normalized-height cutoff Z <= %.6f m removed every point from: %s",
      max_normalized_height,
      final_out
    ))
  }

  .mem_snap(sprintf(
    "Step 2B: height cutoff removed %d points above %.6f m; %d points kept",
    n_before_height - n_after_height,
    max_normalized_height,
    n_after_height
  ))
} else {
  .mem_snap("Step 2B: hard normalized-height cutoff disabled")
}

.mem_snap("Step 2B: classify_noise(SOR) start")

las_clean <- classify_noise(
  las_clean,
  algorithm = sor(k = 15, m = 5)
)

.mem_snap("Step 2B: filter LASNOISE start")

n_before <- lidR::npoints(las_clean)
las_clean <- filter_poi(las_clean, Classification != LASNOISE)
n_after <- lidR::npoints(las_clean)

.mem_snap(sprintf(
  "Step 2B: noise removed: %d points removed; %d points kept",
  n_before - n_after,
  n_after
))

tmp_clean_out <- file.path(
  processed_folder_path,
  paste0(stem, "_noise_cleaned.", ext)
)

if (file.exists(tmp_clean_out)) file.remove(tmp_clean_out)
pre_restore_crs <- tryCatch(sf::st_crs(las_clean), error = function(e) sf::NA_crs_)
cat('[CRS CHECK] pre-cleaned LAS before final save: expected=', wc_crs_label(las_crs_obj),
    '; actual=', wc_crs_label(pre_restore_crs), '\n', sep = '')
if (local_mode) {
  if (!wc_crs_missing(pre_restore_crs)) stop('[CRS CHECK] LOCAL source unexpectedly gained a CRS in normalized LAS')
} else {
  # lidR::st_crs<- updates both the LAS object's CRS slot and LAS header EPSG
  # GeoKey (for LAS < 1.4). It never transforms XY coordinates.
  sf::st_crs(las_clean) <- las_crs_obj
  assigned_crs <- sf::st_crs(las_clean)
  if (wc_crs_missing(assigned_crs) || !isTRUE(assigned_crs == las_crs_obj))
    stop('[CRS CHECK] Could not restore source LAS CRS in the final LAS object')
  cat('[CRS RESTORE] Final LAS CRS header explicitly set to source: ',
      wc_crs_label(assigned_crs), ' (XY unchanged)\n', sep = '')
}
if (manual_override) {
  # Ensure publication of the normalized LAZ uses the same authoritative CRS.
  lidR::st_crs(las_clean) <- manual_crs
  .mem_snap(paste("[CRS OVERRIDE] Setting cleaned normalized LAS CRS to", manual_epsg))
}
writeLAS(las_clean, tmp_clean_out)
check_las_crs_checkpoint(tmp_clean_out, las_crs_obj, 'written cleaned LAZ before publish')

rm(las_clean)
gc()

if (file.exists(final_out)) file.remove(final_out)
if (!file.rename(tmp_clean_out, final_out)) stop('Failed to install cleaned normalized LAS')

.mem_snap(paste("Step 2B: cleaned normalized LAS written:", final_out))
check_las_crs_checkpoint(final_out, las_crs_obj, 'published normalized LAZ')

# =========================================================
# STEP 3: CHMs, no subcircle expansion. Include ground and low vegetation
# down to normalized Z=0; cells with absolutely no returns remain NA.
# The >1m non-ground filter remains unchanged in all OTHER canopy metrics.
# =========================================================
.mem_snap('Step 3: read cleaned normalized LAS once for both CHM resolutions')
las_norm <- lidR::readLAS(final_out, select = '*')
if (is.null(las_norm) || lidR::is.empty(las_norm)) stop('Cleaned normalized LAS is empty before CHM generation')
las_canopy <- lidR::filter_poi(las_norm, is.finite(Z) & Z >= 0)
for (resolution in c(1, 0.5)) {
  grid <- wc_load_grid(grid_dir, resolution)
  suffix <- if (resolution == 1) 'CHM' else 'CHM_05'
  raster_file <- file.path(results_folder_path, paste0(suffix, '.tif'))
  if (is.null(las_canopy) || lidR::is.empty(las_canopy)) {
    # A cell without ANY return remains NA; a ground-only cell has CHM=0.
    chm_final <- wc_raster_from_cells(grid)
  } else {
    # p2r() without subcircle, using the canonical grid as the raster layout.
    chm_raw <- lidR::rasterize_canopy(las_canopy, res = raster::raster(grid$raster), algorithm = lidR::p2r())
    # Check exact grid geometry. Never bilinear-interpolate canopy maxima.
    chm_spat <- terra::rast(chm_raw)
    if (any(abs(terra::res(chm_spat) - terra::res(grid$raster)) > 1e-7)) stop('CHM pixel resolution differs from canonical grid')
    if (any(abs(terra::origin(chm_spat) - terra::origin(grid$raster)) > 1e-7)) stop('CHM pixel origin differs from canonical grid')
    # Match input cell centres to the core template by XY, not interpolation.
    ids <- terra::cellFromXY(grid$raster, terra::xyFromCell(chm_spat, seq_len(terra::ncell(chm_spat))))
    cv <- terra::values(chm_spat, mat = FALSE)
    keep <- !is.na(ids) & is.finite(cv) & grid$permitted[ifelse(is.na(ids), 1L, ids)]
    chm_final <- wc_raster_from_cells(grid, ids[keep], cv[keep], missing_value = NA_real_)
  }
  wc_write_tif(chm_final, raster_file, crs_authority = grid$crs_authority)
  wc_png(chm_final, file.path(results_folder_path, paste0(suffix, '.png')), paste(suffix, '(p2r, no subcircle)'))
  .mem_snap(paste('Step 3: saved', suffix, 'on common buffered plot core (NA preserved)'))
  if (resolution == 1) {
    z <- terra::values(chm_final, mat = FALSE)
    z <- z[is.finite(z)]
    if (length(z)) {
      png(file.path(results_folder_path, 'CHM_hist.png'), width = 1000, height = 800)
      hist(z, main = 'CHM Height Histogram', xlab = 'Height (m)', ylab = 'Frequency')
      dev.off()
    }
  }
}
rm(las_norm, las_canopy)
gc()
.mem_snap("Processing complete")

# Execution in a function gives on.exit() its intended cleanup semantics.
invisible(TRUE)
}
main()
