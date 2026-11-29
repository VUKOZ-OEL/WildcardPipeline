# Shared, deterministic Wildcard 1 m / 0.5 m analysis grids and raster writer.
# DTM products are deliberately exempt from the inward buffer. All canopy/
# metric products use the same geometrically buffered polygon (pixel-centre rule).
# The grid is built exactly once by Preprocessing.R and shared by all modules.

# GeoTIFFs written without an authoritative CRS can be represented by terra/sf
# as a synthetic engineering WKT rather than by an empty string. The exact
# placeholder name differs across GDAL/PROJ builds, so do not key this solely
# to one spelling. Only GENERIC unnamed/unknown engineering CRSs are LOCAL.
# A genuinely named engineering CRS, EPSG, projected or geographic CRS remains
# authoritative even if its datum happens to have an unknown name.
wc_is_unknown_engineering_crs <- function(wkt) {
  if (!is.character(wkt) || length(wkt) != 1L || is.na(wkt)) return(FALSE)
  txt <- trimws(wkt)
  if (!nzchar(txt)) return(FALSE)
  m <- regexec('^\\s*(ENGCRS|LOCAL_CS)\\s*\\[\\s*"([^"]+)"', txt,
               ignore.case = TRUE, perl = TRUE)
  parts <- regmatches(txt, m)[[1L]]
  if (length(parts) != 3L) return(FALSE)
  name <- tolower(trimws(gsub('[[:space:]_-]+', ' ', parts[[3L]])))
  generic <- grepl('^(unknown|undefined|unnamed|unreferenced)([[:space:]]|$)', name) ||
    identical(name, 'local coordinate system with unknown units')
  if (!generic) return(FALSE)
  # A registry ID on the root CRS is authoritative, even when its name is odd.
  # All ordinary synthetic LOCAL placeholders lack such an identifier.
  !grepl('(?:AUTHORITY|ID)\\s*\\[\\s*"?(?:EPSG|ESRI)"?\\s*,', txt,
         ignore.case = TRUE, perl = TRUE)
}

wc_crs_missing <- function(crs) {
  if (is.null(crs)) return(TRUE)
  if (is.character(crs)) {
    return(length(crs) != 1L || is.na(crs) || !nzchar(trimws(crs)) ||
           wc_is_unknown_engineering_crs(crs))
  }
  # sf::NA_crs_ has a missing WKT. Check WKT explicitly rather than relying
  # on is.na() dispatch, which can vary with package versions.
  wkt <- tryCatch(crs$wkt, error = function(e) NA_character_)
  if (!is.character(wkt) || length(wkt) != 1L || is.na(wkt) ||
      !nzchar(trimws(wkt))) return(TRUE)
  wc_is_unknown_engineering_crs(wkt)
}

# This is the same interpretation used by metric scripts and final QA.
wc_crs_from_terra <- function(r) {
  wkt <- terra::crs(r)
  if (wc_crs_missing(wkt)) return(sf::NA_crs_)
  tryCatch(sf::st_crs(wkt), error = function(e) {
    stop('Raster has nonempty but unparseable CRS WKT: ',
         substr(gsub('[\\r\\n]+', ' ', wkt), 1L, 500L),
         '; sf error: ', conditionMessage(e))
  })
}

wc_crs_label <- function(crs) {
  if (wc_crs_missing(crs)) return('LOCAL (no LAS CRS)')
  e <- tryCatch(crs$epsg, error = function(e) NA_integer_)
  w <- tryCatch(crs$wkt, error = function(e) NA_character_)
  if (length(e) == 1L && !is.na(e)) return(paste0('EPSG:', e))
  if (length(w) && !is.na(w) && nzchar(w)) return(paste0('WKT: ', substr(gsub('[\r\n]+', ' ', w), 1L, 160L)))
  'CRS present; no EPSG identifier'
}

# Inspect the GeoTIFF itself through GDAL, independently of terra's in-memory
# CRS heuristic. In particular, a missing CRS and local coordinates near zero
# must never be mistaken for WGS 84. sf::gdal_utils uses the GDAL already
# linked to the project's sf installation (no Python GDAL executable needed).
wc_gdal_raster_has_crs <- function(path) {
  if (!file.exists(path)) stop('Cannot inspect CRS of missing raster: ', path)
  info <- tryCatch(sf::gdal_utils(util = 'info', source = path,
                                  options = c('-json', '-nomd', '-nogcp'), quiet = TRUE),
                   error = function(e) stop('GDAL could not inspect actual GeoTIFF CRS in ', path, ': ', conditionMessage(e)))
  txt <- paste(info, collapse = '\n')
  if (!grepl('^\\s*\\{', trimws(txt), perl = TRUE)) stop('GDAL did not return valid-looking JSON for ', path)
  grepl('"coordinateSystem"\\s*:\\s*\\{', txt, perl = TRUE)
}

wc_read_tif <- function(path, crs_authority) {
  if (!crs_authority %in% c('LOCAL', 'LAS_CRS')) stop('Invalid CRS authority for raster read: ', crs_authority)
  actual_has_crs <- wc_gdal_raster_has_crs(path)
  if (identical(crs_authority, 'LOCAL') && actual_has_crs)
    stop('LOCAL GeoTIFF has an ACTUAL embedded CRS (not merely a terra interpretation): ', path)
  if (identical(crs_authority, 'LAS_CRS') && !actual_has_crs)
    stop('Referenced GeoTIFF has lost its actual embedded CRS: ', path)
  r <- terra::rast(path)
  if (identical(crs_authority, 'LOCAL')) {
    # This only corrects terra's interpretation in memory; the file was
    # already proven genuinely unreferenced by independent GDAL inspection.
    if (!wc_crs_missing(terra::crs(r)))
      cat('[CRS NOTE] terra inferred a CRS for an unreferenced LOCAL GeoTIFF; ignoring inference: ', path, '\n', sep = '')
    terra::crs(r) <- ''
    if (!wc_crs_missing(wc_crs_from_terra(r))) stop('Could not retain LOCAL raster in memory: ', path)
  }
  r
}

# LAS horizontal CRS is authoritative.  Projected polygons with a defined CRS
# are always numerically TRANSFORMED into the LAS CRS before any spatial work.
# Equality is tested via sf/GDAL CRS equivalence, not by comparing EPSG strings.
# The LOCAL branch is intentionally left as in the previous WILDCARD release:
# numeric XY is used unchanged; mapping a projected CRS to LOCAL is NOT supported.
wc_align_polygon_crs <- function(poly, las_crs, label = 'polygon') {
  pc <- sf::st_crs(poly)
  if (wc_crs_missing(las_crs)) {
    # Existing LOCAL mode: no invented origin, offset, rotation, or EPSG.
    if (!wc_crs_missing(pc)) cat('[CRS FLAG] ', label, ' has a CRS but LAS does not; using untransformed local numeric XY. Polygon CRS=', wc_crs_label(pc), '\n', sep = '')
    suppressWarnings(sf::st_crs(poly) <- sf::NA_crs_)
  } else if (wc_crs_missing(pc)) {
    # Existing policy for an unreferenced polygon and referenced LAS:
    # numeric XY are assumed to be in LAS space, with a visible warning.
    cat('[CRS FLAG] ', label, ' CRS is missing; assuming polygon numeric XY are already in the LAS CRS ', wc_crs_label(las_crs), '\n', sep = '')
    suppressWarnings(sf::st_crs(poly) <- las_crs)
  } else if (isTRUE(pc == las_crs)) {
    # No reprojection or modification of polygon coordinates in this case.
    cat('[CRS OK] ', label, ': polygon and LAS CRS match (', wc_crs_label(las_crs), '); polygon XY unchanged\n', sep = '')
  } else {
    # Both CRSs are known and differ: transform the POLYGON, never the LAS.
    source_bbox <- as.numeric(sf::st_bbox(poly))
    source_label <- wc_crs_label(pc)
    target_label <- wc_crs_label(las_crs)
    cat('[CRS FLAG] ', label, ' CRS differs from LAS CRS: ', source_label, ' -> ', target_label, '\n', sep = '')
    transformed <- tryCatch(sf::st_transform(poly, crs = las_crs), error = function(e) {
      stop('Polygon reprojection failed for ', label, ': ', source_label, ' -> ',
           target_label, ': ', conditionMessage(e), call. = FALSE)
    })
    if (!isTRUE(sf::st_crs(transformed) == las_crs))
      stop('Polygon transformation did not produce the LAS CRS for ', label)
    target_bbox <- as.numeric(sf::st_bbox(transformed))
    if (length(target_bbox) != 4L || any(!is.finite(target_bbox)))
      stop('Polygon transformation produced a non-finite bounding box for ', label)
    if (!any(!sf::st_is_empty(transformed)))
      stop('Polygon transformation produced no nonempty geometry for ', label)
    cat(sprintf('[CRS TRANSFORM] %s: numeric polygon coordinates reprojected %s -> %s; before XY bbox [%.3f, %.3f, %.3f, %.3f]; after XY bbox [%.3f, %.3f, %.3f, %.3f]\n',
                label, source_label, target_label,
                source_bbox[1], source_bbox[2], source_bbox[3], source_bbox[4],
                target_bbox[1], target_bbox[2], target_bbox[3], target_bbox[4]))
    poly <- transformed
  }
  poly
}

wc_check_metre_xy <- function(crs) {
  if (wc_crs_missing(crs)) {
    cat('[CRS FLAG] LOCAL source: treating numeric XY coordinates as metres; cannot verify physical units.\n')
    return(invisible(TRUE))
  }
  if (isTRUE(sf::st_is_longlat(crs))) stop('A 1 metre buffer cannot be applied to geographic longitude/latitude LAS coordinates. Reproject the source LAS before running.')
  units <- tryCatch(crs$units_gdal, error = function(e) NA_character_)
  if (length(units) == 1L && !is.na(units) && nzchar(units) && !tolower(units) %in% c('metre', 'meter', 'metres', 'meters', 'm')) {
    stop('LAS horizontal CRS units are not metres (', units, '). The universal one-metre buffer requires metre-based coordinates.')
  }
  invisible(TRUE)
}

wc_write_tif <- function(r, filename, crs_authority = NULL, source_las_crs = NULL) {
  if (!is.null(crs_authority) && !crs_authority %in% c('LOCAL', 'LAS_CRS'))
    stop('Invalid CRS authority for GeoTIFF writer: ', crs_authority)

  # Opt-in ONLY for rasters constructed directly in the source LAS XY space.
  # The legacy raster/sp conversion may discard the original EPSG authority
  # and replace RDN2008/UTM with a BOUNDCRS[PROJCRS["unknown", ...]].
  # Reassert the source LAS WKT on the terra object immediately BEFORE writing.
  # This changes metadata, NEVER X/Y coordinates, raster extent, or values.
  # Metric rasters use the canonical grid and do not pass source_las_crs.
  if (!is.null(source_las_crs)) {
    old_crs <- wc_crs_from_terra(r)
    if (wc_crs_missing(source_las_crs)) {
      if (!identical(crs_authority, 'LOCAL'))
        stop('LOCAL source LAS CRS supplied to referenced raster writer: ', filename)
      terra::crs(r) <- ''
    } else {
      if (!identical(crs_authority, 'LAS_CRS'))
        stop('Referenced source LAS CRS supplied to LOCAL raster writer: ', filename)
      if (wc_crs_missing(old_crs) || !isTRUE(old_crs == source_las_crs)) {
        cat('[CRS RESTORE] ', basename(filename), ': discarding legacy raster/sp CRS ',
            wc_crs_label(old_crs), '; restoring source LAS ',
            wc_crs_label(source_las_crs), ' without changing XY\n', sep = '')
      }
      terra::crs(r) <- source_las_crs$wkt
      restored <- wc_crs_from_terra(r)
      if (wc_crs_missing(restored) || !isTRUE(restored == source_las_crs))
        stop('[CRS CHECK] Failed to install authoritative LAS WKT onto terra raster: ',
             filename, '; expected=', wc_crs_label(source_las_crs),
             '; got=', wc_crs_label(restored))
    }
  }
  if (identical(crs_authority, 'LOCAL')) terra::crs(r) <- ''
  source_wkt <- terra::crs(r)
  if (wc_is_unknown_engineering_crs(source_wkt)) {
    cat('[CRS FLAG] Clearing synthetic unknown engineering CRS before writing: ', filename, '\n', sep = '')
    terra::crs(r) <- ''
  }
  expected <- wc_crs_from_terra(r)
  expected_has_crs <- !wc_crs_missing(expected)
  if (identical(crs_authority, 'LOCAL') && expected_has_crs)
    stop('Attempt to write a georeferenced raster for LOCAL source: ', filename)
  if (identical(crs_authority, 'LAS_CRS') && !expected_has_crs)
    stop('Attempt to write an unreferenced raster for referenced LAS source: ', filename)
  terra::writeRaster(r, filename, overwrite = TRUE, wopt = list(
    datatype = 'FLT4S', NAflag = -9999,
    gdal = c('COMPRESS=LZW', 'TILED=YES', 'BIGTIFF=IF_SAFER')
  ))
  # Crucial: terra::rast() can infer WGS 84 for LOCAL XY coordinates near zero,
  # even when GDAL reports that the TIFF itself contains NO CRS. Do not use
  # terra's read-back CRS alone to determine whether metadata was corrupted.
  actual_has_crs <- wc_gdal_raster_has_crs(filename)
  if (expected_has_crs != actual_has_crs)
    stop('GDAL GeoTIFF CRS presence differs from the LAS authority at ', filename,
         '; expected real CRS: ', expected_has_crs, '; actual embedded CRS: ', actual_has_crs,
         '. A real WGS84 assignment to LOCAL data must not be accepted.')
  if (actual_has_crs) {
    written <- wc_crs_from_terra(terra::rast(filename))
    if (wc_crs_missing(written) || !isTRUE(expected == written))
      stop('Written GeoTIFF CRS differs from the source LAS CRS: ', filename)
  } else {
    # Also verify that downstream code can read it without accidental CRS.
    invisible(wc_read_tif(filename, 'LOCAL'))
  }
  invisible(filename)
}

wc_create_grids <- function(dtm_path, polygon_path, grid_dir, las_crs) {
  if (!file.exists(dtm_path) || !file.exists(polygon_path)) stop('Missing DTM or polygon while creating analysis grid')
  wc_check_metre_xy(las_crs)
  dir.create(grid_dir, recursive = TRUE, showWarnings = FALSE)
  ref <- wc_read_tif(dtm_path, if (wc_crs_missing(las_crs)) 'LOCAL' else 'LAS_CRS')
  # DTM shares the LAS XY coordinates. A raster-library CRS rewrite is NOT
  # a reason to change the LAS CRS or quietly accept a different axis order.
  dtm_crs <- wc_crs_from_terra(ref)
  if (wc_crs_missing(las_crs)) {
    if (!wc_crs_missing(dtm_crs)) stop('[CRS CHECK] LOCAL DTM unexpectedly has a real CRS')
  } else if (wc_crs_missing(dtm_crs) || !isTRUE(dtm_crs == las_crs)) {
    stop('[CRS CHECK] DTM CRS differs from authoritative source LAS: expected=',
         wc_crs_label(las_crs), '; actual=', wc_crs_label(dtm_crs))
  }
  # Source LAS CRS is authoritative, not a generic CRS inferred by terra/GDAL.
  # For LOCAL LAS, clear any accidental CRS on the DTM-derived template.
  if (wc_crs_missing(las_crs)) terra::crs(ref) <- ''
  if (terra::nlyr(ref) != 1L || any(abs(terra::res(ref) - 1) > 1e-7)) stop('DTM must supply a single-band, 1 metre canonical grid')
  poly <- sf::st_read(polygon_path, quiet = TRUE)
  poly <- sf::st_make_valid(sf::st_zm(poly, drop = TRUE, what = 'ZM'))
  poly <- wc_align_polygon_crs(poly, las_crs, 'analysis polygon')
  geom <- sf::st_union(poly)
  core <- suppressWarnings(sf::st_buffer(geom, dist = -1))
  core <- sf::st_make_valid(core)
  if (!length(core) || all(sf::st_is_empty(core))) stop('Polygon has no interior after its 1 metre inward geometric buffer')
  core_sf <- sf::st_sf(value = 1, geometry = core)
  # touches=FALSE: evaluate the cell centre against the physically buffered polygon.
  template1 <- ref
  terra::values(template1) <- NA_real_
  mask1 <- terra::rasterize(terra::vect(core_sf), template1, field = 'value', background = NA, touches = FALSE)
  template05 <- terra::disagg(template1, fact = 2)
  mask05 <- terra::rasterize(terra::vect(core_sf), template05, field = 'value', background = NA, touches = FALSE)
  if (wc_crs_missing(las_crs)) {
    # rasterize(vect(...), template) may reintroduce a synthetic engineering CRS.
    # Clear the metadata without changing numeric local XY coordinates.
    terra::crs(mask1) <- ''
    terra::crs(mask05) <- ''
  }
  # Explicit authority marker prevents later accidental use of polygon CRS.
  writeLines(if (wc_crs_missing(las_crs)) 'LOCAL' else 'LAS_CRS',
             file.path(grid_dir, 'source_crs_mode.txt'))
  mask1_file <- file.path(grid_dir, 'analysis_grid_1m.tif')
  mask05_file <- file.path(grid_dir, 'analysis_grid_05m.tif')
  wc_write_tif(mask1, mask1_file, crs_authority = if (wc_crs_missing(las_crs)) 'LOCAL' else 'LAS_CRS')
  wc_write_tif(mask05, mask05_file, crs_authority = if (wc_crs_missing(las_crs)) 'LOCAL' else 'LAS_CRS')
  n1 <- sum(is.finite(terra::values(mask1, mat = FALSE)))
  n05 <- sum(is.finite(terra::values(mask05, mat = FALSE)))
  if (!n1 || !n05) stop('No raster cell centres are inside the 1 metre polygon core')
  cat(sprintf('[GRID] 1m core: %d cells, 0.5m core: %d cells; geometric inward buffer=1m; pixel-centre inclusion\n', n1, n05))
  invisible(list(grid1 = mask1_file, grid05 = mask05_file, n1 = n1, n05 = n05))
}

wc_load_grid <- function(grid_dir, resolution = 1) {
  name <- if (identical(as.numeric(resolution), 1)) 'analysis_grid_1m.tif' else if (identical(as.numeric(resolution), 0.5)) 'analysis_grid_05m.tif' else stop('Supported grid resolutions: 1, 0.5')
  path <- file.path(grid_dir, name)
  if (!file.exists(path)) stop('Canonical analysis grid is missing: ', path)
  authority_file <- file.path(grid_dir, 'source_crs_mode.txt')
  if (!file.exists(authority_file)) stop('Canonical grid is missing source CRS authority marker: ', authority_file)
  authority <- trimws(readLines(authority_file, n = 1L, warn = FALSE))
  if (!authority %in% c('LOCAL', 'LAS_CRS')) stop('Invalid CRS authority marker in: ', authority_file)
  grid <- wc_read_tif(path, authority)
  permitted <- is.finite(terra::values(grid, mat = FALSE))
  if (!any(permitted)) stop('Canonical analysis mask has no permitted cells: ', path)
  grid_crs <- wc_crs_from_terra(grid)
  if (authority == 'LOCAL' && !wc_crs_missing(grid_crs)) stop('LOCAL canonical grid unexpectedly contains an authoritative CRS: ', path)
  if (authority == 'LAS_CRS' && wc_crs_missing(grid_crs)) stop('Referenced canonical grid has lost its CRS: ', path)
  list(raster = grid, permitted = permitted, n = sum(permitted), resolution = resolution,
       crs_authority = authority)
}

wc_las_points_from_las <- function(las, grid, nonground_over_1 = TRUE) {
  las_crs <- tryCatch(sf::st_crs(las), error = function(e) sf::NA_crs_)
  grid_crs <- wc_crs_from_terra(grid$raster)
  if (identical(grid$crs_authority, 'LOCAL') && !wc_crs_missing(las_crs)) stop('Processed LAS unexpectedly has a CRS but original source was LOCAL')
  if (identical(grid$crs_authority, 'LAS_CRS') && wc_crs_missing(las_crs)) stop('Processed LAS has lost its original source CRS')
  if (wc_crs_missing(las_crs) != wc_crs_missing(grid_crs)) stop('Processed LAS CRS presence differs from the canonical grid CRS')
  if (!wc_crs_missing(las_crs) && !isTRUE(las_crs == grid_crs))
    stop('Processed LAS CRS differs from canonical grid CRS: processed=',
         wc_crs_label(las_crs), '; grid=', wc_crs_label(grid_crs),
         '. EPSG:6708 and EPSG:7792 are not silently considered identical.')
  xyz <- las@data
  keep <- is.finite(xyz$X) & is.finite(xyz$Y) & is.finite(xyz$Z) & is.finite(xyz$Classification) & xyz$Classification != 2L
  if (nonground_over_1) keep <- keep & xyz$Z > 1
  if (!any(keep)) return(data.table::data.table(cell = integer(), Z = numeric()))
  raw_cells <- terra::cellFromXY(grid$raster, cbind(xyz$X[keep], xyz$Y[keep]))
  good <- !is.na(raw_cells)
  if (any(good)) good[good] <- grid$permitted[raw_cells[good]]
  data.table::data.table(cell = as.integer(raw_cells[good]), Z = as.numeric(xyz$Z[keep][good]))
}

wc_las_points <- function(las_folder, grid, nonground_over_1 = TRUE) {
  files <- sort(list.files(las_folder, pattern = '\\.(las|laz)$', full.names = TRUE, ignore.case = TRUE))
  files <- files[file.info(files)$size > 0]
  if (!length(files)) stop('No non-empty LAS/LAZ files in: ', las_folder)
  las_list <- lapply(files, function(f) {
    l <- lidR::readLAS(f, select = '*')
    if (is.null(l) || lidR::is.empty(l)) stop('Failed to read LAS or LAS is empty: ', f)
    l
  })
  las <- if (length(las_list) == 1L) las_list[[1L]] else do.call(rbind, las_list)
  wc_las_points_from_las(las, grid, nonground_over_1 = nonground_over_1)
}

wc_raster_from_cells <- function(grid, cells = integer(), values = numeric(), missing_value = NA_real_) {
  if (length(cells) != length(values)) stop('Cell/value vectors have different lengths')
  out <- rep(NA_real_, terra::ncell(grid$raster))
  if (length(cells)) {
    if (anyNA(cells) || any(cells < 1L | cells > length(out)) || anyDuplicated(cells)) stop('Invalid or duplicate metric cell ID')
    if (any(!grid$permitted[cells])) stop('Metric contains cells outside the analysis mask')
    out[cells] <- as.numeric(values)
  }
  if (!is.na(missing_value)) out[grid$permitted & !is.finite(out)] <- missing_value
  out[!grid$permitted] <- NA_real_
  terra::setValues(grid$raster, out)
}

wc_save_metric <- function(grid, cells, values, filename, missing_value = NA_real_, label = '') {
  r <- wc_raster_from_cells(grid, cells, values, missing_value)
  wc_write_tif(r, filename, crs_authority = grid$crs_authority)
  rv <- terra::values(r, mat = FALSE)
  filled <- if (is.na(missing_value)) 0 else sum(grid$permitted) - sum(grid$permitted & is.finite(values[match(seq_along(grid$permitted), cells)]))
  # This is an audit figure; all valid original metric values are preserved.
  cat(sprintf('[RASTER] %s: %s; core=%d; valid=%d; NA-filled=%d; fill=%s\n',
              label, filename, grid$n, sum(grid$permitted & is.finite(rv)), filled,
              if (is.na(missing_value)) 'unchanged' else as.character(missing_value)))
  r
}

wc_mean <- function(r) {
  x <- terra::values(r, mat = FALSE)
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

# Match the original DTM raster::plot palette on every raster-map PNG.
# Each metric retains its own values, units, and appropriate legend limits.
wc_dtm_palette <- function() rev(grDevices::terrain.colors(255L))

wc_png <- function(r, path, title, limits = NULL) {
  grDevices::png(path, width = 1000, height = 800)
  on.exit(grDevices::dev.off(), add = TRUE)
  rv <- terra::values(r, mat = FALSE)
  if (!any(is.finite(rv))) {
    graphics::plot.new()
    graphics::title(main = title)
    graphics::text(0.5, 0.5, 'No finite observations in the calculation area')
  } else {
    rr <- raster::raster(r)
    if (is.null(limits)) {
      raster::plot(rr, main = title, col = wc_dtm_palette())
    } else {
      raster::plot(rr, main = title, col = wc_dtm_palette(), zlim = limits)
    }
  }
  invisible(path)
}

wc_quantile98 <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) as.numeric(stats::quantile(x, 0.98, names = FALSE)) else NA_real_
}
