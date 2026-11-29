#!/usr/bin/env Rscript
# Universal WILDCARD launcher polygon preparation: preserve already-2D inputs,
# flatten 3D/measure geometry to XY when present; optionally select one feature.
# Does not reproject, assign a CRS or modify source shapefile files.
suppressPackageStartupMessages(library(sf))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3L) stop("Usage: PreparePolygon2D.R source.shp prepared.shp feature_id_or_empty")
source_shp <- a[[1]]
prepared_shp <- a[[2]]
feature_id <- a[[3]]
if (!file.exists(source_shp)) stop("Polygon input not found: ", source_shp)
p <- st_read(source_shp, quiet = TRUE)
if (nrow(p) == 0L) stop("Polygon input has no features: ", source_shp)
source_feature_count <- nrow(p)

if (nzchar(feature_id)) {
  candidates <- names(p)[tolower(names(p)) == "id"]
  if (length(candidates) != 1L) stop("Feature id requested but input has no unique 'id' attribute")
  col <- candidates[[1L]]
  p <- p[!is.na(p[[col]]) & trimws(as.character(p[[col]])) == feature_id, , drop = FALSE]
  if (nrow(p) != 1L) stop("Expected exactly one polygon feature with id=", feature_id, "; found ", nrow(p))
}

if (any(st_is_empty(p))) stop("Polygon contains empty geometry")
geometry_types <- as.character(st_geometry_type(p, by_geometry = TRUE))
if (!all(geometry_types %in% c("POLYGON", "MULTIPOLYGON"))) stop("Non-polygon geometry: ", paste(unique(geometry_types), collapse = ", "))
dimensions <- vapply(st_geometry(p), function(g) class(g)[[1L]], character(1L))
needs_flattening <- any(dimensions != "XY")

# A regular 2D shapefile with no explicit feature selection is passed through
# byte-for-byte; all sidecars (.prj/.cpg/.dbf) remain unmodified.
if (!nzchar(feature_id) && !needs_flattening) {
  cat("[POLYGON 2D] Already XY; original shapefile unchanged; features=", nrow(p), "\n", sep = "")
  quit(save = "no", status = 0L)
}

p <- st_zm(p, drop = TRUE, what = "ZM")
dir.create(dirname(prepared_shp), recursive = TRUE, showWarnings = FALSE)
st_write(p, prepared_shp, driver = "ESRI Shapefile", quiet = TRUE, delete_dsn = TRUE)
if (!file.exists(prepared_shp)) stop("Unable to write prepared polygon: ", prepared_shp)
cat("[POLYGON 2D] Prepared XY; source_features=", source_feature_count,
    "; output_features=", nrow(p),
    "; id=", if (nzchar(feature_id)) feature_id else "(all)",
    "; flattened=", if (needs_flattening) "yes" else "no",
    "; CRS=", if (is.na(st_crs(p))) "UNDEFINED" else "preserved", "\n", sep = "")
