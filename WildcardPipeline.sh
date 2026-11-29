#!/usr/bin/env bash
# Shared, sequential Wildcard per-site pipeline used by both Run.sh and RunAll.sh.
set -Eeuo pipefail
IFS=$'\n\t'
BASEDIR="${WILDCARD_BASEDIR:-/storage/brno2/home/mihazivec/Wildcard_v2}"
if (($# != 6 && $# != 7)); then echo 'Usage: WildcardPipeline.sh <source.las/laz> <polygon.shp> <nOfElements> <voxelSize> <site_id> <max_normalized_height_or_empty> [MANUAL_EPSG]' >&2; exit 2; fi
inputPath="$1"; inputPolygonPath="$2"; nOfElements="$3"; voxelSize="$4"; SITE_ID="$5"; maxNormalizedHeight="$6"
# WILDCARD_MANUAL_EPSG_PATCH_V1: normalize the optional explicit CRS once per run.
manualEPSG="${7:-}"
if [[ -n "$manualEPSG" ]]; then
  manualEPSG="${manualEPSG^^}"
  if [[ "$manualEPSG" =~ ^[1-9][0-9]*$ ]]; then manualEPSG="EPSG:$manualEPSG"; fi
  [[ "$manualEPSG" =~ ^EPSG:[1-9][0-9]*$ ]] || { echo "ERROR: MANUAL_EPSG must be empty, a positive EPSG number, or EPSG:<number>; got: $manualEPSG" >&2; exit 2; }
fi
export WILDCARD_MANUAL_EPSG="$manualEPSG"
# Pass the authoritative CRS to R inside Singularity (even with --cleanenv).
export SINGULARITYENV_WILDCARD_MANUAL_EPSG="$manualEPSG"
[[ -s "$inputPath" && -s "$inputPolygonPath" ]] || { echo 'ERROR: Missing or empty source LAS/LAZ or polygon SHP' >&2; exit 2; }
[[ "$nOfElements" =~ ^[0-9]+$ && "$nOfElements" -ge 1 ]] || { echo 'ERROR: nOfElements must be a positive integer' >&2; exit 2; }
[[ -n "$SITE_ID" ]] || { echo 'ERROR: SITE_ID may not be empty' >&2; exit 2; }
if ! awk -v a="$voxelSize" 'BEGIN { split(a, z, ","); if (length(z) > 2) exit 1; for (i in z) {if (z[i] !~ /^[0-9]+([.][0-9]+)?$/ || z[i] + 0 <= 0) exit 1} }'; then
  echo 'ERROR: voxelSize must be positive, e.g. 0.2 or 0.2,0.1' >&2; exit 2
fi
if [[ -n "$maxNormalizedHeight" ]]; then
  if ! awk -v x="$maxNormalizedHeight" 'BEGIN {if (x !~ /^[0-9]+([.][0-9]+)?$/ || x + 0 < 0) exit 1}'; then
    echo 'ERROR: invalid maximum normalized height' >&2; exit 2
  fi
fi

originalFullFileName="${inputPath##*/}"
originalFileName="${originalFullFileName%.*}"
inputExt="${originalFullFileName##*.}"
inputExt="${inputExt,,}"
fileName="$(printf '%s' "$originalFileName" | sed 's/[^A-Za-z0-9._-]/_/g')"
fullFileName="${fileName}.${inputExt}"
polygonBase="$(basename "${inputPolygonPath%.*}")"
fullPolygonName="${inputPolygonPath##*/}"
inputPolygonDir="$(dirname "$inputPolygonPath")"
safeSiteID="$(printf '%s' "$SITE_ID" | sed 's/[^A-Za-z0-9._-]/_/g')"
[[ -n "$safeSiteID" ]] || { echo 'ERROR: invalid SITE_ID' >&2; exit 2; }
TIMESTAMP="$(date +'%Y-%m-%d_%H-%M-%S')"
mkdir -p "$BASEDIR/logs" "$BASEDIR/Processed" "$BASEDIR/Results"
LOG_FILE="$BASEDIR/logs/${fileName}_${TIMESTAMP}_$$_pipeline.log"
START_TS=$(date +%s)
timelog() { printf '[%s] [elapsed=%ds] %s\n' "$(date +'%Y-%m-%d %H:%M:%S')" "$(($(date +%s) - START_TS))" "$*" | tee -a "$LOG_FILE"; }
trap 'rc=$?; printf "[ERROR] Pipeline stopped at shell line %s, status %s. Prior published result remains unchanged.\n" "$LINENO" "$rc" >> "$LOG_FILE"; exit "$rc"' ERR
timelog "SOURCE=$inputPath | POLYGON=$inputPolygonPath | SITE_ID=$SITE_ID"
timelog "NOFELEMENTS=$nOfElements | VOXELSIZE=$voxelSize | MAX_NORMALIZED_HEIGHT=${maxNormalizedHeight:-disabled}"
if [[ -n "$manualEPSG" ]]; then
  timelog "CRS OVERRIDE: $manualEPSG is authoritative; ASSIGN metadata only, never reproject source XYZ; original source header is not authoritative"
else
  timelog 'CRS: authoritative LAS/LAZ source header; LOCAL only when LAS CRS missing'
fi
[[ -n "${SCRATCHDIR:-}" && -d "$SCRATCHDIR" ]] || { timelog 'ERROR: PBS SCRATCHDIR missing'; exit 2; }
command -v singularity >/dev/null || { timelog 'ERROR: Singularity is unavailable'; exit 127; }
SIMG="/storage/brno2/home/krucek/bluecat/singularity_img/lidr.img"
[[ -s "$SIMG" ]] || { timelog 'ERROR: lidR Singularity image is missing'; exit 2; }
JOBSCRATCH="$SCRATCHDIR/wildcard_${PBS_JOBID:-interactive}_${fileName}_$$"
SCR_IN="$JOBSCRATCH/input"
SCR_POLY="$JOBSCRATCH/polygon"
SCR_POLY_SEL="$JOBSCRATCH/polygon_selected"
SCR_HOM="$JOBSCRATCH/Homogenized/$fileName"
SCR_PROC="$JOBSCRATCH/Processed/$fileName"
SCR_RES="$JOBSCRATCH/Results/$fileName"
SCR_GRID="$JOBSCRATCH/analysis_grid"
SCR_TMP="$JOBSCRATCH/tmp"
mkdir -p "$SCR_IN" "$SCR_POLY" "$SCR_POLY_SEL" "$SCR_HOM" "$SCR_PROC" "$SCR_RES" "$SCR_GRID" "$SCR_TMP"
export TMPDIR="$SCR_TMP" TMP="$SCR_TMP" TEMP="$SCR_TMP" R_TEMP_DIR="$SCR_TMP" R_SESSION_TMPDIR="$SCR_TMP"
export SINGULARITYENV_TMPDIR=/tmp SINGULARITYENV_TMP=/tmp SINGULARITYENV_TEMP=/tmp
export SINGULARITYENV_R_TEMP_DIR=/tmp SINGULARITYENV_R_SESSION_TMPDIR=/tmp
export RESUME=0 FORCE_REMERGE=1
PIPESTATUS_OK=0
on_exit() {
  local rc=$?
  trap - EXIT
  if ((rc == 0)); then
    rm -rf "$JOBSCRATCH" || true
    timelog "Finished successfully; scratch removed; results fully replaced"
  else
    timelog "Failed with status $rc; scratch preserved for diagnostics: $JOBSCRATCH"
  fi
  exit "$rc"
}
trap on_exit EXIT
cp "$inputPath" "$SCR_IN/$fullFileName"
shopt -s nullglob
sidecars=("$inputPolygonDir/$polygonBase".*)
shopt -u nullglob
((${#sidecars[@]} > 0)) || { timelog 'ERROR: No shapefile components present'; exit 2; }
cp -- "${sidecars[@]}" "$SCR_POLY/"
for sidecar in shp shx dbf; do
  [[ -s "$SCR_POLY/$polygonBase.$sidecar" ]] || { timelog "ERROR: Missing shapefile .$sidecar component"; exit 2; }
done

# Prepare a clean 2D polygon, preserving source CRS and selecting by site_id only
# when the input shapefile has multiple features.
SEL_SHP_NAME="selected_${safeSiteID}.shp"
cat > "$SCR_TMP/prepare_polygon.R" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(sf))
infile <- args[1]; outfile <- args[2]; site_id <- args[3]
p <- st_read(infile, quiet = TRUE)
p <- st_make_valid(st_zm(p, drop = TRUE, what = 'ZM'))
if (!nrow(p) || all(st_is_empty(p))) stop('Polygon contains no usable geometry')
site_column <- names(p)[tolower(names(p)) == 'site_id']
if (length(site_column) > 1L) stop('Ambiguous site_id attributes')
if (nrow(p) > 1L) {
  if (!length(site_column)) stop('Multi-feature polygon has no site_id field')
  selected <- p[!is.na(p[[site_column]]) & as.character(p[[site_column]]) == site_id, ]
  if (!nrow(selected)) stop('No matching site_id in multi-feature polygon: ', site_id)
  cat('[POLYGON] Selected ', nrow(selected), ' feature(s) with site_id=', site_id, '\n', sep = '')
} else {
  selected <- p
  if (length(site_column) && !is.na(p[[site_column]][1]) && as.character(p[[site_column]][1]) != site_id)
    cat('[SITE_ID FLAG] Single-feature polygon attribute site_id=', as.character(p[[site_column]][1]),
        ' differs from requested site_id=', site_id, '; using explicitly matched polygon feature\n', sep = '')
}
selected <- st_make_valid(selected)
selected <- st_sf(site_id = site_id, geometry = st_union(selected))
dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
st_write(selected, outfile, driver = 'ESRI Shapefile', quiet = TRUE, delete_dsn = TRUE)
cat('[POLYGON] Prepared: ', outfile, '\n', sep = '')
RSCRIPT

timelog 'Preparing selected polygon'
singularity exec -B "$SCR_POLY:/polygon" -B "$SCR_POLY_SEL:/polygon_sel" -B "$SCR_TMP:/tmp" "$SIMG" \
  Rscript /tmp/prepare_polygon.R "/polygon/$fullPolygonName" "/polygon_sel/$SEL_SHP_NAME" "$SITE_ID" >> "$LOG_FILE" 2>&1
[[ -s "$SCR_POLY_SEL/$SEL_SHP_NAME" ]] || { timelog 'ERROR: Prepared polygon missing'; exit 3; }

timelog 'Homogenization: PDAL voxel-centroid nearest neighbor'
VOX_TAG="$(awk -v v="${voxelSize%%,*}" 'BEGIN {printf "%d", v*100 + 0.5}')"
HOM_OUT="$SCR_HOM/${fileName}_h${VOX_TAG}.laz"
"$BASEDIR/Code/CloudHomogenizationGeometricNN.sh" "$SCR_IN/$fullFileName" "$HOM_OUT" "$voxelSize" >> "$LOG_FILE" 2>&1
[[ -s "$HOM_OUT" ]] || { timelog 'ERROR: PDAL homogenized cloud missing'; exit 3; }

# Dedicated preprocessing input; metrics all consume the final normalized cloud.
timelog 'Preprocessing: pre-terrain noise -> CSF -> DTM -> normalization -> post-height noise -> CHMs'
singularity exec -B "$SCR_HOM:/input" -B "$SCR_PROC:/processed" -B "$SCR_RES:/results" \
  -B "$SCR_GRID:/grid" -B "$SCR_IN:/original" -B "$SCR_POLY_SEL:/polygon_sel" -B "$BASEDIR/Code:/scripts" -B "$SCR_TMP:/tmp" "$SIMG" \
  Rscript /scripts/Preprocessing.R /input /processed /results "/polygon_sel/$SEL_SHP_NAME" "$maxNormalizedHeight" /grid "/original/$fullFileName" >> "$LOG_FILE" 2>&1
[[ ! -e "$SCR_RES/DTM_unmasked_for_normalization.tif" ]] || { timelog 'ERROR: Unmasked normalization intermediate not cleaned'; exit 3; }
[[ -s "$SCR_RES/CHM.tif" && -s "$SCR_RES/CHM_05.tif" ]] || { timelog 'ERROR: CHM products missing'; exit 3; }

run_r() {
  local stage="$1"
  shift
  timelog "Starting $stage"
  singularity exec -B "$SCR_PROC:/input" -B "$SCR_RES:/output" -B "$SCR_GRID:/grid" \
    -B "$BASEDIR/Code:/scripts" -B "$SCR_TMP:/tmp" "$SIMG" \
    Rscript "/scripts/$stage" "$@" >> "$LOG_FILE" 2>&1
  timelog "Completed $stage"
}
HEIGHT_FILE="/input/${fileName}_maxHeight.txt"
run_r MaxHeight98.R /input /input "$fileName" /grid
[[ -s "$SCR_PROC/${fileName}_maxHeight.txt" ]] || { timelog 'ERROR: Missing site height reference'; exit 3; }
run_r HeightVariabilityMetrics.R /input /output "$fileName" "$HEIGHT_FILE" /grid
run_r GappinesMetrics.R /input /output "$HEIGHT_FILE" "$fileName" "$nOfElements" /grid
run_r CanopyDensity.R /input /output "$HEIGHT_FILE" "$fileName" /grid
run_r CanopyVolumeMetrics.R /input /output "$HEIGHT_FILE" "$fileName" "$nOfElements" /grid
run_r VerticalStructureMetrics.R /input /output "$HEIGHT_FILE" "$fileName" /grid
# [PRODUCTION OUTPUT CONTRACT] Discard diagnostics/intermediates from job scratch before QA.
  bash "$BASEDIR/Code/ProductionOutputContract.sh" "$SCR_RES" "$fileName" >> "$LOG_FILE" 2>&1
run_r ValidateOutputs.R /output /input /grid "$fileName" "$nOfElements" "$voxelSize" "$maxNormalizedHeight"

# Copy complete, validated outputs to staging directories before replacing any
# old site. On error the already published version remains available unchanged.
publish_site() {
  local published_proc="$BASEDIR/Processed/$fileName" published_res="$BASEDIR/Results/$fileName"
  local pstage rstage pold rold
  pstage="$(mktemp -d "$BASEDIR/Processed/.stage_${fileName}_XXXXXXXX")"
  rstage="$(mktemp -d "$BASEDIR/Results/.stage_${fileName}_XXXXXXXX")"
  pold="$BASEDIR/Processed/.previous_${fileName}_$$"
  rold="$BASEDIR/Results/.previous_${fileName}_$$"
  cp -a "$SCR_PROC/." "$pstage/" && cp -a "$SCR_RES/." "$rstage/" || { rm -rf "$pstage" "$rstage"; return 1; }
  rm -rf "$rstage/.work"
  if [[ -e "$published_proc" ]]; then mv "$published_proc" "$pold" || return 1; fi
  if [[ -e "$published_res" ]]; then
    if ! mv "$published_res" "$rold"; then
      [[ ! -d "$pold" ]] || mv "$pold" "$published_proc"
      return 1
    fi
  fi
  if ! mv "$pstage" "$published_proc"; then
    [[ ! -d "$pold" ]] || mv "$pold" "$published_proc"
    [[ ! -d "$rold" ]] || mv "$rold" "$published_res"
    return 1
  fi
  if ! mv "$rstage" "$published_res"; then
    rm -rf "$published_proc"
    [[ ! -d "$pold" ]] || mv "$pold" "$published_proc"
    [[ ! -d "$rold" ]] || mv "$rold" "$published_res"
    return 1
  fi
  rm -rf "$pold" "$rold"
  return 0
}
timelog 'Publishing validated outputs; replacing any prior site folders entirely'
publish_site
timelog "Published Processed/$fileName and Results/$fileName; metadata and provenance included"
