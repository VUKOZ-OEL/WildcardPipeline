#!/usr/bin/env bash
#PBS -N Wildcard_multi
#PBS -l select=1:ncpus=5:mem=256gb:scratch_local=450gb
#PBS -l walltime=48:00:00
#PBS -v AWS_SHARED_CREDENTIALS_FILE=/storage/brno2/home/mihazivec/.aws/credentials
# Each PBS array index runs one polygon against the SAME remote source LAS/LAZ.
# The pipeline is unchanged: its output prefix comes from the temporary LAZ name.
set -Eeuo pipefail
IFS=$'\n\t'
trap 'rc=$?; echo "ERROR: RunMultiPolygonArray.sh failed at line ${LINENO} (exit $rc)" >&2; exit "$rc"' ERR

# ----------------------- USER SETTINGS -----------------------------------
S3_BUCKET="wp2"
S3_SUBFOLDER="FVA-BW"          # Example: VUK
S3_FILENAME="FVA-BW__14__Wildseemoor__1123__ULS.laz"       # The ONE source LAS/LAZ for every plot
POLYGON_S3_SUBDIR="CroppedPolygons"        # Polygon directory under the provider
NOFELEMENTS="10"
VOXELSIZE="0.2"
MAX_NORMALIZED_HEIGHT=""             # Empty = disabled
MANUAL_EPSG=""                      # Optional: verified EPSG for shared source LAZ (e.g. "5514")
ALLOW_REPLACE_EXISTING="0"          # 1 allows rerunning a previously published plot
# -------------------------------------------------------------------------
BASEDIR="${WILDCARD_BASEDIR:-/storage/brno2/home/mihazivec/Wildcard_v2}"
MANIFEST="${WILDCARD_PLOT_MANIFEST:-$BASEDIR/multi_polygon_plots.tsv}"
S5_PROFILE="s3cmd_access"
S5_ENDPOINT="https://s3.cl4.du.cesnet.cz"
LIDR_IMAGE="${WILDCARD_LIDR_IMAGE:-/storage/brno2/home/krucek/bluecat/singularity_img/lidr.img}"
s5() { s5cmd --profile "$S5_PROFILE" --endpoint-url="$S5_ENDPOINT" "$@"; }
command -v s5cmd >/dev/null || { echo 'ERROR: s5cmd is unavailable' >&2; exit 127; }
command -v singularity >/dev/null || { echo 'ERROR: singularity is unavailable' >&2; exit 127; }
[[ -s "$BASEDIR/WildcardPipeline.sh" ]] || { echo 'ERROR: WildcardPipeline.sh is missing' >&2; exit 2; }
[[ -s "$BASEDIR/Code/PreparePolygon2D.R" ]] || { echo 'ERROR: Code/PreparePolygon2D.R is missing' >&2; exit 2; }
[[ -s "$MANIFEST" ]] || { echo "ERROR: Missing plot manifest: $MANIFEST" >&2; exit 2; }
[[ "$NOFELEMENTS" =~ ^[0-9]+$ && "$NOFELEMENTS" -ge 1 ]] || { echo 'ERROR: NOFELEMENTS must be positive integer' >&2; exit 2; }
[[ "$S3_FILENAME" == *.las || "$S3_FILENAME" == *.laz || "$S3_FILENAME" == *.LAS || "$S3_FILENAME" == *.LAZ ]] || { echo 'ERROR: S3_FILENAME must be .las or .laz' >&2; exit 2; }

# Each nonempty, non-comment line is exactly four TAB-separated columns:
# output_plot_id<TAB>polygon_filename_or_relative_path<TAB>feature_id_or_-<TAB>site_id_or_-
# Keep one line per plot. The manifest contains no header row.
mapfile -t PLOT_ROWS < <(grep -vE '^[[:space:]]*(#|$)' "$MANIFEST" | sed 's/\r$//')
# Reject duplicated output IDs or malformed rows BEFORE any S3 download.
if ! printf '%s\n' "${PLOT_ROWS[@]}" | awk -F '\t' '
  NF != 4 {print "ERROR: Manifest row " NR " does not have 4 columns" > "/dev/stderr"; bad=1}
  seen[$1]++ {print "ERROR: Duplicate output plot ID: " $1 > "/dev/stderr"; bad=1}
  END {exit bad}
'; then exit 2; fi
ROW_INDEX="${PLOT_ROW:-${PBS_ARRAY_INDEX:-}}"
[[ "$ROW_INDEX" =~ ^[1-9][0-9]*$ ]] || { echo 'ERROR: Run using qsub -J 1-N or set PLOT_ROW=1 for a single row' >&2; exit 2; }
((ROW_INDEX <= ${#PLOT_ROWS[@]})) || { echo "ERROR: PLOT_ROW=$ROW_INDEX but manifest has ${#PLOT_ROWS[@]} rows" >&2; exit 2; }
ROW="${PLOT_ROWS[$((ROW_INDEX - 1))]}"
[[ $(awk -F '\t' '{print NF}' <<< "$ROW") -eq 4 ]] || { echo "ERROR: Plot manifest row $ROW_INDEX requires exactly 4 TAB-separated fields" >&2; exit 2; }
IFS=$'\t' read -r OUTPUT_PLOT_NAME POLYGON_SHP_FILENAME POLYGON_FEATURE_ID SITE_ID_OVERRIDE <<< "$ROW"
[[ "$OUTPUT_PLOT_NAME" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo "ERROR: Invalid output plot ID '$OUTPUT_PLOT_NAME'" >&2; exit 2; }
[[ -n "$POLYGON_SHP_FILENAME" && "${POLYGON_SHP_FILENAME,,}" == *.shp ]] || { echo 'ERROR: Polygon filename must end in .shp' >&2; exit 2; }
[[ "$POLYGON_SHP_FILENAME" != *'..'* ]] || { echo 'ERROR: Relative polygon filename cannot contain ..' >&2; exit 2; }
[[ "$POLYGON_FEATURE_ID" == '-' ]] && POLYGON_FEATURE_ID=''
[[ "$SITE_ID_OVERRIDE" == '-' ]] && SITE_ID_OVERRIDE=''
SITE_ID="${SITE_ID_OVERRIDE:-$OUTPUT_PLOT_NAME}"

if [[ "$ALLOW_REPLACE_EXISTING" != '1' && ( -e "$BASEDIR/Results/$OUTPUT_PLOT_NAME" || -e "$BASEDIR/Processed/$OUTPUT_PLOT_NAME" ) ]]; then
  echo "ERROR: An output folder for '$OUTPUT_PLOT_NAME' already exists; choose a unique ID or set ALLOW_REPLACE_EXISTING=1" >&2
  exit 2
fi

S3_LAZ="s3://$S3_BUCKET/${S3_SUBFOLDER%/}/$S3_FILENAME"
POLYGON_REMOTE_PREFIX="s3://$S3_BUCKET/${S3_SUBFOLDER%/}/${POLYGON_S3_SUBDIR#/}"
if [[ "$POLYGON_SHP_FILENAME" == s3://* ]]; then
  POLYGON_S3="$POLYGON_SHP_FILENAME"
else
  POLYGON_S3="${POLYGON_REMOTE_PREFIX%/}/${POLYGON_SHP_FILENAME#/}"
fi

# Per-job staging avoids cross-job input/polygon races on the shared filesystem.
JOB_KEY="$(printf '%s' "${PBS_JOBID:-manual}_$$" | sed 's/[^A-Za-z0-9._-]/_/g')"
STAGING_DIR="$BASEDIR/Data/${S3_SUBFOLDER%/}/.multipolygon_staging/${OUTPUT_PLOT_NAME}_$JOB_KEY"
[[ ! -e "$STAGING_DIR" ]] || { echo "ERROR: Staging directory exists: $STAGING_DIR" >&2; exit 2; }
cleanup_staging() {
  rc=$?
  trap - EXIT
  if [[ -d "${STAGING_DIR:-}" ]]; then
    rm -rf -- "$STAGING_DIR" || echo "WARNING: Could not remove temporary input staging: $STAGING_DIR" >&2
  fi
  exit "$rc"
}
trap cleanup_staging EXIT
mkdir -p "$STAGING_DIR"
INPUT_EXT="${S3_FILENAME##*.}"
INPUT_EXT="${INPUT_EXT,,}"
# Crucial: output plot ID, not source LAZ stem, is the staged LAS/LAZ basename.
TARGET_LAZ="$STAGING_DIR/${OUTPUT_PLOT_NAME}.${INPUT_EXT}"
POLY_FOLDER="$STAGING_DIR/polygons"

printf 'Source cloud: %s\nPolygon: %s\nOutput ID: %s\nPolygon feature id: %s\nSITE_ID for feature selection: %s\n' \
  "$S3_LAZ" "$POLYGON_S3" "$OUTPUT_PLOT_NAME" "${POLYGON_FEATURE_ID:-(none)}" "$SITE_ID"
s5 cp "$S3_LAZ" "$TARGET_LAZ"
[[ -s "$TARGET_LAZ" ]] || { echo "ERROR: Source point cloud download failed: $TARGET_LAZ" >&2; exit 3; }

# Reuse the production polygon-fetch routine but bypass its whitespace-sensitive
# auto-discovery: the exact polygon URI comes directly from the manifest.
source "$BASEDIR/Code/S3PolygonMatch.sh"
POLY_PATH="$(wildcard_fetch_polygon "$POLYGON_S3" "$POLY_FOLDER")"

# Generic polygon Z/M flattening and optional feature-id selection, same as Run.sh.
POLY_PREP_DIR="$POLY_FOLDER/_prepared_2d"
POLY_PREP_NAME="${OUTPUT_PLOT_NAME}_2d.shp"
mkdir -p "$POLY_PREP_DIR"
singularity exec -B "$POLY_FOLDER:/poly" -B "$BASEDIR/Code:/scripts:ro" "$LIDR_IMAGE" \
  Rscript /scripts/PreparePolygon2D.R "/poly/$(basename "$POLY_PATH")" "/poly/_prepared_2d/$POLY_PREP_NAME" "$POLYGON_FEATURE_ID"
if [[ -s "$POLY_PREP_DIR/$POLY_PREP_NAME" ]]; then POLY_PATH="$POLY_PREP_DIR/$POLY_PREP_NAME"; fi

# Unmodified production pipeline. All output prefixes are derived from the
# renamed STAGED input file and therefore isolated by OUTPUT_PLOT_NAME.
"$BASEDIR/WildcardPipeline.sh" "$TARGET_LAZ" "$POLY_PATH" "$NOFELEMENTS" "$VOXELSIZE" "$SITE_ID" "$MAX_NORMALIZED_HEIGHT" "$MANUAL_EPSG"
printf 'SUCCESS: %s -> Results/%s and Processed/%s\n' "$S3_FILENAME" "$OUTPUT_PLOT_NAME" "$OUTPUT_PLOT_NAME"
