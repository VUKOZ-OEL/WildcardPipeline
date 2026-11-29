#!/usr/bin/env bash
#PBS -N Wildcard_single
#PBS -l select=1:ncpus=5:mem=256gb:scratch_local=450gb
#PBS -l walltime=48:00:00
#PBS -v AWS_SHARED_CREDENTIALS_FILE=/storage/brno2/home/mihazivec/.aws/credentials
set -Eeuo pipefail
IFS=$'\n\t'
trap 'rc=$?; echo "ERROR: Run.sh failed at line ${LINENO} (exit $rc)" >&2; exit "$rc"' ERR

# --------------------------- USER SETTINGS ---------------------------------
S3_SUBFOLDER="UL"
S3_FILENAME="UL__3__Zdrocle__zd1_ULS.las"
NOFELEMENTS="10"
VOXELSIZE="0.2"
MAX_NORMALIZED_HEIGHT="60"             # Empty disables the post-normalization Z cap.
# WILDCARD_MANUAL_EPSG_PATCH_V1: optional authoritative CRS; empty = original LAS CRS.
MANUAL_EPSG=""   # e.g. "3035" or "EPSG:3035"; SET only if verified.
POLYGON_S3_SUBDIR="CroppedPolygons"          # Can be e.g. polygons
POLYGON_SHP_FILENAME="UL__3__Zdrocle__zd1_without_caves.shp"               # Optional EXACT polygon name or path, HIGHEST priority.
POLYGON_FEATURE_ID=""                #ID if multipolygon is used
SITE_ID_OVERRIDE=""                   # Optional attribute site_id override.
SITE_ID_STRIP_MARKER="_ULS"          # Remove this marker and the rest to derive site_id.
POLYGON_MATCH_DROP_SUFFIX="_ULS"     # Try exact LAZ stem, then site_id, then stripped stem.
# ---------------------------------------------------------------------------
BASEDIR="${WILDCARD_BASEDIR:-/storage/brno2/home/mihazivec/Wildcard_v2}"
S5_PROFILE="s3cmd_access"
S5_ENDPOINT="https://s3.cl4.du.cesnet.cz"
S3_BUCKET="wp2"
s5() { s5cmd --profile "$S5_PROFILE" --endpoint-url="$S5_ENDPOINT" "$@"; }
command -v s5cmd >/dev/null || { echo 'ERROR: s5cmd is not available' >&2; exit 127; }
[[ -f "$BASEDIR/WildcardPipeline.sh" ]] || { echo 'ERROR: Pipeline script is missing' >&2; exit 2; }
source "$BASEDIR/Code/S3PolygonMatch.sh"
if [[ ! "$NOFELEMENTS" =~ ^[0-9]+$ || "$NOFELEMENTS" -lt 1 ]]; then echo 'ERROR: invalid NOFELEMENTS' >&2; exit 2; fi
FILE_STEM="${S3_FILENAME%.*}"
SITE_ID="$(wildcard_derive_site_id "$FILE_STEM")"
[[ -n "$SITE_ID" ]] || { echo 'ERROR: Empty derived SITE_ID' >&2; exit 2; }
POLYGON_REMOTE_PREFIX="s3://$S3_BUCKET/${S3_SUBFOLDER%/}/${POLYGON_S3_SUBDIR#/}"
S3_LAZ="s3://$S3_BUCKET/${S3_SUBFOLDER%/}/$S3_FILENAME"
if ! s5 ls "$S3_LAZ" >/dev/null 2>&1; then echo "ERROR: Input LAZ not found: $S3_LAZ" >&2; exit 2; fi
wildcard_list_polygons
if ! POLYGON_S3="$(wildcard_select_polygon "$FILE_STEM" "$SITE_ID")"; then echo 'ERROR: No unambiguous polygon was selected' >&2; exit 2; fi
TARGET_DIR="$BASEDIR/Data/${S3_SUBFOLDER%/}"
mkdir -p "$TARGET_DIR"
TARGET_LAZ="$TARGET_DIR/$S3_FILENAME"
echo "Input LAZ: $S3_LAZ"
echo "Polygon: $POLYGON_S3"
echo "SITE_ID: $SITE_ID | voxel=$VOXELSIZE | threshold=$NOFELEMENTS | CRS: from LAS header"
s5 cp "$S3_LAZ" "$TARGET_LAZ"
POLY_FOLDER="$TARGET_DIR/polygons/.matched_$FILE_STEM"
POLY_PATH="$(wildcard_fetch_polygon "$POLYGON_S3" "$POLY_FOLDER")"

# Generic XY check for every polygon, with optional composite-feature selection.
POLY_PREP_DIR="$POLY_FOLDER/_prepared_2d"
POLY_PREP_NAME="${FILE_STEM}_2d.shp"
mkdir -p "$POLY_PREP_DIR"
LIDR_IMAGE="${WILDCARD_LIDR_IMAGE:-/storage/brno2/home/krucek/bluecat/singularity_img/lidr.img}"
singularity exec -B "$POLY_FOLDER:/poly" -B "$BASEDIR/Code:/scripts:ro" "$LIDR_IMAGE" Rscript /scripts/PreparePolygon2D.R "/poly/$(basename "$POLY_PATH")" "/poly/_prepared_2d/$POLY_PREP_NAME" "${POLYGON_FEATURE_ID:-}"
if [[ -s "$POLY_PREP_DIR/$POLY_PREP_NAME" ]]; then POLY_PATH="$POLY_PREP_DIR/$POLY_PREP_NAME"; fi

"$BASEDIR/WildcardPipeline.sh" "$TARGET_LAZ" "$POLY_PATH" "$NOFELEMENTS" "$VOXELSIZE" "$SITE_ID" "$MAX_NORMALIZED_HEIGHT" "$MANUAL_EPSG"
