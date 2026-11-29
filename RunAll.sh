#!/usr/bin/env bash
#PBS -N Wildcard_batch
#PBS -l select=1:ncpus=5:mem=256gb:scratch_local=450gb
#PBS -l walltime=48:00:00
#PBS -v AWS_SHARED_CREDENTIALS_FILE=/storage/brno2/home/mihazivec/.aws/credentials
set -Eeuo pipefail
IFS=$'\n\t'
trap 'rc=$?; echo "ERROR: RunAll.sh failed at line ${LINENO} (exit $rc)" >&2; exit "$rc"' ERR

# --------------------------- USER SETTINGS ---------------------------------
S3_SUBFOLDER="UNITO"
NOFELEMENTS="10"
VOXELSIZE="0.2"
MAX_NORMALIZED_HEIGHT=""
# WILDCARD_MANUAL_EPSG_PATCH_V1: optional authoritative CRS; empty = original LAS CRS.
MANUAL_EPSG=""   # e.g. "5514" or "EPSG:5514"; SET only if verified.
POLYGON_S3_SUBDIR="polygon"          # Or e.g. polygons/Marashka_chuka_04
POLYGON_SHP_FILENAME=""               # Optional ONE explicit polygon for all files; otherwise auto.
SITE_ID_OVERRIDE=""                   # Optional constant site_id override (usually leave empty).
SITE_ID_STRIP_MARKER=""          # Derive site_id from LAZ filename.
POLYGON_MATCH_DROP_SUFFIX="_ULS"     # Fallback after exact stem / site_id.
# Optional per-file composite-feature mapping; applies to any provider.
# Format: ["LAS_stem"]="polygon_filename.shp|feature_id".
declare -A POLYGON_FEATURE_MAP=(
  ["NPS__20__Spicnik__1__ULS"]="NPS__20__Spicnik_ULS_CHM_split.shp|1"
  ["NPS__20__Spicnik__2__ULS"]="NPS__20__Spicnik_ULS_CHM_split.shp|2"
)
# ---------------------------------------------------------------------------
BASEDIR="${WILDCARD_BASEDIR:-/storage/brno2/home/mihazivec/Wildcard_v2}"
S5_PROFILE="s3cmd_access"
S5_ENDPOINT="https://s3.cl4.du.cesnet.cz"
S3_BUCKET="wp3"
s5() { s5cmd --profile "$S5_PROFILE" --endpoint-url="$S5_ENDPOINT" "$@"; }
command -v s5cmd >/dev/null || { echo 'ERROR: s5cmd is not available' >&2; exit 127; }
[[ -f "$BASEDIR/WildcardPipeline.sh" ]] || { echo 'ERROR: Pipeline script is missing' >&2; exit 2; }
source "$BASEDIR/Code/S3PolygonMatch.sh"
if [[ ! "$NOFELEMENTS" =~ ^[0-9]+$ || "$NOFELEMENTS" -lt 1 ]]; then echo 'ERROR: invalid NOFELEMENTS' >&2; exit 2; fi
POLYGON_REMOTE_PREFIX="s3://$S3_BUCKET/${S3_SUBFOLDER%/}/${POLYGON_S3_SUBDIR#/}"
TARGET_DIR="$BASEDIR/Data/${S3_SUBFOLDER%/}"
mkdir -p "$TARGET_DIR"
wildcard_list_polygons
laz_listing="$(s5 ls "s3://$S3_BUCKET/${S3_SUBFOLDER%/}/*.laz" || true)"
las_listing="$(s5 ls "s3://$S3_BUCKET/${S3_SUBFOLDER%/}/*.las" || true)"
# Resolve discovered objects to full S3 URIs before passing them to s5cmd cp.
# Some s5cmd endpoints return bare filenames instead of full s3:// URLs.
mapfile -t S3_LAZ_PATHS < <(
  printf '%s\n%s\n' "$laz_listing" "$las_listing" | awk 'NF {print $NF}' |
  while IFS= read -r object; do
    [[ "${object,,}" == *.laz || "${object,,}" == *.las ]] || continue
    wildcard_s3_object_uri "s3://$S3_BUCKET/${S3_SUBFOLDER%/}" "$object"
    printf '\n'
  done | sort -u
)
if ((${#S3_LAZ_PATHS[@]} == 0)); then echo 'ERROR: No LAS/LAZ objects found in selected S3 folder' >&2; exit 2; fi
DEFAULT_POLYGON_SHP_FILENAME="$POLYGON_SHP_FILENAME"
PROCESSED=0; FAILED=0; SKIPPED=0
FAILED_FILES=(); SKIPPED_FILES=()
echo "Batch: ${#S3_LAZ_PATHS[@]} LAS/LAZ objects; polygon index: ${#S3_POLYGON_FILES[@]} entries"
for S3_LAZ in "${S3_LAZ_PATHS[@]}"; do
  S3_FILENAME="${S3_LAZ##*/}"
  FILE_STEM="${S3_FILENAME%.*}"
  # Restore defaults for each site to avoid carrying a previous site's choice.
  POLYGON_SHP_FILENAME="$DEFAULT_POLYGON_SHP_FILENAME"
  POLYGON_FEATURE_ID=""
  if [[ -n "${POLYGON_FEATURE_MAP[$FILE_STEM]-}" ]]; then
    IFS='|' read -r POLYGON_SHP_FILENAME POLYGON_FEATURE_ID <<< "${POLYGON_FEATURE_MAP[$FILE_STEM]}"
    if [[ -z "$POLYGON_SHP_FILENAME" || -z "$POLYGON_FEATURE_ID" ]]; then
      FAILED=$((FAILED + 1)); FAILED_FILES+=("$S3_FILENAME (invalid polygon feature mapping)"); continue
    fi
  fi
  SITE_ID="$(wildcard_derive_site_id "$FILE_STEM")"
  echo "========== $S3_FILENAME | SITE_ID=$SITE_ID =========="
  if [[ -z "$SITE_ID" ]]; then FAILED=$((FAILED + 1)); FAILED_FILES+=("$S3_FILENAME (empty SITE_ID)"); continue; fi
  if ! POLYGON_S3="$(wildcard_select_polygon "$FILE_STEM" "$SITE_ID")"; then
    SKIPPED=$((SKIPPED + 1)); SKIPPED_FILES+=("$S3_FILENAME (polygon absent or ambiguous)"); continue
  fi
  TARGET_LAZ="$TARGET_DIR/$S3_FILENAME"
  if ! s5 cp "$S3_LAZ" "$TARGET_LAZ"; then FAILED=$((FAILED + 1)); FAILED_FILES+=("$S3_FILENAME (download)"); continue; fi
  POLY_FOLDER="$TARGET_DIR/polygons/.matched_$FILE_STEM"
  if ! POLY_PATH="$(wildcard_fetch_polygon "$POLYGON_S3" "$POLY_FOLDER")"; then FAILED=$((FAILED + 1)); FAILED_FILES+=("$S3_FILENAME (shapefile download/incomplete)"); continue; fi
  # Generic XY check for every polygon, with optional composite-feature selection.
  POLY_PREP_DIR="$POLY_FOLDER/_prepared_2d"
  POLY_PREP_NAME="${FILE_STEM}_2d.shp"
  mkdir -p "$POLY_PREP_DIR"
  LIDR_IMAGE="${WILDCARD_LIDR_IMAGE:-/storage/brno2/home/krucek/bluecat/singularity_img/lidr.img}"
  if ! singularity exec -B "$POLY_FOLDER:/poly" -B "$BASEDIR/Code:/scripts:ro" "$LIDR_IMAGE" Rscript /scripts/PreparePolygon2D.R "/poly/$(basename "$POLY_PATH")" "/poly/_prepared_2d/$POLY_PREP_NAME" "$POLYGON_FEATURE_ID"; then
    FAILED=$((FAILED + 1)); FAILED_FILES+=("$S3_FILENAME (polygon feature/2D preparation)"); continue
  fi
  if [[ -s "$POLY_PREP_DIR/$POLY_PREP_NAME" ]]; then POLY_PATH="$POLY_PREP_DIR/$POLY_PREP_NAME"; fi
  if "$BASEDIR/WildcardPipeline.sh" "$TARGET_LAZ" "$POLY_PATH" "$NOFELEMENTS" "$VOXELSIZE" "$SITE_ID" "$MAX_NORMALIZED_HEIGHT" "$MANUAL_EPSG"; then
    PROCESSED=$((PROCESSED + 1)); echo "SUCCESS: $S3_FILENAME"
  else
    rc=$?; FAILED=$((FAILED + 1)); FAILED_FILES+=("$S3_FILENAME (pipeline exit $rc)")
    echo "ERROR: $S3_FILENAME failed with status $rc; continuing batch" >&2
  fi
done
printf '\nBatch results: successful=%d failed=%d skipped=%d total=%d\n' "$PROCESSED" "$FAILED" "$SKIPPED" "${#S3_LAZ_PATHS[@]}"
if ((${#FAILED_FILES[@]})); then printf 'FAILED: %s\n' "${FAILED_FILES[@]}"; fi
if ((${#SKIPPED_FILES[@]})); then printf 'SKIPPED: %s\n' "${SKIPPED_FILES[@]}"; fi
# Both failed and missing sites are non-successful: do not report a green batch.
if ((FAILED > 0 || SKIPPED > 0)); then exit 1; fi
