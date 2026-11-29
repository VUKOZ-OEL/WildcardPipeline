#!/usr/bin/env bash
# PDAL voxel centroid nearest-neighbour; preserves the original LAS CRS/header
# where supported, while still allowing non-essential point dimensions to drop.
set -Eeuo pipefail
IFS=$'\n\t'
if (($# != 3)); then echo 'Usage: CloudHomogenizationGeometricNN.sh <input.las/laz> <output.laz> <xy_voxel_size_or_xy,z>' >&2; exit 2; fi
SOURCE_FILE="$1"; RESULT_FILE="$2"; VOXEL_SPEC="$3"
[[ -s "$SOURCE_FILE" && -d "${SCRATCHDIR:-/missing}" ]] || { echo 'ERROR: Source file or PBS scratch is missing' >&2; exit 2; }
if [[ "$VOXEL_SPEC" == *,* ]]; then RES_XY="${VOXEL_SPEC%%,*}"; RES_Z="${VOXEL_SPEC#*,}"; else RES_XY="$VOXEL_SPEC"; RES_Z="$VOXEL_SPEC"; fi
if ! awk -v a="$RES_XY" -v b="$RES_Z" 'BEGIN{if(a !~ /^[0-9]+([.][0-9]+)?$/ || b !~ /^[0-9]+([.][0-9]+)?$/ || a + 0 <= 0 || b + 0 <= 0) exit 1}'; then
  echo 'ERROR: Invalid voxel dimensions' >&2; exit 2
fi
WORK="$(mktemp -d "$SCRATCHDIR/wildcard_pdal_XXXXXXXX")"
trap 'rc=$?; if ((rc == 0)); then rm -rf "$WORK"; else echo "[PDAL] Failed; intermediates preserved: $WORK" >&2; fi' EXIT
PDAL_IMG_SOURCE="/storage/brno2/home/krucek/bluecat/singularity_img/pdal.img"
PDAL_IMG_DEST="$SCRATCHDIR/pdal.img"
[[ -s "$PDAL_IMG_SOURCE" ]] || { echo 'ERROR: PDAL Singularity image unavailable' >&2; exit 2; }
if [[ ! -s "$PDAL_IMG_DEST" ]]; then cp "$PDAL_IMG_SOURCE" "$PDAL_IMG_DEST"; fi
source_ext="${SOURCE_FILE##*.}"
source_ext="${source_ext,,}"
[[ "$source_ext" == 'las' || "$source_ext" == 'laz' ]] || { echo 'ERROR: Expected input .las or .laz' >&2; exit 2; }
cp "$SOURCE_FILE" "$WORK/in.$source_ext"
scale_z="$(awk -v xy="$RES_XY" -v z="$RES_Z" 'BEGIN{printf "%.17g", xy/z}')"
unscale_z="$(awk -v xy="$RES_XY" -v z="$RES_Z" 'BEGIN{printf "%.17g", z/xy}')"
zshift="$(awk -v z="$RES_Z" 'BEGIN{printf "%.17g", z/2}')"
# WILDCARD_MANUAL_EPSG_PATCH_V1: PDAL CRS assignment (not a coordinate transformation).
manual_srs="${WILDCARD_MANUAL_EPSG:-}"
reader_crs_option=""
writer_crs_option=""
if [[ -n "$manual_srs" ]]; then
  [[ "$manual_srs" =~ ^EPSG:[1-9][0-9]*$ ]] || { echo "ERROR: Invalid authoritative CRS $manual_srs" >&2; exit 2; }
  reader_crs_option=', "override_srs":"'"$manual_srs"'"'
  writer_crs_option=', "a_srs":"'"$manual_srs"'"'
  echo "[CRS OVERRIDE] PDAL will assign $manual_srs to homogenized output; source XYZ untouched"
fi
cat > "$WORK/pdal_pipeline.json" <<EOF
{
  "pipeline": [
    {"type":"readers.las", "filename":"in.$source_ext"$reader_crs_option},
    {"type":"filters.transformation", "matrix":"1 0 0 0  0 1 0 0  0 0 1 -$zshift  0 0 0 1"},
    {"type":"filters.transformation", "matrix":"1 0 0 0  0 1 0 0  0 0 $scale_z 0  0 0 0 1"},
    {"type":"filters.voxelcentroidnearestneighbor", "cell":$RES_XY},
    {"type":"filters.transformation", "matrix":"1 0 0 0  0 1 0 0  0 0 $unscale_z 0  0 0 0 1"},
    {"type":"filters.transformation", "matrix":"1 0 0 0  0 1 0 0  0 0 1 $zshift  0 0 0 1"},
    {"type":"writers.las", "filename":"cloud.laz", "forward":"all"$writer_crs_option}
  ]
}
EOF
# 'forward=all' copies supported source header fields, original scales/offsets,
# VLRs and CRS while not forcing old LAS 1.2 point formats. No extra_dims=all:
# arbitrary extra per-point attributes may be dropped as approved.
echo "[PDAL] Original source: $SOURCE_FILE"
echo "[PDAL] Homogenization voxel XY=$RES_XY Z=$RES_Z; forwarding source header fields and SRS"
echo '[PDAL HEADER SOURCE BEGIN]'
if ! singularity exec --pwd /data -B "$WORK:/data" "$PDAL_IMG_DEST" pdal info --metadata "/data/in.$source_ext"; then echo '[PDAL WARNING] pdal info source metadata unavailable; R header logger will still inspect it'; fi
echo '[PDAL HEADER SOURCE END]'
singularity exec --pwd /data -B "$WORK:/data" "$PDAL_IMG_DEST" pdal pipeline /data/pdal_pipeline.json
[[ -s "$WORK/cloud.laz" ]] || { echo 'ERROR: PDAL produced no cloud' >&2; exit 3; }
echo '[PDAL HEADER RESULT BEGIN]'
if ! singularity exec --pwd /data -B "$WORK:/data" "$PDAL_IMG_DEST" pdal info --metadata /data/cloud.laz; then echo '[PDAL WARNING] pdal info result metadata unavailable; R header logger will still inspect it'; fi
echo '[PDAL HEADER RESULT END]'
mkdir -p "$(dirname "$RESULT_FILE")"
cp "$WORK/cloud.laz" "$RESULT_FILE"
[[ -s "$RESULT_FILE" ]] || { echo 'ERROR: Homogenized result not copied' >&2; exit 3; }
echo "[PDAL] Output: $RESULT_FILE"
