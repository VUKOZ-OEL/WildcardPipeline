#!/usr/bin/env bash
# WILDCARD production output contract. Clean only the per-job SCRATCH results dir.
# Called after the scientific metric modules and before ValidateOutputs.R.
set -Eeuo pipefail
if (($# != 2)); then echo 'Usage: ProductionOutputContract.sh <scratch-results-dir> <las-stem>' >&2; exit 2; fi
stage="$1"
stem="$2"
[[ -d "$stage" && ! -L "$stage" ]] || { echo "ERROR: scratch results directory is missing or symlinked: $stage" >&2; exit 2; }
[[ "$stem" =~ ^[A-Za-z0-9._-]+$ ]] || { echo 'ERROR: invalid LAS stem' >&2; exit 2; }
[[ -n "$stem" && "$stem" != '.' && "$stem" != '..' ]] || { echo 'ERROR: unsafe LAS stem' >&2; exit 2; }
# Never allow this destructive filter to run on persistent Results/<site>.
# WildcardPipeline.sh establishes SCRATCHDIR and JOBSCRATCH="$SCRATCHDIR/wildcard_...".
[[ -n "${SCRATCHDIR:-}" && -d "$SCRATCHDIR" ]] || { echo 'ERROR: PBS SCRATCHDIR is required for the job-private output filter' >&2; exit 2; }
[[ "$stage" == "${SCRATCHDIR%/}"/wildcard_*/Results/"$stem" ]] || { echo "ERROR: refusing to filter a path outside a WILDCARD job scratch folder: $stage" >&2; exit 2; }

declare -A keep=()
for name in DTM DTM_05 CHM CHM_05; do
  keep["$name.tif"]=1
  keep["$name.png"]=1
done
keep['CHM_hist.png']=1
for name in TopCanopyHeight MeanCanopyHeight CanopyHeightCoV CanopyDensity CanopyRugosity CanopyOccupancy RelativeLocalOccupancy GapFraction_points GapFraction_voxels DeepGapFraction_points DeepGapFraction_voxels H ENL1 ENL2 VCI UCI NRD; do
  keep["${stem}_${name}.tif"]=1
  keep["${stem}_${name}.png"]=1
done
keep["${stem}_TopCanopyHeight_hist.png"]=1
for name in CanopyDensityMetrics CanopyVolumeMetrics gappines_metrics HeightVariabilityMetrics vertical_structure_metrics; do
  keep["${stem}_${name}.txt"]=1
done
keep['raster_metadata.csv']=1
keep['processing_parameters.tsv']=1

# Restrict final site results to the original WILDCARD deliverables.
# Filter only a job-private scratch folder, never the persistent user Results folder.
removed=0
shopt -s nullglob dotglob
for item in "$stage"/*; do
  name="$(basename "$item")"
  if [[ -n "${keep[$name]:-}" ]]; then
    [[ -f "$item" && ! -L "$item" ]] || { echo "ERROR: expected result is not a regular file: $name" >&2; exit 3; }
    continue
  fi
  echo "[OUTPUT CLEAN] Excluding non-production intermediate/diagnostic: $name"
  rm -rf -- "$item"
  removed=$((removed+1))
done
shopt -u nullglob dotglob

# QA is responsible for science/metadata; this guard only preserves the file set.
count=0
for name in DTM DTM_05 CHM CHM_05; do
  [[ -s "$stage/$name.tif" ]] || { echo "ERROR: missing required output $name.tif" >&2; exit 3; }
  count=$((count+1))
done
for name in TopCanopyHeight MeanCanopyHeight CanopyHeightCoV CanopyDensity CanopyRugosity CanopyOccupancy RelativeLocalOccupancy GapFraction_points GapFraction_voxels DeepGapFraction_points DeepGapFraction_voxels H ENL1 ENL2 VCI UCI NRD; do
  [[ -s "$stage/${stem}_${name}.tif" ]] || { echo "ERROR: missing required output ${stem}_${name}.tif" >&2; exit 3; }
  count=$((count+1))
done
[[ "$count" == 21 ]] || { echo 'ERROR: incorrect production TIFF manifest' >&2; exit 3; }
echo "[OUTPUT CLEAN] Preserved the 21 required GeoTIFFs and original previews/summaries; excluded=$removed; diagnostics remain outside production Results."
