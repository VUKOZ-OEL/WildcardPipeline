# Forestry LiDAR Processing Pipeline

A processing pipeline for deriving raster-based forest structure metrics from forest LiDAR point clouds (LAS/LAZ). The workflow includes point-cloud homogenization, terrain modelling, height normalization, metric calculation, and validation within site polygons.

## Repository structure

* `Run.sh` — submits one selected point cloud and site polygon.
* `RunAll.sh` — submits a batch of LAS/LAZ files from an S3 folder.
* `RunMultiPolygonArray.sh` — processes several plots from **one shared point cloud**, using a PBS job array.
* `WildcardPipeline.sh` — performs the main site-processing workflow.
* `multi\_polygon\_plots.tsv` — plot manifest for the multi-polygon launcher.
* `Code/` — processing, metric, polygon-handling, and validation scripts.
* `Documentation/` — mathematical and technical documentation.

## Requirements

The scripts are designed for a Linux HPC environment with **PBS**, **Singularity**, **PDAL**, and **R** (including packages such as `lidR`, `terra`, `sf`, `raster`, `data.table`, and `ggplot2`). S3-based launchers require `s5cmd` and access to the appropriate object storage. Configure institution-specific storage, container, and working-directory paths before running.

## Running the pipeline

### One site or a batch of point clouds

Configure inputs, polygon selection, processing parameters, and paths in `Run.sh` or `RunAll.sh`, then submit the relevant PBS job:

```bash
qsub Run.sh
# or
qsub RunAll.sh
```

### Several plots in one shared LAS/LAZ file

`RunMultiPolygonArray.sh` uses the **same source point cloud for every plot**. Each PBS array task selects one polygon from `multi\_polygon\_plots.tsv` and publishes results under a distinct output plot ID.

1. In `RunMultiPolygonArray.sh`, configure `S3\_BUCKET`, `S3\_SUBFOLDER`, `S3\_FILENAME` (the common LAS/LAZ file), `POLYGON\_S3\_SUBDIR`, the processing parameters, and environment-specific paths.
2. Create `multi\_polygon\_plots.tsv` in the configured pipeline base directory (or set `WILDCARD\_PLOT\_MANIFEST`). Each non-comment row must contain **four TAB-separated fields**, with no header:

```text
   output\_plot\_id<TAB>polygon\_filename\_or\_relative\_path<TAB>feature\_id\_or\_-<TAB>site\_id\_or\_-
   ```

   For example, a plot in a single-feature shapefile can use `-` in the last two fields. Output plot IDs must be unique; `-` denotes no feature-ID or site-ID override.

3. Submit one PBS array task per non-comment manifest row (run from the repository directory on the HPC system):

```bash
   N=$(grep -cvE '^\[\[:space:]]\*(#|$)' multi\_polygon\_plots.tsv)
   qsub -J "1-${N}" RunMultiPolygonArray.sh
   ```

The array index starts at **1**. The launcher stages the shared LAS/LAZ and the selected polygon separately for each task, then calls `WildcardPipeline.sh`. It requires a configured base directory and PBS job-array support. Do not submit this launcher with plain `qsub RunMultiPolygonArray.sh`, because the script expects an array index (or an explicitly set `PLOT\_ROW`).

## Outputs

Successful runs publish point-cloud products under `Processed/`, raster metrics and related summaries under `Results/`, and execution logs under `logs/`. The production output contract specifies **21 GeoTIFF products** per processed site.

## Documentation

For metric definitions, mathematical formulations, processing procedures, and implementation assumptions, see the [Forestry LiDAR Processing Pipeline documentation](Documentation/Forestry%20LiDAR%20processing%20pipeline.pdf). This document describes only methods implemented in this pipeline; it is not a review of all available forest structure metrics.

License and citation metadata will be added separately.
