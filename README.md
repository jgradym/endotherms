# Endotherms suppress ectotherm diversity in the cold

Analysis code for the manuscript of the same title. The repository holds the full pipeline for the two parts of the study: the global analysis of vertebrate richness against temperature, and the mouse–cockroach predation trials.

## Contents

| File | Purpose | Produces |
|---|---|---|
| `0_range_rasters.sh` | Projects range polygons, merges each species' ranges, and rasterizes clade richness on the terrestrial grid (GDAL) | Clade richness rasters read by `spatial_analysis.R` |
| `0_cbpm_npp.sh` | Converts monthly marine net primary production (NPP) files to a 2003–2022 mean (GDAL, Python) | Mean marine NPP raster read by `spatial_analysis.R` |
| `spatial_analysis.R` | Environmental layers, richness rasters, thermal sensitivity models, robustness analyses, projections, figures | `Spatial_results.xlsx` (Data S1); Figs. 1–3, 6, S1–S8, S12; Tables S1–S3 |
| `experimental_analysis.R` | Cleaning of pose-estimation tracks, mixed models of locomotion, pursuit and capture, figures | `Experimental_results.xlsx` (Data S2); Figs. 4, 5, S9–S11; Table S4 |
| `python/` | Assembly of frame-level pose-estimation tables and chamber temperature logging (see `python/README_Python.md`) | Frame-level tables read by Part 1 of `experimental_analysis.R` |

The first sheet of each results workbook is an index listing every sheet, its contents, and where it is used in the manuscript; the second is a glossary defining every column name, with units.

## Requirements

R 4.5.1. Package versions used for the published results:

| Used by | Packages |
|---|---|
| Both scripts | `tidyverse` 2.0.0 (`dplyr` 1.1.4, `ggplot2` 3.5.2), `openxlsx` 4.2.8, `ggnewscale` 0.5.2, `patchwork` 1.3.2 |
| `spatial_analysis.R` | `terra` 1.8.60, `sf` 1.0.21, `raster` 3.6.32, `sp` 2.2.0, `readxl` 1.4.5, `ncdf4` 1.24, `Matrix` 1.7.3, `nlme` 3.1.168, `VGAM` 1.1.13, `spdep` 1.3.13, `gstat` 2.1.4, `INLA` 25.6.7, `rfishbase` 5.0.1, `DBI` 1.2.3, `RSQLite` 2.4.1, `colorspace` 2.1.1, `ggrastr` 1.0.2, `rasterVis` 0.51.6, `latticeExtra` 0.6.30, `gridExtra` 2.3, `egg` 0.4.5, `scales` 1.4.0 |
| `experimental_analysis.R` | `data.table` 1.17.8, `lme4` 1.1.37, `lmerTest` 3.2.1, `MuMIn` 1.48.11, `emmeans` 1.11.2.8, `performance` 0.15.1 |

Shell scripts: GDAL (with the HDF4 driver for `0_cbpm_npp.sh`); Python 3 with `rasterio` and `numpy`.

`INLA` is not on CRAN; see https://www.r-inla.org/download-install. It is needed only for the BYM2 spatial models (modules `bym_terra`, `bym_marine`).

## Data root

All scripts read from and write to one data root folder. Nothing is written inside the repository.

```r
root      <- "<path to data root>"   # spatial_analysis.R
data_root <- "<path to data root>"   # experimental_analysis.R
```

Alternatively, set the environment variable `PREDATION_DATA_ROOT`, which both R scripts and both shell scripts read:

```bash
export PREDATION_DATA_ROOT="<path to data root>"
```

Layout under the data root:

```
Richness_Distributions/
  rangepolygons_raw/     range polygons as downloaded
  rangepolygons/         projected polygons            (0_range_rasters.sh)
  richnessrasters/       clade richness rasters        (0_range_rasters.sh)
  stacks/                squamate and frog test taxa   (spatial_analysis.R, Part 2)
  marine_spp/            marine bird and reptile species lists
Spatial_data/
  terrestrial/           climate, elevation, NPP, soil temperature, plant richness, trait tables
  marine/                sea surface temperature, NPP, depth, sea ice, richness
  boundaries/            land, ocean, lake, and estuary outlines
  climate/CMIP6/         projected temperature fields
Spatial_results/
  model_fits/Spatial_results.xlsx
  figures/
Experim_data/            frame-level tracks and trial-level tables (read only)
Experim_results/
  Experimental_results.xlsx
  figures/
```

Exact file names are defined in section 0.1 of `spatial_analysis.R` and section 0.2 of `experimental_analysis.R`. The AquaMaps database is read from the default macOS location of the `aquamapsdata` package (`aquamaps_db_path` in section 0.1).

## Data sources

Spatial inputs are public but are not redistributed here; several carry terms of use that do not permit redistribution. Each is obtained from its provider.

| Data | Source |
|---|---|
| Mammal and amphibian ranges | IUCN Red List spatial data, version 2023-1 |
| Shark and ray ranges | IUCN Red List spatial data, version 2025-2 |
| Bird ranges | BirdLife International and Handbook of the Birds of the World, version 2017.2 |
| Reptile ranges | Global Assessment of Reptile Distributions (GARD) 1.1, Roll et al. 2017 |
| Marine fish ranges | AquaMaps, version 10/2019 |
| Marine mammal ranges | AquaMaps, through SeaLifeBase, version 08/2021 |
| Fish habitat and depth | FishBase, version 04/2025, through `rfishbase` |
| Squamate habitat and activity traits | Chen et al. 2025; SquamBase (Meiri 2024) |
| Vascular plant richness | Cai et al. 2023 |
| Terrestrial climate and elevation | WorldClim 2.1 |
| Terrestrial NPP | MODIS MOD17A3HGF v6.1, 2001–2020 mean, exported from Google Earth Engine |
| Soil temperature | Lembrechts et al. 2022 |
| Sea surface temperature | Bio-ORACLE v3.0, 2000–2019 |
| Marine NPP | Carbon-based Productivity Model, Oregon State Ocean Productivity |
| Bathymetry | GEBCO 2024 |
| Sea ice concentration | NSIDC G02202 v6 |
| Projected temperature | CMIP6, CESM2 (file names in section 0.1 of `spatial_analysis.R`) |
| Ross Sea food web | Pinkerton et al. 2010, Tables 5 and 6 (values entered in module 5.10) |

Full citations are in the manuscript Methods.

Per-trial experimental tables and all statistics are in Data S2. Frame-level pose-estimation tracks (about 28 GB) are available from the corresponding author on request.

## Running the spatial analysis

1. Shell stage, once, in a terminal:

   ```bash
   export PREDATION_DATA_ROOT="<path to data root>"
   chmod +x 0_range_rasters.sh 0_cbpm_npp.sh
   run_project=true ./0_range_rasters.sh
   ./0_cbpm_npp.sh
   ```

2. R stage. The script is modular: each module is wrapped in `if (run$<module>)` and loads what it needs, so modules can be run singly or together.

   ```r
   root <- "<path to data root>"
   spatial_script <- "<path>/spatial_analysis.R"

   source(spatial_script)                        # default modules
   run_only("paired_contrasts"); source(spatial_script)
   run_all(); source(spatial_script)             # every module
   rm(run); source(spatial_script)               # restore defaults
   ```

| Part | Modules | Needs |
|---|---|---|
| 1 Environmental inputs | `abiotic_terra`, `marine_env` | Raw climate, NPP, depth, and sea ice files |
| 2 Richness rasters | `herp_rasters`, `toad_rasters`, `plant_rich`, `fish_rich`, `marine_endo_rich` | Range polygons, AquaMaps, trait tables |
| 3 Assembly | `compile_terra`, `compile_marine`, `species_counts` | Outputs of Parts 1–2 |
| 4 Thermal sensitivity models | `ols_terra`, `ols_marine`, `gls`, `bym_terra`, `bym_marine` | Cell tables from Part 3 |
| 5 Robustness | `predictor_checks`, `soil_temperature`, `benthic_demersal`, `paired_contrasts`, `rarefaction`, `count_models`, `grain_sensitivity`, `activity_time`, `freshwater_window`, `silverfish_predation` | Cell tables; some modules also need range polygons |
| 6 Projections | `projections` | Raster stacks from Part 3, CMIP6 files |
| 7–8 Figures | `fig_main`, `fig_supp` | Results workbook, cell tables |
| 9 Reported statistics | `stats` | Results workbook |

Example: the paired contrasts (Fig. 3, Table S3) in a new R session.

```r
root <- "<path to data root>"
run  <- list(paired_contrasts = TRUE)            # this module only
source("<path>/spatial_analysis.R")
```

The module prints its results and writes the `stats_contrasts` sheets to `Spatial_results.xlsx`. It reads the fits written by `ols_terra` and `ols_marine`, so those modules must have run once; to run all three together, use `run <- list(ols_terra = TRUE, ols_marine = TRUE, paired_contrasts = TRUE)`.

Parts 1–3 rebuild the cell tables `terra_df.csv` and `marine_df.csv` from raw data and are off by default. Parts 4–9 need only those two tables, the raster stacks, and the results workbook. The spatial generalized least squares and BYM2 modules are slow and are also off by default.

Rasters and cell tables are written when `save_rasters` is `TRUE` (default); figures when `save_figures` is `TRUE`.

## Running the experimental analysis

```r
data_root <- "<path to data root>"
experimental_script <- "<path>/experimental_analysis.R"

source(experimental_script)                      # default modules
experim_run_only("thermal_sensitivity"); source(experimental_script)
experim_run_all(); source(experimental_script)   # every module
rm(experim_run); source(experimental_script)     # restore defaults
```

| Part | Content |
|---|---|
| 1 | Frame-level cleaning of pose-estimation tracks to per-trial tables |
| 2 | Analysis trial sets |
| 3 | Model selection and thermal-phase comparison |
| 4 | Thermal sensitivity (*E*) of locomotion, pursuit, and capture |
| 5 | Hot–cold contrasts, training regressions, modeled means |
| 6 | Per-mouse estimates, body temperature, locomotion thresholds, counts |
| 7–8 | Figures |
| 9 | Manuscript values |

Example: the thermal sensitivity estimates (Table S4) in a new R session.

```r
data_root   <- "<path to data root>"
experim_run <- list(thermal_sensitivity = TRUE)  # this module only
source("<path>/experimental_analysis.R")
```

Part 1 reads the frame-level tracks and is off by default; Parts 2–9 run from the per-trial tables it writes to the workbook (sheets `trials_`), which are the source of all reported results.

## Contact

John M. Grady, jgradym@gmail.com
