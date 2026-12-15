# ===============================================================
# spatial_analysis.R
# ===============================================================
# Spatial analysis pipeline: endotherm and ectotherm richness against
# temperature on land and in the ocean.
#
# Part 0  Setup (always runs): paths, grids, taxon definitions,
#         classification vectors, shared functions, module switches
# Part 1  Environmental inputs
# Part 2  Species richness rasters
# Part 3  Assembly of analysis tables
# Part 4  Thermal sensitivity models
# Part 5  Robustness and auxiliary analyses
# Part 6  Projections
# Part 7  Main figures
# Part 8  Supporting figures
# Part 9  Reported statistics, sheet index, and column glossary
#
# Each module is wrapped in `if (run$<module>)` and begins by loading
# the objects it needs when they are not already in the session, so
# modules can be run singly, in any order, or all at once.
#
# Usage:
#   root <- "<path to data root>"                 # or set PREDATION_DATA_ROOT
#   spatial_script <- "<path>/spatial_analysis.R"
#   source(spatial_script)                        # default modules
#   run_only("paired_contrasts"); source(spatial_script)
#   run_all(); source(spatial_script)
#   rm(run); source(spatial_script)               # restore defaults
# In a new session, a single module can be selected before the first
# source: run <- list(paired_contrasts = TRUE); source(spatial_script)
#
# Upstream shell stage (run once in Terminal, not called from here):
#   0_range_rasters.sh  range polygons -> clade richness rasters
#   0_cbpm_npp.sh       CBPM HDF files -> mean marine NPP GeoTIFF
#
# Outputs: Spatial_results/model_fits/Spatial_results.xlsx (all tables;
# Data S1, with an index sheet listing every sheet and a glossary of column names);
# rasters and cell tables under Spatial_data/ (written when save_rasters
# is TRUE); figures to Spatial_results/figures/ (written when
# save_figures is TRUE). Workbook sheet writes are always active.
# ===============================================================

library(tidyverse)
library(terra)
library(sf)
library(readxl)
library(openxlsx)

# ===============================================================
# 0.1 Paths
# ===============================================================

# root: data root folder holding Spatial_data, Spatial_results, and the
# range files. Define root before running, or set the environment variable
# PREDATION_DATA_ROOT
if (!exists("root")) root <- Sys.getenv("PREDATION_DATA_ROOT")
if (!nzchar(root) || !dir.exists(root)) stop("Set root (or PREDATION_DATA_ROOT) to the data root folder")

# Workbook holding every fitted slope, count, and reported statistic
xlsx_path <- file.path(root, "Spatial_results", "model_fits", "Spatial_results.xlsx")

# Range polygons and clade richness rasters
range_raw_dir   <- file.path(root, "Richness_Distributions", "rangepolygons_raw")
range_dir       <- file.path(root, "Richness_Distributions", "rangepolygons")
richness_dir    <- file.path(root, "Richness_Distributions", "richnessrasters")
herp_stack_path <- file.path(root, "Richness_Distributions", "stacks", "herp_richness_stack.tif")
toad_stack_path <- file.path(root, "Richness_Distributions", "stacks", "toad_richness_stack.tif")
botw_gpkg_path  <- file.path(root, "Richness_Distributions", "BOTW_All_Species.gpkg")
marine_spp_dir  <- file.path(root, "Richness_Distributions", "marine_spp")
chondrichthyan_shp <- file.path(range_raw_dir, "sharks_rays_iucn", "SHARKS_RAYS_CHIMAERAS")

# Trait and taxonomy tables
chen_traits_path   <- file.path(root, "Spatial_data", "terrestrial", "herps",
                                "fossoriality_dataset_used_in_the_paper_of_donghe_et_al.__2025_.xlsx")
ebird_taxonomy_path <- file.path(root, "taxon_lists", "eBird_taxonomy_v2024.csv")
# squambase_path: SquamBase 1.0 trait table (Meiri 2024), activity time of squamates
squambase_path     <- file.path(dirname(chen_traits_path), "Supplementary_Table_S1_-_squamBase1.xlsx")
aquamaps_db_path   <- path.expand("~/Library/Application Support/aquamaps/am.db")

# Terrestrial raw inputs
terra_dir        <- file.path(root, "Spatial_data", "terrestrial")
bioclim_dir      <- file.path(terra_dir, "temperature", "wc2.1_2.5m_bio")
elevation_30s_path <- file.path(terra_dir, "elevation", "wc2.1_30s_elev.tif")
npp_gee_path     <- file.path(dirname(root), "GEE_exports", "npp_mean_2001_2020.tif")   # Earth Engine export, beside root
soil_temp_path   <- file.path(terra_dir, "soil_temperature", "SBIO1_Annual_Mean_Temperature_0_5cm.tif")
plant_polygons_path <- file.path(terra_dir, "plant_rich", "sr_Ensemble_Prediction_23322_Eckert-IV.RData")

# Terrestrial derived layers and analysis table
npp_terra_path   <- file.path(terra_dir, "npp", "npp_terra_behr.tif")
elevation_stack_path <- file.path(terra_dir, "elevation", "elevation_stack.tif")
worldclim_path   <- file.path(terra_dir, "temperature", "worldclim_behr.tif")
terra_stack_path <- file.path(terra_dir, "terra_stack", "terra_stack.tif")
terra_df_path    <- file.path(terra_dir, "terra_stack", "terra_df.csv")

# Boundaries
boundary_dir <- file.path(root, "Spatial_data", "boundaries")
ocean_shp    <- file.path(boundary_dir, "ocean", "ne_110m_ocean.shp")
lakes_shp    <- file.path(boundary_dir, "lakes", "ne_110m_lakes.shp")
caspian_shp  <- file.path(boundary_dir, "caspian", "XCA_adm0.shp")
islands_shp  <- file.path(boundary_dir, "islands", "ne_10m_minor_islands.shp")
land_shp     <- file.path(boundary_dir, "ne_110m_land", "ne_110m_land.shp")
estuary_shp  <- file.path(boundary_dir, "estuaries", "UBC003_SAU_Estuaries2003_v2",
                          "01_Data", "14_001_UBC003_SAU_Estuaries2003_v2.shp")
ocean_cache_path <- file.path(boundary_dir, "ocean", "ocean_cache.rds")

# Marine raw inputs
marine_dir     <- file.path(root, "Spatial_data", "marine")
ice_north_path <- file.path(marine_dir, "ice", "sic_psn25_197811-202605_v06r00.nc")
ice_south_path <- file.path(marine_dir, "ice", "sic_pss25_197811-202605_v06r00.nc")
depth_path     <- file.path(marine_dir, "depth", "depth_proj.tif")
sst_surface_path <- file.path(marine_dir, "temperature", "thetao_baseline_2000_2019_depthsurf.nc")
npp_marine_path <- file.path(marine_dir, "npp", "cpbm", "cbpm_npp_2003_2022_mean.tif")

# Marine derived layers and analysis table
marine_env_path  <- file.path(marine_dir, "enviro_stack", "marine_env_stack.tif")
marine_fish_path <- file.path(marine_dir, "richness", "marine_fish_rich.tif")
marine_endo_path <- file.path(marine_dir, "richness", "marine_endo_rich.tif")
marine_stack_path <- file.path(marine_dir, "marine_stack", "marine_stack.tif")
marine_df_path   <- file.path(marine_dir, "marine_stack", "marine_df.csv")

# Climate projections (CMIP6, CESM2)
cmip6_dir <- file.path(root, "Spatial_data", "climate", "CMIP6")
cmip6_temp_files <- c(
  ssp126     = file.path(cmip6_dir, "CMIP6_near_surf_temp/CMIP6_SSP1_2.6_CESM2_2100_near_surf_temp/tas_Amon_CESM2_ssp126_r4i1p1f1_gn_21000115-21001215_v20200528.nc"),
  ssp245     = file.path(cmip6_dir, "CMIP6_near_surf_temp/CMIP6_SSP2_4.5_CESM2_2100_near_surf_temp/tas_Amon_CESM2_ssp245_r4i1p1f1_gn_21000115-21001215_v20200528.nc"),
  ssp585     = file.path(cmip6_dir, "CMIP6_near_surf_temp/CMIP6_SSP5_8.5_CESM2_2100_near_surf_temp/tas_Amon_CESM2_ssp585_r4i1p1f1_gn_21000115-21001215_v20200528.nc"),
  historical = file.path(cmip6_dir, "CMIP6_near_surf_temp/CMIP6_Historical_CESM2_1970_2000_near_surf_temp/tas_Amon_CESM2_historical_r1i1p1f1_gn_19700115-20001215.nc"),
  year2014   = file.path(cmip6_dir, "CMIP6_near_surf_temp/CMIP6_Historical_CESM2_2014_near_surf_temp/tas_Amon_CESM2_historical_r1i1p1f1_gn_20140115-20141215_v20190308.nc"))
cmip6_sst_files <- c(
  ssp126     = file.path(cmip6_dir, "CMIP6_sst/CMIP6_SSP1_2.6_CESM2_2100_sst/tos_Omon_CESM2_ssp126_r4i1p1f1_gn_21000115-21001215.nc"),
  ssp245     = file.path(cmip6_dir, "CMIP6_sst/CMIP6_SSP2_4.5_CESM2_2100_sst/tos_Omon_CESM2_ssp245_r4i1p1f1_gn_21000115-21001215.nc"),
  ssp585     = file.path(cmip6_dir, "CMIP6_sst/CMIP6_SSP5_8.5_CESM2_2100_sst/tos_Omon_CESM2_ssp585_r4i1p1f1_gn_21000115-21001215.nc"),
  historical = file.path(cmip6_dir, "CMIP6_sst/CMIP6_historical_sst/tos_Omon_CESM2_historical_r1i1p1f1_gr_185001-201412.nc"))
cmip6_temp_cache <- file.path(cmip6_dir, "cmip6_temp_processed.tif")
cmip6_sst_cache  <- file.path(cmip6_dir, "cmip6_sst_processed.tif")

# Figure output directory (used when save_figures is TRUE)
fig_dir <- file.path(root, "Spatial_results", "figures")

# ===============================================================
# 0.2 Constants and grids
# ===============================================================

# Boltzmann constant, eV per kelvin
k_boltz <- 8.617333e-5

# Inverse temperature 1/kT (eV^-1) from degrees Celsius, and back
to_one_kT   <- function(temp_c) 1 / (k_boltz * (temp_c + 273.15))
to_celsius  <- function(one_kT) 1 / (one_kT * k_boltz) - 273.15

# Thermal sensitivity E (eV) to Q10 at 20 degrees C
E_to_Q10 <- function(E, ref_c = 20) {
  ref_k <- ref_c + 273.15
  exp(E * 10 / (k_boltz * ref_k * (ref_k + 10)))
}

# Behrmann equal-area projection (cylindrical equal area, lat_ts = 30)
crs_behrmann <- "+proj=cea +lat_ts=30 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# grid_terra_48km: terrestrial analysis grid, 48.25 km cells, 720 x 304
grid_terra_48km <- terra::rast(
  nrows = 304, ncols = 720,
  xmin = -17367530, xmax = 17372470,
  ymin = -7325770,  ymax = 7342230,
  crs = crs_behrmann)

# grid_marine_110km: marine analysis grid, 110 km cells, 316 x 134
grid_marine_110km <- terra::rast(
  extent     = terra::ext(-17367530, 17367530, -7342230, 7342230),
  resolution = 110000,
  crs        = crs_behrmann)

# extent_terra_crop: terrestrial extent without Antarctica
extent_terra_crop <- terra::ext(-17367530, 17372470, -6500000, 7342230)

# ---- Ocean, lake, and island polygons (sf, Behrmann) ----
# ocean_polygons:         ocean + lakes + Caspian Sea (land masking, plot outlines)
# ocean_polygons_islands: the same plus minor islands (marine plot outlines)
# Built once and cached; delete the cache file to rebuild.
if (file.exists(ocean_cache_path)) {
  ocean_cache <- readRDS(ocean_cache_path)
  ocean_polygons         <- ocean_cache$ocean_plot
  ocean_polygons_islands <- ocean_cache$ocean_plot_i
  rm(ocean_cache)
} else {
  lakes <- sf::st_read(lakes_shp, quiet = TRUE)[7] %>%
    sf::st_transform(crs_behrmann) %>%
    sf::st_simplify(dTolerance = 10000) %>%
    sf::st_union() %>%
    sf::st_cast("MULTIPOLYGON") %>%
    sf::st_set_crs(crs_behrmann)
  caspian <- sf::st_read(caspian_shp, quiet = TRUE)[1] %>%
    sf::st_transform(crs_behrmann) %>%
    sf::st_simplify(dTolerance = 10000)
  caspian$ID_0 <- NULL
  islands <- sf::st_read(islands_shp, quiet = TRUE)[1] %>%
    sf::st_transform(crs_behrmann) %>%
    sf::st_cast("MULTIPOLYGON")
  islands[[1]] <- NULL
  ocean <- sf::st_read(ocean_shp, quiet = TRUE)[1] %>%
    sf::st_transform(crs_behrmann)
  ocean$scalerank <- NULL
  ocean_polygons         <- rbind(lakes, caspian, ocean)
  ocean_polygons_islands <- rbind(lakes, caspian, ocean, islands)
  # sp versions and a 48 km ocean mask are cached with the polygons
  ocean_sp   <- as(ocean_polygons,         "Spatial")
  ocean_sp_i <- as(ocean_polygons_islands, "Spatial")
  ocean_mask_48 <- terra::rasterize(terra::vect(ocean_polygons), grid_terra_48km, cover = TRUE)
  ocean_mask_48 <- terra::ifel(is.na(ocean_mask_48) | ocean_mask_48 <= 0.1, 0, NA)
  saveRDS(list(ocean_plot = ocean_polygons, ocean_plot_i = ocean_polygons_islands,
               ocean_sp = ocean_sp, ocean_sp_i = ocean_sp_i,
               ocean_mask = raster::raster(ocean_mask_48)),
          ocean_cache_path)
  rm(lakes, caspian, islands, ocean, ocean_sp, ocean_sp_i, ocean_mask_48)
}

# ===============================================================
# 0.3 Taxon definitions
# ===============================================================
# Realm: Terrestrial (48 km grid), Coastal or Oceanic (110 km grid, by
# shelf fraction). Thermy: ecto, endo, plant, or ratio.

# bifurcation_members: the 16 test taxa (Fig. 2), coupled or decoupled
# from endotherm predation by the three criteria
bifurcation_members <- tibble::tribble(
  ~Taxon,                                ~Realm,        ~coupling,
  "exposed_lizard_rich",                 "Terrestrial", "coupled",
  "exposed_snake_rich",                  "Terrestrial", "coupled",
  "teleost_rich_pelagic_neritic",        "Coastal",     "coupled",
  "shark_rich_pelagic_neritic_noshreef", "Coastal",     "coupled",
  "teleost_rich_pelagic_oceanic",        "Oceanic",     "coupled",
  "semifossorial_lizard_rich",           "Terrestrial", "decoupled",
  "semifossorial_snake_rich",            "Terrestrial", "decoupled",
  "fossorial_snake_rich",                "Terrestrial", "decoupled",
  "aquatic_snake_rich",                  "Terrestrial", "decoupled",
  "venomous_snake_rich",                 "Terrestrial", "decoupled",
  "turtle_rich",                         "Terrestrial", "decoupled",
  "frog_rich",                           "Terrestrial", "decoupled",
  "salamander_rich",                     "Terrestrial", "decoupled",
  "teleost_rich_benthic_noshreef",       "Coastal",     "decoupled",
  "shark_rich_benthic_noshreef",         "Coastal",     "decoupled",
  "ray_rich_benthic_noshreef",           "Coastal",     "decoupled")

# endotherm_members: endotherm reference set (Fig. 2F)
endotherm_members <- tibble::tribble(
  ~Taxon,            ~Realm,
  "mammal_rich",     "Terrestrial",
  "bird_rich",       "Terrestrial",
  "mammal_rich_all", "Coastal",
  "bird_rich_all",   "Coastal")

# contrast_pairs: paired contrasts. Within a pair, "coupled" is the member
# predicted to be more coupled to endothermic antagonists (more exposed or
# less defended) and "decoupled" its partner; the terms are relative, so
# both members may be classed decoupled among the 16 test taxa (frogs vs
# salamanders, other frogs vs toads). Section within = same clade,
# between = different clades. Pairs with in_summary TRUE enter the sign
# test and summaries of Delta E. Oceanic epipelagic against deep-sea
# teleosts is a separate comparison (in_summary FALSE): deep-sea teleosts
# occupy water of nearly uniform temperature, so the pair does not contrast
# vulnerability under a shared thermal regime. Pairs with main_figure TRUE
# are plotted in Fig. 3, the remaining pairs are reported in supporting
# information (Data S1). All pairs are refitted on shared cells (5.4) and
# rarefied (5.5).
contrast_pairs <- tibble::tribble(
  ~label_coupled,                   ~taxon_coupled,                           ~label_decoupled,                 ~taxon_decoupled,                      ~Realm,        ~Section,  ~subgroup,      ~main_figure,
  "Surface-active snakes",       "exposed_snake_rich",                  "Venomous snakes",          "venomous_snake_rich",           "Terrestrial", "within",  "Defended",     TRUE,
  "Other frogs",                 "other_frog_rich",                     "Toads",                    "toad_rich",                     "Terrestrial", "within",  "Defended",     FALSE,
  "Surface-active snakes",       "exposed_snake_rich",                  "Fossorial snakes",         "fossorial_snake_rich",          "Terrestrial", "within",  "Refugia",      TRUE,
  "Surface-active snakes",       "exposed_snake_rich",                  "Aquatic snakes",           "aquatic_snake_rich",            "Terrestrial", "within",  "Refugia",      TRUE,
  "Surface-active lizards",      "exposed_lizard_rich",                 "Semifossorial lizards",    "semifossorial_lizard_rich",     "Terrestrial", "within",  "Refugia",      TRUE,
  "Frogs",                       "frog_rich",                           "Salamanders",              "salamander_rich",               "Terrestrial", "within",  "Refugia",      FALSE,
  "Oceanic epipelagic teleosts", "teleost_rich_pelagic_oceanic",        "Deep-sea teleosts",        "teleost_rich_deep",             "Oceanic",     "within",  "No Asymmetry", TRUE,
  "Coastal pelagic sharks",      "shark_rich_pelagic_neritic_noshreef", "Coastal benthic sharks",   "shark_rich_benthic_noshreef",   "Coastal",     "within",  "Refugia",      TRUE,
  "Coastal pelagic teleosts",    "teleost_rich_pelagic_neritic",        "Coastal benthic teleosts", "teleost_rich_benthic_noshreef", "Coastal",     "within",  "Refugia",      TRUE,
  "Terrestrial ectotherms",      "ecto_rich",                           "Vascular plants",          "plant_rich",                    "Terrestrial", "between", "No Asymmetry", TRUE,
  "Squamates",                   "squamate_rich",                       "Turtles",                  "turtle_rich",                   "Terrestrial", "between", "Defended",     TRUE,
  "Reptiles",                    "reptile_rich",                        "Amphibians",               "amphibian_rich",                "Terrestrial", "between", "Refugia",      TRUE,
  "Coastal sharks",              "shark_rich_noshreef",                 "Coastal rays",             "ray_rich_noshreef",               "Coastal",     "between", "Refugia",      TRUE,
  "Surface-active snakes",       "exposed_snake_rich",                  "Semifossorial snakes",     "semifossorial_snake_rich",      "Terrestrial", "within",  "Refugia",      FALSE) %>%
  dplyr::mutate(pair_id = dplyr::row_number(), .before = 1) %>%
  dplyr::mutate(in_summary = taxon_decoupled != "teleost_rich_deep")

# coupling_class: coupling column for workbook sheets (coupled or
# decoupled; NA for taxa outside the 16 test taxa)
coupling_class <- function(taxon, realm) {
  m <- match(paste(taxon, realm), paste(bifurcation_members$Taxon, bifurcation_members$Realm))
  bifurcation_members$coupling[m]
}

# taxa_terra: terrestrial responses fitted in Part 4
taxa_terra <- tibble::tribble(
  ~Taxon,                      ~Thermy,
  "exposed_lizard_rich",       "ecto",
  "exposed_snake_rich",        "ecto",
  "semifossorial_lizard_rich", "ecto",
  "semifossorial_snake_rich",  "ecto",
  "fossorial_snake_rich",      "ecto",
  "aquatic_snake_rich",        "ecto",
  "venomous_snake_rich",       "ecto",
  "turtle_rich",               "ecto",
  "frog_rich",                 "ecto",
  "toad_rich",                 "ecto",
  "other_frog_rich",           "ecto",
  "salamander_rich",           "ecto",
  "squamate_rich",             "ecto",
  "reptile_rich",              "ecto",
  "amphibian_rich",            "ecto",
  "ecto_rich",                 "ecto",
  "plant_rich",                "plant",
  "mammal_rich",               "endo",
  "bird_rich",                 "endo",
  "endo_rich",                 "endo",
  "endo_ecto_rich",            "ratio",
  "mammal_squamate_rich",      "ratio",
  "mammal_reptile_rich",       "ratio") %>%
  dplyr::mutate(Realm = "Terrestrial",
                coupling = coupling_class(Taxon, Realm))

# taxa_marine: marine responses fitted in Part 4, with the zone(s) each
# is fitted in; shelf bins (benthic, demersal, neritic) are coastal only
taxa_marine <- tibble::tribble(
  ~Taxon,                                ~Thermy,  ~zones,
  "teleost_rich_pelagic_neritic",        "ecto",   "coastal",
  "teleost_rich_benthic_noshreef",       "ecto",   "coastal",
  "shark_rich_pelagic_neritic_noshreef", "ecto",   "coastal",
  "shark_rich_benthic_noshreef",         "ecto",   "coastal",
  "ray_rich_benthic_noshreef",           "ecto",   "coastal",
  "teleost_rich_pelagic_oceanic",        "ecto",   "oceanic",
  "teleost_rich_deep",                   "ecto",   "oceanic",
  "teleost_rich_all",                    "ecto",   "coastal;oceanic",
  "shark_rich_all",                      "ecto",   "coastal;oceanic",
  "ray_rich_all",                        "ecto",   "coastal",
  "shark_rich_noshreef",                 "ecto",   "coastal",
  "ray_rich_noshreef",                   "ecto",   "coastal",
  "teleost_rich_noshreef",               "ecto",   "coastal",
  "marine_ecto_rich",                    "ecto",   "coastal;oceanic",
  "mammal_rich_all",                     "endo",   "coastal;oceanic",
  "bird_rich_all",                       "endo",   "coastal;oceanic",
  "marine_endo_rich",                    "endo",   "coastal;oceanic",
  "marine_endo_ecto_rich",               "ratio",  "coastal;oceanic",
  "marine_mammal_shark_rich",            "ratio",  "coastal;oceanic",
  "marine_mammal_teleost_rich",          "ratio",  "coastal;oceanic")

# taxon_labels: display names for figures
taxon_labels <- c(
  exposed_lizard_rich                 = "Surface-active lizards",
  exposed_snake_rich                  = "Surface-active snakes",
  semifossorial_lizard_rich           = "Semifossorial lizards",
  semifossorial_snake_rich            = "Semifossorial snakes",
  fossorial_snake_rich                = "Fossorial snakes",
  venomous_snake_rich                 = "Venomous snakes",
  aquatic_snake_rich                  = "Aquatic snakes",
  turtle_rich                         = "Turtles",
  frog_rich                           = "Frogs",
  toad_rich                           = "Toads",
  other_frog_rich                     = "Other frogs",
  salamander_rich                     = "Salamanders",
  squamate_rich                       = "Squamates",
  reptile_rich                        = "Reptiles",
  amphibian_rich                      = "Amphibians",
  ecto_rich                           = "Terrestrial ectotherms",
  endo_rich                           = "Terrestrial endotherms",
  plant_rich                          = "Vascular plants",
  mammal_rich                         = "Mammals",
  bird_rich                           = "Birds",
  teleost_rich_pelagic_neritic        = "Coastal pelagic teleosts",
  teleost_rich_benthic_noshreef       = "Coastal benthic teleosts",
  shark_rich_pelagic_neritic_noshreef = "Coastal pelagic sharks",
  shark_rich_benthic_noshreef         = "Coastal benthic sharks",
  ray_rich_benthic_noshreef           = "Coastal benthic rays",
  teleost_rich_pelagic_oceanic        = "Oceanic epipelagic teleosts",
  teleost_rich_deep                   = "Deep-sea teleosts",
  teleost_rich_all                    = "Coastal teleosts",
  shark_rich_all                      = "Sharks",
  ray_rich_all                        = "Rays",
  shark_rich_noshreef                 = "Coastal sharks",
  teleost_rich_noshreef               = "Teleosts, excluding shallow reef",
  ray_rich_noshreef                   = "Coastal rays",
  mammal_rich_all                     = "Marine mammals",
  bird_rich_all                       = "Seabirds",
  marine_ecto_rich                    = "Marine ectotherms",
  marine_endo_rich                    = "Marine endotherms")

# herp_layer_names: squamate test-taxon stack layer -> analysis column
herp_layer_names <- c(
  lizard_exposed       = "exposed_lizard_rich",
  snake_exposed        = "exposed_snake_rich",
  snake_venomous       = "venomous_snake_rich",
  lizard_semifossorial = "semifossorial_lizard_rich",
  snake_semifossorial  = "semifossorial_snake_rich",
  snake_fossorial      = "fossorial_snake_rich",
  snake_aquatic        = "aquatic_snake_rich")

# toad_layer_names: toad stack layers (2.2b), Bufonidae and all other frogs
toad_layer_names <- c("toad_rich", "other_frog_rich")

# clade_raster_names: shell-script richness raster -> analysis column
clade_raster_names <- c(
  anura_richness       = "frog_rich",
  caudata_richness     = "salamander_rich",
  gymnophiona_richness = "caecilian_rich",
  birds_richness       = "bird_rich",
  mammals_richness     = "mammal_rich",
  plant_richness       = "plant_rich",
  reptiles_richness    = "reptile_rich",
  squamates_richness   = "squamate_rich",
  turtles_richness     = "turtle_rich",
  crocodile_richness   = "crocodile_rich")

# fish_bin_domain: zone in which each fitted fish bin is modeled
fish_bin_domain <- c(
  teleost_rich_benthic_noshreef       = "coastal",
  teleost_rich_pelagic_neritic        = "coastal",
  teleost_rich_pelagic_oceanic        = "oceanic",
  teleost_rich_deep                   = "oceanic",
  shark_rich_benthic_noshreef         = "coastal",
  shark_rich_pelagic_neritic_noshreef = "coastal",
  ray_rich_benthic_noshreef           = "coastal")

# ===============================================================
# 0.4 Fish classification
# ===============================================================
# FishBase DemersPelag labels and depth ranges assign each marine fish
# species to one habitat bin. Bins: benthic (resting on, buried in,
# sheltering in, or clinging to the bottom or structure on it; family rules below), demersal (near-bottom),
# pelagic_neritic, pelagic_oceanic, deep (bathypelagic or bathydemersal).
# Excluded: mesopelagic families, mesothermic species, species whose
# shallow depth limit exceeds 200 m, freshwater-resident families.

label_deep <- c("bathypelagic", "bathydemersal")

# Freshwater-resident families with Saltwater = 1 records in FishBase
fw_families <- c("Ambassidae", "Butidae", "Ehiravidae", "Retropinnidae",
                 "Plotosidae", "Galaxiidae", "Cichlidae", "Poeciliidae",
                 "Pangasiidae", "Aphaniidae", "Pseudomugilidae",
                 "Cheimarrichthyidae", "Fundulidae")

# Diadromous teleosts with a freshwater adult phase (FishBase AnaCat labels),
# excluded from all teleost layers; anadromous and oceanodromous species stay
freshwater_adult_labels <- c("catadromous", "catadromous?", "amphidromous", "amphidromous?",
                             "potamodromous", "potamodromous?")

# Mesothermic teleosts (billfishes, tunas of the tribe Thunnini, opah)
meso_families <- c("Istiophoridae", "Xiphiidae", "Lampridae")
meso_genera   <- c("Thunnus", "Katsuwonus", "Euthynnus", "Auxis", "Allothunnus",
                   "Istiophorus", "Makaira", "Istiompax",
                   "Tetrapturus", "Kajikia", "Xiphias", "Lampris")

# Mesopelagic families: vertically ambiguous, excluded from all bins
mesopelagic_families <- c(
  "Myctophidae", "Stomiidae", "Gonostomatidae", "Sternoptychidae", "Phosichthyidae",
  "Paralepididae", "Notosudidae", "Scopelarchidae", "Evermannellidae", "Bathylagidae",
  "Opisthoproctidae", "Microstomatidae", "Alepisauridae", "Anotopteridae", "Omosudidae",
  "Giganturidae", "Platytroctidae", "Cetomimidae", "Bathyclupeidae",
  "Serrivomeridae", "Chiasmodontidae", "Trachipteridae", "Regalecidae", "Radiicephalidae",
  "Lophotidae", "Lyconidae", "Muraenolepididae", "Caristiidae", "Anthiadidae",
  "Callanthiidae", "Symphysanodontidae", "Malakichthyidae", "Synagropidae", "Parascorpididae")

# Benthic teleost families. Shelf families are classified by predominant
# habit: benthic families are those whose species mostly rest on the bottom,
# bury in sediment, shelter in crevices or other cover on it, or cling to
# bottom structure such as seagrass, algae, or sessile invertebrates.
# Attachment to mobile hosts (Echeneidae) is not benthic. Families not
# listed keep their FishBase habitat label. Family names follow FishBase.
# Written to sheet taxonomy_fish_classification by 2.4 with species
# counts per bin.
benthic_families <- tibble::tribble(
  ~Family, ~benthic,
  "Pleuronectidae", TRUE,
  "Paralichthyidae", TRUE,
  "Bothidae", TRUE,
  "Soleidae", TRUE,
  "Achiridae", TRUE,
  "Cynoglossidae", TRUE,
  "Cyclopsettidae", TRUE,
  "Samaridae", TRUE,
  "Poecilopsettidae", TRUE,
  "Rhombosoleidae", TRUE,
  "Citharidae", TRUE,
  "Scophthalmidae", TRUE,
  "Achiropsettidae", TRUE,
  "Paralichthodidae", TRUE,
  "Psettodidae", TRUE,
  "Oncopteridae", TRUE,
  "Rhycheridae", TRUE,
  "Tathicarpidae", TRUE,
  "Ranicipitidae", TRUE,
  "Centrogenyidae", TRUE,
  "Myrocongridae", TRUE,
  "Thalasseleotrididae", TRUE,
  "Scorpaenidae", TRUE,
  "Synanceiidae", TRUE,
  "Gnathanacanthidae", TRUE,
  "Platycephalidae", TRUE,
  "Hoplichthyidae", TRUE,
  "Bembridae", TRUE,
  "Bembropidae", TRUE,
  "Hemerocoetidae", TRUE,
  "Percophidae", TRUE,
  "Uranoscopidae", TRUE,
  "Leptoscopidae", TRUE,
  "Creediidae", TRUE,
  "Pseudotrichonotidae", TRUE,
  "Trichonotidae", TRUE,
  "Dactyloscopidae", TRUE,
  "Trachinidae", TRUE,
  "Gonorynchidae", TRUE,
  "Lophiidae", TRUE,
  "Batrachoididae", TRUE,
  "Synodontidae", TRUE,
  "Muraenidae", TRUE,
  "Congridae", TRUE,
  "Ophichthidae", TRUE,
  "Moringuidae", TRUE,
  "Heterenchelyidae", TRUE,
  "Chlopsidae", TRUE,
  "Nettastomatidae", TRUE,
  "Synaphobranchidae", TRUE,
  "Muraenesocidae", TRUE,
  "Ophidiidae", TRUE,
  "Carapidae", TRUE,
  "Bythitidae", TRUE,
  "Dinematichthyidae", TRUE,
  "Rhamphocottidae", TRUE,
  "Trichodontidae", TRUE,
  "Zoarcidae", TRUE,
  "Anarhichadidae", TRUE,
  "Cebidichthyidae", TRUE,
  "Cryptacanthodidae", TRUE,
  "Eulophiidae", TRUE,
  "Lumpenidae", TRUE,
  "Neozoarcidae", TRUE,
  "Opisthocentridae", TRUE,
  "Ptilichthyidae", TRUE,
  "Scytalinidae", TRUE,
  "Stichaeidae", TRUE,
  "Pholidae", TRUE,
  "Pholidichthyidae", TRUE,
  "Bathymasteridae", TRUE,
  "Gaidropsaridae", TRUE,
  "Harpagiferidae", TRUE,
  "Bovichtidae", TRUE,
  "Gobiidae", TRUE,
  "Blenniidae", TRUE,
  "Chaenopsidae", TRUE,
  "Gobiesocidae", TRUE,
  "Callionymidae", TRUE,
  "Draconettidae", TRUE,
  "Eleotridae", TRUE,
  "Opistognathidae", TRUE,
  "Clinidae", TRUE,
  "Labrisomidae", TRUE,
  "Pseudochromidae", TRUE,
  "Grammatidae", TRUE,
  "Cepolidae", TRUE,
  "Plesiopidae", TRUE,
  "Kraemeriidae", TRUE,
  "Xenisthmidae", TRUE,
  "Microdesmidae", TRUE,
  "Oxudercidae", TRUE,
  "Malacanthidae", TRUE,
  "Latilidae", TRUE,
  "Nototheniidae", TRUE,
  "Artedidraconidae", TRUE,
  "Bathydraconidae", TRUE,
  "Channichthyidae", TRUE,
  "Cottidae", TRUE,
  "Agonidae", TRUE,
  "Psychrolutidae", TRUE,
  "Liparidae", TRUE,
  "Cyclopteridae", TRUE,
  "Triglidae", TRUE,
  "Peristediidae", TRUE,
  "Dactylopteridae", TRUE,
  "Pegasidae", TRUE,
  "Antennariidae", TRUE,
  "Histiophrynidae", TRUE,
  "Tetrabrachiidae", TRUE,
  "Lophichthyidae", TRUE,
  "Brachionichthyidae", TRUE,
  "Chaunacidae", TRUE,
  "Ogcocephalidae", TRUE,
  "Aploactinidae", TRUE,
  "Tetrarogidae", TRUE,
  "Apistidae", TRUE,
  "Pataecidae", TRUE,
  "Congiopodidae", TRUE,
  "Neosebastidae", TRUE,
  "Plectrogeniidae", TRUE,
  "Setarchidae", TRUE,
  "Perryenidae", TRUE,
  "Zanclorhynchidae", TRUE,
  "Tripterygiidae", TRUE,
  "Pinguipedidae", TRUE,
  "Cirrhitidae", TRUE,
  "Chironemidae", TRUE,
  "Hexagrammidae", TRUE,
  "Zaniolepididae", TRUE,
  "Jordaniidae", TRUE,
  "Aulopidae", TRUE,
  "Ammodytidae", TRUE,
  "Syngnathidae", TRUE,
  "Aplodactylidae", TRUE,
  "Grammistidae", TRUE,
  "Chlorophthalmidae", TRUE,
  "Echeneidae", FALSE,
  "Apogonidae", FALSE,
  "Holocentridae", FALSE,
  "Pempheridae", FALSE,
  "Pomacentridae", FALSE,
  "Epinephelidae", FALSE,
  "Serranidae", FALSE,
  "Liopropomatidae", FALSE,
  "Haemulidae", FALSE,
  "Priacanthidae", FALSE,
  "Trachichthyidae", FALSE,
  "Anomalopidae", FALSE,
  "Monocentridae", FALSE,
  "Sillaginidae", FALSE,
  "Sebastidae", FALSE,
  "Solenostomidae", FALSE,
  "Centriscidae", FALSE,
  "Labridae", FALSE,
  "Sciaenidae", FALSE,
  "Tetraodontidae", FALSE,
  "Sparidae", FALSE,
  "Chaetodontidae", FALSE,
  "Carangidae", FALSE,
  "Lutjanidae", FALSE,
  "Monacanthidae", FALSE,
  "Scaridae", FALSE,
  "Mullidae", FALSE,
  "Ariidae", FALSE,
  "Pomacanthidae", FALSE,
  "Acanthuridae", FALSE,
  "Nemipteridae", FALSE,
  "Mugilidae", FALSE,
  "Gerreidae", FALSE,
  "Leiognathidae", FALSE,
  "Moridae", FALSE,
  "Lethrinidae", FALSE,
  "Balistidae", FALSE,
  "Trichiuridae", FALSE,
  "Polynemidae", FALSE,
  "Siganidae", FALSE,
  "Latridae", FALSE,
  "Salmonidae", FALSE,
  "Ostraciidae", FALSE,
  "Embiotocidae", FALSE,
  "Atherinidae", FALSE,
  "Girellidae", FALSE,
  "Caesionidae", FALSE,
  "Gadidae", FALSE,
  "Diodontidae", FALSE,
  "Ephippidae", FALSE,
  "Belonidae", FALSE,
  "Gempylidae", FALSE,
  "Stromateidae", FALSE,
  "Triacanthodidae", FALSE,
  "Argentinidae", FALSE,
  "Kyphosidae", FALSE,
  "Emmelichthyidae", FALSE,
  "Lotidae", FALSE,
  "Aracanidae", FALSE,
  "Hemiramphidae", FALSE,
  "Sphyraenidae", FALSE,
  "Epigonidae", FALSE,
  "Centropomidae", FALSE,
  "Atherinopsidae", FALSE,
  "Terapontidae", FALSE,
  "Odacidae", FALSE,
  "Salangidae", FALSE,
  "Centrolophidae", FALSE,
  "Antigoniidae", FALSE,
  "Pentacerotidae", FALSE,
  "Albulidae", FALSE,
  "Phycidae", FALSE,
  "Schindleriidae", FALSE,
  "Polymixiidae", FALSE,
  "Berycidae", FALSE,
  "Scorpididae", FALSE,
  "Gasterosteidae", FALSE,
  "Kuhliidae", FALSE,
  "Dorosomatidae", FALSE,
  "Lobotidae", FALSE,
  "Alepocephalidae", FALSE,
  "Oplegnathidae", FALSE,
  "Merlucciidae", FALSE,
  "Triacanthidae", FALSE,
  "Microcanthidae", FALSE,
  "Engraulidae", FALSE,
  "Bathygadidae", FALSE,
  "Osmeridae", FALSE,
  "Bramidae", FALSE,
  "Paraulopidae", FALSE,
  "Latidae", FALSE,
  "Spratelloididae", FALSE,
  "Scombridae", FALSE,
  "Zeidae", FALSE,
  "Macrouridae", FALSE,
  "Champsodontidae", FALSE,
  "Normanichthyidae", FALSE,
  "Zaproridae", FALSE)
stopifnot(!anyDuplicated(benthic_families$Family))

teleost_benthic_families <- benthic_families$Family[benthic_families$benthic]

# Shark families and species by primary habitat
shark_orders <- c("Carcharhiniformes", "Lamniformes", "Squaliformes",
                  "Hexanchiformes", "Heterodontiformes", "Orectolobiformes",
                  "Echinorhiniformes", "Squatiniformes", "Pristiophoriformes")
shark_deep_families     <- c("Somniosidae", "Dalatiidae", "Etmopteridae",
                             "Centrophoridae", "Pseudotriakidae", "Oxynotidae")
shark_benthic_families  <- c("Hemiscylliidae", "Ginglymostomatidae", "Orectolobidae",
                             "Stegostomatidae", "Squatinidae", "Heterodontidae",
                             "Echinorhinidae", "Brachaeluridae", "Atelomycteridae",
                             "Pristiophoridae")
shark_demersal_families <- c("Triakidae", "Hemigaleidae", "Leptochariidae", "Squalidae",
                             "Scyliorhinidae", "Proscylliidae", "Parascylliidae")
shark_coastal_pelagic   <- c("Carcharhinidae", "Sphyrnidae", "Carchariidae", "Galeocerdonidae")
shark_oceanic_pelagic   <- c("Cetorhinidae", "Rhincodontidae")
shark_pelagic_override  <- c("Galeorhinus galeus")
shark_oceanic_spp       <- c("Prionace glauca", "Carcharhinus longimanus", "Carcharhinus falciformis")
# Mesothermic sharks (lamnids, threshers): excluded from ectotherm layers
shark_meso_spp <- c("Carcharodon carcharias", "Isurus oxyrinchus", "Isurus paucus",
                    "Alopias pelagicus", "Alopias vulpinus", "Alopias superciliosus",
                    "Lamna nasus", "Lamna ditropis")

# Ray taxonomy
ray_orders            <- c("Rajiformes", "Myliobatiformes", "Torpediniformes",
                           "Rhinopristiformes", "Pristiformes")
ray_demersal_families <- c("Myliobatidae", "Aetobatidae", "Rhinopteridae")
ray_pelagic_spp       <- c("Pteroplatytrygon violacea")
# Manta and devil rays (Mobulidae), reported to warm the brain (cranial
# endothermy): excluded from ectotherm layers
ray_meso_families     <- c("Mobulidae")
# River-resident sawfish (Pristis pristis and synonyms)
fw_ray_spp <- c("Pristis pristis", "Pristis microdon", "Pristis perotteti")

# classify_teleost: one bin per teleost species; diadromous species with a
# freshwater adult phase excluded; precedence mesopelagic exclusion > deep >
# too deep > benthic family > FishBase label.
# bin_shreef splits benthic and demersal by euphotic reef status
# (reef-associated and maximum depth <= 50 m).
classify_teleost <- function(fb) {
  fb %>%
    dplyr::filter(Class == "Teleostei", Saltwater == 1,
                  !Family %in% meso_families, !Genus %in% meso_genera,
                  !trimws(dplyr::coalesce(AnaCat, "")) %in% freshwater_adult_labels) %>%
    dplyr::mutate(
      is_meso   = Family %in% mesopelagic_families,
      is_bathy  = DemersPelag %in% label_deep,
      too_deep  = !is.na(DepthRangeShallow) & DepthRangeShallow > 200,
      is_reef   = DemersPelag == "reef-associated",
      is_shreef = is_reef & !is.na(DepthRangeDeep) & DepthRangeDeep <= 50,
      bin = dplyr::case_when(
        is_meso                                          ~ NA_character_,
        is_bathy                                         ~ "deep",
        too_deep                                         ~ NA_character_,
        Family %in% teleost_benthic_families             ~ "benthic",
        DemersPelag %in% c("demersal", "benthopelagic",
                           "reef-associated")            ~ "demersal",
        DemersPelag %in% c("pelagic-oceanic", "pelagic") ~ "pelagic_oceanic",
        DemersPelag == "pelagic-neritic"                 ~ "pelagic_neritic",
        TRUE ~ NA_character_),
      bin_shreef = ifelse(!is.na(bin) & bin %in% c("benthic", "demersal"),
                          paste0(bin, ifelse(is_shreef, "_shreef", "_noshreef")), bin))
}

# classify_shark: one bin per ectothermic shark species; river sharks
# (Glyphis) and mesotherms excluded
classify_shark <- function(fb) {
  fb %>%
    dplyr::filter(Class == "Elasmobranchii", Order %in% shark_orders, Saltwater == 1,
                  Genus != "Glyphis", Species != "Oxynotus japonicus",
                  !Species %in% shark_meso_spp) %>%
    dplyr::mutate(
      is_bathy  = DemersPelag %in% label_deep,
      is_reef   = DemersPelag == "reef-associated",
      is_shreef = is_reef & !is.na(DepthRangeDeep) & DepthRangeDeep <= 50,
      too_deep  = (!is.na(DepthRangeShallow) & DepthRangeShallow > 200) |
        (is.na(DepthRangeShallow) & !is.na(DepthRangeDeep) & DepthRangeDeep > 400),
      bin = dplyr::case_when(
        is_bathy                             ~ "deep",
        Family %in% shark_deep_families      ~ NA_character_,
        too_deep                             ~ NA_character_,
        Species %in% shark_pelagic_override  ~ "pelagic_neritic",
        Family %in% shark_oceanic_pelagic    ~ "pelagic_oceanic",
        Species %in% shark_oceanic_spp       ~ "pelagic_oceanic",
        Family %in% shark_coastal_pelagic    ~ "pelagic_neritic",
        Family %in% shark_demersal_families  ~ "demersal",
        Family %in% shark_benthic_families   ~ "benthic",
        DemersPelag %in% c("demersal", "benthopelagic") ~ "demersal",
        TRUE ~ NA_character_))
}

# classify_ray: one bin per ectothermic ray species; benthic is the
# default within the ray orders; river-resident sawfish and mobulids
# excluded
classify_ray <- function(fb) {
  fb %>%
    dplyr::filter(Order %in% ray_orders, Saltwater == 1, !Species %in% fw_ray_spp,
                  !Family %in% ray_meso_families) %>%
    dplyr::mutate(
      is_bathy  = DemersPelag %in% label_deep,
      is_reef   = DemersPelag == "reef-associated",
      is_shreef = is_reef & !is.na(DepthRangeDeep) & DepthRangeDeep <= 50,
      too_deep  = (!is.na(DepthRangeShallow) & DepthRangeShallow > 200) |
        (is.na(DepthRangeShallow) & !is.na(DepthRangeDeep) & DepthRangeDeep > 400),
      bin = dplyr::case_when(
        Species %in% ray_pelagic_spp      & !is_bathy ~ "pelagic",
        Family %in% ray_demersal_families & !is_bathy ~ "demersal",
        is_bathy                                      ~ "deep",
        too_deep                                      ~ NA_character_,
        TRUE                                          ~ "benthic"))
}

# ===============================================================
# 0.5 Shared functions
# ===============================================================

# require_file: stop with the producing module named when an input is absent
require_file <- function(file, made_by) {
  if (!file.exists(file)) {
    stop("Missing input: ", file, "\nProduced by module ", made_by, call. = FALSE)
  }
  invisible(file)
}

# report_num: significant digits with trailing zeros retained
report_num <- function(x, digits = 3) formatC(x, format = "fg", digits = digits, flag = "#")

# format_equation: log10 regression equation as text
format_equation <- function(slope, intercept, digits) {
  paste0("log10(y) = ", report_num(slope, digits), "x ",
         ifelse(intercept < 0, "- ", "+ "), report_num(abs(intercept), digits))
}

# ratio_temperature_formulas: temperature-only models of the natural-log
# endotherm-to-ectotherm richness ratio, shared by Fig. 1C and Part 9.1
ratio_temperature_formulas <- c(Terrestrial = "log_endo_ecto_rich ~ tempC",
                                Marine      = "log_marine_endo_ecto_rich ~ sst")

# ---- Workbook ----

# read_sheet: one sheet of the workbook as a tibble
read_sheet <- function(sheet) readxl::read_excel(xlsx_path, sheet = sheet)

# sig_fig_format: Excel number format that displays x to three
# significant digits (scientific notation below 0.001 or from 1e6)
sig_fig_format <- function(x) {
  if (!is.finite(x) || x == 0) return("General")
  magnitude <- floor(log10(abs(x)))
  if (magnitude < -3 || magnitude >= 6) return("0.00E+00")
  decimals <- max(0, 2 - magnitude)
  if (decimals == 0) "0" else paste0("0.", strrep("0", decimals))
}

# clean_workbook: removes references to drawing parts that openxlsx lists
# but does not write, so that the workbook opens in every xlsx reader
clean_workbook <- function(path) {
  unzip_dir <- tempfile("xlsx_")
  utils::unzip(path, exdir = unzip_dir)
  part_exists <- function(target, rels_file) {
    file.exists(normalizePath(file.path(dirname(dirname(rels_file)), target), mustWork = FALSE))
  }
  rels_files <- list.files(file.path(unzip_dir, "xl", "worksheets", "_rels"), full.names = TRUE)
  for (rels_file in rels_files) {
    rels <- readLines(rels_file, warn = FALSE) |> paste(collapse = "")
    entries <- regmatches(rels, gregexpr("<Relationship [^>]*/>", rels))[[1]]
    targets <- sub('.*Target="([^"]+)".*', "\\1", entries)
    ids     <- sub('.*Id="([^"]+)".*', "\\1", entries)
    missing <- !vapply(targets, part_exists, logical(1), rels_file = rels_file)
    if (!any(missing)) next
    for (e in entries[missing]) rels <- sub(e, "", rels, fixed = TRUE)
    writeLines(rels, rels_file)
    sheet_file <- file.path(unzip_dir, "xl", "worksheets", sub("\\.rels$", "", basename(rels_file)))
    sheet <- readLines(sheet_file, warn = FALSE) |> paste(collapse = "\n")
    for (id in ids[missing]) sheet <- gsub(sprintf('<(drawing|legacyDrawing) r:id="%s"/>', id), "", sheet)
    writeLines(sheet, sheet_file)
  }
  types_file <- file.path(unzip_dir, "[Content_Types].xml")
  types <- readLines(types_file, warn = FALSE) |> paste(collapse = "")
  overrides <- regmatches(types, gregexpr('<Override PartName="[^"]+"[^>]*/>', types))[[1]]
  parts <- sub('.*PartName="/([^"]+)".*', "\\1", overrides)
  for (o in overrides[!file.exists(file.path(unzip_dir, parts))]) types <- sub(o, "", types, fixed = TRUE)
  writeLines(types, types_file)
  files <- list.files(unzip_dir, recursive = TRUE, all.files = TRUE)
  old_wd <- setwd(unzip_dir); on.exit(setwd(old_wd), add = TRUE)
  unlink(path)
  utils::zip(path, files = files, flags = "-r9Xq")
  unlink(unzip_dir, recursive = TRUE)
  invisible(path)
}

# fit_col_widths: sets each column width to its longest displayed entry,
# header included, up to Excel's maximum of 255 characters. Non-integer
# numbers are measured at three significant digits, matching their display
# format.
fit_col_widths <- function(wb, sheet, data) {
  widths <- vapply(seq_along(data), function(j) {
    x <- data[[j]]
    shown <- if (is.double(x) && !inherits(x, c("Date", "POSIXt"))) format(signif(x, 3), trim = TRUE) else as.character(x)
    max(nchar(c(names(data)[j], shown)), na.rm = TRUE) + 2
  }, numeric(1))
  openxlsx::setColWidths(wb, sheet, cols = seq_along(data), widths = pmin(widths, 255))
}

# write_sheet: replace or add one sheet, creating the workbook if absent;
# all other sheets preserved. Values are stored at full precision; columns
# of non-integer numbers display three significant digits.
write_sheet <- function(sheet, data) {
  stopifnot(nchar(sheet) <= 31)
  wb <- if (file.exists(xlsx_path)) openxlsx::loadWorkbook(xlsx_path) else openxlsx::createWorkbook()
  if (sheet %in% openxlsx::sheets(wb)) openxlsx::removeWorksheet(wb, sheet)
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, data)
  fit_col_widths(wb, sheet, data)
  for (j in seq_along(data)) {
    x <- data[[j]]
    if (!is.double(x) || inherits(x, c("Date", "POSIXt")) || all(is.na(x) | !is.finite(x) | x == round(x))) next
    formats <- vapply(x, sig_fig_format, character(1))
    for (f in unique(formats)) {
      openxlsx::addStyle(wb, sheet, openxlsx::createStyle(numFmt = f), rows = which(formats == f) + 1,
                         cols = j, gridExpand = FALSE, stack = TRUE)
    }
  }
  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
  cat("Wrote sheet", sheet, "-", nrow(data), "rows\n")
  invisible(data)
}

# replace_rows: replace same-Taxon rows in a sheet, keep the rest
replace_rows <- function(sheet, new_rows) {
  existing <- tryCatch(read_sheet(sheet), error = function(e) NULL)
  out <- if (is.null(existing) || !"Taxon" %in% names(existing)) new_rows else
    dplyr::bind_rows(dplyr::filter(existing, !Taxon %in% new_rows$Taxon), new_rows)
  write_sheet(sheet, out)
}

# ---- Analysis tables ----

# add_log_columns: log_<taxon> for richness columns lacking one; zeros
# and non-finite values become NA
add_log_columns <- function(df, taxa) {
  taxa <- intersect(taxa, names(df))
  for (tx in taxa[!paste0("log_", taxa) %in% names(df)]) {
    df[[paste0("log_", tx)]] <- ifelse(is.finite(df[[tx]]) & df[[tx]] > 0, log(df[[tx]]), NA_real_)
  }
  df
}

# load_terra_df: terrestrial cell table (one row per 48 km cell); inverse
# temperature recomputed from tempC with k_boltz
load_terra_df <- function() {
  require_file(terra_df_path, "3.1 compile_terra")
  readr::read_csv(terra_df_path, show_col_types = FALSE) %>%
    dplyr::mutate(one_kT = to_one_kT(tempC)) %>%
    add_log_columns(taxa_terra$Taxon)
}

# load_marine_df: marine cell table (one row per 110 km cell), restricted
# to analyzed ocean cells, zone recoded to coastal/oceanic, inverse
# temperature recomputed from SST
load_marine_df <- function() {
  require_file(marine_df_path, "3.2 compile_marine")
  readr::read_csv(marine_df_path, show_col_types = FALSE) %>%
    dplyr::filter(!is.na(ocean_mask)) %>%
    dplyr::mutate(
      zone_coastal_01 = dplyr::case_when(
        as.character(zone_coastal_01) %in% c("1", "coastal") ~ "coastal",
        as.character(zone_coastal_01) %in% c("2", "oceanic") ~ "oceanic",
        TRUE ~ NA_character_),
      one_kT       = to_one_kT(sst),
      log_npp_cbpm = ifelse(is.finite(npp_cbpm) & npp_cbpm > 0, log(npp_cbpm), NA_real_)) %>%
    add_log_columns(taxa_marine$Taxon)
}

# ---- Ordinary least squares fits ----

# Covariate sets: terrestrial and marine models
predictors_terra  <- c("one_kT", "log_precip", "log_npp", "elevation_sd")
predictors_marine <- c("one_kT", "log_npp_cbpm")

# fit_ols: log(richness) ~ one_kT + covariates on complete cases, plus a
# temperature-only fit; one row in the shared slope-table schema
# (Beta_<predictor>, <predictor>_CI_low/high; log_npp_cbpm stored as log_npp)
fit_ols <- function(taxon, df, predictors, realm, thermy, min_cells = 100) {
  response <- paste0("log_", taxon)
  df_fit <- df %>%
    dplyr::select(dplyr::all_of(c(predictors, response))) %>%
    dplyr::filter(dplyr::if_all(dplyr::everything(), is.finite))
  if (nrow(df_fit) < min_cells) { warning("Too few cells: ", taxon, " (", realm, ")"); return(NULL) }
  
  model      <- lm(reformulate(predictors, response), data = df_fit)
  model_temp <- lm(reformulate("one_kT", response), data = df_fit)
  ci <- confint(model); co <- coef(model); ci_t <- confint(model_temp)
  
  out <- tibble::tibble(
    Taxon = taxon, coupling = coupling_class(taxon, realm), Thermy = thermy,
    Intercept = co[["(Intercept)"]],
    Intercept_CI_low = ci["(Intercept)", 1], Intercept_CI_high = ci["(Intercept)", 2],
    Beta_one_kT = co[["one_kT"]],
    one_kT_CI_low = ci["one_kT", 1], one_kT_CI_high = ci["one_kT", 2],
    one_kT_only = coef(model_temp)[["one_kT"]],
    one_kT_only_CI_low = ci_t["one_kT", 1], one_kT_only_CI_high = ci_t["one_kT", 2])
  for (v in setdiff(predictors, "one_kT")) {
    nm <- sub("_cbpm$", "", v)
    out[[paste0("Beta_", nm)]]       <- co[[v]]
    out[[paste0(nm, "_CI_low")]]     <- ci[v, 1]
    out[[paste0(nm, "_CI_high")]]    <- ci[v, 2]
  }
  out %>% dplyr::mutate(
    Equation     = paste("log(rich) ~", paste(predictors, collapse = " + ")),
    R2           = summary(model)$r.squared,
    Adj_R2       = summary(model)$adj.r.squared,
    Temp_Only_R2 = summary(model_temp)$r.squared,
    AIC          = AIC(model),
    resid_se     = summary(model)$sigma,
    n            = nrow(df_fit))
}

# slopes_to_E: thermal sensitivity E = -Beta_one_kT with CI bounds swapped,
# and SE (standard error) from the 95% CI width
slopes_to_E <- function(slope_sheet) {
  slope_sheet %>%
    dplyr::mutate(E = -Beta_one_kT, E_lo = -one_kT_CI_high, E_hi = -one_kT_CI_low,
                  SE = (one_kT_CI_high - one_kT_CI_low) / (2 * 1.96))
}

# ---- Identification of the temperature slope ----

# temperature_term_r2: 1 - var(log richness - Beta_one_kT * one_kT) /
# var(log richness), over the cells with richness and every covariate.
# The share of variance in log richness removed by subtracting the fitted
# temperature effect. Negative when subtracting it raises the variance,
# which happens when the fitted slope has the opposite sign to the
# unadjusted slope of log richness on one_kT, or exceeds twice that slope.
temperature_term_r2 <- function(taxon, beta_one_kT, df, predictors) {
  response <- paste0("log_", taxon)
  if (!response %in% names(df)) return(NA_real_)
  d <- dplyr::filter(df, dplyr::if_all(dplyr::all_of(c(predictors, response)), is.finite))
  1 - var(d[[response]] - beta_one_kT * d$one_kT) / var(d[[response]])
}

# drop_unidentified: removes BYM2 (Besag-York-Mollie 2) fits whose
# temperature slope is not identified. In a BYM2 fit the spatial field and
# the temperature effect can offset one another (spatial confounding), so
# that the fitted temperature effect raises rather than lowers the variance
# of log richness: Temperature_Only_R2 < 0 (the temperature_term_r2
# quantity, stored with each BYM2 fit). Sheets without that column (OLS,
# GLS) pass through unchanged.
drop_unidentified <- function(slope_sheet) {
  if (!"Temperature_Only_R2" %in% names(slope_sheet)) return(slope_sheet)
  dplyr::filter(slope_sheet, is.na(Temperature_Only_R2) | Temperature_Only_R2 >= 0)
}

# ---- Count models ----

# fit_count_models: thermal sensitivity E from two log-link count models of
# richness on 1/kT and covariates. (1) Quasi-Poisson GLM on all domain cells,
# zero richness included: E is the slope of the expected count and does not
# depend on species number. (2) Zero-truncated Poisson on cells with at
# least one species, the same cells as the OLS fit. richness: counts with 0
# or NA outside the species' range; domain: logical, cells where zeros count.
fit_count_models <- function(richness, domain, df, predictors, min_cells = 100) {
  d <- df %>% dplyr::select(dplyr::all_of(predictors)) %>%
    dplyr::mutate(rich = ifelse(is.na(richness), 0, richness), domain = domain & !is.na(domain)) %>%
    dplyr::filter(dplyr::if_all(dplyr::all_of(predictors), is.finite), domain | rich > 0)
  d_pos <- dplyr::filter(d, rich > 0)
  if (nrow(d_pos) < min_cells) return(NULL)
  slope_ci <- function(est, se) c(E = -est, E_lo = -est - 1.96 * se, E_hi = -est + 1.96 * se)
  glm_zeros <- glm(reformulate(predictors, "rich"), family = quasipoisson, data = d)
  zeros <- slope_ci(coef(glm_zeros)[["one_kT"]], summary(glm_zeros)$coefficients["one_kT", "Std. Error"])
  trunc <- if (all(d_pos$rich == round(d_pos$rich))) {
    fit <- tryCatch(suppressWarnings(VGAM::vglm(reformulate(predictors, "rich"), family = VGAM::pospoisson, data = d_pos)),
                    error = function(e) NULL)
    if (is.null(fit)) c(E = NA_real_, E_lo = NA_real_, E_hi = NA_real_) else
      slope_ci(VGAM::coef(fit)[["one_kT"]], sqrt(diag(VGAM::vcov(fit)))[["one_kT"]])
  } else c(E = NA_real_, E_lo = NA_real_, E_hi = NA_real_)
  tibble::tibble(E_zeros = zeros[["E"]], E_zeros_lo = zeros[["E_lo"]], E_zeros_hi = zeros[["E_hi"]],
                 E_trunc = trunc[["E"]], E_trunc_lo = trunc[["E_lo"]], E_trunc_hi = trunc[["E_hi"]],
                 n_domain = nrow(d), n_positive = nrow(d_pos), frac_le2 = mean(d_pos$rich <= 2))
}

# ---- AquaMaps ----

# connect_aquamaps: SQLite connection to the local AquaMaps database
connect_aquamaps <- function() {
  require_file(aquamaps_db_path, "AquaMaps install (aquamapsdata package)")
  DBI::dbConnect(RSQLite::SQLite(), aquamaps_db_path)
}

# aquamaps_richness: species richness per 0.5 degree cell for the species
# in `species_df` (column SpecCode), counting a species present where its
# AquaMaps probability exceeds prob_thresh; projected to the marine grid
aquamaps_richness <- function(species_df, con, prob_thresh = 0.5,
                              fish_only = TRUE, target = grid_marine_110km) {
  spec_codes <- sort(unique(as.integer(species_df$SpecCode[!is.na(species_df$SpecCode)])))
  if (!length(spec_codes)) return(NULL)
  id_filter <- if (fish_only) "AND a.SpeciesID LIKE 'Fis-%%'" else ""
  sql <- sprintf("
    WITH map AS (
      SELECT DISTINCT a.SpecCode, a.SpeciesID
      FROM speciesoccursum_r a
      WHERE a.SpecCode IN (%s) %s
    ),
    cells AS (
      SELECT h.CenterLong AS lon, h.CenterLat AS lat, m.SpecCode,
             MAX(h.Probability) AS prob
      FROM hcaf_species_native h
      JOIN map m ON h.SpeciesID = m.SpeciesID
      GROUP BY h.CenterLong, h.CenterLat, m.SpecCode
    )
    SELECT lon, lat, COUNT(*) AS richness
    FROM cells WHERE prob > %f
    GROUP BY lon, lat", paste(spec_codes, collapse = ","), id_filter, prob_thresh)
  cell_counts <- DBI::dbGetQuery(con, sql)
  grid_half_degree <- terra::rast(xmin = -180, xmax = 180, ymin = -90, ymax = 90,
                                  ncols = 720, nrows = 360, crs = "EPSG:4326")
  richness_ll <- terra::rast(grid_half_degree); terra::values(richness_ll) <- 0
  if (nrow(cell_counts)) {
    cells <- terra::cellFromXY(grid_half_degree, as.matrix(cell_counts[, c("lon", "lat")]))
    richness_ll[cells] <- cell_counts$richness
  }
  terra::project(richness_ll, target, method = "near")
}

# ---- FishBase ----

# fishbase_release: FishBase data release used for all fish traits and
# taxonomy (see rfishbase::available_releases())
fishbase_release <- "25.04"

# load_fishbase_marine: FishBase species traits and taxonomy for marine
# species (Saltwater = 1), freshwater-resident families removed, one row
# per binomial, from the release in fishbase_release
load_fishbase_marine <- function() {
  releases <- rfishbase::available_releases(server = "fishbase")
  if (!fishbase_release %in% releases) {
    stop("FishBase release ", fishbase_release, " not available; releases: ", paste(releases, collapse = ", "))
  }
  fb_traits <- rfishbase::species(fields = c(
    "SpecCode", "Genus", "Saltwater", "Length",
    "DepthRangeShallow", "DepthRangeComShallow",
    "DepthRangeDeep", "DepthRangeComDeep", "DemersPelag", "AnaCat"),
    server = "fishbase", version = fishbase_release)
  fb_taxonomy <- rfishbase::load_taxa(server = "fishbase", version = fishbase_release) %>%
    dplyr::select(SpecCode, Species, Family, Order, Class)
  fb_traits %>%
    dplyr::left_join(fb_taxonomy, by = "SpecCode") %>%
    dplyr::filter(Saltwater == 1, !Family %in% fw_families) %>%
    dplyr::select(Class, Order, Family, Genus, Species, dplyr::everything()) %>%
    dplyr::arrange(Species, SpecCode) %>%
    dplyr::distinct(Species, .keep_all = TRUE)
}

# attach_aquamaps_id: AquaMaps SpeciesID for each FishBase SpecCode
attach_aquamaps_id <- function(species_df, con, fish_only = TRUE) {
  id_filter <- if (fish_only) "WHERE SpeciesID LIKE 'Fis-%'" else ""
  ids <- DBI::dbGetQuery(con, paste("SELECT SpecCode, SpeciesID FROM speciesoccursum_r", id_filter)) %>%
    dplyr::distinct(SpecCode, .keep_all = TRUE)
  dplyr::left_join(species_df, ids, by = "SpecCode")
}

# ---- Squamate test taxa ----

# herp_species_sets: species list per squamate test taxon from the Chen et
# al. (2025) trait table: exposed (non-fossorial, non-cryptic, non-aquatic
# substrate, limbed for lizards, non-venomous for snakes), venomous
# (Viperidae, Elapidae, same exposed pool), semifossorial, fully fossorial,
# and aquatic groups; one row per stack layer
herp_species_sets <- function(reptile_traits) {
  stopifnot(all(c("Species", "Family", "Fossoriality", "Substrate", "What", "Limbs") %in% names(reptile_traits)))
  reptile_traits <- dplyr::mutate(reptile_traits, Genus = stringr::word(Species, 1))
  sea_snake_genera  <- c("Hydrophis", "Laticauda", "Aipysurus", "Emydocephalus",
                         "Pelamis", "Astrotia", "Enhydrina", "Microcephalophis")
  venomous_families <- c("Viperidae", "Elapidae")
  exposed_pool <- reptile_traits %>%
    dplyr::filter(Fossoriality == "Non-fossorial",
                  !grepl("fossorial|cryptic|aquatic", Substrate, ignore.case = TRUE),
                  !Genus %in% sea_snake_genera)
  species_of <- function(df) unique(df$Species)
  tibble::tribble(
    ~layer,                 ~spp,
    "lizard_exposed",       species_of(dplyr::filter(exposed_pool, What == "lizard", Limbs == "all")),
    "snake_exposed",        species_of(dplyr::filter(exposed_pool, What == "snake", !Family %in% venomous_families)),
    "snake_venomous",       species_of(dplyr::filter(exposed_pool, What == "snake", Family %in% venomous_families)),
    "lizard_semifossorial", species_of(dplyr::filter(reptile_traits, Fossoriality == "Semi-fossorial", What == "lizard", Limbs == "all")),
    "snake_semifossorial",  species_of(dplyr::filter(reptile_traits, Fossoriality == "Semi-fossorial", What == "snake", !Family %in% venomous_families)),
    "snake_fossorial",      species_of(dplyr::filter(reptile_traits, Fossoriality == "Fully-fossorial", What == "snake", !Family %in% venomous_families, !Genus %in% sea_snake_genera)),
    "snake_aquatic",        species_of(dplyr::filter(reptile_traits, grepl("aquatic", Substrate, ignore.case = TRUE), What == "snake", !Family %in% venomous_families, !Genus %in% sea_snake_genera))) %>%
    dplyr::mutate(Taxon = unname(herp_layer_names[layer]), label = unname(taxon_labels[Taxon]))
}

# species_presence_matrix: sparse cells-by-species presence (1 = present)
# on a template grid; a species is present in every cell its range overlaps,
# as in polygon_richness and the clade rasters
species_presence_matrix <- function(poly_sf, species, name_col, template, touches = TRUE) {
  species <- intersect(species, unique(poly_sf[[name_col]]))
  subset_vect <- terra::project(terra::vect(poly_sf[poly_sf[[name_col]] %in% species, ]), terra::crs(template))
  by_species <- split(subset_vect, name_col)
  cell_lists <- lapply(by_species, function(sp) {
    which(!is.na(terra::values(terra::rasterize(sp, template, field = 1, fun = "max", touches = touches))[, 1]))
  })
  names(cell_lists) <- vapply(by_species, function(sp) as.character(sp[[name_col]][1, 1]), character(1))
  cell_lists <- cell_lists[lengths(cell_lists) > 0]
  Matrix::sparseMatrix(i = unlist(cell_lists), j = rep(seq_along(cell_lists), lengths(cell_lists)), x = 1,
                       dims = c(terra::ncell(template), length(cell_lists)),
                       dimnames = list(NULL, names(cell_lists)))
}

# anura_family_table: species and IUCN family (upper case) of every frog
# range polygon, read without geometry
anura_family_table <- function() {
  purrr::map_dfr(c("anura1.gpkg", "anura2.gpkg"), function(f) {
    gpkg <- file.path(range_dir, f)
    require_file(gpkg, "0_range_rasters.sh")
    layer <- sf::st_layers(gpkg)$name[1]
    sf::st_read(gpkg, query = sprintf('SELECT DISTINCT sci_name, family FROM "%s"', layer), quiet = TRUE)
  }) %>%
    dplyr::mutate(family = toupper(family)) %>%
    dplyr::distinct()
}

# cell_latitude: latitude of each row from Behrmann x, y
cell_latitude <- function(d) {
  sf::st_coordinates(sf::st_transform(sf::st_as_sf(d[, c("x", "y")], coords = c("x", "y"), crs = crs_behrmann), "EPSG:4326"))[, 2]
}

# ===============================================================
# 0.6 Module switches and settings
# ===============================================================
# Raster-building, spatial-model, and figure modules default to FALSE;
# fitting and statistics modules default to TRUE.

run_defaults <- list(
  # Part 1 Environmental inputs
  abiotic_terra      = FALSE,   # 1.1
  marine_env         = FALSE,   # 1.2
  # Part 2 Species richness rasters
  herp_rasters       = FALSE,   # 2.2
  toad_rasters       = FALSE,   # 2.2b
  plant_rich         = FALSE,   # 2.3
  fish_rich          = FALSE,   # 2.4
  marine_endo_rich   = FALSE,   # 2.5
  # Part 3 Assembly
  compile_terra      = FALSE,   # 3.1
  compile_marine     = FALSE,   # 3.2
  species_counts     = FALSE,   # 3.3
  # Part 4 Thermal sensitivity models
  ols_terra          = TRUE,    # 4.1
  ols_marine         = TRUE,    # 4.2
  gls                = FALSE,   # 4.3
  bym_terra          = FALSE,   # 4.4
  bym_marine         = FALSE,   # 4.4
  # Part 5 Robustness
  predictor_checks   = TRUE,    # 5.1
  soil_temperature   = FALSE,   # 5.2
  benthic_demersal   = FALSE,   # 5.3
  paired_contrasts   = TRUE,    # 5.4
  rarefaction        = FALSE,   # 5.5
  count_models       = TRUE,    # 5.6
  grain_sensitivity  = FALSE,   # 5.7
  activity_time      = FALSE,   # 5.8
  freshwater_window  = FALSE,   # 5.9
  silverfish_predation = FALSE, # 5.10
  # Part 6 Projections
  projections        = FALSE,   # 6
  # Parts 7-8 Figures
  fig_main           = FALSE,
  fig_supp           = FALSE,
  # Part 9
  stats              = TRUE)

# A run list already in the session is kept across re-sourcing, with any
# new switches added as FALSE; rm(run) restores the defaults.
# run_everything <- TRUE before sourcing switches every module on.
if (exists("run_everything") && isTRUE(run_everything)) run <- lapply(run_defaults, function(x) TRUE)
if (!exists("run")) run <- run_defaults
for (m in setdiff(names(run_defaults), names(run))) run[[m]] <- FALSE

# run_all: every switch TRUE; run_only: the named modules only
run_all  <- function() { run <<- lapply(run_defaults, function(x) TRUE); invisible(run) }
run_only <- function(...) {
  unknown <- setdiff(c(...), names(run_defaults))
  if (length(unknown)) stop("Unknown module: ", paste(unknown, collapse = ", "))
  run <<- lapply(run_defaults, function(x) FALSE); for (m in c(...)) run[[m]] <<- TRUE; invisible(run)
}

# Raster and cell-table outputs of Parts 1-3 are written when TRUE
if (!exists("save_rasters")) save_rasters <- TRUE

# GLS exponential-correlation range ladder (km), subsample size, seeds
if (!exists("gls_range_km")) gls_range_km <- c(150, 250, 500, 1000)
if (!exists("gls_n_cells"))  gls_n_cells  <- 1000
if (!exists("gls_n_seeds"))  gls_n_seeds  <- 30

# Rarefaction draws per paired contrast, and seed
if (!exists("rarefaction_n_draws")) rarefaction_n_draws <- 100
if (!exists("rarefaction_seed"))    rarefaction_seed    <- 1

# Refit taxa already present in model sheets (GLS, BYM2): every taxon
# when refit_all is TRUE, otherwise the taxa named in refit_taxa
if (!exists("refit_all"))  refit_all  <- FALSE
if (!exists("refit_taxa")) refit_taxa <- character(0)

# ===============================================================
# Part 0 check: inputs present for the enabled modules
# ===============================================================

input_checks <- tibble::tribble(
  ~file,              ~made_by,                       ~needed_by,
  terra_df_path,      "3.1 compile_terra",            "ols_terra",
  marine_df_path,     "3.2 compile_marine",           "ols_marine",
  terra_stack_path,   "3.1 compile_terra",            "projections",
  marine_stack_path,  "3.2 compile_marine",           "projections",
  herp_stack_path,    "2.2 herp_rasters",             "compile_terra",
  toad_stack_path,    "2.2b toad_rasters",            "compile_terra",
  marine_env_path,    "1.2 marine_env",               "fish_rich",
  marine_fish_path,   "2.4 fish_rich",                "compile_marine",
  marine_endo_path,   "2.5 marine_endo_rich",         "compile_marine",
  xlsx_path,          "4.1 ols_terra (first write)",  "stats")

# A file is checked only when its module is enabled and the module that
# makes it (second word of made_by) is not enabled in the same run
input_checks$producer <- sub("^\\S+\\s+(\\S+).*$", "\\1", input_checks$made_by)
for (i in seq_len(nrow(input_checks))) {
  if (isTRUE(run[[input_checks$needed_by[i]]]) && !isTRUE(run[[input_checks$producer[i]]])) {
    require_file(input_checks$file[i], input_checks$made_by[i])
  }
}
cat("Setup complete. Enabled modules:",
    paste(names(run)[unlist(run)], collapse = ", "), "\n")

# ===============================================================
# Part 1. Environmental inputs
# ===============================================================

# ---------------------------------------------------------------
# 1.1 Terrestrial covariates -> npp_terra_behr.tif, elevation_stack.tif,
#     worldclim_behr.tif
# ---------------------------------------------------------------
# Each product is loaded from disk when present and rebuilt only when
# its force_rebuild flag is TRUE.
#   NPP: MODIS MOD17A3HGF v6.1 annual NPP, 2001-2020 mean (Earth Engine
#        export), projected to the 48 km grid, masked to mammal range,
#        desert floor of 0.003 kg C m^-2 yr^-1 applied to unfilled land,
#        isolated filled cells removed.
#   Elevation: WorldClim 2.1 30 s elevation aggregated to mean, min, max,
#        SD, and range per 48 km cell.
#   Climate: WorldClim 2.1 bioclim at 2.5 arcmin; mean annual temperature
#        (bio1), warmest-month maximum (bio5), coldest-month minimum
#        (bio6), seasonality (bio4), annual precipitation (bio12, cm).
if (run$abiotic_terra) {
  force_rebuild_npp       <- FALSE
  force_rebuild_elevation <- FALSE
  force_rebuild_worldclim <- FALSE
  
  # ---- NPP ----
  if (file.exists(npp_terra_path) && !force_rebuild_npp) {
    npp_terra <- terra::rast(npp_terra_path)
  } else {
    require_file(npp_gee_path, "Earth Engine export (not distributed)")
    mammal_rich_raster <- terra::rast(file.path(richness_dir, "mammals_richness.tif"))
    if (!terra::compareGeom(mammal_rich_raster, grid_terra_48km, stopOnError = FALSE)) {
      mammal_rich_raster <- terra::resample(mammal_rich_raster, grid_terra_48km, method = "near")
    }
    land_cells <- !is.na(mammal_rich_raster) & mammal_rich_raster > 0
    
    npp_projected <- terra::project(terra::rast(npp_gee_path), grid_terra_48km, method = "bilinear")[[1]]
    npp_values  <- terra::values(npp_projected)[, 1]
    land_values <- terra::values(land_cells)[, 1]
    npp_values[!land_values] <- NA
    npp_values[land_values & is.na(npp_values)] <- 0.003
    npp_values[!is.na(npp_values) & npp_values < 0.003] <- 0.003
    
    # Filled cells kept only with at least two filled neighbors
    filled <- terra::setValues(grid_terra_48km, as.numeric(!is.na(npp_values) & npp_values == 0.003))
    filled_neighbors <- terra::values(terra::focal(filled, w = 3, fun = "sum", na.rm = TRUE))[, 1]
    filled_idx <- which(npp_values == 0.003)
    isolated   <- filled_idx[is.na(filled_neighbors[filled_idx]) | filled_neighbors[filled_idx] < 2]
    npp_values[isolated] <- NA
    
    npp_terra <- terra::setValues(grid_terra_48km, npp_values); names(npp_terra) <- "npp"
    if (save_rasters) terra::writeRaster(npp_terra, npp_terra_path, overwrite = TRUE)
  }
  
  # ---- Elevation ----
  if (file.exists(elevation_stack_path) && !force_rebuild_elevation) {
    elevation_stack <- terra::rast(elevation_stack_path)
  } else {
    require_file(elevation_30s_path, "WorldClim 2.1 download")
    elev_projected <- terra::project(terra::rast(elevation_30s_path), crs_behrmann, method = "bilinear")
    agg_factor <- as.integer(terra::res(grid_terra_48km) / terra::res(elev_projected))
    agg <- function(fun) terra::resample(
      terra::aggregate(elev_projected, fact = agg_factor, fun = fun, na.rm = TRUE),
      grid_terra_48km, method = "bilinear")
    elevation_stack <- c(agg("mean"), agg("min"), agg("max"), agg("sd"))
    elevation_stack <- c(elevation_stack, elevation_stack[[3]] - elevation_stack[[2]])
    names(elevation_stack) <- c("elevation", "elevation_min", "elevation_max", "elevation_sd", "elevation_range")
    if (save_rasters) terra::writeRaster(elevation_stack, elevation_stack_path, overwrite = TRUE)
  }
  
  # ---- WorldClim ----
  if (file.exists(worldclim_path) && !force_rebuild_worldclim) {
    worldclim <- terra::rast(worldclim_path)
  } else {
    bio <- function(i) terra::project(terra::rast(file.path(bioclim_dir, paste0("wc2.1_2.5m_bio_", i, ".tif"))),
                                      grid_terra_48km, method = "bilinear")
    worldclim <- c(bio(1), bio(5), bio(6), bio(4), bio(12) / 10)   # precipitation mm -> cm
    names(worldclim) <- c("temp", "temp_max", "temp_min", "temp_seasonality", "precip")
    if (save_rasters) terra::writeRaster(worldclim, worldclim_path, overwrite = TRUE)
  }
  
  cat("\n===== Terrestrial covariates =====\n")
  print(terra::global(c(npp_terra, elevation_stack[["elevation_sd"]], worldclim[["temp"]], worldclim[["precip"]]),
                      c("min", "max", "mean"), na.rm = TRUE))
}

# ---------------------------------------------------------------
# 1.2 Marine covariates and masks -> marine_env_stack.tif
# ---------------------------------------------------------------
# Layers on the 110 km grid: ocean_mask (sea ice, Antarctic margin,
# inland seas, land, estuaries removed, then isolated cells cleaned),
# sst and one_kT (Bio-ORACLE v3 surface temperature, 2000-2019),
# npp_cbpm (CBPM 2003-2022 mean), prop_shallow (shelf fraction from
# GEBCO: cells with >= 10% area shallower than 200 m are coastal),
# zone_coastal_01, and the component masks.
if (run$marine_env) {
  require_file(depth_path, "GEBCO 2024 projection (depth_proj.tif; preparation described under Depth in this module)")
  require_file(npp_marine_path, "0_cbpm_npp.sh")
  require_file(sst_surface_path, "Bio-ORACLE download (biooracler::download_layers)")
  tmpl <- grid_marine_110km
  
  # ---- Sea ice (NSIDC G02202 v6): mean concentration 2003-2019 > 0.5 ----
  nsidc_url <- "https://noaadata.apps.nsidc.org/NOAA/G02202_V6/%s/aggregate/%s"
  if (!file.exists(ice_north_path)) download.file(sprintf(nsidc_url, "north", basename(ice_north_path)), ice_north_path, mode = "wb")
  if (!file.exists(ice_south_path)) download.file(sprintf(nsidc_url, "south", basename(ice_south_path)), ice_south_path, mode = "wb")
  ice_mean <- function(file) {
    r <- terra::rast(sprintf('NETCDF:"%s":cdr_seaice_conc_monthly', file))
    idx <- which(terra::time(r) >= as.Date("2003-01-01") & terra::time(r) < as.Date("2020-01-01"))
    terra::project(terra::app(r[[idx]], mean, na.rm = TRUE), tmpl, method = "bilinear", mask = FALSE)
  }
  ice_mean_grid <- terra::clamp(terra::mosaic(ice_mean(ice_north_path), ice_mean(ice_south_path), fun = "max"), 0, 1)
  ice_present   <- ice_mean_grid > 0.5
  
  # Antarctic mainland buffer (50 km)
  continents <- terra::vect(land_shp)
  antarctica <- terra::disagg(continents[continents$continents == "Antarctica", ])
  antarctica_main <- antarctica[which.max(terra::expanse(antarctica))]
  antarctica_buffer <- terra::rasterize(terra::buffer(antarctica_main, width = 50000), tmpl, field = 1, background = 0)
  ice_mask_na <- terra::ifel(ice_present | antarctica_buffer == 1, NA, 1)
  
  # ---- Inland seas (bounding boxes, WGS84) ----
  inland_boxes <- list(
    hudson_bay     = c(-95, -75, 50, 67), hudson_straits = c(-80, -64, 58, 64),
    baltic = c(13, 33, 54, 68), black = c(27, 42, 40, 48), caspian = c(44, 55, 36, 49))
  inland_seas <- do.call(c, lapply(inland_boxes, function(b)
    sf::st_as_sfc(sf::st_bbox(c(xmin = b[1], xmax = b[2], ymin = b[3], ymax = b[4]), crs = 4326)))) %>%
    sf::st_union() %>% sf::st_transform(crs_behrmann)
  inland_raster  <- terra::rasterize(terra::vect(inland_seas), tmpl, field = 1, background = NA)
  inland_mask_na <- terra::ifel(is.na(inland_raster), 1, NA)
  
  # ---- Estuaries (Sea Around Us): cells > 10% covered after 10 km
  #      simplification and 20 km buffer ----
  estuary_union <- sf::st_read(estuary_shp, quiet = TRUE)[1] %>%
    sf::st_transform(crs_behrmann) %>% sf::st_union() %>%
    sf::st_simplify(dTolerance = 10000) %>% sf::st_buffer(dist = 20000)
  estuary_frac    <- terra::rasterize(terra::vect(estuary_union), tmpl, field = 1, cover = TRUE)
  estuary_mask_na <- terra::ifel(is.na(estuary_frac) | estuary_frac <= 0.10, 1, NA)
  
  # ---- Land: cells >= 90% land removed ----
  land_cover   <- terra::rasterize(terra::project(continents, crs_behrmann), tmpl, field = 1, background = 0)
  land_mask_na <- terra::ifel(land_cover < 0.9, 1, NA)
  
  # ---- Combined mask with isolated-cell cleaning ----
  ocean_mask <- terra::ifel(!is.na(ice_mask_na) & !is.na(inland_mask_na) &
                              !is.na(land_mask_na) & !is.na(estuary_mask_na), 1, NA)
  # Cells with fewer than three of eight neighbors in the domain are dropped, iterated
  clean_isolated <- function(mask, min_neighbors = 3, max_iter = 8) {
    kernel <- matrix(1, 3, 3); kernel[2, 2] <- 0
    for (i in seq_len(max_iter)) {
      in_domain <- !is.na(mask)
      neighbors <- terra::focal(terra::ifel(in_domain, 1, 0), w = kernel, fun = "sum", na.rm = TRUE, pad = TRUE, padValue = 0)
      drop <- in_domain & neighbors < min_neighbors
      if (terra::global(drop, "sum", na.rm = TRUE)[1, 1] == 0) break
      mask[drop] <- NA
    }
    mask
  }
  ocean_mask <- clean_isolated(ocean_mask); names(ocean_mask) <- "ocean_mask"
  marine_mask_stack <- c(estuary_mask_na, ice_mask_na, inland_raster)
  names(marine_mask_stack) <- c("estuary_mask_na", "ice_mask_na", "inland_mask_raster")
  
  # ---- Depth: shelf fraction and coastal/oceanic zone ----
  # depth_proj.tif is GEBCO 2024 sub-ice topography (GEBCO_2024_sub_ice_topo.nc)
  # with values >= 0 set to NA, projected bilinearly to Behrmann at native
  # resolution (ocean negative, land removed)
  depth_proj <- terra::rast(depth_path)
  shallow <- terra::classify(depth_proj, rcl = matrix(c(-Inf, -200, 0, -200, 0, 1, 0, Inf, NA), ncol = 3, byrow = TRUE))
  shallow <- terra::mask(shallow, depth_proj)
  res_ratio <- round(terra::res(tmpl)[1] / terra::res(depth_proj)[1])
  prop_shallow <- terra::aggregate(shallow, fact = res_ratio, fun = function(x) mean(x, na.rm = TRUE)) %>%
    terra::resample(tmpl, method = "near")
  names(prop_shallow) <- "prop_shallow"
  zone_coastal_01 <- terra::ifel(prop_shallow >= 0.10, 1, 2)
  levels(zone_coastal_01) <- data.frame(ID = c(1, 2), zone = c("coastal", "oceanic"))
  names(zone_coastal_01) <- "zone_coastal_01"
  
  # ---- Temperature: Bio-ORACLE surface thetao, two decadal slices averaged ----
  sst_raw <- terra::rast(sst_surface_path)
  terra::crs(sst_raw) <- "EPSG:4326"
  sst_raw[sst_raw < -100] <- NA
  sst <- terra::mean(sst_raw) %>% terra::project(crs_behrmann, method = "average") %>%
    terra::resample(tmpl, method = "average")
  names(sst) <- "sst"
  one_kT <- to_one_kT(sst); names(one_kT) <- "one_kT"
  
  # ---- NPP: CBPM mean, mg C m^-2 d^-1 ----
  npp_mean <- terra::flip(terra::rast(npp_marine_path), direction = "vertical")
  terra::ext(npp_mean) <- c(-180, 180, -90, 90); terra::crs(npp_mean) <- "EPSG:4326"
  npp_cbpm <- terra::project(npp_mean, tmpl, method = "average"); names(npp_cbpm) <- "npp_cbpm"
  
  marine_env_stack <- c(ocean_mask, sst, one_kT, npp_cbpm, marine_mask_stack, prop_shallow, zone_coastal_01)
  cat("\n===== Marine environment layers =====\n"); print(names(marine_env_stack))
  if (save_rasters) terra::writeRaster(marine_env_stack, marine_env_path, overwrite = TRUE, datatype = "FLT4S")
}

# ===============================================================
# Part 2. Species richness rasters
# ===============================================================
# 2.1 Clade richness from range polygons is produced by 0_range_rasters.sh
#     (Terminal): Richness_Distributions/richnessrasters/*_richness.tif

# ---------------------------------------------------------------
# 2.2 Squamate test taxa -> herp_richness_stack.tif, sheet counts_herp_traits
# ---------------------------------------------------------------
# Species lists from the Chen et al. (2025) fossoriality dataset: exposed
# (non-fossorial, non-cryptic, non-aquatic substrate, limbed for lizards,
# non-venomous for snakes), venomous (Viperidae, Elapidae, same exposed
# pool), semifossorial, fully fossorial, and aquatic groups. Richness per
# 48 km cell from GARD range polygons; a species is present in every cell
# any part of its range overlaps.
if (run$herp_rasters) {
  reptile_gpkg <- file.path(range_dir, "reptiles.gpkg")
  require_file(reptile_gpkg, "0_range_rasters.sh")
  require_file(chen_traits_path, "Chen et al. 2025 dataset")
  
  reptile_polygons <- sf::st_read(reptile_gpkg, quiet = TRUE)
  reptile_traits   <- readxl::read_excel(chen_traits_path)
  stopifnot("Binomial" %in% names(reptile_polygons))
  
  # herp_test_sets: species list per test taxon, keyed by stack layer name
  herp_test_sets <- herp_species_sets(reptile_traits)
  
  # counts_herp_traits: species with range polygons (analyzed) and in the trait list
  counts_herp_traits <- herp_test_sets %>%
    dplyr::transmute(Taxon, label,
                     n_spp    = purrr::map_int(spp, ~ sum(.x %in% reptile_polygons$Binomial)),
                     n_traits = purrr::map_int(spp, length))
  print(counts_herp_traits)
  overlap <- outer(seq_len(nrow(herp_test_sets)), seq_len(nrow(herp_test_sets)),
                   Vectorize(function(i, j) length(intersect(herp_test_sets$spp[[i]], herp_test_sets$spp[[j]]))))
  stopifnot(all(overlap[upper.tri(overlap)] == 0))
  write_sheet("counts_herp_traits", counts_herp_traits)
  
  # polygon_richness: species per cell, each species counted once, present
  # in every cell its range overlaps
  polygon_richness <- function(spp) {
    subset_vect <- terra::project(terra::vect(dplyr::filter(reptile_polygons, Binomial %in% spp)), crs_behrmann)
    per_species <- lapply(split(subset_vect, subset_vect$Binomial),
                          function(sp) terra::rasterize(sp, grid_terra_48km, field = 1, fun = "max", touches = TRUE))
    terra::app(terra::rast(per_species), fun = "sum", na.rm = TRUE)
  }
  herp_stack <- terra::rast(purrr::map2(herp_test_sets$spp, herp_test_sets$layer, function(spp, layer) {
    cat(layer, "\n"); r <- polygon_richness(spp); names(r) <- layer; r }))
  herp_stack <- terra::extend(herp_stack, grid_terra_48km)
  if (save_rasters) terra::writeRaster(herp_stack, herp_stack_path, overwrite = TRUE)
}

# ---------------------------------------------------------------
# 2.2b Toads and other frogs -> toad_richness_stack.tif
# ---------------------------------------------------------------
# Toads are the Bufonidae (IUCN family field of the frog range polygons);
# other frogs are all remaining anurans. Both layers come from one
# per-species presence matrix (a species is present in every cell its
# range touches, the rule of 0_range_rasters.sh), so together they sum to
# the frog richness built in R; agreement with the shell-script frog
# raster is printed as a check.
if (run$toad_rasters) {
  library(Matrix)
  anura_files <- file.path(range_dir, c("anura1.gpkg", "anura2.gpkg"))
  for (gpkg_file in anura_files) require_file(gpkg_file, "0_range_rasters.sh")
  anura_polygons <- dplyr::bind_rows(lapply(anura_files, sf::st_read, quiet = TRUE))
  anura_families <- anura_family_table()
  toad_species   <- unique(anura_families$sci_name[anura_families$family == "BUFONIDAE"])
  stopifnot(length(toad_species) > 0)
  
  # frog_presence: cells x species presence of every frog species
  frog_presence <- species_presence_matrix(anura_polygons, unique(anura_polygons$sci_name), "sci_name", grid_terra_48km)
  is_toad <- colnames(frog_presence) %in% toad_species
  cat("Toads:", sum(is_toad), " Other frogs:", sum(!is_toad), "species with cells\n")
  
  # presence_richness: species per cell on the 48 km grid from a presence matrix
  presence_richness <- function(m) terra::setValues(terra::rast(grid_terra_48km), Matrix::rowSums(m))
  toad_stack <- c(presence_richness(frog_presence[, is_toad, drop = FALSE]),
                  presence_richness(frog_presence[, !is_toad, drop = FALSE]))
  names(toad_stack) <- toad_layer_names
  
  # Check: toads + other frogs against the shell-script frog raster
  frog_shell <- terra::extend(terra::rast(file.path(richness_dir, "anura_richness.tif")), grid_terra_48km)
  if (!terra::compareGeom(frog_shell, toad_stack, stopOnError = FALSE)) frog_shell <- terra::resample(frog_shell, toad_stack, method = "near")
  frog_difference <- terra::values(sum(toad_stack) - frog_shell)[, 1]
  occupied <- terra::values(frog_shell)[, 1] > 0 | terra::values(sum(toad_stack))[, 1] > 0
  cat("Frog richness, R minus shell script, occupied cells: share identical",
      report_num(mean(frog_difference[occupied %in% TRUE] == 0, na.rm = TRUE)),
      "; share within one species", report_num(mean(abs(frog_difference[occupied %in% TRUE]) <= 1, na.rm = TRUE)), "\n")
  if (save_rasters) terra::writeRaster(toad_stack, toad_stack_path, overwrite = TRUE)
}

# ---------------------------------------------------------------
# 2.3 Vascular plants -> plant_richness.tif
# ---------------------------------------------------------------
# Cai et al. (2023) ensemble richness on ~88 km Eckert IV polygons,
# averaged into 48 km cells and masked to land.
if (run$plant_rich) {
  require_file(plant_polygons_path, "Cai et al. 2023 download")
  require_file(worldclim_path, "1.1 abiotic_terra")
  load(plant_polygons_path)   # predictions_grid: sf, column `value` = richness
  plant_polygons <- sf::st_transform(predictions_grid, crs_behrmann) %>% sf::st_make_valid()
  
  # Polygon means per cell on the full 48 km grid, masked to WorldClim land cells
  terra_land <- terra::rast(worldclim_path)[["temp"]]
  plant_rich_raster <- terra::rasterize(terra::vect(plant_polygons), grid_terra_48km, field = "value", fun = "mean") %>%
    terra::mask(terra_land)
  names(plant_rich_raster) <- "plant_rich"
  if (save_rasters) terra::writeRaster(plant_rich_raster, file.path(richness_dir, "plant_richness.tif"), overwrite = TRUE)
}

# ---------------------------------------------------------------
# 2.4 Marine fish -> marine_fish_rich.tif, sheets counts_fish_bins,
#     taxonomy_fish_species, taxonomy_fish_classification
# ---------------------------------------------------------------
# Teleosts from AquaMaps native ranges (probability > 0.5); sharks and
# rays from AquaMaps with IUCN range polygons filling species AquaMaps
# lacks. Species binned by the Part 0 classifiers; fitted bins exclude
# euphotic reef species (reef-associated, maximum depth <= 50 m).
# Coastal-guild layers are masked to the coastal zone.
if (run$fish_rich) {
  library(DBI); library(RSQLite); library(rfishbase)
  require_file(marine_env_path, "1.2 marine_env")
  if (!exists("fb_marine")) fb_marine <- load_fishbase_marine()
  con <- connect_aquamaps()
  marine_env_stack <- terra::rast(marine_env_path)
  
  # Every coded family name must resolve in FishBase
  unresolved <- setdiff(benthic_families$Family, fb_marine$Family)
  if (length(unresolved)) stop("Coded families absent from FishBase: ", paste(unresolved, collapse = ", "))
  
  # IUCN chondrichthyan polygons for species AquaMaps lacks; native,
  # extant, resident or seasonal ranges only
  if (!exists("chondrichthyan_polygons")) {
    chondrichthyan_polygons <- sf::st_read(file.path(chondrichthyan_shp, "SHARKS_RAYS_CHIMAERAS.shp"), quiet = TRUE) %>%
      dplyr::filter(origin %in% c(1, 2), presence %in% c(1, 2, 4), seasonal %in% c(1, 2, 3), !is.na(sci_name)) %>%
      dplyr::mutate(Species = sci_name) %>%
      sf::st_make_valid() %>% sf::st_transform(crs_behrmann)
  }
  
  teleost <- classify_teleost(fb_marine) %>% attach_aquamaps_id(con)
  shark   <- classify_shark(fb_marine)   %>% attach_aquamaps_id(con)
  ray     <- classify_ray(fb_marine)     %>% attach_aquamaps_id(con)
  
  # iucn_richness: species-count raster from IUCN polygons for species lacking AquaMaps IDs
  iucn_richness <- function(species) {
    polys <- dplyr::filter(chondrichthyan_polygons, Species %in% species)
    if (!nrow(polys)) return(NULL)
    rasters <- purrr::map(unique(polys$Species), function(sp) {
      r <- terra::rasterize(terra::vect(dplyr::filter(polys, Species == sp)), grid_marine_110km, field = 1, touches = TRUE)
      if (all(is.na(terra::values(r)))) NULL else r
    }) %>% purrr::compact()
    if (!length(rasters)) return(NULL)
    terra::app(terra::rast(rasters), sum, na.rm = TRUE)
  }
  
  # richness_layer: AquaMaps richness plus IUCN fill, zeros to NA
  richness_layer <- function(species_df, name, use_iucn = FALSE) {
    am   <- aquamaps_richness(dplyr::filter(species_df, !is.na(SpeciesID)), con)
    iucn <- if (use_iucn) iucn_richness(dplyr::filter(species_df, is.na(SpeciesID))$Species) else NULL
    layers <- purrr::compact(list(am, iucn)) %>% purrr::map(~ terra::ifel(is.na(.x), 0, .x))
    if (!length(layers)) return(NULL)
    out <- if (length(layers) == 1) layers[[1]] else terra::app(terra::rast(layers), sum, na.rm = TRUE)
    out <- terra::ifel(out == 0, NA, out); names(out) <- name; out
  }
  
  # Teleost bins, with euphotic-reef-excluded benthic and demersal
  teleost_layers <- c(
    purrr::map(c("benthic", "demersal", "pelagic_neritic", "pelagic_oceanic", "deep"),
               ~ richness_layer(dplyr::filter(teleost, bin == .x), paste0("teleost_rich_", .x))),
    purrr::map(c("benthic_noshreef", "demersal_noshreef"),
               ~ richness_layer(dplyr::filter(teleost, bin_shreef == .x), paste0("teleost_rich_", .x))))
  # Shark bins (IUCN fill), plus euphotic-reef-excluded fitted bins
  shark_layers <- c(
    purrr::map(c("benthic", "demersal", "pelagic_neritic", "pelagic_oceanic", "deep"),
               ~ richness_layer(dplyr::filter(shark, bin == .x), paste0("shark_rich_", .x), use_iucn = TRUE)),
    purrr::map(c("benthic", "pelagic_neritic"),
               ~ richness_layer(dplyr::filter(shark, bin == .x, !is_shreef), paste0("shark_rich_", .x, "_noshreef"), use_iucn = TRUE)))
  # Ray bins (IUCN fill)
  ray_layers <- c(
    purrr::map(c("benthic", "demersal", "pelagic", "deep"),
               ~ richness_layer(dplyr::filter(ray, bin == .x), paste0("ray_rich_", .x), use_iucn = TRUE)),
    list(richness_layer(dplyr::filter(ray, bin == "benthic", !is_shreef), "ray_rich_benthic_noshreef", use_iucn = TRUE)))
  
  # Clade totals: every species in the clade regardless of bin (deep-sea
  # and mesopelagic species included); mesotherms are removed by the
  # classifiers and mapped separately
  teleost_rich_all <- richness_layer(teleost, "teleost_rich_all")
  shark_rich_all   <- richness_layer(shark, "shark_rich_all", use_iucn = TRUE)
  ray_rich_all     <- richness_layer(ray, "ray_rich_all", use_iucn = TRUE)
  # Clade totals without euphotic reef species: sharks and rays for the
  # between-clade contrast, all three clades for Table S1
  not_shallow_reef    <- function(species_df) dplyr::filter(species_df, !(is_shreef %in% TRUE))
  teleost_rich_noshreef <- richness_layer(not_shallow_reef(teleost), "teleost_rich_noshreef")
  shark_rich_noshreef <- richness_layer(not_shallow_reef(shark), "shark_rich_noshreef", use_iucn = TRUE)
  ray_rich_noshreef   <- richness_layer(not_shallow_reef(ray), "ray_rich_noshreef", use_iucn = TRUE)
  meso_shark_rich  <- richness_layer(fb_marine %>% dplyr::filter(Species %in% shark_meso_spp) %>% attach_aquamaps_id(con),
                                     "meso_shark_rich", use_iucn = TRUE)
  ecto_layers <- c(teleost_rich_all, shark_rich_all, ray_rich_all)
  marine_ecto_rich <- terra::app(terra::ifel(is.na(ecto_layers), 0, ecto_layers), sum, na.rm = TRUE)
  marine_ecto_rich <- terra::ifel(marine_ecto_rich == 0, NA, marine_ecto_rich); names(marine_ecto_rich) <- "marine_ecto_rich"
  DBI::dbDisconnect(con)
  
  marine_fish_rich <- terra::rast(c(purrr::compact(teleost_layers), purrr::compact(shark_layers), purrr::compact(ray_layers),
                                    list(teleost_rich_all, shark_rich_all, ray_rich_all, teleost_rich_noshreef, shark_rich_noshreef, ray_rich_noshreef,
                                         marine_ecto_rich, meso_shark_rich)))
  stopifnot(terra::compareGeom(marine_fish_rich, marine_env_stack, stopOnError = FALSE))
  
  # Coastal-guild layers masked to the coastal zone
  coastal_mask <- terra::ifel(marine_env_stack[["zone_coastal_01"]] == "coastal", 1, NA)
  coastal_layers <- intersect(c(grep("benthic|demersal|pelagic_neritic", names(marine_fish_rich), value = TRUE), "ray_rich_pelagic"),
                              names(marine_fish_rich))
  for (nm in coastal_layers) marine_fish_rich[[nm]] <- terra::mask(marine_fish_rich[[nm]], coastal_mask)
  cat("\nFish layers:\n"); print(names(marine_fish_rich))
  if (save_rasters) terra::writeRaster(terra::toMemory(marine_fish_rich), marine_fish_path, overwrite = TRUE, datatype = "FLT4S")
  
  # ---- Species counts and taxonomy tables ----
  # Counts include only species with a range map (AquaMaps, or IUCN
  # polygons for sharks and rays)
  is_mapped <- function(df, use_iucn) !is.na(df$SpeciesID) | (use_iucn & df$Species %in% chondrichthyan_polygons$Species)
  bin_table <- function(df, clade, taxon) {
    df <- df[is_mapped(df, clade != "teleost"), ]
    dplyr::bind_rows(
      df %>% dplyr::filter(!is.na(bin)) %>% dplyr::distinct(Species, bin) %>% dplyr::count(bin, name = "n_spp"),
      if ("bin_shreef" %in% names(df)) df %>% dplyr::filter(grepl("_(no)?shreef$", bin_shreef)) %>%
        dplyr::distinct(Species, bin_shreef) %>% dplyr::count(bin_shreef, name = "n_spp") %>% dplyr::rename(bin = bin_shreef),
      df %>% dplyr::filter(!is_shreef, bin %in% c("benthic", "demersal", "pelagic_neritic"), clade != "teleost") %>%
        dplyr::distinct(Species, bin) %>% dplyr::count(bin, name = "n_spp") %>% dplyr::mutate(bin = paste0(bin, "_noshreef")),
      tibble::tibble(bin = "noshreef", n_spp = dplyr::n_distinct(df$Species[!(df$is_shreef %in% TRUE)]))) %>%
      dplyr::transmute(clade, taxon, bin, layer = paste0(clade, "_rich_", bin), n_spp)
  }
  excluded_table <- function(df, clade, taxon) {
    df <- df[is_mapped(df, clade != "teleost"), ]
    tibble::tibble(clade, taxon, bin = "excluded", layer = NA_character_, n_spp = dplyr::n_distinct(df$Species[is.na(df$bin)]))
  }
  counts_fish_bins <- dplyr::bind_rows(bin_table(teleost, "teleost", "Teleostei"),
                                       bin_table(shark, "shark", "Selachimorpha"),
                                       bin_table(ray, "ray", "Batoidea")) %>%
    dplyr::filter(layer %in% names(marine_fish_rich)) %>%
    dplyr::bind_rows(excluded_table(teleost, "teleost", "Teleostei"),
                     excluded_table(shark, "shark", "Selachimorpha"),
                     excluded_table(ray, "ray", "Batoidea")) %>%
    dplyr::mutate(fitted = !is.na(layer) & layer %in% names(fish_bin_domain),
                  domain = unname(fish_bin_domain[layer]))
  print(counts_fish_bins, n = Inf)
  
  taxonomy_fish_species <- dplyr::bind_rows(
    teleost %>% dplyr::transmute(clade = "teleost", Order, Family, Species, DemersPelag, bin = tidyr::replace_na(bin, "excluded")),
    shark   %>% dplyr::transmute(clade = "shark",   Order, Family, Species, DemersPelag, bin = tidyr::replace_na(bin, "excluded")),
    ray     %>% dplyr::transmute(clade = "ray",     Order, Family, Species, DemersPelag, bin = tidyr::replace_na(bin, "excluded"))) %>%
    dplyr::distinct(clade, Species, .keep_all = TRUE) %>% dplyr::arrange(clade, Family, Species)
  # ---- Family classification (supplementary table) ----
  # taxonomy_fish_classification: habitat assignment or exclusion of every
  # fish family, with the genus- and species-level rules that override it,
  # and species counts per bin from taxonomy_fish_species (n_excluded:
  # species outside the depth limits or in excluded families; teleosts with
  # a freshwater adult phase are removed before classification)
  family_species_counts <- taxonomy_fish_species %>%
    dplyr::count(clade, Order, Family, bin, name = "n") %>%
    tidyr::pivot_wider(names_from = bin, values_from = n, values_fill = 0, names_prefix = "n_")
  
  # rule_families: families named in a classification or exclusion rule (0.4)
  rule_families <- dplyr::bind_rows(
    tibble::tibble(clade = "teleost", Family = c(meso_families, fw_families, mesopelagic_families,
                                                 benthic_families$Family)),
    tibble::tibble(clade = "shark", Family = c(shark_deep_families, shark_oceanic_pelagic, shark_coastal_pelagic,
                                               shark_demersal_families, shark_benthic_families)),
    tibble::tibble(clade = "ray", Family = c(ray_meso_families, ray_demersal_families))) %>%
    dplyr::distinct()
  
  # family_classification: habitat assignment or exclusion of one family
  family_classification <- function(clade, family) dplyr::case_when(
    clade == "teleost" & family %in% meso_families            ~ "excluded: mesotherm",
    clade == "teleost" & family %in% fw_families              ~ "excluded: freshwater-resident",
    clade == "teleost" & family %in% mesopelagic_families     ~ "excluded: mesopelagic",
    clade == "teleost" & family %in% teleost_benthic_families ~ "benthic",
    clade == "teleost" & family %in% benthic_families$Family  ~ "not benthic; FishBase habitat label",
    clade == "teleost"                                        ~ "FishBase habitat label",
    clade == "shark" & family %in% shark_deep_families        ~ "excluded: deep slope",
    clade == "shark" & family %in% shark_oceanic_pelagic      ~ "oceanic pelagic",
    clade == "shark" & family %in% shark_coastal_pelagic      ~ "coastal pelagic",
    clade == "shark" & family %in% shark_demersal_families    ~ "demersal",
    clade == "shark" & family %in% shark_benthic_families     ~ "benthic",
    clade == "shark"                                          ~ "demersal if FishBase demersal or benthopelagic, otherwise excluded",
    clade == "ray" & family %in% ray_meso_families            ~ "excluded: mesotherm",
    clade == "ray" & family %in% ray_demersal_families        ~ "demersal",
    clade == "ray"                                            ~ "benthic")
  
  # exception_rows: genus- and species-level rules that override the family assignment
  exception_rows <- dplyr::bind_rows(
    tibble::tibble(clade = "teleost", Rank = "genus",   Taxon = meso_genera,            classification = "excluded: mesotherm"),
    tibble::tibble(clade = "shark",   Rank = "genus",   Taxon = "Glyphis",              classification = "excluded: river-resident"),
    tibble::tibble(clade = "shark",   Rank = "species", Taxon = shark_meso_spp,         classification = "excluded: mesotherm"),
    tibble::tibble(clade = "shark",   Rank = "species", Taxon = shark_oceanic_spp,      classification = "oceanic pelagic"),
    tibble::tibble(clade = "shark",   Rank = "species", Taxon = shark_pelagic_override, classification = "coastal pelagic"),
    tibble::tibble(clade = "ray",     Rank = "species", Taxon = ray_pelagic_spp,        classification = "pelagic"),
    tibble::tibble(clade = "ray",     Rank = "species", Taxon = fw_ray_spp,             classification = "excluded: river-resident"))
  
  taxonomy_fish_classification <- family_species_counts %>%
    dplyr::full_join(rule_families, by = c("clade", "Family")) %>%
    dplyr::mutate(Rank = "family", Taxon = Family, classification = family_classification(clade, Family)) %>%
    dplyr::bind_rows(exception_rows) %>%
    dplyr::mutate(clade_order = match(clade, c("teleost", "shark", "ray")),
                  rank_order  = match(Rank, c("family", "genus", "species"))) %>%
    dplyr::arrange(clade_order, rank_order, classification, Order, Taxon) %>%
    dplyr::select(clade, Rank, Order, Taxon, classification, dplyr::starts_with("n_"))
  print(dplyr::count(taxonomy_fish_classification, clade, classification), n = Inf)
  
  write_sheet("counts_fish_bins", counts_fish_bins)
  write_sheet("taxonomy_fish_species", taxonomy_fish_species)
  write_sheet("taxonomy_fish_classification", taxonomy_fish_classification)
  rm(con, marine_env_stack)
}

# ---------------------------------------------------------------
# 2.5 Marine endotherms -> marine_endo_rich.tif, sheets
#     counts_marine_endo_bins, taxonomy_marine_endo
# ---------------------------------------------------------------
# Seabirds from BirdLife range polygons (native or reintroduced; extant,
# probably extant, or possibly extinct; resident, breeding, and
# non-breeding ranges, which together make up the at-sea foraging range;
# terrestrial birds are counted on resident and breeding ranges, see
# 0_range_rasters.sh), assigned to aerial, swimming, or benthic-duck
# guilds (presence per 110 km cell by any polygon overlap); marine mammals
# from SeaLifeBase taxonomy with AquaMaps ranges (probability > 0.3).
# Freshwater species excluded.
if (run$marine_endo_rich) {
  library(DBI); library(RSQLite); library(rfishbase)
  require_file(botw_gpkg_path, "BirdLife BOTW geodatabase export")
  require_file(ebird_taxonomy_path, "eBird/Clements taxonomy download")
  con <- connect_aquamaps()
  tmpl <- grid_marine_110km
  
  # ---- Seabird taxonomy: genus -> order, family ----
  clements <- readr::read_csv(ebird_taxonomy_path, show_col_types = FALSE) %>%
    rlang::set_names(tolower(gsub(" ", "_", names(.)))) %>%
    dplyr::filter(category == "species") %>%
    dplyr::mutate(genus = stringr::word(sci_name, 1), family = stringr::word(family, 1)) %>%
    dplyr::distinct(genus, .keep_all = TRUE) %>% dplyr::select(genus, order, family)
  
  aerial_orders        <- c("Procellariiformes", "Phaethontiformes")
  aerial_families_suli <- c("Fregatidae", "Sulidae")
  marine_gull_species  <- c("Rissa tridactyla", "Rissa brevirostris", "Pagophila eburnea", "Xema sabini",
                            "Creagrus furcatus", "Larus dominicanus", "Larus marinus", "Larus schistisagus")
  marine_pelican_spp   <- c("Pelecanus occidentalis", "Pelecanus thagus")
  aerial_fallback_genera <- c("Thalassarche", "Diomedea", "Phoebetria", "Pterodroma", "Bulweria",
                              "Fregetta", "Hydrobates", "Calonectris", "Ardenna", "Puffinus")
  aerial_extra_species <- c("Thalassarche impavida", "Thalassarche steadi", "Pterodroma deserta")
  benthic_duck_species <- c("Somateria mollissima", "Somateria spectabilis", "Somateria fischeri",
                            "Clangula hyemalis", "Histrionicus histrionicus", "Polysticta stelleri",
                            "Melanitta americana", "Melanitta deglandi", "Melanitta fusca",
                            "Mergus serrator", "Mergus australis")
  swimming_genera  <- c("Gavia", "Pelecanoides")
  exclude_species  <- c("Pagophila eburnea", "Microcarbo melanoleucos", "Microcarbo niger",
                        "Microcarbo pygmaeus", "Microcarbo africanus")
  freshwater_grebe_genera <- c("Podiceps", "Tachybaptus", "Poliocephalus", "Rollandia", "Aechmophorus", "Podilymbus")
  freshwater_cormorants <- c("Phalacrocorax carbo", "Phalacrocorax auritus", "Phalacrocorax brasilianus",
                             "Phalacrocorax varius", "Phalacrocorax fuscicollis", "Phalacrocorax sulcirostris")
  
  # BirdLife ranges filtered by origin (1, 2), presence (1, 2, 4), and
  # seasonal (1 resident, 2 breeding, 3 non-breeding) codes
  botw <- sf::st_read(botw_gpkg_path, quiet = TRUE)
  botw_code <- function(field) botw[[match(field, toupper(names(botw)))]]
  stopifnot(all(c("ORIGIN", "PRESENCE", "SEASONAL") %in% toupper(names(botw))))
  botw <- botw[botw_code("ORIGIN") %in% c(1, 2) & botw_code("PRESENCE") %in% c(1, 2, 4) & botw_code("SEASONAL") %in% c(1, 2, 3), ]
  botw_attr <- sf::st_drop_geometry(botw) %>%
    dplyr::mutate(SCINAME = stringr::str_squish(SCINAME),
                  SCINAME = sub("^Oceanodroma\\s+", "Hydrobates ", SCINAME),
                  SCINAME = dplyr::recode(SCINAME,
                                          "Puffinus griseus" = "Ardenna grisea", "Puffinus tenuirostris" = "Ardenna tenuirostris",
                                          "Puffinus pacificus" = "Ardenna pacifica", "Puffinus gravis" = "Ardenna gravis",
                                          "Puffinus carneipes" = "Ardenna carneipes", "Puffinus bulleri" = "Ardenna bulleri",
                                          "Diomedea epomophora sanfordi" = "Diomedea sanfordi",
                                          "Phalacrocorax bougainvilliorum" = "Phalacrocorax bougainvillii"),
                  genus = stringr::word(SCINAME, 1)) %>%
    dplyr::left_join(clements, by = "genus") %>%
    dplyr::mutate(
      is_swimmer = order %in% "Sphenisciformes" | family %in% "Alcidae" | genus %in% swimming_genera |
        (family %in% "Phalacrocoracidae" & !genus %in% "Microcarbo"),
      is_aerial  = order %in% aerial_orders | (order %in% "Suliformes" & family %in% aerial_families_suli) |
        family %in% "Stercorariidae" | SCINAME %in% c(marine_gull_species, marine_pelican_spp, aerial_extra_species) |
        (is.na(order) & genus %in% aerial_fallback_genera),
      foraging_mode = dplyr::case_when(
        SCINAME %in% exclude_species | genus %in% freshwater_grebe_genera ~ NA_character_,
        SCINAME %in% benthic_duck_species ~ "benthic_duck",
        is_swimmer ~ "swimming", is_aerial ~ "aerial", TRUE ~ NA_character_))
  
  seabird_species <- botw_attr %>%
    dplyr::filter(!is.na(foraging_mode), !SCINAME %in% freshwater_cormorants) %>%
    dplyr::bind_rows(tibble::tribble(
      ~SCINAME, ~order, ~family, ~genus, ~foraging_mode,
      "Mergus australis",           "Anseriformes",    "Anatidae",          "Mergus",        "benthic_duck",
      "Pinguinus impennis",         "Charadriiformes", "Alcidae",           "Pinguinus",     "swimming",
      "Phalacrocorax bougainvillii","Suliformes",      "Phalacrocoracidae", "Phalacrocorax", "swimming",
      "Stercorarius skua",          "Charadriiformes", "Stercorariidae",    "Stercorarius",  "aerial",
      "Stercorarius maccormicki",   "Charadriiformes", "Stercorariidae",    "Stercorarius",  "aerial",
      "Stercorarius chilensis",     "Charadriiformes", "Stercorariidae",    "Stercorarius",  "aerial")) %>%
    dplyr::distinct(SCINAME, .keep_all = TRUE) %>%
    dplyr::select(SCINAME, order, family, genus, foraging_mode)
  cat("\n===== Seabird species per guild =====\n"); print(table(seabird_species$foraging_mode))
  
  # Presence per cell by any overlap; geometry repaired only when rasterization fails
  seabird_vect <- botw[botw$SCINAME %in% seabird_species$SCINAME, ] %>%
    dplyr::mutate(foraging_mode = seabird_species$foraging_mode[match(SCINAME, seabird_species$SCINAME)]) %>%
    dplyr::select(SCINAME, foraging_mode) %>% terra::vect() %>% terra::project(tmpl) %>%
    terra::simplifyGeom(tolerance = 27500)
  presence_raster <- function(v) {
    v <- try(terra::crop(v, terra::ext(tmpl)), silent = TRUE)
    if (inherits(v, "try-error") || nrow(v) == 0) return(terra::setValues(tmpl, 0))
    r <- try(terra::ifel(terra::rasterize(v, tmpl, field = 1, cover = TRUE, background = 0) > 0, 1, 0), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    v_sf <- sf::st_make_valid(sf::st_as_sf(v)); v_sf <- v_sf[!sf::st_is_empty(v_sf), ]
    terra::ifel(terra::rasterize(terra::vect(sf::st_buffer(v_sf, 0)), tmpl, field = 1, cover = TRUE, background = 0) > 0, 1, 0)
  }
  guild_richness <- function(guild) {
    v <- seabird_vect[seabird_vect$foraging_mode == guild, ]
    acc <- terra::setValues(tmpl, 0)
    for (sp in unique(v$SCINAME)) {
      r <- try(presence_raster(v[v$SCINAME == sp, ]), silent = TRUE)
      if (!inherits(r, "try-error")) acc <- acc + r
    }
    acc
  }
  bird_rich_aerial       <- guild_richness("aerial")
  bird_rich_swimming     <- guild_richness("swimming")
  bird_rich_benthic_duck <- guild_richness("benthic_duck")
  bird_rich_all <- bird_rich_aerial + bird_rich_swimming + bird_rich_benthic_duck
  seabird_stack <- c(bird_rich_aerial, bird_rich_swimming, bird_rich_benthic_duck, bird_rich_all)
  names(seabird_stack) <- c("bird_rich_aerial", "bird_rich_swimming", "bird_rich_benthic_duck", "bird_rich_all")
  
  # ---- Marine mammals: SeaLifeBase taxonomy, AquaMaps ranges ----
  freshwater_mammals <- c("Inia geoffrensis", "Inia araguaiaensis", "Platanista gangetica", "Lipotes vexillifer",
                          "Sotalia fluviatilis", "Trichechus inunguis", "Lontra longicaudis", "Lontra provocax")
  slb_families <- rfishbase::fb_tbl("families", server = "sealifebase") %>% dplyr::select(FamCode, Family, Order, Class)
  slb_species  <- rfishbase::fb_tbl("species",  server = "sealifebase") %>%
    dplyr::select(SpecCode, Genus, Species, FamCode) %>%
    dplyr::mutate(Species = paste(Genus, Species)) %>%
    dplyr::left_join(slb_families, by = "FamCode")
  marine_mammals <- slb_species %>%
    dplyr::filter(Class == "Mammalia",
                  Order %in% c("Cetartiodactyla", "Sirenia") | Family %in% c("Phocidae", "Otariidae", "Odobenidae") |
                    Genus %in% c("Enhydra", "Lontra"),
                  !Species %in% freshwater_mammals) %>%
    attach_aquamaps_id(con, fish_only = FALSE)
  cat("Marine mammals:", dplyr::n_distinct(marine_mammals$Species), "species\n")
  # Probability threshold 0.3: at 0.5, subtropical basins lack species known
  # to occur there (e.g., Ziphiidae, Physeteridae)
  mammal_rich_all <- aquamaps_richness(marine_mammals, con, prob_thresh = 0.3, fish_only = FALSE); names(mammal_rich_all) <- "mammal_rich_all"
  DBI::dbDisconnect(con)
  
  endo_layers <- c(bird_rich_all, mammal_rich_all)
  marine_endo_rich <- terra::app(terra::ifel(is.na(endo_layers), 0, endo_layers), sum, na.rm = TRUE)
  marine_endo_rich <- terra::ifel(marine_endo_rich == 0, NA, marine_endo_rich); names(marine_endo_rich) <- "marine_endo_rich"
  marine_endo_stack <- c(seabird_stack, mammal_rich_all, marine_endo_rich)
  print(names(marine_endo_stack))
  if (save_rasters) terra::writeRaster(marine_endo_stack, marine_endo_path, overwrite = TRUE, datatype = "FLT4S")
  
  counts_marine_endo_bins <- dplyr::bind_rows(
    seabird_species %>% dplyr::count(foraging_mode, name = "n_spp") %>%
      dplyr::transmute(clade = "bird", taxon = "Aves", bin = foraging_mode, layer = paste0("bird_rich_", bin), n_spp),
    tibble::tibble(clade = "mammal", taxon = "Mammalia", bin = "all", layer = "mammal_rich_all",
                   n_spp = dplyr::n_distinct(marine_mammals$Species[!is.na(marine_mammals$SpeciesID)])))
  taxonomy_marine_endo <- dplyr::bind_rows(
    seabird_species %>% dplyr::transmute(clade = "bird", Order = order, Family = family, Species = SCINAME, bin = foraging_mode),
    marine_mammals %>% dplyr::distinct(Species, .keep_all = TRUE) %>%
      dplyr::transmute(clade = "mammal", Order, Family, Species, bin = "all")) %>%
    dplyr::mutate(mapped = clade == "bird" | Species %in% marine_mammals$Species[!is.na(marine_mammals$SpeciesID)])
  write_sheet("counts_marine_endo_bins", counts_marine_endo_bins)
  write_sheet("taxonomy_marine_endo", taxonomy_marine_endo)
  rm(con)
}

# ===============================================================
# Part 3. Assembly of analysis tables
# ===============================================================

# ---------------------------------------------------------------
# 3.1 Terrestrial stack and cell table -> terra_stack.tif, terra_df.csv,
#     sheet stats_taxon_extent
# ---------------------------------------------------------------
# Clade richness rasters, squamate test-taxon stack, toad stack, and covariates
# combined on the 48 km grid; cells > 10% ocean, lake, or Caspian removed;
# Antarctica cropped; aggregate and ratio layers derived; log columns
# added to the cell table only.
if (run$compile_terra) {
  require_file(herp_stack_path, "2.2 herp_rasters")
  require_file(toad_stack_path, "2.2b toad_rasters")
  for (input_file in c(npp_terra_path, elevation_stack_path, worldclim_path)) require_file(input_file, "1.1 abiotic_terra")
  clade_files <- file.path(richness_dir, paste0(names(clade_raster_names), ".tif"))
  for (input_file in clade_files) require_file(input_file, "0_range_rasters.sh (or 2.3 plant_rich)")
  
  # Clade richness on the analysis grid, renamed to analysis columns
  clade_rich <- terra::rast(lapply(clade_files, function(f) terra::extend(terra::rast(f), grid_terra_48km)))
  names(clade_rich) <- unname(clade_raster_names)
  
  # Squamate test taxa
  herp_stack <- terra::rast(herp_stack_path)
  stopifnot(all(names(herp_stack) %in% names(herp_layer_names)))
  names(herp_stack) <- unname(herp_layer_names[names(herp_stack)])
  if (!terra::compareGeom(herp_stack, clade_rich, stopOnError = FALSE)) {
    herp_stack <- terra::resample(herp_stack, clade_rich, method = "near")
  }
  
  # Toads and other frogs
  toad_stack <- terra::rast(toad_stack_path)
  stopifnot(setequal(names(toad_stack), toad_layer_names))
  if (!terra::compareGeom(toad_stack, clade_rich, stopOnError = FALSE)) {
    toad_stack <- terra::resample(toad_stack, clade_rich, method = "near")
  }
  
  # Covariates
  worldclim <- terra::rast(worldclim_path)
  names(worldclim)[names(worldclim) == "temp"] <- "tempC"
  one_kT <- to_one_kT(worldclim[["tempC"]]); names(one_kT) <- "one_kT"
  abiotic <- c(worldclim, one_kT, terra::rast(npp_terra_path), terra::rast(elevation_stack_path))
  if (!terra::compareGeom(abiotic, clade_rich, stopOnError = FALSE)) {
    abiotic <- terra::resample(abiotic, clade_rich, method = "bilinear")
  }
  
  # Land mask: cells > 10% covered by ocean, lakes, or the Caspian removed
  stack_raw  <- c(clade_rich, herp_stack, toad_stack, abiotic)
  prop_ocean <- terra::rasterize(terra::vect(ocean_polygons), stack_raw[[1]], cover = TRUE)
  prop_ocean <- terra::ifel(is.na(prop_ocean), 0, prop_ocean)
  stack_land <- terra::mask(stack_raw, terra::ifel(prop_ocean > 0.1, NA, 1))
  names(stack_land) <- names(stack_raw)
  
  # Aggregates and ratios (zero and non-finite ratios to NA)
  safe_ratio <- function(num, den) { r <- num / den; r[!is.finite(r) | r == 0] <- NA; r }
  amphibian_rich <- stack_land[["frog_rich"]] + stack_land[["salamander_rich"]] + stack_land[["caecilian_rich"]]
  endo_rich <- stack_land[["bird_rich"]] + stack_land[["mammal_rich"]]
  ecto_rich <- stack_land[["reptile_rich"]] + amphibian_rich
  derived <- c(amphibian_rich, endo_rich, ecto_rich,
               safe_ratio(endo_rich, ecto_rich),
               safe_ratio(stack_land[["mammal_rich"]], stack_land[["squamate_rich"]]),
               safe_ratio(stack_land[["mammal_rich"]], stack_land[["reptile_rich"]]))
  names(derived) <- c("amphibian_rich", "endo_rich", "ecto_rich", "endo_ecto_rich",
                      "mammal_squamate_rich", "mammal_reptile_rich")
  
  terra_stack <- terra::crop(c(stack_land, derived), extent_terra_crop)
  terra_stack <- terra_stack[[!duplicated(names(terra_stack))]]
  cat("\nterra_stack:", terra::nlyr(terra_stack), "layers\n"); print(names(terra_stack))
  if (save_rasters) terra::writeRaster(terra_stack, terra_stack_path, overwrite = TRUE)
  
  # Cell table: zeros and non-finite richness to NA, log columns added
  terra_df <- tibble::as_tibble(terra::as.data.frame(terra_stack, xy = TRUE, na.rm = FALSE)) %>%
    dplyr::mutate(dplyr::across(where(is.numeric) & dplyr::ends_with("_rich"), ~ ifelse(is.finite(.x) & .x > 0, .x, NA_real_)))
  rich_cols <- grep("_rich$", names(terra_df), value = TRUE)
  terra_df <- terra_df %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(rich_cols), ~ log(.x), .names = "log_{.col}"),
                  log_npp    = ifelse(is.finite(npp) & npp > 0, log(npp), NA_real_),
                  log_precip = ifelse(is.finite(precip) & precip > 0, log(precip), NA_real_))
  stopifnot(all(paste0("log_", taxa_terra$Taxon) %in% names(terra_df)))
  cat("terra_df:", nrow(terra_df), "cells x", ncol(terra_df), "columns\n")
  if (save_rasters) readr::write_csv(terra_df, terra_df_path)
  terra_df <- terra_df %>% dplyr::mutate(one_kT = to_one_kT(tempC))   # same columns as load_terra_df()
  
  # Latitudinal and thermal extent per taxon. Membership criterion for the
  # bifurcation set: maximum absolute latitude reaches 45 degrees; the 95th
  # percentile and the fraction of cells beyond 45 degrees show how far
  # each taxon exceeds it
  cell_latlon <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(terra_df, coords = c("x", "y"), crs = crs_behrmann), "EPSG:4326"))
  stats_taxon_extent <- terra_df %>%
    dplyr::mutate(lat = cell_latlon[, 2]) %>%
    dplyr::select(lat, tempC, dplyr::all_of(rich_cols)) %>%
    tidyr::pivot_longer(dplyr::all_of(rich_cols), names_to = "Taxon", values_to = "rich") %>%
    dplyr::filter(!is.na(rich), is.finite(tempC)) %>%
    dplyr::group_by(Taxon) %>%
    dplyr::summarize(max_abs_lat = max(abs(lat)), abs_lat_q95 = quantile(abs(lat), 0.95),
                     frac_beyond_45 = mean(abs(lat) > 45), min_abs_lat = min(abs(lat)),
                     min_mean_temp = min(tempC), temp_q05 = quantile(tempC, 0.05),
                     temp_q95 = quantile(tempC, 0.95), max_mean_temp = max(tempC),
                     n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(max_abs_lat))
  print(stats_taxon_extent, n = Inf)
  write_sheet("stats_taxon_extent", stats_taxon_extent)
}

# ---------------------------------------------------------------
# 3.2 Marine stack and cell table -> marine_stack.tif, marine_df.csv
# ---------------------------------------------------------------
# Environmental, fish, and endotherm layers combined on the 110 km grid.
# Cells < 90% ocean and cells > 10% estuary (unbuffered polygons) are
# removed in addition to the ocean_mask from 1.2. Ratio layers derived;
# log columns added to the cell table only.
if (run$compile_marine) {
  require_file(marine_env_path, "1.2 marine_env")
  require_file(marine_fish_path, "2.4 fish_rich")
  require_file(marine_endo_path, "2.5 marine_endo_rich")
  marine_env_stack <- terra::rast(marine_env_path)
  marine_fish_rich <- terra::rast(marine_fish_path)
  marine_endo_rich <- terra::rast(marine_endo_path)
  stopifnot(terra::compareGeom(marine_fish_rich, marine_env_stack, stopOnError = FALSE),
            terra::compareGeom(marine_endo_rich, marine_env_stack, stopOnError = FALSE))
  marine_stack <- c(marine_env_stack, marine_fish_rich, marine_endo_rich)
  
  # Ocean fraction >= 90%
  prop_ocean <- terra::rasterize(terra::project(terra::vect(ocean_polygons), crs_behrmann), marine_env_stack[[1]], cover = TRUE)
  prop_ocean <- terra::ifel(is.na(prop_ocean), 0, prop_ocean)
  marine_stack <- terra::mask(marine_stack, terra::ifel(prop_ocean >= 0.9, 1, NA))
  
  # Estuary fraction <= 10% (unbuffered polygons)
  estuary_vect <- sf::st_read(estuary_shp, quiet = TRUE)[1] %>% sf::st_make_valid() %>% sf::st_union() %>%
    sf::st_transform(crs_behrmann) %>% terra::vect()
  estuary_frac <- terra::rasterize(estuary_vect, marine_env_stack[[1]], cover = TRUE)
  marine_stack <- terra::mask(marine_stack, terra::ifel(is.na(estuary_frac) | estuary_frac <= 0.10, 1, NA))
  
  ratio_layer <- function(num, den) { r <- num / den; terra::ifel(is.finite(r) & r > 0, r, NA) }
  marine_stack$marine_endo_ecto_rich    <- ratio_layer(marine_stack$marine_endo_rich, marine_stack$marine_ecto_rich)
  marine_stack$marine_mammal_shark_rich <- ratio_layer(marine_stack$mammal_rich_all, marine_stack$shark_rich_all)
  # Epipelagic teleosts: coastal and oceanic pelagic bins (deep and benthic bins excluded)
  zero_if_na <- function(r) terra::ifel(is.na(r), 0, r)
  marine_stack$epipelagic_teleost_rich <- zero_if_na(marine_stack$teleost_rich_pelagic_neritic) + zero_if_na(marine_stack$teleost_rich_pelagic_oceanic)
  marine_stack$epipelagic_teleost_rich <- terra::ifel(marine_stack$epipelagic_teleost_rich > 0, marine_stack$epipelagic_teleost_rich, NA)
  marine_stack$marine_mammal_teleost_rich <- ratio_layer(marine_stack$mammal_rich_all, marine_stack$epipelagic_teleost_rich)
  
  marine_df <- tibble::as_tibble(terra::as.data.frame(marine_stack, xy = TRUE, na.rm = FALSE)) %>%
    dplyr::mutate(dplyr::across(dplyr::matches("rich|npp") & !dplyr::matches("^log_"),
                                ~ { out <- log(.x); out[!is.finite(out)] <- NA_real_; out }, .names = "log_{.col}"))
  stopifnot(all(paste0("log_", taxa_marine$Taxon) %in% names(marine_df)))
  cat("marine_df:", nrow(marine_df), "cells x", ncol(marine_df), "columns\n")
  if (save_rasters) {
    terra::writeRaster(marine_stack, marine_stack_path, overwrite = TRUE, datatype = "FLT4S")
    readr::write_csv(marine_df, marine_df_path)
    marine_df <- load_marine_df()   # reload as the analyzed-cell table
  }
}

# ---------------------------------------------------------------
# 3.3 Species counts for figure labels -> sheet counts_species
# ---------------------------------------------------------------
# Distinct species per terrestrial clade from the projected range
# polygons; squamate test taxa, fish bins, and marine endotherms from
# the count sheets written in Part 2.
if (run$species_counts) {
  for (sheet in c("counts_herp_traits", "counts_fish_bins", "counts_marine_endo_bins", "taxonomy_marine_endo")) {
    if (!sheet %in% readxl::excel_sheets(xlsx_path)) stop("Missing sheet ", sheet, "; run modules 2.2, 2.4, 2.5")
  }
  polygon_files <- tibble::tribble(
    ~clade,        ~files,                                ~name_col,
    "caudata",     list("caudata.gpkg"),                  "sci_name",
    "anura",       list(c("anura1.gpkg", "anura2.gpkg")), "sci_name",
    "gymnophiona", list("gymnophiona.gpkg"),              "sci_name",
    "squamates",   list("squamates.gpkg"),                "Binomial",
    "turtles",     list("turtles.gpkg"),                  "Binomial",
    "crocodiles",  list("crocodile.gpkg"),                "Binomial",
    "reptiles",    list("reptiles.gpkg"),                 "Binomial",
    "birds",       list("birds.gpkg"),                    "SCINAME",
    "mammals",     list("mammals.gpkg"),                  "sci_name")
  for (gpkg_file in unlist(polygon_files$files)) require_file(file.path(range_dir, gpkg_file), "0_range_rasters.sh")
  
  # distinct_species: species names across the range polygons of one clade
  distinct_species <- function(files, name_col) {
    purrr::map(unlist(files), function(f) {
      layer <- sf::st_layers(file.path(range_dir, f))$name[1]
      sf::st_read(file.path(range_dir, f), query = sprintf('SELECT DISTINCT "%s" AS nm FROM "%s"', name_col, layer), quiet = TRUE)$nm
    }) %>% unlist() %>% unique()
  }
  clade_species <- purrr::set_names(purrr::map2(polygon_files$files, polygon_files$name_col, distinct_species), polygon_files$clade)
  clade_n <- lengths(clade_species)
  n_amphibians <- clade_n[["caudata"]] + clade_n[["anura"]] + clade_n[["gymnophiona"]]
  # Reptiles: every species in the reptile range polygons, the set summed
  # in the reptile richness raster (squamates, turtles, crocodilians, and
  # any species outside those three groups)
  n_reptiles   <- clade_n[["reptiles"]]
  n_terra_ecto <- n_amphibians + n_reptiles
  n_terra_endo <- clade_n[["birds"]] + clade_n[["mammals"]]
  n_vascular_plants <- 298087L   # Cai et al. 2023
  # Toads: Bufonidae species with range polygons; other frogs: remaining anurans
  anura_families <- anura_family_table()
  n_toads <- dplyr::n_distinct(anura_families$sci_name[anura_families$family == "BUFONIDAE"])
  
  # Squamate test taxa; count-sheet labels recoded to the figure labels
  herp_counts <- read_sheet("counts_herp_traits") %>%
    dplyr::transmute(label = dplyr::recode(label, "Exposed lizards" = "Surface-active lizards",
                                           "Exposed snakes" = "Surface-active snakes"),
                     n_species = as.integer(n_spp))
  fish_bins   <- read_sheet("counts_fish_bins")
  endo_bins   <- read_sheet("counts_marine_endo_bins")
  fish_bin_n  <- function(layer) { v <- fish_bins$n_spp[!is.na(fish_bins$layer) & fish_bins$layer == layer]; stopifnot(length(v) == 1); as.integer(v) }
  fish_clade_n <- function(clade) as.integer(sum(fish_bins$n_spp[fish_bins$clade == clade & !grepl("(^|_)(no)?shreef$", fish_bins$bin)]))
  n_marine_ecto <- fish_clade_n("teleost") + fish_clade_n("shark") + fish_clade_n("ray")
  n_marine_endo <- as.integer(sum(endo_bins$n_spp[endo_bins$layer %in% c("bird_rich_aerial", "bird_rich_swimming", "bird_rich_benthic_duck", "mammal_rich_all")]))
  # Marine reptiles: species list excluded from the terrestrial layers
  n_marine_reptiles <- dplyr::n_distinct(readr::read_csv(file.path(marine_spp_dir, "marine_reptiles.csv"), show_col_types = FALSE)[[1]])
  
  # Land: amphibians, reptiles, birds, mammals. Ocean: teleosts, sharks,
  # rays, marine birds, marine mammals, marine reptiles. Species mapped in
  # both realms (birds, mammals) are counted once in the vertebrate total
  marine_endo_species <- read_sheet("taxonomy_marine_endo") %>% dplyr::filter(mapped) %>% dplyr::pull(Species)
  n_both_realms <- length(intersect(marine_endo_species, c(clade_species[["birds"]], clade_species[["mammals"]])))
  cat("Endotherm species mapped in both realms:", n_both_realms, "\n")
  
  clade_counts <- tibble::tribble(
    ~label,                        ~n_species,
    "Salamanders",                 clade_n[["caudata"]],
    "Frogs",                       clade_n[["anura"]],
    "Toads",                       n_toads,
    "Other frogs",                 clade_n[["anura"]] - n_toads,
    "Caecilians",                  clade_n[["gymnophiona"]],
    "Squamates",                   clade_n[["squamates"]],
    "Turtles",                     clade_n[["turtles"]],
    "Crocodilians",                clade_n[["crocodiles"]],
    "Reptiles",                    n_reptiles,
    "Amphibians",                  n_amphibians,
    "Mammals",                     clade_n[["mammals"]],
    "Birds",                       clade_n[["birds"]],
    "Terrestrial ectotherms",      n_terra_ecto,
    "Terrestrial endotherms",      n_terra_endo,
    "Terrestrial vertebrates",     n_terra_ecto + n_terra_endo,
    "Vascular plants",             n_vascular_plants,
    "Coastal pelagic teleosts",    fish_bin_n("teleost_rich_pelagic_neritic"),
    "Coastal benthic teleosts",    fish_bin_n("teleost_rich_benthic_noshreef"),
    "Oceanic epipelagic teleosts", fish_bin_n("teleost_rich_pelagic_oceanic"),
    "Deep-sea teleosts",           fish_bin_n("teleost_rich_deep"),
    "Coastal pelagic sharks",      fish_bin_n("shark_rich_pelagic_neritic_noshreef"),
    "Coastal benthic sharks",      fish_bin_n("shark_rich_benthic_noshreef"),
    "Coastal benthic rays",        fish_bin_n("ray_rich_benthic_noshreef"),
    "Coastal teleosts",            fish_clade_n("teleost"),
    "Teleosts",                    fish_clade_n("teleost"),
    "Coastal sharks",              fish_bin_n("shark_rich_noshreef"),
    "Coastal rays",                fish_bin_n("ray_rich_noshreef"),
    "Sharks",                      fish_clade_n("shark"),
    "Rays",                        fish_clade_n("ray"),
    "Marine ectotherms",           n_marine_ecto,
    "Seabirds",                    as.integer(sum(endo_bins$n_spp[endo_bins$clade == "bird"])),
    "Marine mammals",              as.integer(endo_bins$n_spp[endo_bins$layer == "mammal_rich_all"]),
    "Marine endotherms",           n_marine_endo,
    "Marine reptiles",             n_marine_reptiles,
    "Marine vertebrates",          n_marine_ecto + n_marine_endo + n_marine_reptiles,
    "All vertebrates",             n_terra_ecto + n_terra_endo + n_marine_ecto + n_marine_endo + n_marine_reptiles - n_both_realms,
    # Species analyzed: species with gridded ranges in the analyses (the
    # species total reported in the text); marine reptiles are counted in
    # the two rows above but are not analyzed
    "Species analyzed",            n_terra_ecto + n_terra_endo + n_marine_ecto + n_marine_endo - n_both_realms) %>%
    dplyr::mutate(n_species = as.integer(n_species))
  
  counts_species <- dplyr::bind_rows(herp_counts, clade_counts) %>% dplyr::distinct(label, .keep_all = TRUE)
  figure_labels <- unique(c(contrast_pairs$label_coupled, contrast_pairs$label_decoupled))
  missing_labels <- setdiff(figure_labels, counts_species$label)
  if (length(missing_labels)) stop("No species count for: ", paste(missing_labels, collapse = ", "))
  print(dplyr::filter(counts_species, label %in% c(figure_labels, "Terrestrial vertebrates", "Marine vertebrates", "All vertebrates", "Species analyzed")), n = Inf)
  write_sheet("counts_species", counts_species)
}

# ===============================================================
# Part 4. Thermal sensitivity models
# ===============================================================
# log(richness) ~ 1/kT + covariates. Terrestrial covariates: log
# precipitation, log NPP, elevation SD. Marine covariate: log NPP;
# coastal and oceanic zones fitted separately. E = -Beta_one_kT.

# ---------------------------------------------------------------
# 4.1 OLS, terrestrial -> sheet lm_terra_onekT
# ---------------------------------------------------------------
if (run$ols_terra) {
  if (!exists("terra_df")) terra_df <- load_terra_df()
  
  # lm_terra_onekT: one row per terrestrial response
  lm_terra_onekT <- purrr::pmap_dfr(taxa_terra, function(Taxon, Thermy, Realm, coupling)
    fit_ols(Taxon, terra_df, predictors_terra, Realm, Thermy))
  
  cat("\n===== OLS terrestrial =====\n")
  lm_terra_onekT %>%
    dplyr::transmute(Taxon, Thermy, E = -Beta_one_kT, E_lo = -one_kT_CI_high,
                     E_hi = -one_kT_CI_low, R2, n) %>%
    dplyr::mutate(dplyr::across(c(E, E_lo, E_hi, R2), ~ round(.x, 3))) %>%
    print(n = Inf)
  
  write_sheet("lm_terra_onekT", lm_terra_onekT)
}

# ---------------------------------------------------------------
# 4.2 OLS, marine -> sheets lm_coastal_onekT, lm_oceanic_onekT
# ---------------------------------------------------------------
if (run$ols_marine) {
  if (!exists("marine_df")) marine_df <- load_marine_df()
  
  # fit_ols_zone: one response in one zone (coastal or oceanic)
  fit_ols_zone <- function(taxon, thermy, zone) {
    fit_ols(taxon, dplyr::filter(marine_df, zone_coastal_01 == zone),
            predictors_marine, realm = stringr::str_to_title(zone), thermy = thermy)
  }
  
  # taxa_marine_zone: one row per response per zone it is fitted in
  taxa_marine_zone <- taxa_marine %>%
    tidyr::separate_rows(zones, sep = ";") %>%
    dplyr::rename(zone = zones)
  
  lm_coastal_onekT <- taxa_marine_zone %>%
    dplyr::filter(zone == "coastal") %>%
    purrr::pmap_dfr(function(Taxon, Thermy, zone) fit_ols_zone(Taxon, Thermy, zone))
  lm_oceanic_onekT <- taxa_marine_zone %>%
    dplyr::filter(zone == "oceanic") %>%
    purrr::pmap_dfr(function(Taxon, Thermy, zone) fit_ols_zone(Taxon, Thermy, zone))
  
  cat("\n===== OLS marine =====\n")
  dplyr::bind_rows(Coastal = lm_coastal_onekT, Oceanic = lm_oceanic_onekT, .id = "Realm") %>%
    dplyr::transmute(Realm, Taxon, Thermy, E = -Beta_one_kT, E_lo = -one_kT_CI_high,
                     E_hi = -one_kT_CI_low, R2, n) %>%
    dplyr::mutate(dplyr::across(c(E, E_lo, E_hi, R2), ~ round(.x, 3))) %>%
    print(n = Inf)
  
  write_sheet("lm_coastal_onekT", lm_coastal_onekT)
  write_sheet("lm_oceanic_onekT", lm_oceanic_onekT)
}

# ---------------------------------------------------------------
# 4.3 GLS with exponential spatial correlation
#     -> sheets gls_terra_onekT, gls_coastal_onekT, gls_oceanic_onekT
# ---------------------------------------------------------------
# Generalized least squares (GLS) with corExp correlation at each fixed
# range in gls_range_km, fitted to gls_n_seeds random subsamples of
# gls_n_cells cells; coefficients are medians across subsamples. One
# row per taxon per range. Taxa: bifurcation set, endotherm reference
# set, and contrast members.
if (run$gls) {
  library(nlme)
  if (!exists("terra_df"))  terra_df  <- load_terra_df()
  if (!exists("marine_df")) marine_df <- load_marine_df()
  
  # gls_taxa: Taxon-Realm pairs fitted
  gls_taxa <- dplyr::bind_rows(
    dplyr::select(bifurcation_members, Taxon, Realm),
    endotherm_members,
    dplyr::transmute(contrast_pairs, Taxon = taxon_coupled, Realm),
    dplyr::transmute(contrast_pairs, Taxon = taxon_decoupled,  Realm)) %>%
    dplyr::distinct() %>%
    dplyr::left_join(dplyr::bind_rows(dplyr::select(taxa_terra, Taxon, Thermy),
                                      dplyr::select(taxa_marine, Taxon, Thermy)) %>%
                       dplyr::distinct(), by = "Taxon")
  
  # gls_one: full and temperature-only GLS on one random subsample;
  # R2 is 1 - residual variance / response variance; n is the total
  # complete-case cell count, n_subsample the cells fitted
  gls_one <- function(taxon, df, predictors, range_m, seed) {
    response <- paste0("log_", taxon)
    dat <- df %>%
      dplyr::select(x, y, dplyr::all_of(c(predictors, response))) %>%
      tidyr::drop_na()
    set.seed(seed)
    dat_sub <- dat[sample(nrow(dat), min(gls_n_cells, nrow(dat))), ]
    cor_struct <- nlme::corExp(value = range_m, form = ~ x + y, fixed = TRUE)
    fit      <- nlme::gls(reformulate(predictors, response), data = dat_sub, correlation = cor_struct)
    fit_temp <- nlme::gls(reformulate("one_kT", response),   data = dat_sub, correlation = cor_struct)
    cf <- coef(fit); ci <- nlme::intervals(fit, which = "coef")$coef
    ci_t <- nlme::intervals(fit_temp, which = "coef")$coef["one_kT", ]
    obs <- dat_sub[[response]]
    
    out <- tibble::tibble(
      Intercept = cf[["(Intercept)"]],
      Intercept_CI_low = ci["(Intercept)", "lower"], Intercept_CI_high = ci["(Intercept)", "upper"],
      Beta_one_kT = cf[["one_kT"]],
      one_kT_CI_low = ci["one_kT", "lower"], one_kT_CI_high = ci["one_kT", "upper"],
      one_kT_only = coef(fit_temp)[["one_kT"]],
      one_kT_only_CI_low = ci_t[["lower"]], one_kT_only_CI_high = ci_t[["upper"]])
    for (v in setdiff(predictors, "one_kT")) {
      nm <- sub("_cbpm$", "", v)
      out[[paste0("Beta_", nm)]]    <- cf[[v]]
      out[[paste0(nm, "_CI_low")]]  <- ci[v, "lower"]
      out[[paste0(nm, "_CI_high")]] <- ci[v, "upper"]
    }
    r2 <- 1 - var(resid(fit)) / var(obs)
    out %>% dplyr::mutate(
      R2 = r2,
      Adj_R2 = 1 - (1 - r2) * (nrow(dat_sub) - 1) / (nrow(dat_sub) - length(predictors) - 1),
      Temp_Only_R2 = 1 - var(resid(fit_temp)) / var(obs),
      AIC = AIC(fit), resid_se = fit$sigma,
      n_subsample = nrow(dat_sub), n = nrow(dat))
  }
  
  # gls_taxon_range: medians across subsamples for one taxon at one range;
  # E_seed_sd is the SD of the temperature slope across subsamples
  gls_taxon_range <- function(taxon, realm, thermy, df, predictors, range_km) {
    cat(taxon, realm, range_km, "km ")
    reps <- purrr::map_dfr(seq_len(gls_n_seeds), ~ gls_one(taxon, df, predictors, range_km * 1000, .x))
    cat("\n")
    tibble::tibble(Taxon = taxon, coupling = coupling_class(taxon, realm),
                   Thermy = thermy, range_km = range_km) %>%
      dplyr::bind_cols(dplyr::summarize(reps, dplyr::across(dplyr::everything(), median))) %>%
      dplyr::mutate(E_seed_sd = sd(-reps$Beta_one_kT), n_seeds = gls_n_seeds,
                    Equation = paste0("log(rich) ~ ", paste(predictors, collapse = " + "),
                                      " + corExp(", range_km, " km)"))
  }
  
  # gls_sheet: fits all taxon-range combinations for one realm that are
  # absent from the sheet or named in refit_taxa (all of them when
  # refit_all is TRUE)
  gls_sheet <- function(realm, df, predictors, sheet) {
    plan <- gls_taxa %>% dplyr::filter(Realm == realm) %>%
      tidyr::expand_grid(range_km = gls_range_km)
    if (!refit_all) {
      existing <- tryCatch(read_sheet(sheet), error = function(e) NULL)
      if (!is.null(existing) && all(c("Taxon", "range_km", "n_subsample") %in% names(existing))) {
        plan <- dplyr::anti_join(plan, dplyr::filter(existing, !Taxon %in% refit_taxa), by = c("Taxon", "range_km"))
      }
    }
    cat(sheet, ":", nrow(plan), "fits\n")
    if (nrow(plan) == 0) return(invisible(NULL))
    new_rows <- purrr::pmap_dfr(plan, function(Taxon, Realm, Thermy, range_km)
      gls_taxon_range(Taxon, Realm, Thermy, df, predictors, range_km))
    existing <- tryCatch(read_sheet(sheet), error = function(e) NULL)
    out <- if (is.null(existing) || !"range_km" %in% names(existing)) new_rows else
      dplyr::bind_rows(dplyr::anti_join(existing, new_rows, by = c("Taxon", "range_km")), new_rows)
    write_sheet(sheet, dplyr::arrange(out, range_km, Taxon))
  }
  
  gls_sheet("Terrestrial", terra_df, predictors_terra, "gls_terra_onekT")
  gls_sheet("Coastal", dplyr::filter(marine_df, zone_coastal_01 == "coastal"),
            predictors_marine, "gls_coastal_onekT")
  gls_sheet("Oceanic", dplyr::filter(marine_df, zone_coastal_01 == "oceanic"),
            predictors_marine, "gls_oceanic_onekT")
  
  # Residual variograms (diagnostic for the range ladder): near-field
  # exponential range and far-field climb ratio of OLS residuals
  gls_run_variograms <- FALSE
  if (gls_run_variograms) {
    library(gstat); library(sp)
    variogram_taxon <- function(taxon, df, predictors, n_cells = 4000, cutoff_m = 2e6, seed = 1) {
      response <- paste0("log_", taxon)
      dat <- df %>% dplyr::select(x, y, dplyr::all_of(c(predictors, response))) %>% tidyr::drop_na()
      set.seed(seed)
      dat_sub <- dat[sample(nrow(dat), min(n_cells, nrow(dat))), ]
      dat_sub$res <- resid(lm(reformulate(predictors, response), data = dat_sub))
      sp::coordinates(dat_sub) <- ~ x + y
      vg_near  <- gstat::variogram(res ~ 1, data = dat_sub, cutoff = 7.5e5, width = 48000)
      fit_near <- tryCatch(gstat::fit.variogram(vg_near, gstat::vgm("Exp")), error = function(e) NULL)
      vg_far   <- gstat::variogram(res ~ 1, data = dat_sub, cutoff = cutoff_m, width = 48000)
      tibble::tibble(
        Taxon = taxon,
        near_range_km = if (!is.null(fit_near)) fit_near$range[fit_near$model == "Exp"] / 1000 else NA_real_,
        climb_ratio = max(vg_far$gamma[vg_far$dist > 0.75 * cutoff_m]) /
          max(vg_far$gamma[vg_far$dist < 0.25 * cutoff_m]))
    }
    residual_variograms <- dplyr::bind_rows(
      purrr::map_dfr(dplyr::filter(bifurcation_members, Realm == "Terrestrial")$Taxon,
                     ~ variogram_taxon(.x, terra_df, predictors_terra)),
      purrr::map_dfr(dplyr::filter(bifurcation_members, Realm == "Coastal")$Taxon,
                     ~ variogram_taxon(.x, dplyr::filter(marine_df, zone_coastal_01 == "coastal"), predictors_marine)),
      purrr::map_dfr(dplyr::filter(bifurcation_members, Realm == "Oceanic")$Taxon,
                     ~ variogram_taxon(.x, dplyr::filter(marine_df, zone_coastal_01 == "oceanic"), predictors_marine)))
    print(residual_variograms, n = Inf)
  }
}

# ---------------------------------------------------------------
# 4.4 BYM2 spatial models -> sheets bym_terra_onekT, bym_coastal_onekT,
#     bym_oceanic_onekT
# ---------------------------------------------------------------
# Besag-York-Mollie 2 (BYM2) Gaussian models with a spatial random field
# on the cell neighbor graph (cells within 1.5 grid steps), fitted with
# INLA. Fixed effects as in the OLS models. Rows are written per taxon
# as fits complete. Taxa: bifurcation set and endotherm reference set.
if (run$bym_terra || run$bym_marine) {
  library(spdep)
  library(INLA)
  
  # bym_fit: one BYM2 fit; cells with missing data or no neighbors dropped
  bym_fit <- function(taxon, df, predictors) {
    response <- paste0("log_", taxon)
    grid_step <- min(diff(sort(unique(df$x))))
    cells <- df %>%
      dplyr::select(x, y, dplyr::all_of(c(predictors, response))) %>%
      dplyr::filter(dplyr::if_all(dplyr::everything(), ~ !is.na(.x)))
    nb <- spdep::dnearneigh(as.matrix(cells[, c("x", "y")]), 0, grid_step * 1.5)
    cells <- cells[spdep::card(nb) > 0, ]
    cells$id <- seq_len(nrow(cells))
    nb <- spdep::dnearneigh(as.matrix(cells[, c("x", "y")]), 0, grid_step * 1.5, row.names = cells$id)
    graph_file <- tempfile()
    spdep::nb2INLA(graph_file, nb)
    formula <- as.formula(paste0(
      response, " ~ f(id, model = 'bym2', graph = graph_file, scale.model = TRUE, ",
      "hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01)), ",
      "phi = list(prior = 'pc', param = c(0.5, 2/3)))) + ",
      paste(predictors, collapse = " + ")))
    fit <- INLA::inla(formula, family = "gaussian", data = cells,
                      control.predictor = list(compute = TRUE, link = 1),
                      control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
                      verbose = FALSE)
    list(fit = fit, cells = cells, response = response, predictors = predictors)
  }
  
  # bym_extract: fixed-effect means and 95% credible intervals, R2
  # decomposition (full, fixed effects, temperature only, spatial field),
  # DIC, WAIC, n; one row in the shared schema
  bym_extract <- function(result) {
    fit <- result$fit; cells <- result$cells; predictors <- result$predictors
    fixed <- fit$summary.fixed
    get_param <- function(nm) c(mean = fixed[nm, "mean"], low = fixed[nm, "0.025quant"],
                                high = fixed[nm, "0.975quant"])
    design <- cbind(Intercept = 1, as.matrix(cells[, predictors]))
    fixed_pred   <- as.numeric(design %*% fixed$mean)
    spatial_mean <- fit$summary.random$id$mean[match(cells$id, fit$summary.random$id$ID)]
    obs <- cells[[result$response]]
    var_total <- var(obs)
    temp_pred <- fixed["(Intercept)", "mean"] + fixed["one_kT", "mean"] * cells$one_kT
    
    out <- tibble::tibble(
      Intercept = get_param("(Intercept)")[["mean"]],
      Intercept_CI_low = get_param("(Intercept)")[["low"]],
      Intercept_CI_high = get_param("(Intercept)")[["high"]])
    for (v in predictors) {
      nm <- sub("_cbpm$", "", v); p <- get_param(v)
      out[[paste0("Beta_", nm)]]    <- p[["mean"]]
      out[[paste0(nm, "_CI_low")]]  <- p[["low"]]
      out[[paste0(nm, "_CI_high")]] <- p[["high"]]
    }
    out %>% dplyr::mutate(
      Equation = paste("log(rich) ~", paste(predictors, collapse = " + "), "+ bym2"),
      Full_Model_R2       = 1 - var(obs - fixed_pred - spatial_mean) / var_total,
      Fixed_Effects_R2    = 1 - var(obs - fixed_pred) / var_total,
      Temperature_Only_R2 = 1 - var(obs - temp_pred) / var_total,
      Spatial_Effects_R2  = var(spatial_mean) / var_total,
      DIC  = fit$dic$dic,
      WAIC = if (!is.null(fit$waic)) fit$waic$waic else NA_real_,
      n    = nrow(cells))
  }
  
  # bym_sheet: fits each taxon absent from the sheet or named in refit_taxa
  # (all when refit_all), writing its row on completion
  bym_sheet <- function(taxa, realm, df, predictors, sheet) {
    fitted_taxa <- tryCatch(read_sheet(sheet)$Taxon, error = function(e) character(0))
    to_fit <- if (refit_all) taxa else setdiff(taxa, setdiff(fitted_taxa, refit_taxa))
    cat("\n===", sheet, ":", length(to_fit), "fits ===\n")
    thermy <- dplyr::bind_rows(dplyr::select(taxa_terra, Taxon, Thermy),
                               dplyr::select(taxa_marine, Taxon, Thermy)) %>% dplyr::distinct()
    for (tx in to_fit) {
      t0 <- Sys.time(); cat(tx, "... ")
      tryCatch({
        stats <- bym_extract(bym_fit(tx, df, predictors))
        row <- tibble::tibble(Taxon = tx, coupling = coupling_class(tx, realm),
                              Thermy = thermy$Thermy[match(tx, thermy$Taxon)]) %>%
          dplyr::bind_cols(stats)
        replace_rows(sheet, row)
        cat(sprintf("E = %.3f, spatial R2 = %.2f, n = %d (%.1f min)\n",
                    -stats$Beta_one_kT, stats$Spatial_Effects_R2, stats$n,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      }, error = function(e) cat("FAILED:", conditionMessage(e), "\n"))
    }
  }
  
  if (run$bym_terra) {
    if (!exists("terra_df")) terra_df <- load_terra_df()
    bym_taxa_terra <- c(dplyr::filter(bifurcation_members, Realm == "Terrestrial")$Taxon,
                        dplyr::filter(endotherm_members, Realm == "Terrestrial")$Taxon)
    bym_sheet(bym_taxa_terra, "Terrestrial", terra_df, predictors_terra, "bym_terra_onekT")
  }
  if (run$bym_marine) {
    if (!exists("marine_df")) marine_df <- load_marine_df()
    marine_endotherms <- dplyr::filter(endotherm_members, Realm == "Coastal")$Taxon
    bym_taxa_coastal <- c(dplyr::filter(bifurcation_members, Realm == "Coastal")$Taxon, marine_endotherms)
    bym_taxa_oceanic <- c(dplyr::filter(bifurcation_members, Realm == "Oceanic")$Taxon, marine_endotherms)
    bym_sheet(bym_taxa_coastal, "Coastal", dplyr::filter(marine_df, zone_coastal_01 == "coastal"),
              predictors_marine, "bym_coastal_onekT")
    bym_sheet(bym_taxa_oceanic, "Oceanic", dplyr::filter(marine_df, zone_coastal_01 == "oceanic"),
              predictors_marine, "bym_oceanic_onekT")
  }
}

# ===============================================================
# Part 5. Robustness and auxiliary analyses
# ===============================================================

# ---------------------------------------------------------------
# 5.1 Predictor checks -> sheet stats_predictor_checks
# ---------------------------------------------------------------
# Variance inflation factors of the full terrestrial model, temperature
# metrics compared by AIC, residualized seasonality, elevation range in
# place of elevation SD, and full-model versus temperature-only E for
# all fitted taxa.
if (run$predictor_checks) {
  library(car)
  if (!exists("terra_df")) terra_df <- load_terra_df()
  
  # check_df: terrestrial ectotherm cells complete for every metric tested
  check_df <- terra_df %>%
    dplyr::select(log_ecto_rich, one_kT, tempC, temp_max, temp_min, temp_seasonality,
                  log_precip, log_npp, elevation_sd, elevation_range) %>%
    tidyr::drop_na()
  
  model_full <- lm(log_ecto_rich ~ one_kT + log_precip + log_npp + elevation_sd, data = check_df)
  vif_full   <- car::vif(model_full)
  
  # Temperature metrics in the full covariate set, compared by AIC
  metric_models <- list(
    mean        = lm(log_ecto_rich ~ tempC + log_precip + log_npp + elevation_sd, data = check_df),
    max         = lm(log_ecto_rich ~ temp_max + log_precip + log_npp + elevation_sd, data = check_df),
    min         = lm(log_ecto_rich ~ temp_min + log_precip + log_npp + elevation_sd, data = check_df),
    seasonality = lm(log_ecto_rich ~ temp_seasonality + log_precip + log_npp + elevation_sd, data = check_df))
  aic_metrics <- tibble::tibble(metric = names(metric_models),
                                AIC = purrr::map_dbl(metric_models, AIC)) %>%
    dplyr::mutate(delta_AIC = AIC - min(AIC))
  
  # Seasonality orthogonalized against mean temperature, then added
  check_df$seasonality_resid <- residuals(lm(temp_seasonality ~ tempC, data = check_df))
  model_seasonality <- lm(log_ecto_rich ~ tempC + log_precip + log_npp + elevation_sd + seasonality_resid,
                          data = check_df)
  r2_gain_seasonality <- summary(model_seasonality)$adj.r.squared -
    summary(metric_models$mean)$adj.r.squared
  
  # Elevation range in place of elevation SD
  model_elev_range <- lm(log_ecto_rich ~ one_kT + log_precip + log_npp + elevation_range, data = check_df)
  
  # Best temperature metric per taxon (fitted terrestrial taxa)
  temp_metric_by_taxon <- purrr::map_dfr(taxa_terra$Taxon, function(taxon) {
    df_taxon <- terra_df %>%
      dplyr::select(y = dplyr::all_of(paste0("log_", taxon)), tempC, temp_max, temp_min,
                    temp_seasonality, log_precip, log_npp, elevation_sd) %>%
      tidyr::drop_na()
    aics <- c(mean = AIC(lm(y ~ tempC + log_precip + log_npp + elevation_sd, data = df_taxon)),
              max  = AIC(lm(y ~ temp_max + log_precip + log_npp + elevation_sd, data = df_taxon)),
              min  = AIC(lm(y ~ temp_min + log_precip + log_npp + elevation_sd, data = df_taxon)),
              seasonality = AIC(lm(y ~ temp_seasonality + log_precip + log_npp + elevation_sd, data = df_taxon)))
    tibble::tibble(Taxon = taxon, best_metric = names(which.min(aics)),
                   delta_AIC_mean_vs_best = aics[["mean"]] - min(aics))
  })
  
  # Full-model versus temperature-only E, all fitted taxa and realms
  covariate_shift <- purrr::map_dfr(
    c(Terrestrial = "lm_terra_onekT", Coastal = "lm_coastal_onekT", Oceanic = "lm_oceanic_onekT"),
    ~ read_sheet(.x) %>%
      dplyr::transmute(Taxon, E_full = -Beta_one_kT, E_temp_only = -one_kT_only,
                       shift = E_temp_only - E_full),
    .id = "Realm")
  
  # predictor_checks: all blocks in one long table
  predictor_checks <- dplyr::bind_rows(
    tibble::tibble(block = "vif", item = names(vif_full), value = unname(vif_full)),
    aic_metrics %>% dplyr::transmute(block = "temperature_metric_AIC", item = metric, value = delta_AIC),
    tibble::tibble(block = "seasonality", item = "adj_R2_gain", value = r2_gain_seasonality),
    tibble::tibble(block = "elevation", item = c("E_elevation_sd", "E_elevation_range"),
                   value = c(-coef(model_full)[["one_kT"]], -coef(model_elev_range)[["one_kT"]])),
    temp_metric_by_taxon %>% dplyr::transmute(block = "best_metric_by_taxon", item = Taxon,
                                              value = delta_AIC_mean_vs_best, label = best_metric),
    covariate_shift %>% dplyr::transmute(block = "covariate_shift", item = paste(Realm, Taxon),
                                         value = shift, label = report_num(E_full)))
  
  cat("\n===== Predictor checks =====\n")
  cat("Max VIF:", report_num(max(vif_full)), "\n")
  print(aic_metrics)
  cat("Adjusted R2 gain, residualized seasonality:", report_num(r2_gain_seasonality), "\n")
  cat("E with elevation SD / range:", report_num(-coef(model_full)[["one_kT"]]),
      "/", report_num(-coef(model_elev_range)[["one_kT"]]), "\n")
  cat("Covariate shift in E, median absolute:", report_num(median(abs(covariate_shift$shift))),
      " max:", report_num(max(abs(covariate_shift$shift))), "\n")
  
  write_sheet("stats_predictor_checks", predictor_checks)
}

# ---------------------------------------------------------------
# 5.2 Soil versus air temperature -> sheet stats_soil_offset
# ---------------------------------------------------------------
# Mean annual soil temperature (SoilTemp SBIO1, 0-5 cm, 1 km; Lembrechts
# et al. 2022) regressed on WorldClim mean annual air temperature across
# land cells. The slope on the 1/kT scale is the factor by which E
# estimated from air temperature is deflated for taxa whose body
# temperature tracks the substrate; corrected E reported for refuge taxa.
if (run$soil_temperature) {
  if (!exists("terra_df")) terra_df <- load_terra_df()
  require_file(soil_temp_path, "download: https://zenodo.org/records/4558732")
  
  # soil_1km: native SoilTemp raster; soil_grid: area-averaged to 48 km cells
  soil_1km <- terra::rast(soil_temp_path)
  soil_range <- terra::global(soil_1km, "range", na.rm = TRUE)
  soil_scale <- if (max(abs(unlist(soil_range))) > 100) 0.1 else 1   # stored as deg C x 10 if range exceeds +-100
  soil_grid <- terra::project(soil_1km * soil_scale, grid_terra_48km, method = "average")
  
  refuge_taxa  <- c("fossorial_snake_rich", "semifossorial_snake_rich",
                    "semifossorial_lizard_rich", "salamander_rich", "frog_rich")
  exposed_taxa <- c("exposed_snake_rich", "exposed_lizard_rich")
  
  # cell_temps: air and soil temperature per cell, both as deg C and 1/kT
  cell_temps <- terra_df %>%
    dplyr::select(x, y, air_c = tempC, dplyr::all_of(c(refuge_taxa, exposed_taxa))) %>%
    dplyr::mutate(soil_c = terra::extract(soil_grid, cbind(x, y))[, 1]) %>%
    dplyr::filter(!is.na(air_c), !is.na(soil_c)) %>%
    dplyr::mutate(air_one_kT = to_one_kT(air_c), soil_one_kT = to_one_kT(soil_c))
  
  fit_c      <- lm(soil_c ~ air_c, data = cell_temps)
  fit_one_kT <- lm(soil_one_kT ~ air_one_kT, data = cell_temps)
  
  # compression: soil-on-air slope, CI, intercept, R2 on both scales
  compression <- tibble::tibble(
    scale = c("deg_C", "one_kT"),
    slope = c(coef(fit_c)[[2]], coef(fit_one_kT)[[2]]),
    slope_lo = c(confint(fit_c)[2, 1], confint(fit_one_kT)[2, 1]),
    slope_hi = c(confint(fit_c)[2, 2], confint(fit_one_kT)[2, 2]),
    intercept = c(coef(fit_c)[[1]], coef(fit_one_kT)[[1]]),
    r2 = c(summary(fit_c)$r.squared, summary(fit_one_kT)$r.squared),
    n_cells = nrow(cell_temps))
  
  # offset_by_zone: mean soil minus air offset in cold, temperate, warm cells
  offset_by_zone <- cell_temps %>%
    dplyr::mutate(zone = cut(air_c, c(-Inf, 5, 20, Inf), labels = c("cold", "temperate", "warm"))) %>%
    dplyr::group_by(zone) %>%
    dplyr::summarize(mean_offset_c = mean(soil_c - air_c), n_cells = dplyr::n(), .groups = "drop")
  
  # soil_slope_taxon: soil-on-air slope (1/kT) over the cells a taxon occupies
  soil_slope_taxon <- function(taxon) {
    occupied <- cell_temps[!is.na(cell_temps[[taxon]]) & cell_temps[[taxon]] > 0, ]
    m <- lm(soil_one_kT ~ air_one_kT, data = occupied)
    tibble::tibble(Taxon = taxon, n_cells = nobs(m), b_taxon = coef(m)[[2]],
                   b_taxon_r2 = summary(m)$r.squared)
  }
  
  # corrected_E: E on air temperature and E divided by the taxon-specific
  # compression factor; exposed taxa carry the uncorrected value
  corrected_E <- read_sheet("lm_terra_onekT") %>%
    slopes_to_E() %>%
    dplyr::filter(Taxon %in% c(refuge_taxa, exposed_taxa)) %>%
    dplyr::left_join(purrr::map_dfr(c(refuge_taxa, exposed_taxa), soil_slope_taxon), by = "Taxon") %>%
    dplyr::mutate(group = ifelse(Taxon %in% refuge_taxa, "refuge", "exposed"),
                  E_soil_corrected    = ifelse(group == "refuge", E / b_taxon, E),
                  E_soil_corrected_lo = ifelse(group == "refuge", E_lo / b_taxon, E_lo),
                  E_soil_corrected_hi = ifelse(group == "refuge", E_hi / b_taxon, E_hi)) %>%
    dplyr::select(Taxon, group, n_cells, b_taxon, b_taxon_r2, E_air = E, E_lo, E_hi,
                  E_soil_corrected, E_soil_corrected_lo, E_soil_corrected_hi)
  
  soil_offset_table <- dplyr::bind_rows(
    compression %>% dplyr::mutate(block = "compression"),
    offset_by_zone %>% dplyr::mutate(block = "offset_by_zone"),
    corrected_E %>% dplyr::mutate(block = "corrected_E")) %>%
    dplyr::select(block, dplyr::everything())
  
  b_one_kT <- compression$slope[compression$scale == "one_kT"]
  manuscript_values_soil <- tibble::tribble(
    ~Quantity, ~Value,
    "soil on air slope (deg C)",                 compression$slope[1],
    "soil on air R2 (deg C)",                    compression$r2[1],
    "soil on air slope (1/kT), all land cells",  b_one_kT,
    "gradient compression (%), all land cells",  100 * (1 - b_one_kT),
    "mean offset, cold cells (deg C)",           offset_by_zone$mean_offset_c[offset_by_zone$zone == "cold"],
    "mean offset, warm cells (deg C)",           offset_by_zone$mean_offset_c[offset_by_zone$zone == "warm"],
    "fossorial snake E on air",                  corrected_E$E_air[corrected_E$Taxon == "fossorial_snake_rich"],
    "fossorial snake E corrected",               corrected_E$E_soil_corrected[corrected_E$Taxon == "fossorial_snake_rich"],
    "exposed snake E on air",                    corrected_E$E_air[corrected_E$Taxon == "exposed_snake_rich"])
  
  cat("\n===== Manuscript values: soil temperature =====\n")
  manuscript_values_soil %>% dplyr::mutate(Value = report_num(Value)) %>% print(n = Inf)
  
  write_sheet("stats_soil_offset", soil_offset_table)
}

# ---------------------------------------------------------------
# 5.3 Benthic versus demersal fishes -> sheets stats_benthic_demersal,
#     stats_benthic_demersal_depths
# ---------------------------------------------------------------
# Benthic vs demersal teleosts (euphotic reef species excluded), fitted on
# shared coastal cells. Depth distributions reported for teleosts and sharks.
if (run$benthic_demersal) {
  if (!exists("marine_df")) marine_df <- load_marine_df()
  bottom_pairs <- tibble::tribble(
    ~clade,     ~benthic,                        ~demersal,
    "teleosts", "teleost_rich_benthic_noshreef", "teleost_rich_demersal_noshreef")
  stopifnot(all(paste0("log_", c(bottom_pairs$benthic, bottom_pairs$demersal)) %in% names(marine_df)))
  marine_coastal <- dplyr::filter(marine_df, zone_coastal_01 == "coastal")
  
  # fit_E_shared: E, CI, SE, R2 for one response on the rows given
  fit_E_shared <- function(d, response) {
    m <- lm(reformulate(c("one_kT", "log_npp_cbpm"), response), data = d)
    ci <- confint(m)["one_kT", ]
    tibble::tibble(E = -coef(m)[["one_kT"]], CI_low = -ci[[2]], CI_high = -ci[[1]],
                   SE = summary(m)$coefficients["one_kT", "Std. Error"],
                   R2 = summary(m)$r.squared, n_cells = nobs(m))
  }
  # fit_bottom_pair: both members of one pair on the cells both occupy
  fit_bottom_pair <- function(clade, benthic, demersal) {
    shared <- marine_coastal %>%
      dplyr::filter(is.finite(.data[[paste0("log_", benthic)]]), is.finite(.data[[paste0("log_", demersal)]]),
                    is.finite(one_kT), is.finite(log_npp_cbpm))
    dplyr::bind_rows(fit_E_shared(shared, paste0("log_", benthic))  %>% dplyr::mutate(clade, bin = "benthic",  Taxon = benthic),
                     fit_E_shared(shared, paste0("log_", demersal)) %>% dplyr::mutate(clade, bin = "demersal", Taxon = demersal)) %>%
      dplyr::select(clade, bin, Taxon, dplyr::everything())
  }
  stats_benthic_demersal <- purrr::pmap_dfr(bottom_pairs, fit_bottom_pair)
  
  # Depth distributions of the shelf bins (FishBase depth ranges; euphotic
  # reef species excluded; species with AquaMaps ranges)
  library(DBI); library(RSQLite); library(rfishbase)
  if (!exists("fb_marine")) fb_marine <- load_fishbase_marine()
  con <- connect_aquamaps()
  depth_summary <- function(df, clade) {
    df %>% dplyr::filter(bin %in% c("benthic", "demersal", "pelagic_neritic"), !is_shreef) %>%
      attach_aquamaps_id(con) %>% dplyr::filter(!is.na(SpeciesID)) %>%
      dplyr::group_by(bin) %>%
      dplyr::summarize(clade = clade, n_species = dplyr::n(),
                       min_depth_median_m = median(DepthRangeShallow, na.rm = TRUE),
                       max_depth_q25_m = quantile(DepthRangeDeep, 0.25, na.rm = TRUE),
                       max_depth_median_m = median(DepthRangeDeep, na.rm = TRUE),
                       max_depth_q75_m = quantile(DepthRangeDeep, 0.75, na.rm = TRUE),
                       share_max_depth_le_50m = mean(DepthRangeDeep <= 50, na.rm = TRUE),
                       share_no_depth_record = mean(is.na(DepthRangeDeep)), .groups = "drop") %>%
      dplyr::select(clade, bin, dplyr::everything())
  }
  stats_benthic_demersal_depths <- dplyr::bind_rows(depth_summary(classify_teleost(fb_marine), "teleosts"),
                                                    depth_summary(classify_shark(fb_marine), "sharks"))
  DBI::dbDisconnect(con)
  print(stats_benthic_demersal_depths %>% dplyr::mutate(dplyr::across(where(is.numeric) & !n_species, ~ signif(.x, 3))), width = Inf)
  
  # delta_E: demersal minus benthic, with z from the two SEs
  manuscript_values_benthic_demersal <- stats_benthic_demersal %>%
    dplyr::group_by(clade) %>%
    dplyr::summarize(E_benthic = E[bin == "benthic"], E_demersal = E[bin == "demersal"],
                     delta_E = E_demersal - E_benthic,
                     delta_E_z = delta_E / sqrt(sum(SE^2)), shared_cells = n_cells[1], .groups = "drop")
  
  cat("\n===== Manuscript values: benthic versus demersal =====\n")
  manuscript_values_benthic_demersal %>% dplyr::mutate(dplyr::across(where(is.numeric) & !shared_cells, report_num)) %>% print(n = Inf)
  
  write_sheet("stats_benthic_demersal", stats_benthic_demersal)
  write_sheet("stats_benthic_demersal_depths", stats_benthic_demersal_depths)
  rm(con)
}

# ---------------------------------------------------------------
# 5.4 Paired contrasts (Fig. 3) -> sheets stats_contrasts,
#     stats_contrast_summary, stats_contrasts_paired,
#     stats_contrasts_paired_summary
# ---------------------------------------------------------------
# Delta E = E(coupled member) - E(decoupled member) for each pair, from
# the all-cell OLS slopes (Fig. 3) and from both members refitted on the
# cells they share (supporting information, Data S1).
if (run$paired_contrasts) {
  if (!exists("terra_df"))  terra_df  <- load_terra_df()
  if (!exists("marine_df")) marine_df <- load_marine_df()
  
  # ols_E: all-cell OLS E by Taxon and Realm
  ols_E <- purrr::map_dfr(
    c(Terrestrial = "lm_terra_onekT", Coastal = "lm_coastal_onekT", Oceanic = "lm_oceanic_onekT"),
    ~ read_sheet(.x) %>% slopes_to_E() %>% dplyr::select(Taxon, E, E_lo, E_hi, SE, n),
    .id = "Realm")
  
  pair_members <- dplyr::bind_rows(
    dplyr::transmute(contrast_pairs, Taxon = taxon_coupled, Realm),
    dplyr::transmute(contrast_pairs, Taxon = taxon_decoupled,  Realm)) %>% dplyr::distinct()
  stopifnot(nrow(dplyr::semi_join(ols_E, pair_members, by = c("Taxon", "Realm"))) == nrow(pair_members))
  
  # contrast_table: Delta E per pair, all cells; SE from the two members
  contrast_table <- contrast_pairs %>%
    dplyr::left_join(dplyr::rename_with(ols_E, ~ paste0(.x, "_coupled"), -c(Taxon, Realm)) %>%
                       dplyr::rename(taxon_coupled = Taxon), by = c("taxon_coupled", "Realm")) %>%
    dplyr::left_join(dplyr::rename_with(ols_E, ~ paste0(.x, "_decoupled"), -c(Taxon, Realm)) %>%
                       dplyr::rename(taxon_decoupled = Taxon), by = c("taxon_decoupled", "Realm")) %>%
    dplyr::transmute(pair_id, Section, Realm, subgroup, main_figure, in_summary,
                     Comparison = paste(label_coupled, "vs", label_decoupled),
                     label_coupled, label_decoupled, taxon_coupled, taxon_decoupled,
                     E_coupled, E_lo_coupled, E_hi_coupled, E_decoupled, E_lo_decoupled, E_hi_decoupled,
                     Delta_E = E_coupled - E_decoupled, SE_Delta_E = sqrt(SE_coupled^2 + SE_decoupled^2),
                     n_coupled, n_decoupled)
  stopifnot(all(contrast_table$Delta_E > 0))
  
  # contrast_summary: mean, SE, range of Delta E; binomial sign test
  summarize_contrasts <- function(delta) {
    tibble::tibble(n_pairs = length(delta), n_positive = sum(delta > 0),
                   mean_DeltaE = mean(delta), SE_DeltaE = sd(delta) / sqrt(length(delta)),
                   min_DeltaE = min(delta), max_DeltaE = max(delta),
                   binomial_p = binom.test(sum(delta > 0), length(delta))$p.value)
  }
  contrast_summary <- summarize_contrasts(contrast_table$Delta_E[contrast_table$in_summary])
  
  # ---- Shared-cell refits ----
  # fit_member_shared: full OLS for one member on the shared cells
  fit_member_shared <- function(taxon, df, predictors) {
    response <- paste0("log_", taxon)
    m <- lm(reformulate(predictors, response), data = df)
    ci <- confint(m)["one_kT", ]
    tibble::tibble(E = -coef(m)[["one_kT"]], E_lo = -ci[[2]], E_hi = -ci[[1]],
                   SE = summary(m)$coefficients["one_kT", "Std. Error"], n = nobs(m))
  }
  
  # fit_pair_shared: both members on cells where both have richness
  fit_pair_shared <- function(pair_id, taxon_coupled, taxon_decoupled, Realm, ...) {
    if (Realm == "Terrestrial") { df <- terra_df; predictors <- predictors_terra } else {
      df <- dplyr::filter(marine_df, zone_coastal_01 == tolower(Realm)); predictors <- predictors_marine }
    shared <- df %>%
      dplyr::filter(is.finite(.data[[paste0("log_", taxon_coupled)]]),
                    is.finite(.data[[paste0("log_", taxon_decoupled)]]),
                    dplyr::if_all(dplyr::all_of(predictors), is.finite))
    hi <- fit_member_shared(taxon_coupled, shared, predictors)
    lo <- fit_member_shared(taxon_decoupled,  shared, predictors)
    temp_col <- if (Realm == "Terrestrial") "tempC" else "sst"
    tibble::tibble(pair_id,
                   E_coupled = hi$E, E_lo_coupled = hi$E_lo, E_hi_coupled = hi$E_hi, SE_coupled = hi$SE,
                   E_decoupled  = lo$E, E_lo_decoupled  = lo$E_lo, E_hi_decoupled  = lo$E_hi, SE_decoupled  = lo$SE,
                   n_shared = nrow(shared),
                   shared_temp_q05 = quantile(shared[[temp_col]], 0.05, na.rm = TRUE),
                   shared_temp_q95 = quantile(shared[[temp_col]], 0.95, na.rm = TRUE),
                   shared_abs_lat_q95 = quantile(abs(cell_latitude(shared)), 0.95))
  }
  
  contrasts_paired <- contrast_pairs %>%
    dplyr::select(pair_id, Section, Realm, subgroup, main_figure, in_summary, label_coupled, label_decoupled, taxon_coupled, taxon_decoupled) %>%
    dplyr::left_join(purrr::pmap_dfr(contrast_pairs, fit_pair_shared), by = "pair_id") %>%
    dplyr::mutate(Comparison = paste(label_coupled, "vs", label_decoupled),
                  Delta_E_paired = E_coupled - E_decoupled,
                  SE_Delta_E = sqrt(SE_coupled^2 + SE_decoupled^2)) %>%
    dplyr::left_join(dplyr::select(contrast_table, pair_id, Delta_E_all_cells = Delta_E), by = "pair_id")
  contrasts_paired_summary <- summarize_contrasts(contrasts_paired$Delta_E_paired[contrasts_paired$in_summary]) %>%
    dplyr::mutate(mean_DeltaE_all_cells = mean(contrasts_paired$Delta_E_all_cells[contrasts_paired$in_summary]))
  
  cat("\n===== Paired contrasts: all cells and shared cells =====\n")
  contrasts_paired %>%
    dplyr::select(Comparison, Delta_E_all_cells, Delta_E_paired, n_shared) %>%
    dplyr::mutate(dplyr::across(where(is.numeric) & !n_shared, ~ round(.x, 3))) %>%
    print(n = Inf, width = Inf)
  
  write_sheet("stats_contrasts",                contrast_table)
  write_sheet("stats_contrast_summary",         contrast_summary)
  write_sheet("stats_contrasts_paired",         contrasts_paired)
  write_sheet("stats_contrasts_paired_summary", contrasts_paired_summary)
}

# ---------------------------------------------------------------
# 5.5 Rarefaction of paired contrasts -> sheet stats_rarefaction_draws
#     (summarized in 9.8c)
# ---------------------------------------------------------------
# Tests whether species number alone sets a member's thermal sensitivity.
# Each member is fitted on the cells it occupies with all its species, by
# the main-text OLS model on log richness and by a quasi-Poisson count
# model. The member with more species (larger member) is then subsampled
# without replacement to its partner's species number, and each draw is
# refitted with the count model on the larger member's original cells,
# cells left without species entering as zeros, so the cell set never
# depends on the draw. Spatial extent is tested separately, by refitting
# both members on shared cells (5.4). Both members are rebuilt from
# species-level ranges (range polygons on land; AquaMaps cells with IUCN
# polygon fill at sea) so that rasterization is identical across the
# comparison; the check sheet compares each rebuilt full pool with the
# reported E. Every pair is included except terrestrial ectotherms
# against vascular plants, whose richness is a modeled surface with no
# species ranges to subsample.
# Species presence matrices are cached after the first build (written
# when save_rasters is TRUE), and only pools absent from the cache are
# built; delete the cache file to rebuild all of them. Marine pools are
# rebuilt when the fish classification or FishBase release differs from
# the one recorded in the cache.
if (run$rarefaction) {
  library(Matrix); library(VGAM); library(DBI); library(RSQLite); library(rfishbase)
  if (!exists("terra_df"))  terra_df  <- load_terra_df()
  if (!exists("marine_df")) marine_df <- load_marine_df()
  require_file(chen_traits_path, "Chen et al. 2025 dataset")
  
  # rarefaction_pairs: within- and between-clade pairs built from species ranges
  rarefaction_pairs <- dplyr::filter(contrast_pairs, taxon_decoupled != "plant_rich")
  # marine_pool_taxa: marine pair members, one species pool each
  marine_pool_taxa <- with(dplyr::filter(rarefaction_pairs, Realm != "Terrestrial"), unique(c(taxon_coupled, taxon_decoupled)))
  
  # ---- Species presence per cell (base_presence) ----
  # reptiles, frogs, salamanders, caecilians: every species of each range
  # layer on the 48 km grid; reptile_group: GARD group of each reptile
  # species; one matrix per marine pool on the 110 km grid
  presence_cache <- file.path(dirname(herp_stack_path), "presence_pools_rarefaction.rds")
  base_presence  <- if (file.exists(presence_cache)) readRDS(presence_cache) else list()
  # marine_pool_key: fish classification vectors and FishBase release that
  # define the marine pools; cached marine pools built under another key are dropped
  marine_pool_key <- paste(c(fishbase_release, sort(teleost_benthic_families), sort(mesopelagic_families),
                             sort(fw_families), sort(meso_families), sort(meso_genera), freshwater_adult_labels,
                             sort(shark_deep_families), sort(shark_benthic_families), sort(shark_demersal_families),
                             sort(shark_coastal_pelagic), sort(shark_oceanic_pelagic), sort(shark_oceanic_spp),
                             sort(shark_pelagic_override), sort(shark_meso_spp), sort(ray_demersal_families),
                             sort(ray_pelagic_spp), sort(ray_meso_families), sort(fw_ray_spp)), collapse = "|")
  if (!identical(attr(base_presence, "marine_pool_key"), marine_pool_key)) {
    base_presence[intersect(marine_pool_taxa, names(base_presence))] <- NULL
  }
  land_layers    <- c("reptiles", "reptile_group", "frogs", "salamanders", "caecilians")
  missing_land   <- !all(land_layers %in% names(base_presence))
  missing_marine <- setdiff(marine_pool_taxa, names(base_presence))
  if (missing_land) {
    for (gpkg_file in c("reptiles.gpkg", "anura1.gpkg", "anura2.gpkg", "caudata.gpkg", "gymnophiona.gpkg")) require_file(file.path(range_dir, gpkg_file), "0_range_rasters.sh")
    # Terrestrial pools: range polygons
    reptile_polygons <- sf::st_read(file.path(range_dir, "reptiles.gpkg"), quiet = TRUE)
    stopifnot(all(c("Binomial", "Group") %in% names(reptile_polygons)))
    anura_polygons   <- dplyr::bind_rows(sf::st_read(file.path(range_dir, "anura1.gpkg"), quiet = TRUE),
                                         sf::st_read(file.path(range_dir, "anura2.gpkg"), quiet = TRUE))
    caudata_polygons     <- sf::st_read(file.path(range_dir, "caudata.gpkg"), quiet = TRUE)
    gymnophiona_polygons <- sf::st_read(file.path(range_dir, "gymnophiona.gpkg"), quiet = TRUE)
    all_species_presence <- function(polygons, name_col) {
      species_presence_matrix(polygons, unique(polygons[[name_col]]), name_col, grid_terra_48km)
    }
    reptile_table <- dplyr::distinct(sf::st_drop_geometry(reptile_polygons)[, c("Binomial", "Group")])
    cat("Species presence: reptiles\n")
    base_presence$reptiles      <- all_species_presence(reptile_polygons, "Binomial")
    base_presence$reptile_group <- stats::setNames(reptile_table$Group, reptile_table$Binomial)
    cat("Species presence: amphibians\n")
    base_presence$frogs       <- all_species_presence(anura_polygons, "sci_name")
    base_presence$salamanders <- all_species_presence(caudata_polygons, "sci_name")
    base_presence$caecilians  <- all_species_presence(gymnophiona_polygons, "sci_name")
  }
  if (length(missing_marine)) {
    # Marine pools: AquaMaps cells and IUCN polygons
    if (!exists("fb_marine")) fb_marine <- load_fishbase_marine()
    con <- connect_aquamaps()
    teleost <- classify_teleost(fb_marine) %>% attach_aquamaps_id(con)
    shark   <- classify_shark(fb_marine)   %>% attach_aquamaps_id(con)
    ray     <- classify_ray(fb_marine)     %>% attach_aquamaps_id(con)
    if (!exists("chondrichthyan_polygons")) {
      chondrichthyan_polygons <- sf::st_read(file.path(chondrichthyan_shp, "SHARKS_RAYS_CHIMAERAS.shp"), quiet = TRUE) %>%
        dplyr::filter(origin %in% c(1, 2), presence %in% c(1, 2, 4), seasonal %in% c(1, 2, 3), !is.na(sci_name)) %>%
        dplyr::mutate(Species = sci_name) %>%
        sf::st_make_valid() %>% sf::st_transform(crs_behrmann)
    }
    # marine_pool_species: species table and IUCN-fill flag for one marine
    # pool; the clade totals hold every species regardless of bin
    marine_pool_species <- function(taxon) {
      switch(taxon,
             teleost_rich_pelagic_oceanic        = list(spp = dplyr::filter(teleost, bin == "pelagic_oceanic"), iucn = FALSE),
             teleost_rich_deep                   = list(spp = dplyr::filter(teleost, bin == "deep"), iucn = FALSE),
             teleost_rich_pelagic_neritic        = list(spp = dplyr::filter(teleost, bin == "pelagic_neritic"), iucn = FALSE),
             teleost_rich_benthic_noshreef       = list(spp = dplyr::filter(teleost, bin_shreef == "benthic_noshreef"), iucn = FALSE),
             shark_rich_pelagic_neritic_noshreef = list(spp = dplyr::filter(shark, bin == "pelagic_neritic", !is_shreef), iucn = TRUE),
             shark_rich_benthic_noshreef         = list(spp = dplyr::filter(shark, bin == "benthic", !is_shreef), iucn = TRUE),
             shark_rich_noshreef                 = list(spp = dplyr::filter(shark, !(is_shreef %in% TRUE)), iucn = TRUE),
             ray_rich_noshreef                   = list(spp = dplyr::filter(ray, !(is_shreef %in% TRUE)), iucn = TRUE),
             stop("No species pool for ", taxon))
    }
    # half_degree_of_marine_cell: AquaMaps 0.5 degree cell nearest the center
    # of each 110 km cell, the sampling rule of aquamaps_richness
    grid_half_degree <- terra::rast(xmin = -180, xmax = 180, ymin = -90, ymax = 90, ncols = 720, nrows = 360, crs = "EPSG:4326")
    marine_centers_ll <- terra::project(terra::xyFromCell(grid_marine_110km, seq_len(terra::ncell(grid_marine_110km))), crs_behrmann, "EPSG:4326")
    half_degree_of_marine_cell <- terra::cellFromXY(grid_half_degree, marine_centers_ll)
    # aquamaps_presence_matrix: sparse cells-by-species presence on the marine
    # grid from AquaMaps native ranges (probability > 0.5), with IUCN polygons
    # for species lacking an AquaMaps range when use_iucn is TRUE
    aquamaps_presence_matrix <- function(species_df, use_iucn = FALSE, prob_thresh = 0.5) {
      mapped <- dplyr::filter(species_df, !is.na(SpeciesID))
      spec_codes <- sort(unique(as.integer(mapped$SpecCode)))
      cells <- DBI::dbGetQuery(con, sprintf("
        WITH map AS (SELECT DISTINCT SpecCode, SpeciesID FROM speciesoccursum_r WHERE SpecCode IN (%s) AND SpeciesID LIKE 'Fis-%%')
        SELECT m.SpecCode, h.CenterLong AS lon, h.CenterLat AS lat, MAX(h.Probability) AS prob
        FROM hcaf_species_native h JOIN map m ON h.SpeciesID = m.SpeciesID
        GROUP BY m.SpecCode, h.CenterLong, h.CenterLat HAVING prob > %f", paste(spec_codes, collapse = ","), prob_thresh))
      cells$half_cell <- terra::cellFromXY(grid_half_degree, as.matrix(cells[, c("lon", "lat")]))
      species_ids <- sort(unique(cells$SpecCode))
      half_presence <- Matrix::sparseMatrix(i = cells$half_cell, j = match(cells$SpecCode, species_ids), x = 1,
                                            dims = c(terra::ncell(grid_half_degree), length(species_ids)))
      presence <- half_presence[half_degree_of_marine_cell, , drop = FALSE]
      presence@x[] <- 1
      colnames(presence) <- mapped$Species[match(species_ids, as.integer(mapped$SpecCode))]
      if (use_iucn) {
        fill_species <- intersect(dplyr::filter(species_df, is.na(SpeciesID))$Species, chondrichthyan_polygons$Species)
        fill_lists <- purrr::map(fill_species, function(sp) {
          r <- terra::rasterize(terra::vect(dplyr::filter(chondrichthyan_polygons, Species == sp)), grid_marine_110km, field = 1, touches = TRUE)
          which(!is.na(terra::values(r)[, 1]))
        })
        filled <- lengths(fill_lists) > 0
        if (any(filled)) {
          fill <- Matrix::sparseMatrix(i = unlist(fill_lists[filled]), j = rep(seq_len(sum(filled)), lengths(fill_lists[filled])), x = 1,
                                       dims = c(terra::ncell(grid_marine_110km), sum(filled)))
          colnames(fill) <- fill_species[filled]
          presence <- cbind(presence, fill)
        }
      }
      presence
    }
    for (taxon in missing_marine) {
      cat("Species presence:", taxon, "\n")
      pool <- marine_pool_species(taxon)
      base_presence[[taxon]] <- aquamaps_presence_matrix(pool$spp, pool$iucn)
    }
    DBI::dbDisconnect(con); rm(con)
  }
  attr(base_presence, "marine_pool_key") <- marine_pool_key
  if (save_rasters && (missing_land || length(missing_marine))) saveRDS(base_presence, presence_cache)
  stopifnot(all(c(land_layers, marine_pool_taxa) %in% names(base_presence)))
  
  # pool_presence: presence matrix of one pair member, keyed by analysis
  # column; squamate trait groups, squamates, and turtles are column
  # subsets of the reptile matrix, toads and other frogs column subsets of
  # the frog matrix, amphibians the three amphibian orders
  if (!exists("herp_test_sets")) herp_test_sets <- herp_species_sets(readxl::read_excel(chen_traits_path))
  reptile_columns <- function(species) base_presence$reptiles[, colnames(base_presence$reptiles) %in% species, drop = FALSE]
  reptile_group_species <- function(groups) names(base_presence$reptile_group)[base_presence$reptile_group %in% groups]
  # toad_species: Bufonidae species (frog range polygons, IUCN family field)
  toad_species <- with(anura_family_table(), unique(sci_name[family == "BUFONIDAE"]))
  is_toad_column <- colnames(base_presence$frogs) %in% toad_species
  pool_presence <- function(taxon) {
    if (taxon %in% herp_test_sets$Taxon) return(reptile_columns(herp_test_sets$spp[[match(taxon, herp_test_sets$Taxon)]]))
    pool <- switch(taxon,
                   squamate_rich   = reptile_columns(reptile_group_species(c("lizard", "worm lizard", "snake"))),
                   turtle_rich     = reptile_columns(reptile_group_species("turtle")),
                   reptile_rich    = base_presence$reptiles,
                   frog_rich       = base_presence$frogs,
                   toad_rich       = base_presence$frogs[, is_toad_column, drop = FALSE],
                   other_frog_rich = base_presence$frogs[, !is_toad_column, drop = FALSE],
                   salamander_rich = base_presence$salamanders,
                   amphibian_rich  = cbind(base_presence$frogs, base_presence$salamanders, base_presence$caecilians),
                   base_presence[[taxon]])
    if (is.null(pool)) stop("No species pool for ", taxon)
    pool
  }
  pool_taxa <- unique(c(rarefaction_pairs$taxon_coupled, rarefaction_pairs$taxon_decoupled))
  presence_pools <- purrr::set_names(purrr::map(pool_taxa, pool_presence), pool_taxa)
  pool_realm <- purrr::set_names(c(rarefaction_pairs$Realm, rarefaction_pairs$Realm)[match(pool_taxa, c(rarefaction_pairs$taxon_coupled, rarefaction_pairs$taxon_decoupled))], pool_taxa)
  
  # ---- Fitting rebuilt richness with the main-text model ----
  # realm_setup: cell table, covariates, template cell index of each row, and
  # reported slope sheet for each realm
  realm_setup <- list(
    Terrestrial = list(df = terra_df, predictors = predictors_terra, sheet = "lm_terra_onekT",
                       cell = terra::cellFromXY(grid_terra_48km, as.matrix(terra_df[, c("x", "y")]))),
    Coastal = list(df = dplyr::filter(marine_df, zone_coastal_01 == "coastal"), predictors = predictors_marine, sheet = "lm_coastal_onekT"),
    Oceanic = list(df = dplyr::filter(marine_df, zone_coastal_01 == "oceanic"), predictors = predictors_marine, sheet = "lm_oceanic_onekT"))
  for (realm in c("Coastal", "Oceanic")) realm_setup[[realm]]$cell <- terra::cellFromXY(grid_marine_110km, as.matrix(realm_setup[[realm]]$df[, c("x", "y")]))
  
  # fit_E_rebuilt: OLS E (main-text model), count-model E (fit_count_models),
  # n, and share of fitted cells at <= 2 species for a richness vector on the
  # realm's template grid; zeros count in the cells of domain_richness
  fit_E_rebuilt <- function(richness, realm, domain_richness = richness) {
    setup <- realm_setup[[realm]]
    r <- richness[setup$cell]
    df_fit <- setup$df %>%
      dplyr::select(dplyr::all_of(setup$predictors)) %>%
      dplyr::mutate(log_rebuilt = ifelse(is.finite(r) & r > 0, log(r), NA_real_), rich = r)
    row <- fit_ols("rebuilt", df_fit, setup$predictors, realm, "ecto")
    fitted <- dplyr::filter(df_fit, dplyr::if_all(dplyr::all_of(c(setup$predictors, "log_rebuilt")), is.finite))
    counts <- fit_count_models(r, domain_richness[setup$cell] > 0, setup$df, setup$predictors)
    tibble::tibble(E = -row$Beta_one_kT, E_lo = -row$one_kT_CI_high, E_hi = -row$one_kT_CI_low,
                   n_cells = row$n, frac_le2 = mean(fitted$rich <= 2)) %>%
      dplyr::bind_cols(dplyr::select(counts, E_zeros, E_trunc, n_domain))
  }
  
  # ---- Check: rebuilt full pools against the reported slopes ----
  reported_E <- purrr::imap_dfr(realm_setup, function(s, realm)
    read_sheet(s$sheet) %>% slopes_to_E() %>% dplyr::transmute(Realm = realm, Taxon, E_reported = E, n_reported = n))
  rebuilt_pool_check <- purrr::imap_dfr(presence_pools, function(m, taxon)
    fit_E_rebuilt(Matrix::rowSums(m), pool_realm[[taxon]]) %>%
      dplyr::mutate(Taxon = taxon, Realm = pool_realm[[taxon]], n_spp = ncol(m), .before = 1)) %>%
    dplyr::left_join(reported_E, by = c("Taxon", "Realm")) %>%
    dplyr::mutate(E_diff = E - E_reported)
  cat("\n===== Rebuilt full-pool E versus reported E =====\n")
  print(dplyr::select(rebuilt_pool_check, Taxon, Realm, n_spp, E, E_reported, E_diff, n_cells, n_reported, E_trunc, E_zeros), n = Inf, width = Inf)
  
  # ---- Rarefaction draws on each member's own cells ----
  # E_ols_cells: E from the main-text OLS model on log richness
  E_ols_cells <- function(d, predictors) {
    -coef(lm(reformulate(predictors, "log(rich)"), data = d))[["one_kT"]]
  }
  # E_count_cells: E from a quasi-Poisson model on richness; cells where a
  # subsampled member has no species enter as zeros
  E_count_cells <- function(d, predictors) {
    -coef(glm(reformulate(predictors, "rich"), family = quasipoisson, data = d))[["one_kT"]]
  }
  # own_cells: covariates and richness of one member on the realm cells
  # (complete covariates) where it has at least one species
  own_cells <- function(richness, Realm) {
    setup <- realm_setup[[Realm]]
    setup$df %>% dplyr::select(dplyr::all_of(setup$predictors)) %>%
      dplyr::mutate(cell = setup$cell, rich = richness[setup$cell]) %>%
      dplyr::filter(dplyr::if_all(dplyr::all_of(setup$predictors), is.finite), rich > 0)
  }
  
  # rarefy_pair: one row per draw. Columns fixed within a pair: the larger
  # member, its species number, the matched species number, its number of
  # cells, and E of both members with all species on their own cells (OLS
  # and count model). Columns per draw: count-model E of the larger member
  # at matched species number, Delta E (coupled minus decoupled member)
  # with the larger member matched, and the share of its cells left
  # without species.
  rarefy_pair <- function(pair_id, taxon_coupled, taxon_decoupled, Realm, ...) {
    predictors <- realm_setup[[Realm]]$predictors
    realm_cells <- realm_setup[[Realm]]$cell
    # in_realm: columns of a presence matrix for species occurring in the realm
    in_realm <- function(m) m[, Matrix::colSums(m[realm_cells, , drop = FALSE]) > 0, drop = FALSE]
    m_coupled <- in_realm(presence_pools[[taxon_coupled]]); m_decoupled <- in_realm(presence_pools[[taxon_decoupled]])
    cells_coupled   <- own_cells(Matrix::rowSums(m_coupled), Realm)
    cells_decoupled <- own_cells(Matrix::rowSums(m_decoupled), Realm)
    coupled_larger <- ncol(m_coupled) >= ncol(m_decoupled)
    m_larger     <- if (coupled_larger) m_coupled else m_decoupled
    cells_larger <- if (coupled_larger) cells_coupled else cells_decoupled
    n_matched    <- min(ncol(m_coupled), ncol(m_decoupled))
    fixed <- tibble::tibble(
      pair_id = pair_id, larger_member = if (coupled_larger) "coupled" else "decoupled",
      taxon_larger = if (coupled_larger) taxon_coupled else taxon_decoupled,
      n_spp_larger = ncol(m_larger), n_spp_matched = n_matched, n_cells_larger = nrow(cells_larger),
      E_ols_coupled = E_ols_cells(cells_coupled, predictors), E_ols_decoupled = E_ols_cells(cells_decoupled, predictors),
      E_count_coupled = E_count_cells(cells_coupled, predictors), E_count_decoupled = E_count_cells(cells_decoupled, predictors))
    cat(sprintf("pair %d: %s drawn to %d of %d species on %d cells\n",
                pair_id, fixed$taxon_larger, n_matched, ncol(m_larger), nrow(cells_larger)))
    set.seed(rarefaction_seed + pair_id)
    draws <- purrr::map_dfr(seq_len(rarefaction_n_draws), function(draw) {
      d <- cells_larger
      d$rich <- Matrix::rowSums(m_larger[, sample(ncol(m_larger), n_matched), drop = FALSE])[d$cell]
      E_larger_matched <- E_count_cells(d, predictors)
      tibble::tibble(draw = draw, E_larger_matched = E_larger_matched,
                     Delta_E_matched = if (coupled_larger) E_larger_matched - fixed$E_count_decoupled else fixed$E_count_coupled - E_larger_matched,
                     share_empty_cells = mean(d$rich == 0))
    })
    dplyr::bind_cols(fixed[rep(1, nrow(draws)), ], draws)
  }
  stats_rarefaction_draws <- purrr::pmap_dfr(rarefaction_pairs, rarefy_pair)
  
  # rarefaction_summary: per pair, Delta E with all species (OLS and count
  # model), the larger member's count-model E with all species and its
  # median across draws, the change between them, and the median Delta E,
  # share of positive draws, and share of empty cells at matched species number
  rarefaction_summary <- stats_rarefaction_draws %>%
    dplyr::group_by(pair_id, larger_member, taxon_larger, n_spp_larger, n_spp_matched, n_cells_larger,
                    E_ols_coupled, E_ols_decoupled, E_count_coupled, E_count_decoupled) %>%
    dplyr::summarize(E_larger_matched = median(E_larger_matched),
                     prop_draws_positive = mean(Delta_E_matched > 0),
                     Delta_E_matched = median(Delta_E_matched),
                     share_empty_cells = median(share_empty_cells), .groups = "drop") %>%
    dplyr::left_join(dplyr::transmute(rarefaction_pairs, pair_id, Comparison = paste(label_coupled, "vs", label_decoupled)), by = "pair_id") %>%
    dplyr::mutate(Delta_E_ols = E_ols_coupled - E_ols_decoupled, Delta_E_count = E_count_coupled - E_count_decoupled,
                  E_larger_all_species = ifelse(larger_member == "coupled", E_count_coupled, E_count_decoupled),
                  E_change_from_matching = E_larger_matched - E_larger_all_species)
  cat("\n===== Rarefaction: species number matched on each member's own cells =====\n")
  rarefaction_summary %>%
    dplyr::select(Comparison, larger_member, n_spp_larger, n_spp_matched, Delta_E_ols, Delta_E_count,
                  E_larger_all_species, E_larger_matched, E_change_from_matching, Delta_E_matched, prop_draws_positive, share_empty_cells) %>%
    dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 3))) %>% print(n = Inf, width = Inf)
  
  write_sheet("stats_rarefaction_draws", stats_rarefaction_draws)
}

# ---------------------------------------------------------------
# 5.6 Count-model thermal sensitivities -> sheets stats_count_models,
#     stats_count_bifurcation
# ---------------------------------------------------------------
# OLS on log richness drops cells with no species, so where a clade thins
# to one or two species over much of its range the slope cannot register
# further decline and E is deflated (module 5.5). Two count models refit
# every bifurcation taxon and contrast member (fit_count_models): a
# quasi-Poisson GLM on all domain cells with zeros included, whose slope is
# independent of species number, and a zero-truncated Poisson on the OLS
# cells. The domain of a taxon is the set of cells occupied by its parent
# clade in the same realm (count_domains); cells outside the domain are
# not counted as absences.
if (run$count_models) {
  library(VGAM)
  if (!exists("terra_df"))  terra_df  <- load_terra_df()
  if (!exists("marine_df")) marine_df <- load_marine_df()
  
  # count_domains: parent-clade richness column defining the zero domain
  count_domains <- c(
    exposed_lizard_rich = "squamate_rich", exposed_snake_rich = "squamate_rich",
    semifossorial_lizard_rich = "squamate_rich", semifossorial_snake_rich = "squamate_rich",
    fossorial_snake_rich = "squamate_rich", aquatic_snake_rich = "squamate_rich", venomous_snake_rich = "squamate_rich",
    turtle_rich = "reptile_rich", frog_rich = "amphibian_rich", salamander_rich = "amphibian_rich",
    toad_rich = "frog_rich", other_frog_rich = "frog_rich",
    squamate_rich = "mammal_rich", reptile_rich = "mammal_rich", amphibian_rich = "mammal_rich", ecto_rich = "mammal_rich",
    plant_rich = "plant_rich",
    teleost_rich_pelagic_neritic = "teleost_rich_all", teleost_rich_benthic_noshreef = "teleost_rich_all",
    teleost_rich_pelagic_oceanic = "teleost_rich_all", teleost_rich_deep = "teleost_rich_all",
    shark_rich_pelagic_neritic_noshreef = "shark_rich_all", shark_rich_benthic_noshreef = "shark_rich_all",
    ray_rich_benthic_noshreef = "ray_rich_all",
    shark_rich_all = "marine_ecto_rich", ray_rich_all = "marine_ecto_rich",
    shark_rich_noshreef = "marine_ecto_rich", ray_rich_noshreef = "marine_ecto_rich")
  
  # count_taxa: bifurcation taxa and contrast members, with realm
  count_taxa <- dplyr::bind_rows(
    dplyr::select(bifurcation_members, Taxon, Realm),
    dplyr::transmute(contrast_pairs, Taxon = taxon_coupled, Realm),
    dplyr::transmute(contrast_pairs, Taxon = taxon_decoupled,  Realm)) %>% dplyr::distinct()
  missing_domain <- setdiff(count_taxa$Taxon, names(count_domains))
  if (length(missing_domain)) stop("No zero domain for: ", paste(missing_domain, collapse = ", "))
  
  # fit_count_taxon: both count models for one taxon in its realm
  fit_count_taxon <- function(Taxon, Realm) {
    if (Realm == "Terrestrial") { df <- terra_df; predictors <- predictors_terra } else {
      df <- dplyr::filter(marine_df, zone_coastal_01 == tolower(Realm)); predictors <- predictors_marine }
    domain_col <- count_domains[[Taxon]]
    stopifnot(all(c(Taxon, domain_col) %in% names(df)))
    fit_count_models(df[[Taxon]], !is.na(df[[domain_col]]) & df[[domain_col]] > 0, df, predictors) %>%
      dplyr::mutate(Taxon = Taxon, Realm = Realm, domain = domain_col, .before = 1)
  }
  ols_E_all <- purrr::map_dfr(
    c(Terrestrial = "lm_terra_onekT", Coastal = "lm_coastal_onekT", Oceanic = "lm_oceanic_onekT"),
    ~ read_sheet(.x) %>% slopes_to_E() %>% dplyr::select(Taxon, E_ols = E, n_ols = n), .id = "Realm")
  stats_count_models <- purrr::pmap_dfr(count_taxa, fit_count_taxon) %>%
    dplyr::left_join(ols_E_all, by = c("Taxon", "Realm")) %>%
    dplyr::left_join(dplyr::select(bifurcation_members, Taxon, Realm, coupling), by = c("Taxon", "Realm")) %>%
    dplyr::select(Taxon, Realm, coupling, domain, E_ols, E_trunc, E_trunc_lo, E_trunc_hi, E_zeros, E_zeros_lo, E_zeros_hi,
                  n_ols, n_positive, n_domain, frac_le2)
  stopifnot(all(stats_count_models$n_positive == stats_count_models$n_ols))
  cat("\n===== Thermal sensitivity under OLS, truncated Poisson, and quasi-Poisson with zeros =====\n")
  stats_count_models %>% dplyr::select(Taxon, Realm, coupling, E_ols, E_trunc, E_zeros, frac_le2, n_positive, n_domain) %>%
    dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))) %>% dplyr::arrange(coupling, Realm) %>% print(n = Inf, width = Inf)
  
  # ---- Bifurcation test under each estimator ----
  # group_summary: mean E per group with t-based 95% CI, difference, Welch p
  group_summary <- function(E, coupling, estimator) {
    coupled <- E[coupling == "coupled"]; decoupled <- E[coupling == "decoupled"]
    hw <- function(e) qt(0.975, length(e) - 1) * sd(e) / sqrt(length(e))
    tibble::tibble(Estimator = estimator,
                   mean_coupled = mean(coupled), coupled_CI_low = mean(coupled) - hw(coupled), coupled_CI_high = mean(coupled) + hw(coupled),
                   mean_decoupled = mean(decoupled), decoupled_CI_low = mean(decoupled) - hw(decoupled), decoupled_CI_high = mean(decoupled) + hw(decoupled),
                   difference = mean(coupled) - mean(decoupled), p_welch = t.test(coupled, decoupled)$p.value,
                   n_coupled = length(coupled), n_decoupled = length(decoupled))
  }
  bifurcation_counts <- dplyr::filter(stats_count_models, !is.na(coupling))
  stopifnot(nrow(bifurcation_counts) == nrow(bifurcation_members))
  stats_count_bifurcation <- dplyr::bind_rows(
    group_summary(bifurcation_counts$E_ols,   bifurcation_counts$coupling, "OLS"),
    group_summary(bifurcation_counts$E_trunc, bifurcation_counts$coupling, "Truncated Poisson"),
    group_summary(bifurcation_counts$E_zeros, bifurcation_counts$coupling, "Quasi-Poisson with zeros"))
  cat("\n===== Bifurcation test by estimator =====\n")
  stats_count_bifurcation %>% dplyr::select(Estimator, mean_coupled, mean_decoupled, difference, p_welch) %>%
    dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 3))) %>% print(width = Inf)
  
  write_sheet("stats_count_models",      stats_count_models)
  write_sheet("stats_count_bifurcation", stats_count_bifurcation)
}

# ---------------------------------------------------------------
# 5.7 Grain size -> sheets stats_grain_sensitivity, stats_grain_groups
# ---------------------------------------------------------------
# Thermal slopes of the terrestrial test taxa and of land mammals and land
# birds refitted at the 48.25 km analysis grain and at 2x (96.5 km) and 4x
# (193 km). At each grain every species range is rasterized onto that grid,
# a species being present in every cell any part of its range overlaps, and
# richness is the number of species present. Mammal and bird ranges are
# the filtered range files of 0_range_rasters.sh (land birds: resident and
# breeding ranges). Covariates are means of the 48.25 km cells within each
# coarse cell; elevational SD combines the variance within and among them.
# Marine cells (110 km) are not refitted.
if (run$grain_sensitivity) {
  library(Matrix)
  if (!exists("terra_df")) terra_df <- load_terra_df()
  grain_taxa <- dplyr::filter(bifurcation_members, Realm == "Terrestrial")$Taxon
  grain_factors <- c(1, 2, 4)
  stopifnot(terra::ncol(grid_terra_48km) %% 4 == 0, terra::nrow(grid_terra_48km) %% 4 == 0)
  # grain_grids: analysis grid aggregated by each factor (same extent and origin)
  grain_grids <- purrr::set_names(purrr::map(grain_factors, function(f)
    if (f == 1) grid_terra_48km else terra::aggregate(grid_terra_48km, fact = f)), grain_factors)
  
  # ---- Species presence per cell at each grain, any overlap; cached after the first build ----
  presence_cache <- file.path(dirname(herp_stack_path), "presence_terra_any_overlap_by_grain.rds")
  if (file.exists(presence_cache)) {
    presence_by_grain <- readRDS(presence_cache)
  } else {
    for (gpkg_file in c("reptiles.gpkg", "turtles.gpkg", "anura1.gpkg", "anura2.gpkg", "caudata.gpkg")) require_file(file.path(range_dir, gpkg_file), "0_range_rasters.sh")
    require_file(chen_traits_path, "Chen et al. 2025 dataset")
    reptile_polygons <- sf::st_read(file.path(range_dir, "reptiles.gpkg"), quiet = TRUE)
    turtle_polygons  <- sf::st_read(file.path(range_dir, "turtles.gpkg"), quiet = TRUE)
    anura_polygons   <- dplyr::bind_rows(sf::st_read(file.path(range_dir, "anura1.gpkg"), quiet = TRUE),
                                         sf::st_read(file.path(range_dir, "anura2.gpkg"), quiet = TRUE))
    caudata_polygons <- sf::st_read(file.path(range_dir, "caudata.gpkg"), quiet = TRUE)
    herp_test_sets   <- herp_species_sets(readxl::read_excel(chen_traits_path))
    # presence_any_overlap: presence matrix for one terrestrial test taxon on one grid
    presence_any_overlap <- function(taxon, grid) {
      if (taxon %in% herp_test_sets$Taxon) {
        species_presence_matrix(reptile_polygons, herp_test_sets$spp[[match(taxon, herp_test_sets$Taxon)]], "Binomial", grid, touches = TRUE)
      } else if (taxon == "turtle_rich") {
        species_presence_matrix(turtle_polygons, unique(turtle_polygons$Binomial), "Binomial", grid, touches = TRUE)
      } else if (taxon == "frog_rich") {
        species_presence_matrix(anura_polygons, unique(anura_polygons$sci_name), "sci_name", grid, touches = TRUE)
      } else if (taxon == "salamander_rich") {
        species_presence_matrix(caudata_polygons, unique(caudata_polygons$sci_name), "sci_name", grid, touches = TRUE)
      } else stop("No species pool for ", taxon)
    }
    presence_by_grain <- purrr::imap(grain_grids, function(grid, f) {
      purrr::set_names(purrr::map(grain_taxa, function(taxon) { cat(taxon, "at factor", f, "\n"); presence_any_overlap(taxon, grid) }), grain_taxa)
    })
    if (save_rasters) saveRDS(presence_by_grain, presence_cache)
  }
  stopifnot(all(as.character(grain_factors) %in% names(presence_by_grain)),
            all(purrr::map_lgl(presence_by_grain, ~ all(grain_taxa %in% names(.x)))))
  
  # ---- Land mammals and land birds: presence per cell at each grain; separate cache ----
  # grain_endotherms: analysis column, range file, and species-name field.
  # Species are read and rasterized in batches of grain_batch_size to limit
  # memory; the cache is written after both clades are built.
  grain_endotherms <- tibble::tribble(
    ~Taxon,        ~gpkg,          ~name_field,
    "mammal_rich", "mammals.gpkg", "sci_name",
    "bird_rich",   "birds.gpkg",   "SCINAME")
  if (!exists("grain_batch_size")) grain_batch_size <- 500
  endotherm_cache <- file.path(dirname(herp_stack_path), "presence_terra_endotherms_any_overlap_by_grain.rds")
  if (file.exists(endotherm_cache)) {
    endotherm_presence_by_grain <- readRDS(endotherm_cache)
  } else {
    endotherm_presence_by_grain <- purrr::set_names(purrr::map(grain_factors, ~ list()), grain_factors)
    for (i in seq_len(nrow(grain_endotherms))) {
      gpkg  <- file.path(range_dir, grain_endotherms$gpkg[i])
      require_file(gpkg, "0_range_rasters.sh")
      layer <- sf::st_layers(gpkg)$name[1]
      # name_col: species-name field as spelled in the range file
      fields   <- names(sf::st_read(gpkg, query = sprintf('SELECT * FROM "%s" LIMIT 1', layer), quiet = TRUE))
      name_col <- grep(paste0("^", grain_endotherms$name_field[i], "$"), fields, ignore.case = TRUE, value = TRUE)[1]
      if (is.na(name_col)) stop("No field ", grain_endotherms$name_field[i], " in ", gpkg)
      species <- sort(unique(sf::st_read(gpkg, query = sprintf('SELECT DISTINCT "%s" FROM "%s"', name_col, layer), quiet = TRUE)[[1]]))
      species <- species[!is.na(species) & nzchar(species)]
      batches <- split(species, ceiling(seq_along(species) / grain_batch_size))
      # batch_presence: presence matrices of each batch, by grain
      batch_presence <- purrr::set_names(purrr::map(grain_factors, ~ vector("list", length(batches))), grain_factors)
      for (b in seq_along(batches)) {
        cat(grain_endotherms$Taxon[i], "batch", b, "of", length(batches), "\n")
        species_sql <- paste0("'", gsub("'", "''", batches[[b]]), "'", collapse = ", ")
        polygons <- sf::st_read(gpkg, query = sprintf('SELECT * FROM "%s" WHERE "%s" IN (%s)', layer, name_col, species_sql), quiet = TRUE)
        for (f in as.character(grain_factors)) {
          batch_presence[[f]][[b]] <- species_presence_matrix(polygons, batches[[b]], name_col, grain_grids[[f]], touches = TRUE)
        }
        rm(polygons); invisible(gc())
      }
      for (f in as.character(grain_factors)) {
        endotherm_presence_by_grain[[f]][[grain_endotherms$Taxon[i]]] <- do.call(cbind, batch_presence[[f]])
      }
    }
    if (save_rasters) saveRDS(endotherm_presence_by_grain, endotherm_cache)
  }
  stopifnot(all(purrr::map_lgl(endotherm_presence_by_grain, ~ all(grain_endotherms$Taxon %in% names(.x)))))
  
  # fit_grain: E of every test taxon, land mammals, and land birds at
  # aggregation factor f
  fit_grain <- function(f) {
    grid <- grain_grids[[as.character(f)]]
    # Covariate means per grid cell; elevational SD from the mean within-cell
    # variance plus the variance of cell mean elevations
    covariates <- terra_df %>%
      dplyr::transmute(cell = terra::cellFromXY(grid, as.matrix(terra_df[, c("x", "y")])), tempC, precip, npp, elevation, elevation_sd) %>%
      dplyr::group_by(cell) %>%
      dplyr::summarize(elevation_sd = sqrt(mean(elevation_sd^2, na.rm = TRUE) + mean((elevation - mean(elevation, na.rm = TRUE))^2, na.rm = TRUE)),
                       tempC = mean(tempC, na.rm = TRUE), precip = mean(precip, na.rm = TRUE), npp = mean(npp, na.rm = TRUE), .groups = "drop") %>%
      dplyr::mutate(one_kT = to_one_kT(tempC),
                    log_precip = ifelse(is.finite(precip) & precip > 0, log(precip), NA_real_),
                    log_npp = ifelse(is.finite(npp) & npp > 0, log(npp), NA_real_))
    presence_all <- c(presence_by_grain[[as.character(f)]], endotherm_presence_by_grain[[as.character(f)]])
    purrr::imap_dfr(presence_all, function(presence, taxon) {
      richness <- Matrix::rowSums(presence)[covariates$cell]
      fit <- fit_ols("rebuilt", dplyr::mutate(covariates, log_rebuilt = ifelse(richness > 0, log(richness), NA_real_)),
                     predictors_terra, "Terrestrial", if (taxon %in% grain_endotherms$Taxon) "endo" else "ecto")
      tibble::tibble(Taxon = taxon, grain_km = 48.25 * f, E = -fit$Beta_one_kT, E_lo = -fit$one_kT_CI_high, E_hi = -fit$one_kT_CI_low,
                     n_cells = fit$n, n_species = ncol(presence))
    })
  }
  reported_E <- read_sheet("lm_terra_onekT") %>% slopes_to_E() %>% dplyr::select(Taxon, E_reported = E, n_cells_reported = n)
  stats_grain_sensitivity <- purrr::map_dfr(grain_factors, fit_grain) %>%
    dplyr::left_join(dplyr::select(bifurcation_members, Taxon, coupling), by = "Taxon") %>%
    dplyr::mutate(coupling = ifelse(Taxon %in% grain_endotherms$Taxon, "endotherm", coupling)) %>%
    dplyr::left_join(reported_E, by = "Taxon") %>%
    dplyr::mutate(E_minus_reported = E - E_reported) %>%
    dplyr::group_by(Taxon) %>% dplyr::mutate(E_change_from_base = E - E[grain_km < 50]) %>% dplyr::ungroup() %>%
    dplyr::select(Taxon, coupling, grain_km, E, E_lo, E_hi, n_cells, n_species, E_change_from_base, E_reported, n_cells_reported, E_minus_reported) %>%
    dplyr::arrange(coupling, Taxon, grain_km)
  
  # stats_grain_groups: mean E of coupled and decoupled terrestrial taxa,
  # their difference, the largest change in any test taxon's E from the
  # 48.25 km grain, and the largest change in endotherm E, per grain
  endotherm_change <- stats_grain_sensitivity %>%
    dplyr::filter(coupling == "endotherm") %>%
    dplyr::group_by(grain_km) %>%
    dplyr::summarize(max_abs_change_endotherms = max(abs(E_change_from_base)),
                     E_mammals = E[Taxon == "mammal_rich"], E_birds = E[Taxon == "bird_rich"], .groups = "drop")
  stats_grain_groups <- stats_grain_sensitivity %>%
    dplyr::filter(coupling %in% c("coupled", "decoupled")) %>%
    dplyr::group_by(grain_km) %>%
    dplyr::summarize(mean_coupled = mean(E[coupling == "coupled"]), mean_decoupled = mean(E[coupling == "decoupled"]),
                     difference = mean_coupled - mean_decoupled, min_coupled = min(E[coupling == "coupled"]),
                     max_decoupled = max(E[coupling == "decoupled"]), max_abs_change_from_base = max(abs(E_change_from_base)),
                     n_coupled = sum(coupling == "coupled"), n_decoupled = sum(coupling == "decoupled"),
                     median_cells = median(n_cells), .groups = "drop") %>%
    dplyr::left_join(endotherm_change, by = "grain_km")
  
  cat("\n===== Thermal sensitivity by grain size (any-overlap presence) =====\n")
  stats_grain_sensitivity %>% dplyr::select(Taxon, coupling, grain_km, E, E_change_from_base, n_cells, n_species, E_reported, E_minus_reported) %>%
    dplyr::mutate(dplyr::across(c(E, E_change_from_base, E_reported, E_minus_reported), ~ round(.x, 3))) %>% print(n = Inf, width = Inf)
  cat("\n===== Group means by grain size =====\n")
  print(stats_grain_groups %>% dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))), width = Inf)
  
  write_sheet("stats_grain_sensitivity", stats_grain_sensitivity)
  write_sheet("stats_grain_groups",      stats_grain_groups)
}

# ---------------------------------------------------------------
# 5.8 Activity time of coupled squamates -> sheet stats_activity_time
# ---------------------------------------------------------------
# Thermal sensitivity of richness in diurnal and nocturnal species of the
# two coupled terrestrial squamate taxa (surface-active lizards and
# surface-active snakes). Activity time is from SquamBase 1.0 (Meiri
# 2024); cathemeral, crepuscular, and unscored species are left out.
# Richness of each activity group is rebuilt from species ranges on the
# 48.25 km grid and fitted with the main-text terrestrial OLS model, on
# the cells each group occupies and on the cells where both groups of a
# taxon occur. The difference between groups is the temperature slope of
# log(diurnal richness / nocturnal richness) on the shared cells.
if (run$activity_time) {
  library(Matrix)
  if (!exists("terra_df")) terra_df <- load_terra_df()
  require_file(chen_traits_path, "Chen et al. 2025 dataset")
  require_file(squambase_path, "SquamBase 1.0 (Meiri 2024), Dryad doi:10.5061/dryad.76hdr7t3b")
  
  # plain_name: binomial with underscores as spaces, for matching across sources
  plain_name <- function(x) trimws(gsub("_", " ", x))
  
  # activity_by_species: one activity time per SquamBase species
  squambase <- readxl::read_excel(squambase_path, col_types = "text")
  stopifnot(all(c("Species name (Binomial)", "Activity time") %in% names(squambase)))
  activity_by_species <- squambase %>%
    dplyr::transmute(Species  = plain_name(`Species name (Binomial)`),
                     activity = stringr::str_to_title(trimws(`Activity time`))) %>%
    dplyr::filter(!is.na(Species)) %>%
    dplyr::distinct(Species, .keep_all = TRUE)
  
  # activity_taxa: coupled squamate taxa split by activity time
  activity_taxa <- c("exposed_lizard_rich", "exposed_snake_rich")
  if (!exists("herp_test_sets")) herp_test_sets <- herp_species_sets(readxl::read_excel(chen_traits_path))
  taxon_species <- purrr::set_names(purrr::map(activity_taxa, ~ herp_test_sets$spp[[match(.x, herp_test_sets$Taxon)]]), activity_taxa)
  
  # reptile_presence: cells-by-species presence on the 48.25 km grid, from
  # the cache of module 5.5 when present, otherwise from the range polygons
  rarefaction_cache <- file.path(dirname(herp_stack_path), "presence_pools_rarefaction.rds")
  reptile_presence <- if (file.exists(rarefaction_cache)) readRDS(rarefaction_cache)$reptiles else NULL
  if (is.null(reptile_presence)) {
    require_file(file.path(range_dir, "reptiles.gpkg"), "0_range_rasters.sh")
    reptile_polygons <- sf::st_read(file.path(range_dir, "reptiles.gpkg"), quiet = TRUE)
    reptile_presence <- species_presence_matrix(reptile_polygons, unlist(taxon_species), "Binomial", grid_terra_48km)
  }
  
  # activity_groups: one row per taxon and activity time, with the columns
  # of reptile_presence belonging to it
  mapped_activity <- activity_by_species$activity[match(plain_name(colnames(reptile_presence)), activity_by_species$Species)]
  activity_groups <- tidyr::expand_grid(Taxon = activity_taxa, activity = c("Diurnal", "Nocturnal")) %>%
    dplyr::mutate(columns = purrr::map2(Taxon, activity, function(taxon, act)
      which(colnames(reptile_presence) %in% taxon_species[[taxon]] & mapped_activity %in% act)),
      n_species = lengths(columns))
  
  # counts_activity: species of each taxon with ranges, by SquamBase activity time
  counts_activity <- purrr::map_dfr(activity_taxa, function(taxon) {
    in_taxon <- colnames(reptile_presence) %in% taxon_species[[taxon]]
    tibble::tibble(Taxon = taxon, activity = ifelse(is.na(mapped_activity[in_taxon]) | mapped_activity[in_taxon] == "Na", "Unscored", mapped_activity[in_taxon])) %>%
      dplyr::count(Taxon, activity, name = "n_species")
  })
  
  # activity_df: terrestrial cell table with log richness of each group
  terra_cells <- terra::cellFromXY(grid_terra_48km, as.matrix(terra_df[, c("x", "y")]))
  group_name  <- function(taxon, act) paste0(sub("_rich$", "", taxon), "_", tolower(act))
  activity_df <- terra_df
  for (i in seq_len(nrow(activity_groups))) {
    richness <- Matrix::rowSums(reptile_presence[, activity_groups$columns[[i]], drop = FALSE])[terra_cells]
    activity_df[[paste0("log_", group_name(activity_groups$Taxon[i], activity_groups$activity[i]))]] <- ifelse(richness > 0, log(richness), NA_real_)
  }
  
  # fit_group: E, 95% CI, and n from the terrestrial OLS model for one response column
  fit_group <- function(response, df) {
    d  <- dplyr::filter(df, dplyr::if_all(dplyr::all_of(c(predictors_terra, response)), is.finite))
    m  <- lm(reformulate(predictors_terra, response), data = d)
    ci <- confint(m)["one_kT", ]
    tibble::tibble(E = -coef(m)[["one_kT"]], E_lo = -ci[[2]], E_hi = -ci[[1]], n_cells = nobs(m))
  }
  
  # stats_activity_time: per taxon, E of diurnal and nocturnal species on
  # own cells (E_*) and shared cells (E_shared_*), and Delta_E (diurnal
  # minus nocturnal) with 95% CI on shared cells
  stats_activity_time <- purrr::map_dfr(activity_taxa, function(taxon) {
    col_d <- paste0("log_", group_name(taxon, "Diurnal")); col_n <- paste0("log_", group_name(taxon, "Nocturnal"))
    shared <- dplyr::filter(activity_df, is.finite(.data[[col_d]]), is.finite(.data[[col_n]])) %>%
      dplyr::mutate(log_ratio = .data[[col_d]] - .data[[col_n]])
    own_d <- fit_group(col_d, activity_df); own_n <- fit_group(col_n, activity_df)
    sh_d  <- fit_group(col_d, shared);      sh_n  <- fit_group(col_n, shared)
    delta <- fit_group("log_ratio", shared)
    n_spp <- function(act) activity_groups$n_species[activity_groups$Taxon == taxon & activity_groups$activity == act]
    tibble::tibble(Taxon = taxon,
                   n_species_diurnal = n_spp("Diurnal"), n_species_nocturnal = n_spp("Nocturnal"),
                   E_diurnal = own_d$E, E_diurnal_lo = own_d$E_lo, E_diurnal_hi = own_d$E_hi, n_cells_diurnal = own_d$n_cells,
                   E_nocturnal = own_n$E, E_nocturnal_lo = own_n$E_lo, E_nocturnal_hi = own_n$E_hi, n_cells_nocturnal = own_n$n_cells,
                   E_shared_diurnal = sh_d$E, E_shared_nocturnal = sh_n$E,
                   Delta_E = delta$E, Delta_E_lo = delta$E_lo, Delta_E_hi = delta$E_hi, n_cells_shared = delta$n_cells)
  })
  
  cat("\n===== Species by activity time (SquamBase) =====\n")
  print(tidyr::pivot_wider(counts_activity, names_from = activity, values_from = n_species, values_fill = 0), width = Inf)
  cat("\n===== Thermal sensitivity by activity time (Delta_E = diurnal minus nocturnal, shared cells) =====\n")
  stats_activity_time %>% dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))) %>% as.data.frame() %>% print()
  
  write_sheet("stats_activity_time", stats_activity_time)
}

# ---------------------------------------------------------------
# 5.9 Freshwater temperature window -> sheet stats_freshwater_window
# ---------------------------------------------------------------
# Lake surface temperature departs from air temperature mainly in the
# coldest and warmest climates (Armitage 2023). Aquatic snakes, turtles,
# and their contrast partners are refit with the full terrestrial OLS
# model on all cells and on cells with mean annual air temperature of
# 5-27 deg C; contrasts are the more minus the less vulnerable member.
if (run$freshwater_window) {
  if (!exists("terra_df")) terra_df <- load_terra_df()
  
  window_c     <- c(5, 27)   # mean annual air temperature window, deg C
  window_taxa  <- c("aquatic_snake_rich", "turtle_rich", "exposed_snake_rich", "squamate_rich")
  window_pairs <- tibble::tribble(
    ~contrast,                          ~more_vulnerable,      ~less_vulnerable,
    "surface-active vs aquatic snakes", "exposed_snake_rich",  "aquatic_snake_rich",
    "squamates vs turtles",             "squamate_rich",       "turtle_rich")
  
  # window_fit: E and 95% CI from the full terrestrial OLS model for one taxon
  window_fit <- function(taxon, dat) {
    response <- paste0("log_", taxon)
    cells <- dat %>%
      dplyr::select(dplyr::all_of(c(predictors_terra, response))) %>%
      tidyr::drop_na()
    fit <- lm(reformulate(predictors_terra, response), data = cells)
    ci  <- confint(fit)["one_kT", ]
    tibble::tibble(Taxon = taxon, n = nrow(cells),
                   E = -coef(fit)[["one_kT"]], E_lo = -ci[[2]], E_hi = -ci[[1]])
  }
  
  # window_cells: all cells and cells inside the temperature window
  window_cells <- list(
    all    = terra_df,
    window = dplyr::filter(terra_df, tempC >= window_c[1], tempC <= window_c[2]))
  
  # window_E: E per taxon on each cell set
  window_E <- purrr::imap_dfr(window_cells, function(dat, cell_set)
    purrr::map_dfr(window_taxa, window_fit, dat = dat) %>% dplyr::mutate(cells = cell_set)) %>%
    dplyr::select(cells, Taxon, n, E, E_lo, E_hi)
  
  # window_contrasts: Delta E per contrast on each cell set
  window_contrasts <- window_pairs %>%
    tidyr::crossing(cells = names(window_cells)) %>%
    dplyr::left_join(dplyr::select(window_E, cells, more_vulnerable = Taxon, E_more = E),
                     by = c("cells", "more_vulnerable")) %>%
    dplyr::left_join(dplyr::select(window_E, cells, less_vulnerable = Taxon, E_less = E),
                     by = c("cells", "less_vulnerable")) %>%
    dplyr::mutate(Delta_E = E_more - E_less)
  
  stats_freshwater_window <- dplyr::bind_rows(
    window_E %>% dplyr::mutate(block = "E"),
    window_contrasts %>% dplyr::mutate(block = "contrast")) %>%
    dplyr::select(block, dplyr::everything())
  
  cat("\n===== Freshwater temperature window (", window_c[1], "-", window_c[2], " deg C) =====\n", sep = "")
  window_E %>% dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))) %>% as.data.frame() %>% print()
  window_contrasts %>% dplyr::select(cells, contrast, E_more, E_less, Delta_E) %>%
    dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))) %>% as.data.frame() %>% print()
  
  write_sheet("stats_freshwater_window", stats_freshwater_window)
}

# ---------------------------------------------------------------
# 5.10 Predation on Antarctic silverfish in the Ross Sea (printed only)
# ---------------------------------------------------------------
# Share of predation on Antarctic silverfish (Pleuragramma antarcticum)
# by endothermic and ectothermic predators, calculated from the balanced
# Ross Sea food web model of Pinkerton et al. (2010, CCAMLR Science 17:
# 1-31). Each predator's silverfish consumption is its biomass (Table 5)
# times its consumption per unit biomass, Q/B (Table 5), times the
# proportion of silverfish in its diet (Table 6). Large Antarctic
# toothfish are assigned no silverfish in that model; a lower bound on
# the endotherm share adds their entire consumption to silverfish
# predation. No spatial data are read and no sheet is written.
if (run$silverfish_predation) {

  # silverfish_predators: one row per predator group that consumes silverfish.
  # biomass in gC m^-2; consumption_per_biomass (Q/B) in y^-1
  silverfish_predators <- tibble::tribble(
    ~predator,                ~thermal_group, ~biomass, ~consumption_per_biomass, ~silverfish_diet_fraction,
    "Emperor penguin",        "endotherm",    4.90e-4,  41.8,                     0.67,
    "Adelie penguin",         "endotherm",    1.23e-3,  65.9,                     0.49,
    "Flying birds",           "endotherm",    1.33e-4,  112,                      0.40,
    "Weddell seal",           "endotherm",    3.98e-4,  27.7,                     0.50,
    "Leopard seal",           "endotherm",    1.44e-4,  22.9,                     0.24,
    "Ross seal",              "endotherm",    3.52e-5,  33.0,                     0.10,
    "Minke whale",            "endotherm",    8.91e-4,  14.4,                     0.20,
    "Other baleen whales",    "endotherm",    4.65e-4,  8.32,                     0.08,
    "Orca",                   "endotherm",    4.67e-4,  10.4,                     0.53,
    "Sperm whale",            "endotherm",    8.45e-4,  5.08,                     0.10,
    "Other toothed whales",   "endotherm",    2.46e-5,  12.0,                     0.12,
    "Medium demersal fishes", "ectotherm",    9.67e-3,  1.89,                     0.15,
    "Small demersal fishes",  "ectotherm",    9.28e-2,  4.26,                     0.02,
    "Cephalopods",            "ectotherm",    4.78e-3,  15.8,                     0.03) %>%
    # silverfish_consumed: gC m^-2 y^-1
    dplyr::mutate(silverfish_consumed = biomass * consumption_per_biomass * silverfish_diet_fraction,
                  share = silverfish_consumed / sum(silverfish_consumed))

  # silverfish_predation_share: share of silverfish predation by thermal group
  silverfish_predation_share <- silverfish_predators %>%
    dplyr::group_by(thermal_group) %>%
    dplyr::summarize(silverfish_consumed = sum(silverfish_consumed), share = sum(share), .groups = "drop")

  # Check: total predation against the silverfish production consumed in
  # the model (biomass 6.44e-2 x production per biomass 1.383 x
  # ecotrophic efficiency 0.954, Table 5)
  silverfish_predation_check <- c(
    calculated = sum(silverfish_predators$silverfish_consumed),
    model      = 6.44e-2 * 1.383 * 0.954)

  # endotherm_share_toothfish_bound: endotherm share of silverfish predation
  # if the entire consumption of large Antarctic toothfish (biomass 9.45e-3
  # x Q/B 1.13, Table 5) were silverfish
  toothfish_consumption <- 9.45e-3 * 1.13
  endotherm_consumed <- sum(silverfish_predators$silverfish_consumed[silverfish_predators$thermal_group == "endotherm"])
  endotherm_share_toothfish_bound <- endotherm_consumed /
    (sum(silverfish_predators$silverfish_consumed) + toothfish_consumption)
  
  cat("\n===== Predation on Antarctic silverfish, Ross Sea model =====\n")
  silverfish_predators %>% dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame() %>% print()
  silverfish_predation_share %>% dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 3))) %>% as.data.frame() %>% print()
  print(signif(silverfish_predation_check, 3))
  cat("Endotherm share if all toothfish consumption were silverfish:",
      signif(endotherm_share_toothfish_bound, 3), "\n")
}

# ===============================================================
# Part 6. Projections
# ===============================================================
# Mammal:squamate (land) and mammal:ectothermic shark (ocean) richness
# ratios projected to 2100 under CMIP6 SSP scenarios (CESM2). The
# observed log ratio is regressed on present-day temperature alone; the
# projected anomaly (scenario mean minus the 1970-2000 historical mean)
# times that slope is added to the observed log ratio. The mammal:reptile
# ratio and the endotherm:ectotherm ratios are projected for supporting
# information. A robustness table compares the univariate slope with the
# full-model slope.
if (run$projections) {
  library(raster); library(ncdf4); library(sp)
  require_file(terra_stack_path, "3.1 compile_terra")
  require_file(marine_stack_path, "3.2 compile_marine")
  if (!exists("terra_df"))  terra_df  <- load_terra_df()
  if (!exists("marine_df")) marine_df <- load_marine_df()
  terra_stack  <- terra::rast(terra_stack_path)
  marine_stack <- terra::rast(marine_stack_path)
  stopifnot(nrow(terra_df) == terra::ncell(terra_stack))
  
  # ---- CMIP6 near-surface air temperature on the terrestrial grid ----
  # Monthly means averaged, K to deg C, 0-360 longitude rotated, projected
  # to the 48 km grid; cached after the first run
  process_cmip6_temperature <- function(file) {
    nc <- ncdf4::nc_open(file)
    lon <- ncdf4::ncvar_get(nc, "lon"); lat <- ncdf4::ncvar_get(nc, "lat")
    tas <- ncdf4::ncvar_get(nc, "tas"); ncdf4::nc_close(nc)
    mean_tas <- apply(tas, c(1, 2), mean, na.rm = TRUE) - 273.15
    r <- raster::raster(mean_tas, xmn = min(lon), xmx = max(lon), ymn = min(lat), ymx = max(lat),
                        crs = sp::CRS("+proj=longlat +datum=WGS84"))
    r <- raster::flip(raster::t(r)); raster::extent(r) <- c(0, 360, -90, 90)
    raster::projectRaster(raster::rotate(r), to = raster::raster(terra_stack[["tempC"]]), crs = crs_behrmann)
  }
  temp_layer_names <- c("ssp126_temp", "ssp245_temp", "ssp585_temp", "historical_temp", "temp_2014")
  if (file.exists(cmip6_temp_cache)) {
    cmip6_temp <- terra::rast(cmip6_temp_cache)
  } else {
    for (input_file in cmip6_temp_files) require_file(input_file, "CMIP6 download (Copernicus CDS)")
    cmip6_temp <- terra::rast(raster::stack(lapply(cmip6_temp_files, process_cmip6_temperature)))
    if (save_rasters) terra::writeRaster(cmip6_temp, cmip6_temp_cache, overwrite = TRUE)
  }
  names(cmip6_temp) <- temp_layer_names
  
  # ---- CMIP6 sea surface temperature on the marine grid ----
  # Historical file is a regular 1 degree grid subset to 1970-2000; scenario
  # files are on the curvilinear ocean grid and are rasterized from points
  process_sst_historical <- function(file, start_year = 1970, end_year = 2000) {
    nc <- ncdf4::nc_open(file)
    start_idx <- (start_year - 1850) * 12 + 1; end_idx <- (end_year - 1850 + 1) * 12
    tos <- ncdf4::ncvar_get(nc, "tos", start = c(1, 1, start_idx), count = c(-1, -1, end_idx - start_idx + 1))
    ncdf4::nc_close(nc)
    r <- raster::raster(t(apply(tos, c(1, 2), mean, na.rm = TRUE)), xmn = 0, xmx = 360, ymn = -90, ymx = 90,
                        crs = sp::CRS("+proj=longlat +datum=WGS84"))
    r <- raster::rotate(raster::flip(r, direction = "y"))
    raster::projectRaster(r, to = raster::raster(marine_stack[["sst"]]), method = "bilinear")
  }
  process_sst_scenario <- function(file) {
    nc <- ncdf4::nc_open(file)
    lon <- as.vector(ncdf4::ncvar_get(nc, "lon")); lat <- as.vector(ncdf4::ncvar_get(nc, "lat"))
    tos <- as.vector(apply(ncdf4::ncvar_get(nc, "tos"), c(1, 2), mean, na.rm = TRUE)); ncdf4::nc_close(nc)
    lon[lon > 180] <- lon[lon > 180] - 360
    ok <- is.finite(tos) & is.finite(lon) & is.finite(lat)
    pts <- data.frame(lon = lon[ok], lat = lat[ok], sst = tos[ok])
    sp::coordinates(pts) <- ~ lon + lat; sp::proj4string(pts) <- sp::CRS("+proj=longlat +datum=WGS84")
    r <- raster::rasterize(pts, raster::raster(raster::extent(-180, 180, -90, 90), res = 0.25,
                                               crs = "+proj=longlat +datum=WGS84"), field = "sst", fun = mean)
    for (i in 1:5) r <- raster::focal(r, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE, NAonly = TRUE)
    raster::projectRaster(r, to = raster::raster(marine_stack[["sst"]]), method = "bilinear")
  }
  sst_layer_names <- c("historical_sst", "ssp126_sst", "ssp245_sst", "ssp585_sst")
  if (file.exists(cmip6_sst_cache)) {
    cmip6_sst <- terra::rast(cmip6_sst_cache)
  } else {
    for (input_file in cmip6_sst_files) require_file(input_file, "CMIP6 download (Copernicus CDS)")
    cmip6_sst <- terra::rast(raster::stack(
      process_sst_historical(cmip6_sst_files[["historical"]]),
      process_sst_scenario(cmip6_sst_files[["ssp126"]]),
      process_sst_scenario(cmip6_sst_files[["ssp245"]]),
      process_sst_scenario(cmip6_sst_files[["ssp585"]])))
    if (save_rasters) terra::writeRaster(cmip6_sst, cmip6_sst_cache, overwrite = TRUE)
  }
  names(cmip6_sst) <- sst_layer_names
  cmip6_sst <- terra::mask(cmip6_sst, marine_stack[["sst"]])
  
  # ---- Projected warming: mean anomaly (scenario minus 1970-2000 baseline)
  #      across the cells entering each projected ratio ----
  scenarios <- c(ssp126 = "SSP1-2.6", ssp245 = "SSP2-4.5", ssp585 = "SSP5-8.5")
  # mean_anomaly: mean of scenario minus baseline over the cells where the
  # richness ratio is finite and positive
  mean_anomaly <- function(scenario_layer, baseline_layer, ratio_layer) {
    ratio   <- terra::values(ratio_layer)[, 1]
    anomaly <- terra::values(scenario_layer - baseline_layer)[, 1]
    mean(anomaly[is.finite(ratio) & ratio > 0], na.rm = TRUE)
  }
  stopifnot(all(dim(cmip6_temp)[1:2] == dim(terra_stack)[1:2]), all(dim(cmip6_sst)[1:2] == dim(marine_stack)[1:2]))
  # stats_projection_warming: one row per scenario; land uses the
  # mammal-to-squamate cells, ocean the mammal-to-epipelagic-teleost cells
  stats_projection_warming <- tibble::tibble(
    scenario = unname(scenarios),
    land_dT_vs_1970_2000 = sapply(names(scenarios), function(s)
      mean_anomaly(cmip6_temp[[paste0(s, "_temp")]], cmip6_temp[["historical_temp"]], terra_stack[["mammal_squamate_rich"]])),
    ocean_dSST_vs_1970_2000 = sapply(names(scenarios), function(s)
      mean_anomaly(cmip6_sst[[paste0(s, "_sst")]], cmip6_sst[["historical_sst"]], marine_stack[["marine_mammal_teleost_rich"]])))
  print(stats_projection_warming)
  
  # ---- Slope robustness: univariate temperature versus full model ----
  # Partial R2 of temperature is the reduction in residual sum of squares
  # from adding temperature to the covariate-only model
  robustness_row <- function(realm, ratio_name, ratio_values, model_data, temp_var, covariates) {
    d <- model_data; d$log_ratio <- log(ratio_values)
    d <- d[complete.cases(d[, c("log_ratio", temp_var, covariates)]), ]
    m_uni <- lm(reformulate(temp_var, "log_ratio"), data = d)
    m_full <- lm(reformulate(c(temp_var, covariates), "log_ratio"), data = d)
    m_cov <- lm(reformulate(covariates, "log_ratio"), data = d)
    tibble::tibble(realm, ratio = ratio_name, n = nobs(m_full),
                   slope_temp_uni = coef(m_uni)[[temp_var]], slope_temp_full = coef(m_full)[[temp_var]],
                   r2_uni = summary(m_uni)$r.squared, r2_full = summary(m_full)$r.squared,
                   partial_r2_temp = (deviance(m_cov) - deviance(m_full)) / deviance(m_cov))
  }
  terra_covariates_c <- c("log_precip", "log_npp", "elevation_sd")
  # marine_cells_all: every marine cell in raster order (matches marine_stack)
  marine_cells_all <- readr::read_csv(marine_df_path, show_col_types = FALSE) %>%
    dplyr::mutate(log_npp_cbpm = ifelse(is.finite(npp_cbpm) & npp_cbpm > 0, log(npp_cbpm), NA_real_))
  stopifnot(nrow(marine_cells_all) == terra::ncell(marine_stack))
  stats_projection_robustness <- dplyr::bind_rows(
    robustness_row("Terrestrial", "mammal_squamate", terra::values(terra_stack[["mammal_squamate_rich"]])[, 1], terra_df, "tempC", terra_covariates_c),
    robustness_row("Terrestrial", "mammal_reptile",  terra::values(terra_stack[["mammal_reptile_rich"]])[, 1],  terra_df, "tempC", terra_covariates_c),
    robustness_row("Terrestrial", "endo_ecto",       terra::values(terra_stack[["endo_ecto_rich"]])[, 1],       terra_df, "tempC", terra_covariates_c),
    robustness_row("Marine", "mammal_teleost", terra::values(marine_stack[["marine_mammal_teleost_rich"]])[, 1], marine_cells_all, "sst", "log_npp_cbpm"),
    robustness_row("Marine", "mammal_shark",   terra::values(marine_stack[["marine_mammal_shark_rich"]])[, 1],   marine_cells_all, "sst", "log_npp_cbpm"),
    robustness_row("Marine", "endo_ecto",      terra::values(marine_stack[["marine_endo_ecto_rich"]])[, 1],      marine_cells_all, "sst", "log_npp_cbpm"))
  print(stats_projection_robustness)
  
  # ---- Projected ratios ----
  # project_ratio: observed ratio times exp(anomaly x univariate slope)
  project_ratio <- function(observed, projected_temp, baseline_temp, slope) {
    exp(log(observed) + (projected_temp - baseline_temp) * slope)
  }
  # slope_of: univariate temperature slope for one realm and ratio
  slope_of <- function(realm_name, ratio_name) {
    v <- stats_projection_robustness$slope_temp_uni[stats_projection_robustness$realm == realm_name & stats_projection_robustness$ratio == ratio_name]
    stopifnot(length(v) == 1); v
  }
  terra_ratio_layers <- c(mammal_squam = "mammal_squamate_rich", mammal_reptile = "mammal_reptile_rich", endo_ecto = "endo_ecto_rich")
  terra_ratio_slopes <- c(mammal_squam = slope_of("Terrestrial", "mammal_squamate"), mammal_reptile = slope_of("Terrestrial", "mammal_reptile"),
                          endo_ecto = slope_of("Terrestrial", "endo_ecto"))
  terra_projections <- purrr::imap(terra_ratio_layers, function(layer, nm) {
    purrr::imap(scenarios, function(label, s) {
      r <- project_ratio(terra_stack[[layer]], cmip6_temp[[paste0(s, "_temp")]], cmip6_temp[["historical_temp"]], terra_ratio_slopes[[nm]])
      names(r) <- paste0(nm, "_", s); r })
  }) %>% unlist() %>% terra::rast()
  names(terra_projections) <- sub("\\.", "_", names(terra_projections))
  marine_ratio_layers <- c(mammal_teleost = "marine_mammal_teleost_rich", mammal_shark = "marine_mammal_shark_rich", marine_endo_ecto = "marine_endo_ecto_rich")
  marine_ratio_slopes <- c(mammal_teleost = slope_of("Marine", "mammal_teleost"), mammal_shark = slope_of("Marine", "mammal_shark"),
                           marine_endo_ecto = slope_of("Marine", "endo_ecto"))
  marine_projections <- purrr::imap(marine_ratio_layers, function(layer, nm) {
    purrr::imap(scenarios, function(label, s) {
      r <- project_ratio(marine_stack[[layer]], cmip6_sst[[paste0(s, "_sst")]], cmip6_sst[["historical_sst"]], marine_ratio_slopes[[nm]])
      names(r) <- paste0(nm, "_", s); r })
  }) %>% unlist() %>% terra::rast()
  names(marine_projections) <- sub("\\.", "_", names(marine_projections))
  
  # terra_proj_stack, marine_proj_stack: analysis stacks with CMIP6 fields and projections
  terra_proj_stack  <- c(terra_stack, cmip6_temp, terra_projections)
  marine_proj_stack <- c(marine_stack, cmip6_sst, marine_projections)
  if (save_rasters) {
    terra::writeRaster(terra_proj_stack, sub("\\.tif$", "_with_proj.tif", terra_stack_path), overwrite = TRUE)
    terra::writeRaster(marine_proj_stack, sub("\\.tif$", "_with_proj.tif", marine_stack_path), overwrite = TRUE)
  }
  
  # ---- Ratio statistics per layer: percent mammal-dominant, geometric mean and SD ----
  ratio_stats <- function(r) {
    v <- terra::values(r)[, 1]; v <- v[is.finite(v) & v > 0]
    tibble::tibble(layer = names(r), percent_mammal_dominant = 100 * mean(v > 1),
                   geometric_mean = exp(mean(log(v))), geometric_sd = exp(sd(log(v))), n_cells = length(v))
  }
  stats_projection_ratios <- dplyr::bind_rows(
    purrr::map_dfr(c("mammal_squamate_rich", "mammal_reptile_rich", "endo_ecto_rich", names(terra_projections)), ~ ratio_stats(terra_proj_stack[[.x]])) %>% dplyr::mutate(realm = "Terrestrial"),
    purrr::map_dfr(c("marine_mammal_teleost_rich", "marine_mammal_shark_rich", "marine_endo_ecto_rich", names(marine_projections)), ~ ratio_stats(marine_proj_stack[[.x]])) %>% dplyr::mutate(realm = "Marine")) %>%
    dplyr::select(realm, dplyr::everything())
  print(stats_projection_ratios, n = Inf)
  
  # ---- Fold change in relative ectotherm richness: present geometric mean
  #      ratio divided by the projected ratio, per realm and scenario ----
  fold_change_row <- function(realm, present_layer, projection_prefix) {
    present <- stats_projection_ratios$geometric_mean[stats_projection_ratios$layer == present_layer]
    purrr::map_dfr(names(scenarios), function(s) {
      projected <- stats_projection_ratios$geometric_mean[stats_projection_ratios$layer == paste0(projection_prefix, "_", s)]
      tibble::tibble(realm, scenario = scenarios[[s]], ratio_present = present, ratio_projected = projected,
                     fold_change_toward_ectotherms = present / projected)
    })
  }
  stats_projection_fold_change <- dplyr::bind_rows(
    fold_change_row("Terrestrial", "mammal_squamate_rich",       "mammal_squam"),
    fold_change_row("Marine",      "marine_mammal_teleost_rich", "mammal_teleost"))
  cat("\n===== Manuscript values: projected shift toward ectotherms =====\n")
  print(stats_projection_fold_change %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3))))
  
  # ---- Terrestrial projection by present temperature ----
  # The mammal-to-squamate ratio declines with temperature up to about
  # projection_split_temp and varies little above it (9.1b). The share of
  # cells where mammals outnumber squamates and the fold change toward
  # ectotherms are reported for all land cells and for cells below, and at
  # or above, that temperature
  projection_split_temp <- 20   # mean annual temperature, deg C
  split_groups <- c(paste("below", projection_split_temp, "C"), paste(projection_split_temp, "C and above"))
  # land_projection_cells: one row per land cell with the present and
  # projected mammal-to-squamate ratio
  land_projection_cells <- tibble::as_tibble(terra::as.data.frame(
    terra_proj_stack[[c("tempC", "mammal_squamate_rich", paste0("mammal_squam_", names(scenarios)))]], na.rm = FALSE)) %>%
    dplyr::filter(dplyr::if_all(dplyr::everything(), is.finite), mammal_squamate_rich > 0) %>%
    dplyr::mutate(temperature_group = ifelse(tempC < projection_split_temp, split_groups[1], split_groups[2]))
  # stats_projection_by_temp: one row per temperature group and scenario
  stats_projection_by_temp <- purrr::map_dfr(c("all land", split_groups), function(group) {
    group_cells <- if (group == "all land") land_projection_cells else dplyr::filter(land_projection_cells, temperature_group == group)
    present_mean <- exp(mean(log(group_cells$mammal_squamate_rich)))
    group_size <- tibble::tibble(temperature_group = group, n_cells = nrow(group_cells),
                                 percent_of_land_cells = 100 * nrow(group_cells) / nrow(land_projection_cells))
    dplyr::bind_rows(
      dplyr::mutate(group_size, scenario = "present",
                    percent_mammal_dominant = 100 * mean(group_cells$mammal_squamate_rich > 1),
                    fold_change_toward_ectotherms = NA_real_),
      purrr::map_dfr(names(scenarios), function(s) {
        projected <- group_cells[[paste0("mammal_squam_", s)]]
        dplyr::mutate(group_size, scenario = scenarios[[s]],
                      percent_mammal_dominant = 100 * mean(projected > 1),
                      fold_change_toward_ectotherms = present_mean / exp(mean(log(projected))))
      }))
  })
  print(stats_projection_by_temp, n = Inf, width = Inf)
  
  write_sheet("stats_projection_by_temp",     stats_projection_by_temp)
  write_sheet("stats_projection_fold_change", stats_projection_fold_change)
  write_sheet("stats_projection_warming",    stats_projection_warming)
  write_sheet("stats_projection_robustness", stats_projection_robustness)
  write_sheet("stats_projection_ratios",     stats_projection_ratios)
  rm(marine_cells_all)
}

# ===============================================================
# Parts 7-8. Figures: shared setup
# ===============================================================
if (run$fig_main || run$fig_supp) {
  library(ggplot2); library(ggnewscale); library(ggrepel); library(patchwork)
  library(colorspace); library(egg); library(grid); library(gridExtra); library(ggrastr)
  library(rasterVis); library(latticeExtra); library(raster)
  
  # theme_plot: shared ggplot theme (no gridlines, black axis text and ticks,
  # boxed panel); legend = FALSE hides the legend
  theme_plot <- function(legend = TRUE) {
    ggplot2::theme(
      panel.grid = element_blank(), aspect.ratio = .75,
      axis.text = element_text(size = 18, color = "black"),
      axis.ticks.length = unit(0.2, "cm"), axis.ticks = element_line(color = "black"),
      axis.title = element_text(size = 18),
      axis.title.y = element_text(margin = margin(r = 10)),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.x.top = element_text(margin = margin(b = 5)),
      plot.title = element_text(size = 18, face = "plain", hjust = 0.5),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.background = element_blank(), strip.background = element_blank(),
      legend.text = element_text(size = 15), legend.title = element_text(size = 18),
      legend.position = if (legend) "right" else "none",
      text = element_text(family = "Helvetica"))
  }
  
  # col_br: ColorBrewer RdBu diverging palette (blue = low, red = high)
  col_br <- rev(c("#67001f", "#b2182b", "#d6604d", "#f4a582", "#fddbc7",
                  "#f7f7f7", "#d1e5f0", "#92c5de", "#4393c3", "#2166ac", "#053061"))
  # col_br2: 100-step extension of the RdBu palette, dark blue to dark red,
  # used for ratio maps centered on 1
  col_br2 <- c(
    "#08306B", "#0A306D", "#0C3070", "#0F3172", "#113175", "#143177", "#16327A", "#19327C", "#1B327F", "#1E3381",
    "#203384", "#233487", "#253489", "#28348C", "#2A358E", "#2D3591", "#2F3593", "#333996", "#37409A", "#3B489E",
    "#3F4FA1", "#4356A5", "#475DA9", "#4B64AC", "#4F6CB0", "#5373B3", "#577AB7", "#5B81BB", "#5F88BE", "#6390C2",
    "#6797C6", "#6B9EC9", "#6FA5CD", "#74ADD1", "#7BB1D3", "#83B5D5", "#8BBAD7", "#93BEDA", "#9BC3DC", "#A3C7DE",
    "#ABCCE1", "#B3D0E3", "#BBD5E5", "#C3D9E8", "#CBDEEA", "#D3E2EC", "#DBE7EE", "#E3EBF1", "#EBF0F3", "#F3F4F5",
    "#F6F2F1", "#F6EAE6", "#F6E2DB", "#F6D9D0", "#F6D1C5", "#F6C8BA", "#F5C0B0", "#F5B8A5", "#F5AF9A", "#F5A78F",
    "#F59F84", "#F49679", "#F48E6E", "#F48663", "#F47D58", "#F4754D", "#F36C42", "#EF6641", "#EA5F3F", "#E5593D",
    "#E0523B", "#DC4B3A", "#D74538", "#D23E36", "#CD3834", "#C83133", "#C42A31", "#BF242F", "#BA1D2D", "#B5172C",
    "#B0102A", "#AC0928", "#A70326", "#A30025", "#9F0023", "#9B0022", "#970020", "#94001F", "#90001D", "#8C001C",
    "#88001A", "#850019", "#810017", "#7D0016", "#790014", "#760013", "#720011", "#6E0010", "#6A000E", "#67000D")
  
  # ocean_sp, ocean_sp_i: map outlines (sp) from the ocean polygons in 0.2;
  # ocean_sp_i adds minor islands, used for marine maps
  ocean_sp   <- as(ocean_polygons,         "Spatial")
  ocean_sp_i <- as(ocean_polygons_islands, "Spatial")
  
  # log2_key_labels: key labels for log2 positions (2^x, or 1/2^|x| below 1)
  log2_key_labels <- function(positions) {
    sapply(positions, function(x) {
      if (x >= 1) as.character(round(2^x, 0)) else {
        f <- as.integer(2^(abs(x))); if (f == 1) "1" else paste0("1/", f)
      }
    })
  }
  
  # plot_land_log: log2 land map with a color key and ocean outline (drawn)
  plot_land_log <- function(raster, color = col_br, breaks = 99, z_limits = NULL, num_labels = 6, maxpixels = raster::ncell(raster)) {
    log_raster <- log2(raster); log_raster[!is.finite(log_raster[])] <- NA
    if (is.null(z_limits)) z_limits <- range(log_raster[], na.rm = TRUE)
    at_values <- seq(z_limits[1], z_limits[2], length.out = breaks)
    pretty_indices <- pretty(at_values, n = num_labels)
    colorkey <- list(at = at_values, labels = list(at = pretty_indices, labels = log2_key_labels(pretty_indices)))
    color_ramp <- grDevices::colorRampPalette(color)(length(at_values))
    raster_plot <- rasterVis::levelplot(log_raster, col.regions = color_ramp, at = at_values, colorkey = colorkey,
                                        maxpixels = maxpixels, xlab = NULL, ylab = NULL,
                                        scales = list(x = list(draw = FALSE), y = list(draw = FALSE)),
                                        par.settings = list(layout.heights = list(top.padding = 0, bottom.padding = 0)),
                                        margin = FALSE)
    raster_plot <- raster_plot + latticeExtra::layer(sp::sp.polygons(ocean_sp, col = "black", fill = NA, lwd = 0.5))
    print(raster_plot)
  }
  
  # build_log_plot: transparent log2 land map without a key, plus the
  # matching key, so land and marine maps can be overlaid
  build_log_plot <- function(r, color = col_br, breaks = 99, z_limits = NULL, num_labels = 6, maxpixels = raster::ncell(r)) {
    if (inherits(r, "SpatRaster")) r <- raster::raster(r)
    log_r <- log2(r); log_r[!is.finite(log_r[])] <- NA
    if (is.null(z_limits)) z_limits <- range(log_r[], na.rm = TRUE)
    at_values <- seq(z_limits[1], z_limits[2], length.out = breaks)
    pretty_indices <- pretty(at_values, n = num_labels)
    col_ramp <- grDevices::colorRampPalette(color)(length(at_values))
    ps <- list(layout.heights = list(top.padding = 0, bottom.padding = 0),
               panel.background = list(col = "transparent"), plot.background = list(col = "transparent"),
               strip.background = list(col = "transparent"))
    p <- rasterVis::levelplot(log_r, col.regions = col_ramp, at = at_values, colorkey = FALSE, maxpixels = maxpixels,
                              xlab = NULL, ylab = NULL, scales = list(x = list(draw = FALSE), y = list(draw = FALSE)),
                              par.settings = ps, margin = FALSE)
    key <- list(at = at_values, col = col_ramp, labels = list(at = pretty_indices, labels = log2_key_labels(pretty_indices), rot = 0))
    list(plot = p, key = key)
  }
  
  # build_log_plot_marine: as build_log_plot for marine maps, with room for
  # keys on both sides and the ocean outline including minor islands
  build_log_plot_marine <- function(r, color = col_br, breaks = 99, z_limits = NULL, num_labels = 6, maxpixels = raster::ncell(r)) {
    if (inherits(r, "SpatRaster")) r <- raster::raster(r)
    log_r <- log2(r); log_r[!is.finite(log_r[])] <- NA
    if (is.null(z_limits)) z_limits <- range(log_r[], na.rm = TRUE)
    at_values <- seq(z_limits[1], z_limits[2], length.out = breaks)
    pretty_indices <- pretty(at_values, n = num_labels)
    col_ramp <- grDevices::colorRampPalette(color)(length(at_values))
    ps <- list(layout.heights = list(top.padding = 0, bottom.padding = 0),
               layout.widths  = list(left.padding = 0.2, axis.left = 0, ylab.left = 0, key.left = 3.5, key.right = 3.5, right.padding = 0.2),
               panel.background = list(col = "transparent"), plot.background = list(col = "transparent"),
               strip.background = list(col = "transparent"))
    p <- rasterVis::levelplot(log_r, col.regions = col_ramp, at = at_values, colorkey = FALSE, maxpixels = maxpixels,
                              xlab = NULL, ylab = NULL, scales = list(x = list(draw = FALSE), y = list(draw = FALSE)),
                              par.settings = ps, margin = FALSE) +
      latticeExtra::layer(sp::sp.polygons(ocean_sp_i, col = "black", fill = NA, lwd = 0.7))
    key <- list(at = at_values, col = col_ramp, labels = list(at = pretty_indices, labels = log2_key_labels(pretty_indices), rot = 0))
    list(plot = p, key = key)
  }
  
  # Figures are written to fig_dir only when save_figures is TRUE; nothing
  # is drawn on screen
  if (!exists("save_figures")) save_figures <- FALSE
  if (!save_figures) message("Figures are built but not written: set save_figures <- TRUE to write PDFs to ", fig_dir)
  # fig_estimator: slope sheets used for the main figures (lm, gls, or bym)
  if (!exists("fig_estimator")) fig_estimator <- "lm"
  
  # save_pdf: ggplot with fixed panel size to PDF
  save_pdf <- function(p, file, w_cm = 11.8, h_cm = 8.5, ...) {
    if (!save_figures) return(invisible(NULL))
    g <- egg::set_panel_size(p, width = grid::unit(w_cm, "cm"), height = grid::unit(h_cm, "cm"))
    pdf(file.path(fig_dir, file), ...); grid::grid.newpage(); grid::grid.draw(g); dev.off()
  }
  # save_lattice: lattice map to PDF
  save_lattice <- function(p, file, width = 12, height = 6) {
    if (!save_figures) return(invisible(NULL))
    pdf(file.path(fig_dir, file), width = width, height = height); print(p); dev.off()
  }
  
  # Group palette: coupled, decoupled, endotherm, plant
  group_colors <- c(coupled = "navy", decoupled = "skyblue2", endotherm = "#CD2626", plant = "palegreen3")
  coupling_fills <- c(coupled = "#C9CFF0", decoupled = "#C5E4F5")
  ratio_label <- expression(frac("Endotherm Richness", "Ectotherm Richness"))
  
  # Slope tables for the chosen estimator, as E with CI, joined to
  # membership; BYM2 fits with an unidentified temperature slope are left
  # out (drop_unidentified)
  read_estimator_E <- function(estimator) {
    purrr::map_dfr(c(Terrestrial = "terra", Coastal = "coastal", Oceanic = "oceanic"), function(zone) {
      sheet <- paste0(estimator, "_", zone, "_onekT")
      read_sheet(sheet) %>%
        drop_unidentified() %>%
        { if ("range_km" %in% names(.)) dplyr::filter(., range_km == 250) else . } %>%
        slopes_to_E()
    }, .id = "Realm")
  }
  fig_E <- read_estimator_E(fig_estimator) %>%
    dplyr::select(-dplyr::any_of("coupling")) %>%
    dplyr::left_join(bifurcation_members, by = c("Taxon", "Realm"))
  
  # Two-line display labels for in-panel text
  wrap_label <- function(x) sub(" ", "\n", x)
  
  # Analysis tables and stacks
  if (!exists("terra_df"))  terra_df  <- load_terra_df()
  if (!exists("marine_df")) marine_df <- load_marine_df()
  require_file(terra_stack_path, "3.1 compile_terra"); require_file(marine_stack_path, "3.2 compile_marine")
  terra_stack  <- terra::rast(terra_stack_path)
  marine_stack <- terra::rast(marine_stack_path)
  # Terrestrial stack extended to the marine extent so maps overlay
  terra_stack_map <- terra::extend(terra_stack, terra::ext(marine_stack))
  
  # overlay_map: land and marine lattice layers with left (marine) and right (land) keys
  overlay_map <- function(land, marine, title = NULL) {
    p <- land$plot + latticeExtra::as.layer(marine$plot)
    marine$key$space <- "left"; marine$key$labels$side <- "left"; marine$key$labels$rot <- 0
    marine$key$labels$cex <- 1.5; marine$key$tck <- 1; marine$key$width <- 2
    land$key$space <- "right"; land$key$labels$rot <- 0; land$key$labels$cex <- 1.5; land$key$tck <- 1; land$key$width <- 2
    p$legend <- list(left = list(fun = "draw.colorkey", args = list(key = marine$key, draw = FALSE)),
                     right = list(fun = "draw.colorkey", args = list(key = land$key, draw = FALSE)))
    if (!is.null(title)) p <- update(p, main = list(title, cex = 2))
    p
  }
  
  # max_abs_log4: largest absolute log base 4 ratio across the given layers
  # of a stack
  max_abs_log4 <- function(stack, layers) {
    max(sapply(layers, function(layer) {
      v <- terra::values(stack[[layer]])[, 1]
      max(abs(log2(v[is.finite(v) & v > 0]) / 2))
    }))
  }
  
  # ratio_layer_map: log base 4 map (log2 / 2) of a ratio raster on color
  # limits z_limits, cropped to map_extent; cells without a finite ratio are
  # blank; ocean outline (with minor islands) on the marine layer
  ratio_layer_map <- function(r, z_limits, map_extent, marine = FALSE, breaks = 99) {
    r <- raster::raster(terra::crop(r, map_extent))
    log_r <- log2(r) / 2; log_r[!is.finite(log_r[])] <- NA
    at_values <- seq(z_limits[1], z_limits[2], length.out = breaks)
    col_ramp <- grDevices::colorRampPalette(col_br2)(length(at_values))
    ps <- list(layout.heights = list(top.padding = 0, bottom.padding = 0, key.axis.padding = 0, axis.top = 0,
                                     axis.bottom = 0, axis.xlab.padding = 0, xlab.key.padding = 0, key.sub.padding = 0),
               panel.background = list(col = "transparent"), plot.background = list(col = "transparent"))
    p <- rasterVis::levelplot(log_r, col.regions = col_ramp, at = at_values, colorkey = FALSE,
                              maxpixels = raster::ncell(r), xlab = NULL, ylab = NULL, margin = FALSE,
                              scales = list(draw = FALSE), par.settings = ps)
    if (marine) p <- p + latticeExtra::layer(sp::sp.polygons(ocean_sp_i, col = "black", fill = NA, lwd = 0.7))
    list(plot = p, at = at_values, col = col_ramp)
  }
  
  # ratio_key: color key labeled at every whole power of 4 within the
  # limits (1/4^n ... 1 ... 4^n); side gives the margin ("left" or "right")
  # and the label side
  ratio_key <- function(at_values, col_ramp, z_limits, side) {
    key_at <- seq(ceiling(z_limits[1]), floor(z_limits[2]), by = 1)
    key_labels <- ifelse(key_at >= 0, as.character(4^key_at), paste0("1/", 4^abs(key_at)))
    list(at = at_values, col = col_ramp, space = side, tck = 1, width = 2,
         labels = list(at = key_at, labels = key_labels, cex = 1.5, side = side, rot = 0))
  }
  
  # ratio_overlay_map: land and ocean ratio rasters overlaid on shared color
  # limits z_limits; ocean key at left, land key at right; title in plain type
  ratio_overlay_map <- function(land_ratio, ocean_ratio, z_limits, map_extent, title) {
    land  <- ratio_layer_map(land_ratio,  z_limits, map_extent)
    ocean <- ratio_layer_map(ocean_ratio, z_limits, map_extent, marine = TRUE)
    p <- land$plot + latticeExtra::as.layer(ocean$plot)
    p$legend <- list(
      left  = list(fun = "draw.colorkey", args = list(key = ratio_key(ocean$at, ocean$col, z_limits, "left"), draw = FALSE)),
      right = list(fun = "draw.colorkey", args = list(key = ratio_key(land$at,  land$col,  z_limits, "right"), draw = FALSE)))
    update(p, main = list(title, cex = 2, font = 1))
  }
  
  # draw_stacked_maps: lattice maps stacked in one column under a bold main title
  draw_stacked_maps <- function(maps, title) {
    gridExtra::grid.arrange(grobs = maps, ncol = 1,
                            top = grid::textGrob(title, gp = grid::gpar(fontsize = 24, fontface = "bold")))
  }
  
  # save_stacked_maps: stacked maps to PDF
  save_stacked_maps <- function(maps, title, file, width = 12, height = 17) {
    if (!save_figures) return(invisible(NULL))
    pdf(file.path(fig_dir, file), width = width, height = height); draw_stacked_maps(maps, title); dev.off()
  }
  
  # Axis with 1/kT reversed and degrees C on top
  axis_one_kT <- function(breaks = c(45, 43, 41, 39, 37), temp_breaks = c(-10, 0, 10, 20, 30),
                          temp_name = "Mean Annual Temperature (ºC)") {
    scale_x_reverse(name = expression("1/kT (eV"^-1*")"), breaks = breaks,
                    sec.axis = sec_axis(transform = ~ to_celsius(.), name = temp_name, breaks = temp_breaks))
  }
  
  # ---- Paired-contrast figure (Fig. 3) ----
  counts_species <- if ("counts_species" %in% readxl::excel_sheets(xlsx_path)) read_sheet("counts_species") else NULL
  
  # add_species_count: "(n = ...)" appended to a label when a count exists
  add_species_count <- function(label) {
    if (is.null(counts_species)) return(label)
    n <- counts_species$n_species[match(label, counts_species$label)]
    ifelse(is.na(n), label, sprintf("%s (n = %s)", label, formatC(n, format = "d", big.mark = ",")))
  }
  
  # contrast_plot_df: one row per pair member, with display order and
  # subgroup; labels carry the species count from sheet counts_species
  contrast_plot_df <- function(tbl) {
    dplyr::bind_rows(
      tbl %>% dplyr::transmute(pair_id, Comparison, Realm, Section, subgroup, coupling = "coupled",   label = add_species_count(label_coupled), E = E_coupled, E_lo = E_lo_coupled, E_hi = E_hi_coupled),
      tbl %>% dplyr::transmute(pair_id, Comparison, Realm, Section, subgroup, coupling = "decoupled", label = add_species_count(label_decoupled),  E = E_decoupled,  E_lo = E_lo_decoupled,  E_hi = E_hi_decoupled))
  }
  panel_order <- list(
    within  = c("Surface-active snakes vs Venomous snakes", "Surface-active snakes vs Fossorial snakes",
                "Surface-active snakes vs Aquatic snakes", "Surface-active lizards vs Semifossorial lizards",
                "Oceanic epipelagic teleosts vs Deep-sea teleosts", "Coastal pelagic sharks vs Coastal benthic sharks",
                "Coastal pelagic teleosts vs Coastal benthic teleosts"),
    between = c("Terrestrial ectotherms vs Vascular plants", "Squamates vs Turtles", "Reptiles vs Amphibians", "Coastal sharks vs Coastal rays"))
  realm_fill   <- c(Marine = "#EBEEF7", Terrestrial = "#F3F9F4")
  realm_border <- c(Marine = "#dbe2f2", Terrestrial = "#e7f2e7")
  realm_text   <- c(Marine = "#2771a8", Terrestrial = "#147f7a")
  
  # contrast_layout: layout of the contrast figure (x in units of E, y in rows)
  contrast_layout <- list(
    bar_extend_left    = 0.75,  # realm bar width left of the panel (decoupled labels)
    bar_extend_right   = 0.66,  # realm bar width right of the panel (coupled labels)
    realm_label_x      = 0.14,  # left edge of the realm labels (Q10 = 1.2)
    header_offset      = 0.35,  # "Decoupled" and "Coupled" headers above the top bar
    top_axis_gap       = 0.08,  # gap between the top bar and the Q10 axis (within-clade panel)
    bottom_axis_gap    = 0.08,  # gap between the bottom bar and the E axis (between-clade panel)
    within_bottom_gap  = 0.10,  # gap below the within-clade bars
    between_top_gap    = 0.10,  # gap above the between-clade bars
    between_title_drop = -6,    # points; negative moves the between-clade title toward its bars
    panel_gap_pt       = 10,    # points of white space between the two panels
    outer_margin_pt    = 2,     # points of white space above the top title
    bottom_margin_pt   = -6,    # points below the E axis title; negative offsets the text descender space
    panel_width_cm     = 13.25, # panel width; sets the side margins to the width of the realm bars
    label_clearance    = 0.05,  # a label moves outward when its point is this close to the panel edge
    # row_gap_above: extra space (rows) above a named row
    row_gap_above        = c("Terrestrial ectotherms vs Vascular plants" = 0.45,
                             "Oceanic epipelagic teleosts vs Deep-sea teleosts" = 0.2),
    # subgroup_label_raise: rows by which the subgroup label of a named row is lifted above it
    subgroup_label_raise = c("Terrestrial ectotherms vs Vascular plants" = 0.50))
  
  # contrast_panel: dumbbell panel for one section (within or between
  # clade); returns the plot and its height in rows (span). The top panel
  # carries the Q10 axis, realm labels, and group headers; the bottom panel
  # carries the E axis.
  contrast_panel <- function(df, order, title, x_label, x_limits = c(0.1, 1.1), top_panel = TRUE,
                             realm_gap = 1, block_top_pad = 0.5, subgroup_offset = 0, layout = contrast_layout) {
    df <- df %>% dplyr::mutate(Comparison = factor(Comparison, levels = order), Realm = ifelse(Realm == "Terrestrial", "Terrestrial", "Marine"))
    realm_by_level <- df %>% dplyr::distinct(Comparison, Realm) %>% dplyr::arrange(Comparison) %>% dplyr::pull(Realm)
    # gaps: space added below each row, from a change of realm or a named row gap
    realm_gaps <- c(0, (realm_by_level[-1] != realm_by_level[-length(realm_by_level)]) * realm_gap)
    named_gaps <- c(0, dplyr::coalesce(unname(layout$row_gap_above[order[-length(order)]]), 0))
    pos <- tibble::tibble(Comparison = factor(order, levels = order), Realm = realm_by_level,
                          y_pos = seq_along(order) + cumsum(realm_gaps + named_gaps))
    # label_x: label position beside the panel edge, moved outward where a
    # point lies within label_clearance of the edge
    df <- dplyr::left_join(df, dplyr::select(pos, Comparison, y_pos), by = "Comparison") %>%
      dplyr::mutate(label_x = ifelse(coupling == "decoupled", pmin(x_limits[1] - 0.02, E - layout$label_clearance),
                                     pmax(x_limits[2] + 0.02, E + layout$label_clearance)))
    blocks <- pos %>% dplyr::group_by(Realm) %>% dplyr::summarize(ymin = min(y_pos) - 0.5, ymax = max(y_pos) + block_top_pad, .groups = "drop")
    # subgroups: top row of each subgroup within each realm, with its label height
    subgroups <- df %>% dplyr::distinct(Comparison, subgroup, Realm, y_pos) %>% dplyr::arrange(Comparison) %>%
      dplyr::filter(subgroup != dplyr::lead(subgroup, default = "") | Realm != dplyr::lead(Realm, default = "")) %>%
      dplyr::mutate(label_y = y_pos + subgroup_offset + dplyr::coalesce(unname(layout$subgroup_label_raise[as.character(Comparison)]), 0))
    bars_top <- max(blocks$ymax); bars_bottom <- min(blocks$ymin)
    # side_margins: left and right plot margins (cm) equal to the realm bar width outside the panel
    cm_per_E <- layout$panel_width_cm / (diff(x_limits) * 1.1)  # panel spans x_limits plus the default 5% expansion on each side
    side_margins <- (c(layout$bar_extend_left, layout$bar_extend_right) - 0.05 * diff(x_limits)) * cm_per_E
    cm_per_pt <- 2.54 / 72.27
    y_limits <- if (top_panel) c(bars_bottom - layout$within_bottom_gap, bars_top + layout$top_axis_gap) else
      c(bars_bottom - layout$bottom_axis_gap, bars_top + layout$between_top_gap)
    p <- ggplot() +
      geom_rect(data = blocks, aes(ymin = ymin, ymax = ymax), xmin = x_limits[1] - layout$bar_extend_left, xmax = x_limits[2] + layout$bar_extend_right,
                fill = realm_fill[blocks$Realm], color = realm_border[blocks$Realm], linewidth = 0.7) +
      geom_line(data = df, aes(E, y_pos, group = Comparison), color = "#c8c8c8", linewidth = 0.8) +
      geom_errorbarh(data = df, aes(xmin = E_lo, xmax = E_hi, y = y_pos, color = coupling), height = 0, linewidth = 1.2) +
      geom_point(data = df, aes(E, y_pos, fill = coupling), shape = 21, color = "black", size = 8) +
      geom_errorbarh(data = df, aes(xmin = E_lo, xmax = E_hi, y = y_pos), color = "white", height = 0, linewidth = 0.6) +
      geom_text(data = dplyr::filter(df, coupling == "decoupled"), aes(x = label_x, y = y_pos, label = label), hjust = 1, size = 4.5) +
      geom_text(data = dplyr::filter(df, coupling == "coupled"),   aes(x = label_x, y = y_pos, label = label), hjust = 0, size = 4.5) +
      scale_color_manual(values = c(coupled = "#1a3a6b", decoupled = "#7fc7e8"), guide = "none") +
      scale_fill_manual(values = c(coupled = "#1a3a6b", decoupled = "#7fc7e8"), guide = "none") +
      scale_x_continuous(breaks = c(0.2, 0.4, 0.6, 0.8, 1.0),
                         sec.axis = sec_axis(~ E_to_Q10(.), name = expression(italic(Q)[10]~"(at 20"*degree*"C)"), breaks = c(1.2, 1.5, 2, 2.5, 3, 3.5))) +
      scale_y_continuous(breaks = NULL, expand = expansion(0)) +
      labs(x = x_label, y = NULL, title = title) +
      coord_cartesian(xlim = x_limits, ylim = y_limits, clip = "off") +
      theme_minimal() +
      theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5, margin = margin(b = if (top_panel) 5.5 else layout$between_title_drop)),
            axis.text.y = element_blank(), axis.text.x = element_text(size = 16, color = "black"),
            axis.title.x = element_text(size = 20, color = "black"), axis.ticks.x = element_line(color = "black"),
            panel.grid = element_blank(), axis.line.x = element_line(color = "black"),
            plot.margin = margin((if (top_panel) layout$outer_margin_pt else layout$panel_gap_pt) * cm_per_pt, side_margins[2],
                                 (if (top_panel) 0 else layout$bottom_margin_pt) * cm_per_pt, side_margins[1], unit = "cm"), legend.position = "none") +
      annotate("text", x = x_limits[1] - layout$bar_extend_left + 0.03, y = subgroups$label_y, label = subgroups$subgroup,
               hjust = 0, size = 5, fontface = "italic")
    if (top_panel) {
      realm_lab <- pos %>% dplyr::group_by(Realm) %>% dplyr::summarize(y = max(y_pos) + subgroup_offset, .groups = "drop")
      p <- p + annotate("text", x = layout$realm_label_x, y = realm_lab$y, label = realm_lab$Realm, hjust = 0, size = 5.5, color = realm_text[realm_lab$Realm]) +
        annotate("text", x = x_limits[1] - 0.36, y = bars_top + layout$header_offset, label = "Decoupled", size = 7, fontface = "bold", color = "#6ba5cc") +
        annotate("text", x = x_limits[2] + 0.36, y = bars_top + layout$header_offset, label = "Coupled",   size = 7, fontface = "bold", color = "#1a3a6b") +
        theme(axis.text.x.bottom = element_blank(), axis.title.x.bottom = element_blank(), axis.line.x.bottom = element_blank(), axis.ticks.x.bottom = element_blank())
    } else {
      p <- p + theme(axis.text.x.top = element_blank(), axis.title.x.top = element_blank(), axis.line.x.top = element_blank(), axis.ticks.x.top = element_blank())
    }
    list(plot = p, span = diff(y_limits))
  }
  
  # contrast_figure: within-clade panel (pA) over between-clade panel (pB);
  # suffix and suffix_between are appended to the two panel titles
  contrast_figure <- function(tbl, x_label, suffix = "", suffix_between = suffix, x_limits = c(0.1, 1.1)) {
    df <- contrast_plot_df(tbl)
    within_order <- panel_order$within[panel_order$within %in% df$Comparison]
    pA <- contrast_panel(dplyr::filter(df, Section == "within"),  within_order,  paste0("Within-Clade Contrasts", suffix),  x_label, x_limits = x_limits,
                         top_panel = TRUE, realm_gap = 0.7, block_top_pad = 1, subgroup_offset = 0.55)
    pB <- contrast_panel(dplyr::filter(df, Section == "between"), panel_order$between, paste0("Between-Clade Contrasts", suffix_between), x_label, x_limits = x_limits,
                         top_panel = FALSE, realm_gap = 0.2)
    list(pA = pA, pB = pB)
  }
  # save_contrast_pdf: page sized to the figure plus a border of border_in inches
  save_contrast_pdf <- function(cf, file, panel_width_cm = contrast_layout$panel_width_cm, row_height_cm = 1.2, border_in = 0.1) {
    if (!save_figures) return(invisible(NULL))
    gA <- egg::set_panel_size(cf$pA$plot, width = unit(panel_width_cm, "cm"), height = unit(row_height_cm * cf$pA$span, "cm"))
    gB <- egg::set_panel_size(cf$pB$plot, width = unit(panel_width_cm, "cm"), height = unit(row_height_cm * cf$pB$span, "cm"))
    g <- gridExtra::gtable_rbind(gA, gB, size = "first")
    width_in  <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE) + 2 * border_in
    height_in <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE) + 2 * border_in
    pdf(file.path(fig_dir, file), width = width_in, height = height_in); grid::grid.newpage(); grid::grid.draw(g); dev.off()
  }
  
  # ---- Plotting functions for Parts 7 and 8 ----
  # equation_label: realm, log10 equation (coefficients / ln 10), and R2
  equation_label <- function(realm) {
    m <- ratio_fits[[realm]]
    sprintf("%s\n%s\nr\u00b2 = %s", realm,
            format_equation(coef(m)[[2]] / log(10), coef(m)[[1]] / log(10), 2),
            report_num(summary(m)$r.squared, 2))
  }
  # predicted_line: richness along 1/kT between the 1st and 99th percentile of
  # occupied cells, other predictors at their means
  predicted_line <- function(row, df, predictors, n_points = 200) {
    d <- df %>% dplyr::select(dplyr::all_of(c(predictors, row$Taxon))) %>% tidyr::drop_na() %>% dplyr::filter(.data[[row$Taxon]] > 0)
    one_kT_seq <- seq(quantile(d$one_kT, 0.01), quantile(d$one_kT, 0.99), length.out = n_points)
    log_pred <- row$Intercept + row$Beta_one_kT * one_kT_seq
    for (v in setdiff(predictors, "one_kT")) log_pred <- log_pred + row[[paste0("Beta_", sub("_cbpm$", "", v))]] * mean(d[[v]])
    tibble::tibble(Taxon = row$Taxon, coupling = row$coupling, one_kT = one_kT_seq, pred = exp(log_pred))
  }
  # richness_panel: richness against 1/kT with fitted lines and taxon labels (Fig. 2C, D)
  richness_panel <- function(points, lines, text, title, x_breaks, x_lim) {
    ggplot() +
      ggrastr::rasterize(geom_point(data = points, aes(one_kT, richness, fill = coupling), size = 1, shape = 21, stroke = 0.2, color = "white"), dpi = 300) +
      geom_text(data = text, aes(one_kT, pred, label = label, color = coupling), hjust = 0, vjust = 0, size = 2.8, fontface = "italic", lineheight = 0.7) +
      scale_color_manual(values = group_colors, guide = "none") +
      scale_fill_manual(values = coupling_fills, guide = "none") +
      scale_y_log10(name = "Richness", limits = c(0.6, 1000), breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1000"), expand = expansion(0)) +
      axis_one_kT(breaks = x_breaks) +
      ggnewscale::new_scale_color() +
      geom_line(data = lines, aes(one_kT, pred, group = Taxon), color = "white", linewidth = 2.2) +
      scale_color_manual(values = group_colors, guide = "none") +
      geom_line(data = lines, aes(one_kT, pred, group = Taxon, color = coupling), linewidth = 1.2) +
      theme_plot(legend = FALSE) +
      theme(plot.title = element_text(hjust = 0.5, vjust = -17, face = "bold", margin = margin(b = -15))) +
      coord_cartesian(xlim = x_lim, clip = "off") + ggtitle(title)
  }
  # t_summary: mean with t-based 95% confidence interval
  t_summary <- function(e) { n <- length(e); hw <- qt(0.975, n - 1) * sd(e) / sqrt(n)
  tibble::tibble(mean_E = mean(e), ci_lo = mean(e) - hw, ci_hi = mean(e) + hw) }
  # estimator_slopes: E with 95% CI by Taxon and Realm for one estimator
  estimator_slopes <- function(est) {
    if (est == "trunc") {
      read_sheet("stats_count_models") %>% dplyr::transmute(Realm, Taxon, E = E_trunc, E_lo = E_trunc_lo, E_hi = E_trunc_hi)
    } else read_estimator_E(est)
  }
  # estimator_panel: taxa (top) and group means (bottom) for one estimator.
  # Each taxon is labeled beside its interval, to the right unless the
  # interval ends near the right edge; taxa whose fit is confounded with the spatial field are
  # listed at the left edge
  estimator_panel <- function(est_label) {
    taxa <- dplyr::left_join(y_key, dplyr::filter(estimator_E, estimator == est_label) %>% dplyr::select(Taxon, Realm, E, E_lo, E_hi),
                             by = c("Taxon", "Realm")) %>%
      dplyr::mutate(label_right = E_hi < 0.8,
                    label_x = dplyr::case_when(is.na(E) ~ x_lims[1] + 0.02, label_right ~ E_hi + 0.03, TRUE ~ E_lo - 0.03),
                    label_hjust = ifelse(is.na(E) | label_right, 0, 1),
                    label_text = ifelse(is.na(E), paste(taxon_label, "(confounded)"), taxon_label))
    fitted <- dplyr::filter(taxa, !is.na(E))
    means <- dplyr::filter(estimator_means, estimator == est_label)
    top <- ggplot() +
      geom_errorbarh(data = fitted, aes(xmin = E_lo, xmax = E_hi, y = y, color = coupling), height = 0, linewidth = 0.7) +
      geom_point(data = fitted, aes(E, y, fill = coupling), shape = 21, size = 2.4, stroke = 0.3, color = "black") +
      geom_errorbarh(data = fitted, aes(xmin = E_lo, xmax = E_hi, y = y), color = "white", height = 0, linewidth = 0.3) +
      geom_vline(data = means, aes(xintercept = mean_E, color = coupling), linewidth = 0.6) +
      geom_text(data = taxa, aes(label_x, y, label = label_text, color = coupling, hjust = label_hjust),
                size = 2.6, fontface = "italic") +
      scale_fill_manual(values = group_colors, guide = "none") + scale_color_manual(values = group_colors, guide = "none") +
      scale_x_continuous(name = NULL) + scale_y_continuous(name = NULL, breaks = NULL, expand = expansion(add = 0.8)) +
      coord_cartesian(xlim = x_lims) +
      ggtitle(est_label) +
      theme_classic(base_size = 11) +
      theme(panel.grid = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4), axis.line = element_blank(),
            plot.title = element_text(face = "bold", size = 14, hjust = 0.5), axis.text.x = element_blank(), axis.ticks = element_blank())
    bottom <- ggplot(means, aes(mean_E, coupling, color = coupling, fill = coupling)) +
      annotate("rect", xmin = 0.6, xmax = 0.7, ymin = -Inf, ymax = Inf, fill = "gray70", alpha = 0.4) +
      geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 1.4) +
      geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), color = "white", height = 0, linewidth = 0.5) +
      geom_point(shape = 21, size = 5, stroke = 0.5, color = "black") +
      scale_fill_manual(values = group_colors, guide = "none") + scale_color_manual(values = colorspace::darken(group_colors, 0.3), guide = "none") +
      scale_x_continuous(name = "Thermal Sensitivity, E (eV)", breaks = c(0, 0.2, 0.4, 0.6, 0.7, 0.8, 1.0),
                         labels = c("0.0", "0.2", "0.4", "0.6", "", "0.8", "1.0")) +
      coord_cartesian(xlim = x_lims) +
      scale_y_discrete(name = NULL, labels = NULL) +
      theme_classic(base_size = 12) +
      theme(panel.grid = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4), axis.line = element_blank(),
            axis.ticks = element_line(color = "black"), axis.ticks.y = element_blank())
    top / bottom + patchwork::plot_layout(heights = c(3, 1))
  }
  # lat_to_m: Behrmann y coordinate (m) of a latitude
  lat_to_m <- function(lat) sf::st_coordinates(sf::st_transform(sf::st_sfc(sf::st_point(c(0, lat)), crs = 4326), crs_behrmann))[2]
  # species_n: species count for a counts_species label, comma formatted
  species_n <- function(label) {
    n <- counts_species$n_species[counts_species$label == label]
    stopifnot(length(n) == 1); format(n, big.mark = ",")
  }
  # richness_map: one clade map with its own color key; outline is the
  # ocean polygon set (islands included for marine maps)
  richness_map <- function(r, title, marine = FALSE) {
    if (inherits(r, "SpatRaster")) r <- raster::raster(r)
    log_r <- log2(r); log_r[!is.finite(log_r[])] <- NA
    z_limits <- range(log_r[], na.rm = TRUE)
    at_values <- seq(z_limits[1], z_limits[2], length.out = 99)
    label_at <- seq(ceiling(z_limits[1]), floor(z_limits[2]), by = max(1, round(diff(z_limits) / 5)))
    outline <- if (marine) ocean_sp_i else ocean_sp
    rasterVis::levelplot(log_r, col.regions = grDevices::hcl.colors(length(at_values) - 1, "viridis"), at = at_values,
                         colorkey = list(labels = list(at = label_at, labels = format(2^label_at, big.mark = ","), cex = 0.9)),
                         main = list(title, cex = 1.1), maxpixels = raster::ncell(r), xlab = NULL, ylab = NULL,
                         scales = list(x = list(draw = FALSE), y = list(draw = FALSE)), margin = FALSE,
                         par.settings = list(layout.heights = list(top.padding = 0, bottom.padding = 0))) +
      latticeExtra::layer(sp::sp.polygons(outline, col = "black", fill = NA, lwd = 0.4), data = list(outline = outline))
  }
  # arrange_maps: panels in a grid, written to fig_dir when save_figures is TRUE
  arrange_maps <- function(maps, file, ncol, width, height) {
    if (save_figures) { pdf(file.path(fig_dir, file), width = width, height = height); gridExtra::grid.arrange(grobs = maps, ncol = ncol); dev.off() }
  }
  # fit_realm_cells: cell table for a realm; fit_realm_predictors: its OLS predictors
  fit_realm_cells <- function(Realm) {
    switch(Realm, Terrestrial = terra_df,
           Coastal = dplyr::filter(marine_df, zone_coastal_01 == "coastal"),
           Oceanic = dplyr::filter(marine_df, zone_coastal_01 == "oceanic"))
  }
  fit_realm_predictors <- function(Realm) if (Realm == "Terrestrial") predictors_terra else predictors_marine
  # fit_panel_data: cells and both fits for one taxon in one realm
  fit_panel_data <- function(taxon, Realm) {
    predictors <- fit_realm_predictors(Realm)
    covariates <- setdiff(predictors, "one_kT")
    d <- fit_realm_cells(Realm) %>%
      dplyr::select(dplyr::all_of(predictors), richness = dplyr::all_of(taxon)) %>%
      dplyr::filter(dplyr::if_all(dplyr::everything(), is.finite), richness > 0) %>%
      dplyr::mutate(log_richness = log(richness))
    fit_temp <- lm(log_richness ~ one_kT, data = d)
    fit_full <- lm(reformulate(predictors, "log_richness"), data = d)
    b <- coef(fit_full)
    covariate_means <- colMeans(d[covariates])
    # adjusted: richness with each covariate moved to its mean
    covariate_shift <- as.vector(as.matrix(sweep(as.matrix(d[covariates]), 2, covariate_means)) %*% b[covariates])
    d$adjusted <- exp(d$log_richness - covariate_shift)
    # E_ci: E (negative slope on 1/kT) with its 95% CI
    E_ci <- function(fit) {
      ci <- confint(fit)["one_kT", ]
      c(E = -coef(fit)[["one_kT"]], lo = -ci[[2]], hi = -ci[[1]])
    }
    list(d = d,
         temp = list(E = E_ci(fit_temp), R2 = summary(fit_temp)$r.squared,
                     intercept = coef(fit_temp)[["(Intercept)"]], slope = coef(fit_temp)[["one_kT"]]),
         full = list(E = E_ci(fit_full), R2 = summary(fit_full)$r.squared,
                     VIF = 1 / (1 - summary(lm(reformulate(covariates, "one_kT"), data = d))$r.squared),
                     intercept = b[["(Intercept)"]] + sum(b[covariates] * covariate_means), slope = b[["one_kT"]]))
  }
  # fit_panel: one panel; fit is "temp" (bivariate) or "full" (multivariate).
  # x_limits is shared by all panels of a realm block; show_top,
  # show_bottom, and show_ylab draw the temperature axis, the 1/kT axis, and
  # the richness title only on the outer panels of the block
  fit_panel <- function(panel_data, fit, title, color, temp_name, x_limits,
                        show_top = TRUE, show_bottom = TRUE, show_ylab = TRUE) {
    d <- panel_data$d; f <- panel_data[[fit]]
    points <- tibble::tibble(one_kT = d$one_kT, y = if (fit == "temp") d$richness else d$adjusted)
    line <- tibble::tibble(one_kT = range(d$one_kT)) %>% dplyr::mutate(y = exp(f$intercept + f$slope * one_kT))
    stats_label <- paste0(sprintf("E = %.2f\n[%.2f, %.2f]\nR² = %.2f", f$E[["E"]], f$E[["lo"]], f$E[["hi"]], f$R2),
                          if (fit == "full") sprintf("\nVIF(1/kT) = %.1f", f$VIF) else "")
    hidden <- element_blank()
    ggplot(points, aes(one_kT, y)) +
      ggrastr::rasterize(geom_point(color = color, size = 0.25, stroke = 0, alpha = 0.6), dpi = 300) +
      geom_line(data = line, color = "black", linewidth = 0.4) +
      annotate("text", x = max(x_limits), y = Inf, label = stats_label, hjust = 0, vjust = 1.1,
               size = 1.9, lineheight = 0.9) +
      scale_y_log10(name = if (fit == "temp") "Richness" else "Richness (adjusted)", labels = scales::label_comma(accuracy = 1)) +
      scale_x_reverse(name = expression("1/kT (eV"^-1*")"), limits = rev(sort(x_limits)),
                      sec.axis = sec_axis(~ to_celsius(.), name = temp_name)) +
      ggtitle(title) +
      theme_classic(base_size = 7) +
      theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4), axis.line = element_blank(),
            panel.grid = element_blank(), plot.title = element_text(size = 6.5, face = "bold", hjust = 0.5, lineheight = 0.9),
            axis.title = element_text(size = 6.5), axis.text = element_text(size = 6, color = "black"), axis.ticks = element_line(color = "black"),
            axis.text.x.top    = if (show_top) element_text(size = 6, color = "black") else hidden,
            axis.title.x.top   = if (show_top) element_text(size = 6.5) else hidden,
            axis.text.x.bottom = if (show_bottom) element_text(size = 6, color = "black") else hidden,
            axis.title.x.bottom = if (show_bottom) element_text(size = 6.5) else hidden,
            axis.title.y       = if (show_ylab) element_text(size = 6.5) else hidden)
  }
  # fit_figure: two panels per taxon, two taxa per row, one letter per
  # taxon. Terrestrial and marine taxa form separate blocks that each start
  # a new row and share one 1/kT range, so the temperature axis is drawn on
  # the first row of a block, the 1/kT axis on its last row, and the
  # richness title in the first column
  fit_figure <- function(taxa, file) {
    taxa <- dplyr::mutate(taxa, letter = LETTERS[dplyr::row_number()],
                          block = ifelse(Realm == "Terrestrial", "Terrestrial", "Marine"))
    panel_data <- purrr::map2(taxa$Taxon, taxa$Realm, fit_panel_data)
    panels <- list()
    for (blk in unique(taxa$block)) {
      in_block <- which(taxa$block == blk)
      x_limits <- range(unlist(purrr::map(panel_data[in_block], ~ .x$d$one_kT)))
      temp_name <- if (blk == "Terrestrial") "Mean Annual Temperature (ºC)" else "Sea Surface Temperature (ºC)"
      n_rows <- ceiling(2 * length(in_block) / 4)
      block_panels <- list()
      for (k in seq_along(in_block)) {
        i <- in_block[k]
        for (fit in c("temp", "full")) {
          position <- length(block_panels)            # 0-based slot within the block
          row <- position %/% 4 + 1; col <- position %% 4 + 1
          # a panel is on the bottom edge if no panel sits below it in the block
          on_bottom <- row == n_rows || position + 4 >= 2 * length(in_block)
          block_panels[[length(block_panels) + 1]] <- fit_panel(
            panel_data[[i]], fit, paste0(taxa$letter[i], ". ", taxa$label[i], "\n", if (fit == "temp") "bivariate" else "multivariate"),
            taxa$color[i], temp_name, x_limits,
            show_top = row == 1, show_bottom = on_bottom, show_ylab = col == 1)
        }
      }
      # fill the last row of the block so the next block starts a new row
      while (length(block_panels) %% 4 != 0) block_panels[[length(block_panels) + 1]] <- patchwork::plot_spacer()
      panels <- c(panels, block_panels)
    }
    figure <- patchwork::wrap_plots(panels, ncol = 4)
    if (save_figures) ggsave(file.path(fig_dir, file), figure, width = 18, height = 4.2 * (length(panels) / 4), units = "cm")
    invisible(figure)
  }
  # fit_label: display name for a taxon (taxon_labels, else the taxon code)
  fit_label <- function(taxon) {
    extra_labels <- c(teleost_rich_demersal_noshreef = "Coastal demersal teleosts")
    dplyr::coalesce(unname(taxon_labels[taxon]), unname(extra_labels[taxon]), taxon)
  }
}

# ===============================================================
# Part 7. Main figures
# ===============================================================
if (run$fig_main) {
  
  # ---------------------------------------------------------------
  # 7.1 Fig. 1: endotherm-to-ectotherm richness ratio
  # ---------------------------------------------------------------
  land_limits   <- c(0.1, 190)
  marine_limits <- c(0.0024, 16)
  col_dark <- colorspace::darken(col_br, 0.5)
  
  # A. Map
  land_layer   <- build_log_plot(terra_stack_map[["endo_ecto_rich"]], z_limits = log2(land_limits))
  marine_layer <- build_log_plot_marine(raster::raster(marine_stack[["marine_endo_ecto_rich"]]), z_limits = log2(marine_limits))
  fig1a_map <- overlay_map(land_layer, marine_layer)
  save_lattice(fig1a_map, "Fig1A_map.pdf")
  
  # B. Ratio against latitude, quadratic fit per realm
  ratio_lat <- dplyr::bind_rows(
    terra_df %>% dplyr::transmute(lat = cell_latitude(terra_df), ratio = endo_ecto_rich, realm = "Terrestrial"),
    marine_df %>% dplyr::transmute(lat = cell_latitude(marine_df), ratio = marine_endo_ecto_rich, realm = "Marine")) %>%
    dplyr::filter(is.finite(lat), is.finite(ratio), ratio > 0)
  quadratic_fits <- ratio_lat %>% dplyr::group_split(realm) %>% purrr::map_dfr(function(d) {
    m <- lm(log10(ratio) ~ lat + I(lat^2), data = d)
    lat_seq <- seq(min(d$lat), max(d$lat), length.out = 400)
    tibble::tibble(realm = d$realm[1], lat = lat_seq, ratio = 10^predict(m, newdata = data.frame(lat = lat_seq)))
  })
  fig1b_latitude <- ggplot() +
    geom_point(data = dplyr::filter(ratio_lat, realm == "Terrestrial"), aes(lat, ratio, color = ratio, fill = ratio),
               shape = 21, size = 1.5, stroke = 0.2, show.legend = FALSE) +
    scale_fill_gradientn(colors = col_br, trans = "log", limits = land_limits) +
    scale_color_gradientn(colors = col_dark, trans = "log", limits = land_limits) +
    ggnewscale::new_scale_color() + ggnewscale::new_scale_fill() +
    geom_point(data = dplyr::filter(ratio_lat, realm == "Marine"), aes(lat, ratio, color = ratio, fill = ratio),
               shape = 21, size = 1.5, stroke = 0.2, show.legend = FALSE) +
    scale_fill_gradientn(colors = col_br, trans = "log", limits = marine_limits) +
    scale_color_gradientn(colors = col_dark, trans = "log", limits = marine_limits) +
    geom_line(data = quadratic_fits, aes(lat, ratio, group = realm), color = "black", linewidth = 1) +
    scale_y_continuous(name = ratio_label, trans = "log10", breaks = c(0.001, 0.01, 0.1, 1, 10, 100),
                       labels = c("0.001", "0.01", "0.1", "1", "10", "100")) +
    scale_x_continuous(name = "Latitude (º)", limits = c(-60, 75), breaks = c(-60, -30, 0, 30, 60)) +
    theme_plot(legend = FALSE)
  save_pdf(fig1b_latitude, "Fig1B_latitude.pdf")
  
  # C. Ratio against temperature, linear fit on log scale, with each
  # realm's log10 equation and R2 (same models as Part 9.1)
  # ratio_fits: temperature-only ratio models, natural-log response
  ratio_fits <- list(Terrestrial = lm(as.formula(ratio_temperature_formulas[["Terrestrial"]]), data = terra_df),
                     Marine      = lm(as.formula(ratio_temperature_formulas[["Marine"]]),      data = marine_df))
  fig1c_temperature <- ggplot() +
    geom_point(data = dplyr::filter(terra_df, is.finite(endo_ecto_rich)), aes(tempC, endo_ecto_rich, color = endo_ecto_rich, fill = endo_ecto_rich),
               shape = 21, size = 1.5, stroke = 0.15, show.legend = FALSE) +
    scale_fill_gradientn(colors = col_br, trans = "log", limits = land_limits) +
    scale_color_gradientn(colors = col_dark, trans = "log", limits = land_limits) +
    ggnewscale::new_scale_color() + ggnewscale::new_scale_fill() +
    geom_point(data = dplyr::filter(marine_df, is.finite(marine_endo_ecto_rich)), aes(sst, marine_endo_ecto_rich, color = marine_endo_ecto_rich, fill = marine_endo_ecto_rich),
               shape = 21, size = 1.5, stroke = 0.15, show.legend = FALSE) +
    scale_fill_gradientn(colors = col_br, trans = "log", limits = marine_limits) +
    scale_color_gradientn(colors = col_dark, trans = "log", limits = marine_limits) +
    geom_smooth(data = dplyr::filter(terra_df, is.finite(endo_ecto_rich)), aes(tempC, endo_ecto_rich), method = "lm", color = "black", formula = y ~ x) +
    geom_smooth(data = dplyr::filter(marine_df, is.finite(marine_endo_ecto_rich)), aes(sst, marine_endo_ecto_rich), method = "lm", color = "black", formula = y ~ x) +
    annotate("text", x = 30, y = 280,    label = equation_label("Terrestrial"), hjust = 1, vjust = 1, size = 3, lineheight = 0.9) +
    annotate("text", x = 30, y = 0.0025, label = equation_label("Marine"),      hjust = 1, vjust = 0, size = 3, lineheight = 0.9) +
    scale_y_continuous(name = ratio_label, position = "right", trans = "log10", limits = c(0.0023, 300),
                       breaks = c(0.01, 0.1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100")) +
    scale_x_continuous(name = "Mean Annual Temperature (ºC)") + theme_plot()
  save_pdf(fig1c_temperature, "Fig1C_temperature.pdf")
  
  # ---------------------------------------------------------------
  # 7.2 Fig. 2: thermal sensitivity of coupled and decoupled ectotherms
  # ---------------------------------------------------------------
  # Fitted lines are the full model at mean covariates; a representative
  # terrestrial subset is drawn to leave room for labels
  taxa_fig2c <- c("exposed_lizard_rich", "exposed_snake_rich", "semifossorial_lizard_rich",
                  "fossorial_snake_rich", "venomous_snake_rich", "aquatic_snake_rich",
                  "turtle_rich", "frog_rich", "salamander_rich")
  
  
  # A. Terrestrial
  terra_rows  <- fig_E %>% dplyr::filter(Realm == "Terrestrial", Taxon %in% taxa_fig2c)
  terra_lines <- purrr::map_dfr(seq_len(nrow(terra_rows)), ~ predicted_line(terra_rows[.x, ], terra_df, predictors_terra))
  terra_points <- terra_df %>% dplyr::select(one_kT, dplyr::all_of(taxa_fig2c)) %>%
    tidyr::pivot_longer(-one_kT, names_to = "Taxon", values_to = "richness") %>%
    dplyr::filter(is.finite(richness), richness > 0) %>%
    dplyr::inner_join(dplyr::select(terra_rows, Taxon, coupling), by = "Taxon")
  terra_text <- terra_lines %>% dplyr::group_by(Taxon) %>% dplyr::slice_min(one_kT, n = 1) %>% dplyr::ungroup() %>%
    dplyr::mutate(label = wrap_label(taxon_labels[Taxon]), one_kT = 38,
                  pred = dplyr::case_when(Taxon == "frog_rich" ~ pred * 1.8, Taxon == "exposed_snake_rich" ~ pred * 0.7, TRUE ~ pred))
  
  fig2c_terra <- richness_panel(terra_points, terra_lines, terra_text, "Terrestrial Ectotherms", c(45, 43, 41, 39, 37), c(45, 37))
  save_pdf(fig2c_terra, "Fig2C_terrestrial.pdf", 11.5, 8.5)
  
  # B. Marine, each bin in its own zone
  marine_rows <- fig_E %>% dplyr::filter(Realm %in% c("Coastal", "Oceanic"), !is.na(coupling))
  marine_lines <- purrr::map_dfr(seq_len(nrow(marine_rows)), function(i) {
    row <- marine_rows[i, ]
    predicted_line(row, dplyr::filter(marine_df, zone_coastal_01 == tolower(row$Realm)), predictors_marine)
  })
  marine_points <- marine_df %>% dplyr::select(one_kT, zone_coastal_01, dplyr::all_of(marine_rows$Taxon)) %>%
    tidyr::pivot_longer(-c(one_kT, zone_coastal_01), names_to = "Taxon", values_to = "richness") %>%
    dplyr::filter(is.finite(richness), richness > 0) %>%
    dplyr::inner_join(dplyr::transmute(marine_rows, Taxon, coupling, zone_coastal_01 = tolower(Realm)), by = c("Taxon", "zone_coastal_01"))
  marine_text <- marine_lines %>% dplyr::group_by(Taxon) %>% dplyr::slice_min(one_kT, n = 1) %>% dplyr::ungroup() %>%
    dplyr::mutate(label = taxon_labels[Taxon])
  fig2d_marine <- richness_panel(marine_points, marine_lines, marine_text, "Marine Ectotherms", c(43, 41, 39, 37), c(43, 37))
  save_pdf(fig2d_marine, "Fig2D_marine.pdf", 11.5, 8.5)
  
  # C. E per test taxon with CI, group means as vertical lines
  test_E <- fig_E %>% dplyr::semi_join(bifurcation_members, by = c("Taxon", "Realm"))
  group_E <- test_E %>% dplyr::group_by(coupling) %>%
    dplyr::summarize(n = dplyr::n(), mean_E = mean(E), se_E = sd(E) / sqrt(n),
                     ci_lo = mean_E - qt(0.975, n - 1) * se_E, ci_hi = mean_E + qt(0.975, n - 1) * se_E, .groups = "drop")
  set.seed(1)
  test_E <- test_E %>% dplyr::mutate(y = ifelse(coupling == "decoupled", runif(dplyr::n(), 1, 9), runif(dplyr::n(), -9, -1)))
  fig2e_slopes <- ggplot() +
    geom_point(data = test_E, aes(E, y, fill = coupling), shape = 21, size = 10, stroke = 0.6, color = "black") +
    geom_segment(data = group_E, aes(x = mean_E, xend = mean_E, y = -Inf, yend = Inf, color = coupling), linewidth = 1.2) +
    geom_errorbarh(data = test_E, aes(xmin = E_lo, xmax = E_hi, y = y, color = coupling), height = 0, linewidth = 1.1) +
    geom_errorbarh(data = test_E, aes(xmin = E_lo, xmax = E_hi, y = y), color = "white", height = 0, linewidth = 0.5) +
    scale_fill_manual(values = group_colors, guide = "none") +
    scale_color_manual(values = colorspace::darken(group_colors, 0.3), guide = "none") +
    scale_x_continuous(name = expression("Thermal Sensitivity, "*italic(E)*" (eV)"), breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1)) +
    scale_y_continuous(name = NULL, breaks = NULL, limits = c(-11, 11)) +
    coord_cartesian(xlim = c(-0.05, 1.05), clip = "off") +
    theme_plot(legend = FALSE) + theme(aspect.ratio = 0.4)
  save_pdf(fig2e_slopes, "Fig2E_slopes.pdf", 12.5, 5.1)
  
  # D. Group means with 95% CI against the metabolic band (0.6-0.7 eV)
  endo_E  <- fig_E %>% dplyr::semi_join(endotherm_members, by = c("Taxon", "Realm"))
  # plant_E_gls: plant E and 95% CI from GLS (250 km); neighboring cells share
  # values of the modeled richness surface, so the OLS interval is too narrow
  plant_E_gls <- read_estimator_E("gls") %>% dplyr::filter(Realm == "Terrestrial", Taxon == "plant_rich")
  group_means_fig <- dplyr::bind_rows(
    t_summary(test_E$E[test_E$coupling == "coupled"])   %>% dplyr::mutate(Group = "coupled",   label = "Coupled"),
    t_summary(test_E$E[test_E$coupling == "decoupled"]) %>% dplyr::mutate(Group = "decoupled", label = "Decoupled"),
    t_summary(endo_E$E) %>% dplyr::mutate(Group = "endotherm", label = "Endotherms"),
    tibble::tibble(mean_E = plant_E_gls$E, ci_lo = plant_E_gls$E_lo, ci_hi = plant_E_gls$E_hi, Group = "plant", label = "Vascular\nPlants")) %>%
    dplyr::mutate(Group = factor(Group, levels = c("endotherm", "plant", "decoupled", "coupled")))
  # group_label_colors: text color of the group labels
  group_label_colors <- c(coupled = "#000080", decoupled = "#7EC0EE", endotherm = "#CD2626",
                          plant = colorspace::darken("palegreen3", 0.3))
  fig2f_means <- ggplot(group_means_fig, aes(mean_E, Group)) +
    annotate("rect", xmin = 0.6, xmax = 0.7, ymin = -Inf, ymax = Inf, fill = "gray70", alpha = 0.5) +
    geom_point(aes(fill = Group), color = "black", size = 10, shape = 21, stroke = 0.6) +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi, color = Group), height = 0, linewidth = 1.1) +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), color = "white", height = 0, linewidth = 0.5) +
    geom_text(aes(x = Inf, label = label), color = group_label_colors[as.character(group_means_fig$Group)], hjust = 1.15, size = 6, lineheight = 0.85) +
    scale_fill_manual(values = group_colors, guide = "none") +
    scale_color_manual(values = colorspace::darken(group_colors, 0.3), guide = "none") +
    scale_x_continuous(name = expression("Thermal Sensitivity, "*italic(E)*" (eV)"), breaks = c(0, 0.2, 0.4, 0.6, 0.7, 0.8, 1),
                       labels = c("0.0", "0.2", "0.4", "0.6", "", "0.8", "1.0")) +
    scale_y_discrete(name = NULL, labels = NULL, position = "right") +
    coord_cartesian(xlim = c(-0.2, 1.2)) +
    theme_plot(legend = FALSE) + theme(aspect.ratio = 0.4, axis.ticks.length.y = unit(-0.2, "cm"))
  save_pdf(fig2f_means, "Fig2F_group_means.pdf", 13.25, 5.1)
  
  # ---------------------------------------------------------------
  # 7.3 Fig. 3: paired contrasts, all-cell OLS slopes
  # ---------------------------------------------------------------
  contrast_table <- if (exists("contrast_table")) contrast_table else read_sheet("stats_contrasts")
  fig3_contrasts <- contrast_figure(dplyr::filter(contrast_table, main_figure), expression("Thermal Sensitivity ("*italic(E)*")"))
  save_contrast_pdf(fig3_contrasts, paste0("Fig3_contrasts_", fig_estimator, ".pdf"))
  
  # ---------------------------------------------------------------
  # 7.4 Projection maps (Fig. 6): mammal-to-squamate (land) and
  #     mammal-to-epipelagic-teleost (ocean) richness ratios at present and
  #     at two warming levels. Warming levels are the CESM2 anomalies for
  #     2100 under SSP2-4.5 and SSP5-8.5 relative to 1970-2000 (module 6);
  #     maps show the ratio expected at each level from the present-day
  #     relationship with temperature. One log base 4 color scale centered
  #     on a ratio of 1 and spanning the data range, shared by both realms
  #     and all panels (ocean key left, land key right). Cells without a
  #     ratio are left blank.
  # ---------------------------------------------------------------
  terra_proj_path  <- sub("\\.tif$", "_with_proj.tif", terra_stack_path)
  marine_proj_path <- sub("\\.tif$", "_with_proj.tif", marine_stack_path)
  if (!exists("terra_proj_stack")) {
    if (file.exists(terra_proj_path) && file.exists(marine_proj_path)) {
      terra_proj_stack <- terra::rast(terra_proj_path); marine_proj_stack <- terra::rast(marine_proj_path)
    } else {
      warning("Projection stacks not found; run module 6 (projections) first. Projection maps skipped.")
    }
  }
  if (exists("terra_proj_stack")) {
    terra_proj_map <- terra::extend(terra_proj_stack, terra::ext(marine_proj_stack))
    # fig6_layers: land and ocean ratio layers for each panel
    fig6_layers <- list(
      present = c(land = "mammal_squamate_rich", ocean = "marine_mammal_teleost_rich"),
      ssp245  = c(land = "mammal_squam_ssp245",  ocean = "mammal_teleost_ssp245"),
      ssp585  = c(land = "mammal_squam_ssp585",  ocean = "mammal_teleost_ssp585"))
    # fig6_title: main title of the combined figure
    fig6_title <- "Mammal:Ectotherm Richness with Warming"
    
    # map_extent: full grid width, trimmed in the south to one cell below
    # the southernmost ocean cell with a ratio (Antarctica holds no ratios)
    ocean_ratio <- marine_proj_stack[[fig6_layers$present[["ocean"]]]]
    map_extent <- terra::ext(terra::xmin(ocean_ratio), terra::xmax(ocean_ratio),
                             min(terra::crds(ocean_ratio, na.rm = TRUE)[, 2]) - terra::res(ocean_ratio)[2],
                             terra::ymax(ocean_ratio))
    
    # ratio_zlim: log base 4 color limits shared by both realms and all
    # panels, symmetric around a ratio of 1 and set by the most extreme ratio
    # in either realm (widened by 0.1% so that cell is inside the limits)
    ratio_zlim <- c(-1, 1) * 1.001 * max(max_abs_log4(terra_proj_stack,  sapply(fig6_layers, `[[`, "land")),
                                         max_abs_log4(marine_proj_stack, sapply(fig6_layers, `[[`, "ocean")))
    
    # warming: mean warming across projected cells in the ocean and on land,
    # both relative to 1970-2000 (sheet stats_projection_warming)
    warming <- if ("stats_projection_warming" %in% readxl::excel_sheets(xlsx_path)) read_sheet("stats_projection_warming") else NULL
    # fig6_titles: panel titles; warming levels for the two scenarios, or the
    # scenario label when the warming sheet is absent
    fig6_titles <- c(present = "Present", ssp245 = "SSP2-4.5", ssp585 = "SSP5-8.5")
    if (!is.null(warming)) for (panel in c("ssp245", "ssp585")) {
      w <- warming[warming$scenario == fig6_titles[[panel]], ]
      fig6_titles[[panel]] <- sprintf("Ocean +%.1f\u00b0C, Land +%.1f\u00b0C", w$ocean_dSST_vs_1970_2000, w$land_dT_vs_1970_2000)
    }
    
    # fig6_maps: panels A-C (present, SSP2-4.5, SSP5-8.5)
    fig6_maps <- lapply(names(fig6_layers), function(panel) {
      ratio_overlay_map(terra_proj_map[[fig6_layers[[panel]][["land"]]]], marine_proj_stack[[fig6_layers[[panel]][["ocean"]]]],
                        ratio_zlim, map_extent, fig6_titles[[panel]])
    })
    names(fig6_maps) <- names(fig6_layers)
    
    save_lattice(fig6_maps$present, "Fig6A_present.pdf"); save_lattice(fig6_maps$ssp245, "Fig6B_ssp245.pdf"); save_lattice(fig6_maps$ssp585, "Fig6C_ssp585.pdf")
    save_stacked_maps(fig6_maps, fig6_title, "Fig6_projections.pdf", height = 14.5)
  }
}

# ===============================================================
# Part 8. Supporting figures
# ===============================================================
if (run$fig_supp) {
  
  # ---------------------------------------------------------------
  # 8.1 Estimator comparison: per-taxon E and group means under OLS, GLS,
  #     BYM2, and the zero-truncated Poisson count model (module 5.6)
  # ---------------------------------------------------------------
  sheets_present <- readxl::excel_sheets(xlsx_path)
  estimators_available <- c(lm = "OLS", gls = "GLS (250 km)", bym = "BYM2", trunc = "Truncated Poisson")[
    c(sapply(c("lm", "gls", "bym"), function(e) all(paste0(e, c("_terra", "_coastal", "_oceanic"), "_onekT") %in% sheets_present)),
      trunc = "stats_count_models" %in% sheets_present)]
  estimator_E <- purrr::imap_dfr(estimators_available, function(label, est) {
    estimator_slopes(est) %>% dplyr::select(-dplyr::any_of("coupling")) %>% dplyr::inner_join(bifurcation_members, by = c("Taxon", "Realm")) %>% dplyr::mutate(estimator = label)
  }) %>% dplyr::mutate(estimator = factor(estimator, levels = estimators_available))
  
  # y_key: one evenly spaced row per test taxon, the same in every panel;
  # decoupled taxa above coupled taxa, each group in the realm and clade
  # order of bifurcation_members
  y_key <- bifurcation_members %>%
    dplyr::mutate(group_order = match(coupling, c("decoupled", "coupled"))) %>%
    dplyr::arrange(group_order) %>%
    dplyr::mutate(y = -(dplyr::row_number() + 1.5 * (group_order - 1)), taxon_label = unname(taxon_labels[Taxon])) %>%
    dplyr::select(Taxon, Realm, coupling, y, taxon_label)
  estimator_means <- estimator_E %>% dplyr::group_by(estimator, coupling) %>%
    dplyr::summarize(n = dplyr::n(), mean_E = mean(E), se = sd(E) / sqrt(n),
                     ci_lo = mean_E - qt(0.975, n - 1) * se, ci_hi = mean_E + qt(0.975, n - 1) * se, .groups = "drop")
  # x_lims: shared display range; intervals beyond it are clipped at the panel edge, not dropped
  x_lims <- c(-0.05, 1.15)
  
  figS_estimators <- patchwork::wrap_plots(lapply(estimators_available, estimator_panel), ncol = 2)
  if (save_figures) ggsave(file.path(fig_dir, "FigS_estimators.pdf"), figS_estimators, width = 15, height = 21, units = "cm")
  
  # ---------------------------------------------------------------
  # 8.2 Ratio against elevation in the tropics and subtropics
  # ---------------------------------------------------------------
  elevation_cells <- terra_df %>% dplyr::filter(is.finite(endo_ecto_rich), y > lat_to_m(-30), y < lat_to_m(30))
  elev_limits <- range(elevation_cells$endo_ecto_rich)
  figS_elevation <- ggplot(elevation_cells, aes(elevation, endo_ecto_rich, fill = endo_ecto_rich, color = endo_ecto_rich)) +
    geom_point(shape = 21, size = 1.5, stroke = 0.2, show.legend = FALSE) +
    scale_color_gradientn(colors = colorspace::darken(col_br, 0.5), trans = "log", limits = elev_limits) +
    scale_fill_gradientn(colors = col_br, trans = "log", limits = elev_limits) +
    geom_smooth(method = "lm", color = "black", formula = y ~ x, show.legend = FALSE) +
    scale_y_continuous(name = ratio_label, position = "right", trans = "log10", limits = c(0.3, 100), breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100")) +
    scale_x_continuous(name = "Elevation (m)") + theme_plot()
  save_pdf(figS_elevation, "FigS_elevation.pdf")
  
  # ---------------------------------------------------------------
  # 8.3 Clade richness maps (supporting figures S1, S2): log2 color scale
  #     with a sequential palette; species counts from sheet counts_species
  # ---------------------------------------------------------------
  counts_species <- read_sheet("counts_species")
  
  # Fig. S2: terrestrial vertebrates. Amphibian and reptile totals include
  # caecilians and crocodilians, which are not mapped separately
  figS_terrestrial_maps <- list(
    richness_map(terra_stack[["bird_rich"]],       paste0("A. Birds (n = ", species_n("Birds"), ")")),
    richness_map(terra_stack[["mammal_rich"]],     paste0("B. Mammals (n = ", species_n("Mammals"), ")")),
    richness_map(terra_stack[["amphibian_rich"]],  paste0("C. Amphibians (n = ", species_n("Amphibians"), ")")),
    richness_map(terra_stack[["reptile_rich"]],    paste0("D. Reptiles (n = ", species_n("Reptiles"), ")")),
    richness_map(terra_stack[["frog_rich"]],       paste0("E. Frogs (n = ", species_n("Frogs"), ")")),
    richness_map(terra_stack[["squamate_rich"]],   paste0("F. Squamates (n = ", species_n("Squamates"), ")")),
    richness_map(terra_stack[["salamander_rich"]], paste0("G. Salamanders (n = ", species_n("Salamanders"), ")")),
    richness_map(terra_stack[["turtle_rich"]],     paste0("H. Turtles (n = ", species_n("Turtles"), ")")))
  arrange_maps(figS_terrestrial_maps, "FigS_terrestrial_richness.pdf", ncol = 2, width = 12, height = 13)
  
  # Fig. S3: marine vertebrates
  figS_marine_maps <- list(
    richness_map(marine_stack[["teleost_rich_all"]], paste0("A. Teleosts (n = ", species_n("Teleosts"), ")"), marine = TRUE),
    richness_map(marine_stack[["shark_rich_all"]],   paste0("B. Sharks (n = ", species_n("Sharks"), ")"), marine = TRUE),
    richness_map(marine_stack[["ray_rich_all"]],     paste0("C. Rays (n = ", species_n("Rays"), ")"), marine = TRUE),
    richness_map(marine_stack[["bird_rich_all"]],    paste0("D. Seabirds (n = ", species_n("Seabirds"), ")"), marine = TRUE),
    richness_map(marine_stack[["mammal_rich_all"]],  paste0("E. Marine mammals (n = ", species_n("Marine mammals"), ")"), marine = TRUE))
  arrange_maps(figS_marine_maps, "FigS_marine_richness.pdf", ncol = 2, width = 12, height = 10)
  
  # ---------------------------------------------------------------
  # 8.4 Richness against temperature: temperature-only (bivariate) and
  #     multivariate OLS fits per taxon (supporting figures by clade, by
  #     trait, and vascular plants)
  # ---------------------------------------------------------------
  # Each taxon is shown as two panels: richness against 1/kT with the
  # temperature-only fit, and covariate-adjusted richness (partial
  # residuals, covariates held at their means) with the multivariate fit.
  # Both fits use the same cells: complete covariates and richness > 0, as
  # in the main-text slope tables. Panels report E with 95% CI, R2, and,
  # for the multivariate fit, the variance inflation factor (VIF) of 1/kT.
  
  
  
  
  
  # fit_colors: point color by group
  fit_colors <- c(coupled = "navy", decoupled = "skyblue2", demersal = "navy")
  
  # Clades: whole clades on land; teleosts and sharks in coastal and
  # oceanic cells, rays in coastal cells; navy for clades dominated by exposed taxa, light blue for
  # clades dominated by refuge-using or defended taxa
  clade_taxa <- tibble::tribble(
    ~Taxon,             ~Realm,        ~label,               ~group,
    "squamate_rich",    "Terrestrial", "Squamates",          "coupled",
    "frog_rich",        "Terrestrial", "Frogs",              "decoupled",
    "salamander_rich",  "Terrestrial", "Salamanders",        "decoupled",
    "turtle_rich",      "Terrestrial", "Turtles",            "decoupled",
    "teleost_rich_all", "Coastal",     "Teleosts, coastal",  "coupled",
    "teleost_rich_all", "Oceanic",     "Teleosts, oceanic",  "coupled",
    "shark_rich_all",   "Coastal",     "Sharks, coastal",    "coupled",
    "shark_rich_all",   "Oceanic",     "Sharks, oceanic",    "coupled",
    "ray_rich_all",     "Coastal",     "Rays, coastal",      "decoupled") %>%
    dplyr::mutate(color = unname(fit_colors[group])) %>%
    dplyr::select(Taxon, Realm, label, color)
  fit_figure(clade_taxa, "FigS_fits_clades.pdf")
  
  # Traits: the test taxa not shown as clades, with demersal teleosts (the
  # depth-matched comparison with benthic teleosts); color by coupling;
  # terrestrial and marine taxa in separate figures
  trait_taxa <- tibble::tribble(
    ~Taxon,                                ~Realm,
    "exposed_lizard_rich",                 "Terrestrial",
    "exposed_snake_rich",                  "Terrestrial",
    "venomous_snake_rich",                 "Terrestrial",
    "semifossorial_snake_rich",            "Terrestrial",
    "fossorial_snake_rich",                "Terrestrial",
    "aquatic_snake_rich",                  "Terrestrial",
    "semifossorial_lizard_rich",           "Terrestrial",
    "teleost_rich_pelagic_oceanic",        "Oceanic",
    "teleost_rich_pelagic_neritic",        "Coastal",
    "teleost_rich_benthic_noshreef",       "Coastal",
    "teleost_rich_demersal_noshreef",      "Coastal",
    "shark_rich_pelagic_neritic_noshreef", "Coastal",
    "shark_rich_benthic_noshreef",         "Coastal",
    "ray_rich_benthic_noshreef",           "Coastal") %>%
    dplyr::left_join(dplyr::select(bifurcation_members, Taxon, Realm, coupling), by = c("Taxon", "Realm")) %>%
    dplyr::mutate(coupling = dplyr::coalesce(coupling, "demersal"),
                  label = fit_label(Taxon),
                  color = unname(fit_colors[coupling])) %>%
    dplyr::select(Taxon, Realm, label, color)
  stopifnot(!anyNA(trait_taxa$color))
  # one figure per realm, each lettered from A
  fit_figure(dplyr::filter(trait_taxa, Realm == "Terrestrial"), "FigS_fits_traits_land.pdf")
  fit_figure(dplyr::filter(trait_taxa, Realm != "Terrestrial"), "FigS_fits_traits_marine.pdf")
  
  # Vascular plants: richness map (A, log2 color scale) and richness
  # against 1/kT with the temperature-only fit (B) and the partial effect
  # of temperature from the multivariate fit (C), on the 48.25 km cells
  # and model behind the reported plant E
  plant_palette <- c("#f5f5f0", "#f0e6d0", "#f6e8c3", "#f2e2b6", "#ffffcc", "#f7fcb9", "#d9f0a3", "#addd8e", "#78c679", "#41ab5d", "#238443", "#006837", "#004529")
  plant_raster <- raster::raster(terra_stack[["plant_rich"]])
  plant_data <- fit_panel_data("plant_rich", "Terrestrial")
  plants_plot <- plant_data$d
  # trim: 0.5% tails of the partial values, for display only
  trim <- quantile(plants_plot$adjusted, c(0.005, 0.995))
  # plant_y_limits, plant_y_breaks: shared y range and ticks for both panels
  plant_y_limits <- range(c(plants_plot$richness, plants_plot$adjusted[plants_plot$adjusted > trim[1] & plants_plot$adjusted < trim[2]]))
  plant_y_breaks <- c(100, 300, 1000, 3000)
  plant_axis <- scale_x_reverse(name = expression("1/kT (eV"^-1*")"), breaks = c(45, 43, 41, 39),
                                sec.axis = sec_axis(~ to_celsius(.), breaks = c(-20, -10, 0, 10, 20, 30), name = "Mean Annual Temperature (\u00baC)"))
  figS_plant_raw <- ggplot(plants_plot, aes(one_kT, richness)) +
    geom_point(shape = 21, size = 1, stroke = 0.2) + geom_smooth(method = "lm", formula = y ~ x, color = "forestgreen") +
    scale_y_log10(name = "Plant Richness", limits = plant_y_limits, breaks = plant_y_breaks, labels = scales::label_comma()) + plant_axis + theme_plot()
  figS_plant_partial <- ggplot(dplyr::filter(plants_plot, adjusted > trim[1], adjusted < trim[2]), aes(one_kT, adjusted)) +
    geom_point(shape = 21, size = 1, stroke = 0.2) + geom_smooth(method = "lm", formula = y ~ x, color = "forestgreen") +
    scale_y_log10(name = "Plant Richness (partial)", limits = plant_y_limits, breaks = plant_y_breaks, labels = scales::label_comma(), position = "right") + plant_axis + theme_plot()
  save_pdf(figS_plant_raw, "FigS_plant_raw.pdf"); save_pdf(figS_plant_partial, "FigS_plant_partial.pdf")
  if (save_figures) { pdf(file.path(fig_dir, "FigS_plant_map.pdf")); plot_land_log(plant_raster, num_labels = 4, color = plant_palette); dev.off() }
  cat("Plant E: temperature only", report_num(plant_data$temp$E[["E"]]), "; multivariate", report_num(plant_data$full$E[["E"]]),
      "; R2", report_num(plant_data$temp$R2), "and", report_num(plant_data$full$R2), "\n")
  
  # ---------------------------------------------------------------
  # 8.5 Present-day ratios mapped in Fig. 6A against temperature:
  #     mammal-to-squamate richness (land, red) and mammal-to-epipelagic-
  #     teleost richness (ocean, blue), with linear fits (solid) and
  #     generalized additive model (GAM) smooths (dashed) of the log10 ratio
  # ---------------------------------------------------------------
  # ratio_cells: cells holding both groups, land and ocean stacked; ocean
  # ratio and SST from marine_stack, the source of the projection fits
  marine_ratio_values <- terra::values(marine_stack[[c("sst", "marine_mammal_teleost_rich")]], dataframe = TRUE)
  ratio_cells <- rbind(
    data.frame(realm = "Land: mammals to squamates",            temperature = terra_df$tempC,          ratio = terra_df$mammal_squamate_rich),
    data.frame(realm = "Ocean: mammals to epipelagic teleosts", temperature = marine_ratio_values$sst, ratio = marine_ratio_values$marine_mammal_teleost_rich))
  ratio_cells <- ratio_cells[is.finite(ratio_cells$ratio) & ratio_cells$ratio > 0 & is.finite(ratio_cells$temperature), ]
  realm_colors <- c("Land: mammals to squamates" = "#CD2626", "Ocean: mammals to epipelagic teleosts" = "#2166ac")
  figS_ratio_fits <- ggplot(ratio_cells, aes(temperature, ratio, color = realm)) +
    ggrastr::rasterize(geom_point(shape = 21, size = 1, stroke = 0.2, color = "black"), dpi = 300) +
    geom_smooth(method = "lm", formula = y ~ x, linewidth = 1) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), linetype = "dashed", linewidth = 1) +
    scale_color_manual(values = realm_colors) +
    scale_y_continuous(name = "Mammal : Ectotherm Richness", trans = "log10",
                       breaks = c(0.01, 0.1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100")) +
    scale_x_continuous(name = "Mean Annual Temperature (\u00baC)") +
    facet_wrap(~ realm, nrow = 1, scales = "free") +
    theme_plot(legend = FALSE) + theme(strip.text = element_text(size = 16))
  if (save_figures) ggsave(file.path(fig_dir, "FigS_ratio_fits.pdf"), figS_ratio_fits, width = 30, height = 11, units = "cm")
}

# ===============================================================
# Part 9. Reported statistics
# ===============================================================
# Statistics cited in Results and Methods, in manuscript order, written
# as stats_ sheets with a combined stats_manuscript_values table.
if (run$stats) {
  library(rsq)
  if (!exists("terra_df"))  terra_df  <- load_terra_df()
  if (!exists("marine_df")) marine_df <- load_marine_df()
  
  # range_str: minimum to maximum as text
  range_str <- function(x, digits = 2) paste(report_num(range(x), digits), collapse = " to ")
  
  # slope_row: temperature slope per degree C in log10 units, CI, intercept,
  # R2, thermal range, and fold change across the range
  slope_row <- function(model, temp_col, label, realm) {
    slope_ln <- coef(model)[[temp_col]]; ci_ln <- confint(model)[temp_col, ]
    span <- diff(range(model$model[[temp_col]]))
    tibble::tibble(Realm = realm, Model = label,
                   Slope_log10C = slope_ln / log(10),
                   CI_low_log10 = ci_ln[[1]] / log(10), CI_high_log10 = ci_ln[[2]] / log(10),
                   Intercept_log10 = coef(model)[["(Intercept)"]] / log(10),
                   R2 = summary(model)$r.squared, Temp_range = span,
                   Fold_change = exp(abs(slope_ln) * span), n = nobs(model))
  }
  
  # fit_global: lm whose call holds the data symbol so rsq.partial can refit
  fit_global <- function(formula_text, df_name) {
    f <- as.formula(formula_text, env = globalenv())
    eval(bquote(lm(.(f), data = .(as.name(df_name)))), envir = globalenv())
  }
  
  # partial_r2_row: adjusted partial R2 of each predictor
  partial_r2_row <- function(model, realm) {
    p <- suppressWarnings(rsq::rsq.partial(model, adj = TRUE))
    tibble::tibble(Realm = realm, Predictor = p$variable, Partial_R2 = p$partial.rsq)
  }
  
  # pull_value: one field of one row matched on Realm and a key column
  pull_value <- function(df, realm, key, field, key_col = "Model") {
    df[[field]][df$Realm == realm & df[[key_col]] == key]
  }
  
  # ---- 9.1 Endotherm-to-ectotherm ratio versus temperature (Fig. 1) ----
  # Univariate (figure lines) and multivariate (Results text); marine
  # models pool zones with zone as a covariate.
  terra_covariates  <- "log_precip + log_npp + elevation_sd"
  marine_covariates <- "log_npp_cbpm + zone_coastal_01"
  
  lm_terra_temp  <- fit_global(ratio_temperature_formulas[["Terrestrial"]], "terra_df")
  lm_terra_full  <- fit_global(paste("log_endo_ecto_rich ~ tempC +", terra_covariates), "terra_df")
  lm_marine_temp <- fit_global(ratio_temperature_formulas[["Marine"]], "marine_df")
  lm_marine_full <- fit_global(paste("log_marine_endo_ecto_rich ~ sst +", marine_covariates), "marine_df")
  
  ratio_tempC_table <- dplyr::bind_rows(
    slope_row(lm_terra_temp,  "tempC", "Temperature only", "Terrestrial"),
    slope_row(lm_terra_full,  "tempC", "Multivariate",     "Terrestrial"),
    slope_row(lm_marine_temp, "sst",   "Temperature only", "Marine"),
    slope_row(lm_marine_full, "sst",   "Multivariate",     "Marine"))
  
  partial_r2_ratio <- dplyr::bind_rows(partial_r2_row(lm_terra_full, "Terrestrial"),
                                       partial_r2_row(lm_marine_full, "Marine"))
  
  manuscript_values_ratio <- tibble::tribble(
    ~Quantity,                        ~Group,        ~Value,
    "fold change over thermal range", "Terrestrial", pull_value(ratio_tempC_table, "Terrestrial", "Temperature only", "Fold_change"),
    "thermal range (deg C)",          "Terrestrial", pull_value(ratio_tempC_table, "Terrestrial", "Temperature only", "Temp_range"),
    "fold change over thermal range", "Marine",      pull_value(ratio_tempC_table, "Marine", "Temperature only", "Fold_change"),
    "thermal range (deg C)",          "Marine",      pull_value(ratio_tempC_table, "Marine", "Temperature only", "Temp_range"),
    "slope, temperature only",        "Terrestrial", pull_value(ratio_tempC_table, "Terrestrial", "Temperature only", "Slope_log10C"),
    "slope, temperature only",        "Marine",      pull_value(ratio_tempC_table, "Marine", "Temperature only", "Slope_log10C"),
    "R2, temperature only",           "Terrestrial", pull_value(ratio_tempC_table, "Terrestrial", "Temperature only", "R2"),
    "R2, temperature only",           "Marine",      pull_value(ratio_tempC_table, "Marine", "Temperature only", "R2"),
    "slope, multivariate",            "Terrestrial", pull_value(ratio_tempC_table, "Terrestrial", "Multivariate", "Slope_log10C"),
    "slope, multivariate",            "Marine",      pull_value(ratio_tempC_table, "Marine", "Multivariate", "Slope_log10C"),
    "partial R2, temperature",        "Terrestrial", pull_value(partial_r2_ratio, "Terrestrial", "tempC", "Partial_R2", "Predictor"),
    "partial R2, temperature",        "Marine",      pull_value(partial_r2_ratio, "Marine", "sst", "Partial_R2", "Predictor"),
    "partial R2, productivity",       "Terrestrial", pull_value(partial_r2_ratio, "Terrestrial", "log_npp", "Partial_R2", "Predictor"),
    "partial R2, productivity",       "Marine",      pull_value(partial_r2_ratio, "Marine", "log_npp_cbpm", "Partial_R2", "Predictor"))
  
  # ---- 9.1b Cells without ectotherms and linearity of the ratio (Methods) ----
  # ratio_count_cells: cells holding endotherms, with ectotherm richness set
  # to zero where ectotherms are absent. These cells have no defined ratio
  # and are absent from the ratio models above
  ratio_count_cells <- dplyr::bind_rows(
    dplyr::transmute(terra_df,  Realm = "Terrestrial", endotherm_richness = endo_rich,        ectotherm_richness = ecto_rich,        temperature = tempC),
    dplyr::transmute(marine_df, Realm = "Marine",      endotherm_richness = marine_endo_rich, ectotherm_richness = marine_ecto_rich, temperature = sst)) %>%
    dplyr::filter(is.finite(endotherm_richness), endotherm_richness > 0, is.finite(temperature)) %>%
    dplyr::mutate(ectotherm_richness = ifelse(is.finite(ectotherm_richness), ectotherm_richness, 0),
                  ectotherms_absent = ectotherm_richness == 0)
  
  # count_model_slope: quasibinomial model of ectotherm versus endotherm
  # species per cell on temperature, which retains cells without
  # ectotherms. The logit slope is the change in ln(ectotherm/endotherm)
  # per degree C; returned as the change in log10(endotherm/ectotherm)
  count_model_slope <- function(count_cells) {
    m <- glm(cbind(round(ectotherm_richness), round(endotherm_richness)) ~ temperature, family = quasibinomial, data = count_cells)
    -coef(m)[["temperature"]] / log(10)
  }
  # ratio_zero_cells: number and temperature of cells without ectotherms,
  # and the count-model slope without and with those cells
  ratio_zero_cells <- purrr::map_dfr(c("Terrestrial", "Marine"), function(realm) {
    realm_count_cells <- dplyr::filter(ratio_count_cells, Realm == realm)
    absent_cells <- dplyr::filter(realm_count_cells, ectotherms_absent)
    slope_with_ectotherms <- count_model_slope(dplyr::filter(realm_count_cells, !ectotherms_absent))
    slope_all_cells <- count_model_slope(realm_count_cells)
    tibble::tibble(Realm = realm, n_cells_with_endotherms = nrow(realm_count_cells),
                   n_cells_without_ectotherms = nrow(absent_cells),
                   percent_without_ectotherms = 100 * nrow(absent_cells) / nrow(realm_count_cells),
                   median_temperature_without_ectotherms = if (nrow(absent_cells)) median(absent_cells$temperature) else NA_real_,
                   count_slope_log10C_with_ectotherms = slope_with_ectotherms,
                   count_slope_log10C_all_cells = slope_all_cells,
                   percent_change_in_slope = 100 * (slope_all_cells - slope_with_ectotherms) / slope_with_ectotherms)
  })
  cat("\n===== Cells with endotherms but no ectotherms =====\n")
  print(ratio_zero_cells, width = Inf)
  
  # ratio_band_slopes: temperature slope of a log10 richness ratio across all
  # temperatures and within 10 degree C bands, with the covariates of the
  # multivariate ratio models; a covariate constant within a band is dropped
  ratio_band_slopes <- function(df, ratio_col, temp_col, covariates, realm) {
    ratio_cells <- df[is.finite(df[[ratio_col]]) & df[[ratio_col]] > 0 & is.finite(df[[temp_col]]), ]
    ratio_cells$log10_ratio <- log10(ratio_cells[[ratio_col]])
    ratio_cells$temperature_band <- cut(ratio_cells[[temp_col]], breaks = c(-Inf, 10, 20, Inf),
                                        labels = c("below 10 C", "10 to 20 C", "above 20 C"))
    purrr::map_dfr(c("all temperatures", levels(ratio_cells$temperature_band)), function(band) {
      band_cells <- if (band == "all temperatures") ratio_cells else ratio_cells[ratio_cells$temperature_band == band, ]
      varying <- covariates[vapply(covariates, function(v) dplyr::n_distinct(band_cells[[v]], na.rm = TRUE) > 1, logical(1))]
      m <- lm(reformulate(c(temp_col, varying), "log10_ratio"), data = band_cells)
      ci <- confint(m)[temp_col, ]
      tibble::tibble(Realm = realm, Ratio = ratio_col, Temperature_band = band,
                     Slope_log10C = coef(m)[[temp_col]], CI_low_log10 = ci[[1]], CI_high_log10 = ci[[2]], n = nobs(m))
    })
  }
  terra_ratio_covariates  <- c("log_precip", "log_npp", "elevation_sd")
  marine_ratio_covariates <- c("log_npp_cbpm", "zone_coastal_01")
  # ratio_linearity: endotherm-to-ectotherm ratios and the two ratios used
  # in the projections (mammals to squamates, mammals to epipelagic teleosts)
  ratio_linearity <- dplyr::bind_rows(
    ratio_band_slopes(terra_df,  "endo_ecto_rich",             "tempC", terra_ratio_covariates,  "Terrestrial"),
    ratio_band_slopes(terra_df,  "mammal_squamate_rich",       "tempC", terra_ratio_covariates,  "Terrestrial"),
    ratio_band_slopes(marine_df, "marine_endo_ecto_rich",      "sst",   marine_ratio_covariates, "Marine"),
    ratio_band_slopes(marine_df, "marine_mammal_teleost_rich", "sst",   marine_ratio_covariates, "Marine"))
  cat("\n===== Ratio slope by temperature band, with covariates =====\n")
  print(ratio_linearity %>% dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)
  
  # band_slope: slope of one ratio in one temperature band
  band_slope <- function(ratio, band) with(ratio_linearity, Slope_log10C[Ratio == ratio & Temperature_band == band])
  land_zero_cells   <- dplyr::filter(ratio_zero_cells, Realm == "Terrestrial")
  marine_zero_cells <- dplyr::filter(ratio_zero_cells, Realm == "Marine")
  manuscript_values_ratio_checks <- tibble::tribble(
    ~Quantity,                                                            ~Group,        ~Value,
    "cells with endotherms but no ectotherms",                            "Terrestrial", as.character(land_zero_cells$n_cells_without_ectotherms),
    "percent of cells without ectotherms",                                "Terrestrial", report_num(land_zero_cells$percent_without_ectotherms, 2),
    "median temperature of cells without ectotherms (deg C)",             "Terrestrial", report_num(land_zero_cells$median_temperature_without_ectotherms),
    "change in count-model slope with those cells added (%)",             "Terrestrial", report_num(land_zero_cells$percent_change_in_slope, 2),
    "cells with endotherms but no ectotherms",                            "Marine",      as.character(marine_zero_cells$n_cells_without_ectotherms),
    "mammal-to-squamate ratio slope with covariates, below 10 C",         "Terrestrial", report_num(band_slope("mammal_squamate_rich", "below 10 C")),
    "mammal-to-squamate ratio slope with covariates, 10 to 20 C",         "Terrestrial", report_num(band_slope("mammal_squamate_rich", "10 to 20 C")),
    "mammal-to-squamate ratio slope with covariates, above 20 C",         "Terrestrial", report_num(band_slope("mammal_squamate_rich", "above 20 C")),
    "mammal-to-teleost ratio slope with covariates, below 10 C",          "Marine",      report_num(band_slope("marine_mammal_teleost_rich", "below 10 C")),
    "mammal-to-teleost ratio slope with covariates, 10 to 20 C",          "Marine",      report_num(band_slope("marine_mammal_teleost_rich", "10 to 20 C")),
    "mammal-to-teleost ratio slope with covariates, above 20 C",          "Marine",      report_num(band_slope("marine_mammal_teleost_rich", "above 20 C")))
  
  # ---- 9.1c Ratio against elevation, 30 S to 30 N (Results; supporting elevation figure) ----
  # log10 endotherm-to-ectotherm ratio on elevation, alone and with log NPP
  # and log precipitation; fold change is over the full elevation range of
  # the fitted cells, as for the thermal range in 9.1
  elevation_cells <- terra_df %>%
    dplyr::mutate(latitude = cell_latitude(.)) %>%
    dplyr::filter(is.finite(endo_ecto_rich), abs(latitude) < 30)
  elevation_ratio_row <- function(formula, model) {
    dat <- elevation_cells[stats::complete.cases(elevation_cells[, all.vars(formula)]), ]
    fit <- lm(formula, data = dat)
    ci  <- confint(fit)["elevation", ]
    span <- diff(range(dat$elevation))
    tibble::tibble(model = model, n_cells = nrow(dat), intercept_log10 = coef(fit)[["(Intercept)"]],
                   slope_log10_per_m = coef(fit)[["elevation"]], slope_lo = ci[[1]], slope_hi = ci[[2]],
                   R2 = summary(fit)$r.squared, elevation_range_m = span,
                   fold_change_over_range = 10^(coef(fit)[["elevation"]] * span))
  }
  elevation_ratio <- dplyr::bind_rows(
    elevation_ratio_row(log10(endo_ecto_rich) ~ elevation, "elevation only"),
    elevation_ratio_row(log10(endo_ecto_rich) ~ elevation + log_npp + log_precip, "with log NPP and log precipitation"))
  cat("\n===== Ratio against elevation, 30 S to 30 N =====\n")
  print(elevation_ratio, width = Inf)
  
  # ---- 9.2 Clade richness versus temperature (supporting figures) ----
  clade_set <- tibble::tribble(
    ~Taxon,             ~Realm,        ~Thermy, ~Clade,
    "squamate_rich",    "Terrestrial", "ecto",  "squamates",
    "frog_rich",        "Terrestrial", "ecto",  "frogs",
    "mammal_rich",      "Terrestrial", "endo",  "mammals",
    "bird_rich",        "Terrestrial", "endo",  "birds",
    "teleost_rich_all", "Marine",      "ecto",  "teleosts",
    "shark_rich_all",   "Marine",      "ecto",  "sharks",
    "ray_rich_all",     "Marine",      "ecto",  "rays",
    "mammal_rich_all",  "Marine",      "endo",  "mammals",
    "bird_rich_all",    "Marine",      "endo",  "birds")
  
  # marine_coastal_df: coastal cells of marine_df
  # coastal_only_clades: marine clades fitted in coastal cells only
  marine_coastal_df   <- dplyr::filter(marine_df, zone_coastal_01 == "coastal")
  coastal_only_clades <- "ray_rich_all"
  
  # clade_models: univariate and multivariate fits on the degree C scale;
  # marine clades pool coastal and oceanic cells with zone as a covariate,
  # except coastal_only_clades (coastal cells, no zone term)
  clade_models <- function(taxon, realm) {
    coastal_only <- taxon %in% coastal_only_clades
    temp_col <- if (realm == "Terrestrial") "tempC" else "sst"
    df_name  <- if (realm == "Terrestrial") "terra_df" else if (coastal_only) "marine_coastal_df" else "marine_df"
    covars   <- if (realm == "Terrestrial") terra_covariates else if (coastal_only) "log_npp_cbpm" else marine_covariates
    list(temp_col = temp_col,
         uni  = fit_global(paste0("log_", taxon, " ~ ", temp_col), df_name),
         mult = fit_global(paste0("log_", taxon, " ~ ", temp_col, " + ", covars), df_name))
  }
  clade_fits <- purrr::pmap(clade_set, function(Taxon, Realm, ...) clade_models(Taxon, Realm))
  
  clade_slopes <- purrr::pmap_dfr(list(clade_fits, clade_set$Realm, clade_set$Thermy, clade_set$Clade),
                                  function(fit, realm, thermy, clade) {
                                    dplyr::bind_rows(slope_row(fit$uni,  fit$temp_col, "Temperature only", realm),
                                                     slope_row(fit$mult, fit$temp_col, "Multivariate", realm)) %>%
                                      dplyr::mutate(Clade = clade, Thermy = thermy, .after = Realm)
                                  })
  mult_slopes <- dplyr::filter(clade_slopes, Model == "Multivariate")
  
  # Every ectotherm clade steeper than every endotherm clade, within realm
  realm_separation <- mult_slopes %>%
    dplyr::group_by(Realm) %>%
    dplyr::summarize(min_ecto = min(Slope_log10C[Thermy == "ecto"]),
                     max_endo = max(Slope_log10C[Thermy == "endo"]), .groups = "drop")
  stopifnot(all(realm_separation$min_ecto > realm_separation$max_endo))
  
  partial_r2_clades <- purrr::pmap_dfr(list(clade_fits, clade_set$Realm, clade_set$Thermy, clade_set$Clade),
                                       function(fit, realm, thermy, clade) {
                                         partial_r2_row(fit$mult, realm) %>% dplyr::mutate(Clade = clade, Thermy = thermy, .after = Realm)
                                       })
  strongest_predictor <- partial_r2_clades %>%
    dplyr::group_by(Realm, Clade) %>% dplyr::slice_max(Partial_R2, n = 1) %>% dplyr::ungroup()
  temp_partial <- dplyr::filter(partial_r2_clades, Predictor %in% c("tempC", "sst"))
  temp_dominant_ecto <- dplyr::filter(strongest_predictor, Thermy == "ecto", Predictor %in% c("tempC", "sst"))
  
  subset_slopes <- function(thermy, realm) {
    mult_slopes$Slope_log10C[mult_slopes$Thermy == thermy & mult_slopes$Realm == realm]
  }
  manuscript_values_clades <- tibble::tribble(
    ~Quantity,     ~Group,              ~Value,
    "slope range", "ectotherms, land",  range_str(subset_slopes("ecto", "Terrestrial")),
    "slope range", "ectotherms, ocean", range_str(subset_slopes("ecto", "Marine")),
    "slope range", "endotherms, land",  range_str(subset_slopes("endo", "Terrestrial")),
    "slope range", "endotherms, ocean", range_str(subset_slopes("endo", "Marine")),
    "partial R2 of temperature, ectotherm clades where temperature is strongest", "land",
    range_str(temp_partial$Partial_R2[temp_partial$Realm == "Terrestrial" & temp_partial$Clade %in% temp_dominant_ecto$Clade]),
    "partial R2 of temperature, ectotherm clades where temperature is strongest", "ocean",
    range_str(temp_partial$Partial_R2[temp_partial$Realm == "Marine" & temp_partial$Clade %in% temp_dominant_ecto$Clade]),
    "ectotherm clades where temperature is the strongest predictor", "both realms",
    paste(nrow(temp_dominant_ecto), "of", sum(clade_set$Thermy == "ecto")))
  
  # ---- 9.3 Slope table across estimators (Data S1) ----
  # BYM2 fits with an unidentified temperature slope are left out
  # (drop_unidentified); keep_unidentified = TRUE returns every fit.
  read_estimator <- function(prefix, estimator, keep_unidentified = FALSE) {
    purrr::map_dfr(c(Terrestrial = "terra", Coastal = "coastal", Oceanic = "oceanic"), function(zone) {
      sheet <- paste0(prefix, "_", zone, "_onekT")
      if (!sheet %in% readxl::excel_sheets(xlsx_path)) return(NULL)
      read_sheet(sheet) %>%
        { if (keep_unidentified) . else drop_unidentified(.) } %>%
        { if ("range_km" %in% names(.)) dplyr::filter(., range_km == 250) else . } %>%
        { if (!"Temperature_Only_R2" %in% names(.)) dplyr::mutate(., Temperature_Only_R2 = NA_real_, Spatial_Effects_R2 = NA_real_) else . } %>%
        dplyr::transmute(Estimator = estimator, Taxon, coupling, Thermy,
                         E = -Beta_one_kT, CI_low = -one_kT_CI_high, CI_high = -one_kT_CI_low, n,
                         Temperature_Only_R2, Spatial_Effects_R2)
    }, .id = "Realm")
  }
  slope_table_unfiltered <- dplyr::bind_rows(read_estimator("lm", "OLS", keep_unidentified = TRUE),
                                             read_estimator("gls", "GLS", keep_unidentified = TRUE),
                                             read_estimator("bym", "BYM2", keep_unidentified = TRUE))
  # truncated_poisson_slopes: zero-truncated Poisson E of the test taxa
  # (module 5.6, same cells as OLS) in the slope-table layout
  truncated_poisson_slopes <- if ("stats_count_models" %in% readxl::excel_sheets(xlsx_path)) {
    read_sheet("stats_count_models") %>%
      dplyr::semi_join(bifurcation_members, by = c("Taxon", "Realm")) %>%
      dplyr::transmute(Realm, Estimator = "Truncated Poisson", Taxon, coupling, Thermy = "ecto",
                       E = E_trunc, CI_low = E_trunc_lo, CI_high = E_trunc_hi, n = n_positive)
  } else NULL
  slope_table_all <- dplyr::bind_rows(read_estimator("lm", "OLS"),
                                      read_estimator("gls", "GLS"),
                                      read_estimator("bym", "BYM2"),
                                      truncated_poisson_slopes) %>%
    dplyr::select(-Temperature_Only_R2, -Spatial_Effects_R2)
  stopifnot(all(slope_table_all$CI_low <= slope_table_all$CI_high, na.rm = TRUE))
  ols_slopes <- dplyr::filter(slope_table_all, Estimator == "OLS")
  cat("\n===== BYM2 fits excluded as unidentified, all taxa =====\n")
  slope_table_unfiltered %>%
    dplyr::filter(Estimator == "BYM2", !is.na(Temperature_Only_R2), Temperature_Only_R2 < 0) %>%
    dplyr::select(Realm, Taxon, Thermy, E, Temperature_Only_R2, Spatial_Effects_R2) %>%
    dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))) %>% print(n = Inf, width = Inf)
  
  # slope_identification: every fit of the test taxa under each estimator
  # with the variance in log richness removed by its temperature effect
  # (temperature_term_r2; for BYM2 the value stored with the fit, for OLS
  # and GLS computed from the slope and the fitted cells) and, for BYM2,
  # the variance of the spatial field relative to that of log richness
  # (the field and the fixed effects can offset, so it can exceed 1).
  # identified is FALSE where the temperature effect raises the variance;
  # only BYM2 fits are excluded on it, since OLS and GLS have no spatial
  # field to offset the slope.
  realm_cells <- function(realm) {
    if (realm == "Terrestrial") list(df = terra_df, predictors = predictors_terra) else
      list(df = dplyr::filter(marine_df, zone_coastal_01 == tolower(realm)), predictors = predictors_marine)
  }
  slope_identification <- slope_table_unfiltered %>%
    dplyr::select(-coupling) %>%
    dplyr::inner_join(bifurcation_members, by = c("Taxon", "Realm")) %>%
    dplyr::mutate(temperature_term_R2 = purrr::pmap_dbl(list(Taxon, Realm, E, Estimator, Temperature_Only_R2),
                                                        function(taxon, realm, E, estimator, stored) {
                                                          if (estimator == "BYM2") return(stored)
                                                          cells <- realm_cells(realm)
                                                          temperature_term_r2(taxon, -E, cells$df, cells$predictors)
                                                        }),
                  identified = is.na(temperature_term_R2) | temperature_term_R2 >= 0) %>%
    dplyr::transmute(Estimator, Realm, Taxon, coupling, E, CI_low, CI_high, n, temperature_term_R2,
                     spatial_field_variance_ratio = Spatial_Effects_R2, identified) %>%
    dplyr::arrange(Estimator, identified, temperature_term_R2)
  cat("\n===== Identification of the temperature slope =====\n")
  print(dplyr::count(slope_identification, Estimator, identified))
  print(dplyr::filter(slope_identification, !identified) %>% dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))), n = Inf, width = Inf)
  
  # ---- 9.4 Aggregate taxa on the 1/kT scale (Data S1) ----
  # fit_E_row: E with covariates (95% CI, R2, cells) and E from temperature
  # alone (with the coastal-oceanic term where present), on the same cells
  fit_E_row <- function(taxon, df_name, predictors, label, realm) {
    response <- paste0("log_", taxon)
    df <- get(df_name, envir = globalenv()) %>%
      dplyr::select(dplyr::all_of(c(response, predictors))) %>% tidyr::drop_na()
    m <- lm(reformulate(predictors, response), data = df)
    m_temp <- lm(reformulate(intersect(predictors, c("one_kT", "zone_coastal_01")), response), data = df)
    ci <- confint(m)["one_kT", ]
    tibble::tibble(Realm = realm, Taxon = label, E = -coef(m)[["one_kT"]],
                   CI_low = -ci[[2]], CI_high = -ci[[1]], R2 = summary(m)$r.squared, n = nobs(m),
                   E_temp_only = -coef(m_temp)[["one_kT"]])
  }
  marine_preds_zone <- c("one_kT", "log_npp_cbpm", "zone_coastal_01")
  aggregate_E_table <- dplyr::bind_rows(
    fit_E_row("ecto_rich",        "terra_df",  predictors_terra,  "ectotherms", "Terrestrial"),
    fit_E_row("endo_rich",        "terra_df",  predictors_terra,  "endotherms", "Terrestrial"),
    fit_E_row("squamate_rich",    "terra_df",  predictors_terra,  "squamates",  "Terrestrial"),
    fit_E_row("frog_rich",        "terra_df",  predictors_terra,  "frogs",      "Terrestrial"),
    fit_E_row("mammal_rich",      "terra_df",  predictors_terra,  "mammals",    "Terrestrial"),
    fit_E_row("bird_rich",        "terra_df",  predictors_terra,  "birds",      "Terrestrial"),
    fit_E_row("marine_ecto_rich", "marine_df", marine_preds_zone, "ectotherms", "Marine"),
    fit_E_row("marine_endo_rich", "marine_df", marine_preds_zone, "endotherms", "Marine"),
    fit_E_row("teleost_rich_all", "marine_df", marine_preds_zone, "teleosts",   "Marine"),
    fit_E_row("shark_rich_all",   "marine_df", marine_preds_zone, "sharks",     "Marine"),
    fit_E_row("ray_rich_all",     "marine_coastal_df", predictors_marine, "rays, coastal cells", "Marine"),
    fit_E_row("mammal_rich_all",  "marine_df", marine_preds_zone, "mammals",    "Marine"),
    fit_E_row("bird_rich_all",    "marine_df", marine_preds_zone, "birds",      "Marine"))
  
  # ---- 9.5 Bifurcation test (Fig. 2) ----
  stopifnot(nrow(dplyr::semi_join(ols_slopes, bifurcation_members, by = c("Taxon", "Realm"))) == nrow(bifurcation_members),
            nrow(dplyr::semi_join(ols_slopes, endotherm_members, by = c("Taxon", "Realm"))) == nrow(endotherm_members))
  
  # group_mean: mean E, t-based 95% CI, range, n for one member set and estimator
  group_mean <- function(members, label, estimator) {
    e <- slope_table_all %>% dplyr::filter(Estimator == estimator) %>%
      dplyr::semi_join(members, by = c("Taxon", "Realm")) %>% dplyr::pull(E)
    if (length(e) < 2) return(NULL)
    hw <- qt(0.975, length(e) - 1) * sd(e) / sqrt(length(e))
    tibble::tibble(Estimator = estimator, Group = label, Mean_E = mean(e),
                   CI_low = mean(e) - hw, CI_high = mean(e) + hw,
                   Range_low = min(e), Range_high = max(e), n = length(e))
  }
  group_means <- purrr::map_dfr(unique(slope_table_all$Estimator), function(est) dplyr::bind_rows(
    group_mean(dplyr::filter(bifurcation_members, coupling == "coupled"),   "Coupled",    est),
    group_mean(dplyr::filter(bifurcation_members, coupling == "decoupled"), "Decoupled",  est),
    group_mean(endotherm_members, "Endotherms", est)))
  
  # bifurcation_E: OLS E of the test taxa with coupling and realm
  bifurcation_E <- dplyr::inner_join(dplyr::select(ols_slopes, -coupling), bifurcation_members, by = c("Taxon", "Realm"))
  
  # group_contrast: group means, difference, Welch t-test p
  group_contrast <- function(df) {
    coupled <- df$E[df$coupling == "coupled"]; decoupled <- df$E[df$coupling == "decoupled"]
    tibble::tibble(mean_coupled = mean(coupled), mean_decoupled = mean(decoupled),
                   difference = mean(coupled) - mean(decoupled),
                   p_welch = t.test(coupled, decoupled)$p.value,
                   n_coupled = length(coupled), n_decoupled = length(decoupled))
  }
  contrast_full <- group_contrast(bifurcation_E) %>%
    dplyr::mutate(dropped_taxon = "none", dropped_group = NA_character_, .before = 1)
  leave_one_out <- purrr::map_dfr(seq_len(nrow(bifurcation_E)), function(i) {
    group_contrast(bifurcation_E[-i, ]) %>%
      dplyr::mutate(dropped_taxon = bifurcation_E$Taxon[i], dropped_group = bifurcation_E$coupling[i], .before = 1)
  })
  loo_table <- dplyr::bind_rows(contrast_full, leave_one_out)
  loo_group_means <- tibble::tibble(
    Group = c("Coupled", "Decoupled"),
    Full_mean = c(contrast_full$mean_coupled, contrast_full$mean_decoupled),
    LOO_min = c(min(leave_one_out$mean_coupled), min(leave_one_out$mean_decoupled)),
    LOO_max = c(max(leave_one_out$mean_coupled), max(leave_one_out$mean_decoupled)))
  
  # permutation_test: exact test of the coupled minus decoupled mean E
  # against every assignment of the coupled labels; the stratified version
  # permutes labels within realm only
  permutation_test <- function(taxa_E, stratified = FALSE) {
    observed <- mean(taxa_E$E[taxa_E$coupling == "coupled"]) - mean(taxa_E$E[taxa_E$coupling == "decoupled"])
    strata <- if (stratified) split(seq_len(nrow(taxa_E)), taxa_E$Realm) else list(seq_len(nrow(taxa_E)))
    choices <- lapply(strata, function(idx) {
      k <- sum(taxa_E$coupling[idx] == "coupled")
      if (k == 0 || k == length(idx)) return(list(idx[taxa_E$coupling[idx] == "coupled"]))
      asplit(combn(idx, k), 2)
    })
    grid <- expand.grid(lapply(choices, seq_along))
    null_diffs <- apply(grid, 1, function(row) {
      coupled_idx <- unlist(Map(function(ch, i) ch[[i]], choices, row))
      mean(taxa_E$E[coupled_idx]) - mean(taxa_E$E[-coupled_idx])
    })
    tibble::tibble(test = if (stratified) "realm-stratified" else "unstratified",
                   observed_diff = observed, n_permutations = length(null_diffs),
                   p_two_sided = mean(abs(null_diffs) >= abs(observed) - 1e-12),
                   p_one_sided = mean(null_diffs >= observed - 1e-12),
                   null_q025 = unname(quantile(null_diffs, 0.025)),
                   null_q975 = unname(quantile(null_diffs, 0.975)))
  }
  permutation_table <- dplyr::bind_rows(permutation_test(bifurcation_E, stratified = FALSE),
                                        permutation_test(bifurcation_E, stratified = TRUE))
  
  # ---- Richness floor and clade size ----
  # Slopes are fitted to log richness on cells holding at least one
  # species, so a clade that thins to one or two species over much of its
  # range cannot register further decline. Three checks: the share of
  # fitted cells at <= 1, 2, and 5 species per test taxon; E regressed on
  # coupling and log10 species number; and the group contrast refitted
  # without taxa whose median fitted richness is one species.
  # fitted_richness: richness in the cells entering the OLS fit for one taxon
  fitted_richness <- function(taxon, realm) {
    if (realm == "Terrestrial") { df <- terra_df; predictors <- predictors_terra } else {
      df <- dplyr::filter(marine_df, zone_coastal_01 == tolower(realm)); predictors <- predictors_marine }
    df %>%
      dplyr::filter(dplyr::if_all(dplyr::all_of(c(predictors, paste0("log_", taxon))), is.finite)) %>%
      dplyr::pull(dplyr::all_of(taxon))
  }
  floor_check <- bifurcation_members %>%
    dplyr::mutate(summary = purrr::map2(Taxon, Realm, function(taxon, realm) {
      r <- fitted_richness(taxon, realm)
      tibble::tibble(n_cells = length(r), median_richness = median(r),
                     frac_le1 = mean(r <= 1), frac_le2 = mean(r <= 2), frac_le5 = mean(r <= 5))
    })) %>%
    tidyr::unnest(summary) %>%
    dplyr::arrange(coupling, dplyr::desc(frac_le2))
  stopifnot(all(floor_check$n_cells == bifurcation_E$n[match(paste(floor_check$Taxon, floor_check$Realm), paste(bifurcation_E$Taxon, bifurcation_E$Realm))]))
  
  # clade_size_E: E per test taxon with species number (sheet counts_species)
  counts_species <- read_sheet("counts_species")
  clade_size_E <- bifurcation_E %>%
    dplyr::mutate(label = unname(taxon_labels[Taxon]),
                  n_species = counts_species$n_species[match(label, counts_species$label)]) %>%
    dplyr::select(Realm, Taxon, label, coupling, E, n_species)
  stopifnot(!anyNA(clade_size_E$n_species))
  clade_size_model <- lm(E ~ coupling + log10(n_species), data = clade_size_E)
  clade_size_coef <- summary(clade_size_model)$coefficients
  clade_size_table <- tibble::tibble(term = rownames(clade_size_coef), estimate = clade_size_coef[, "Estimate"],
                                     SE = clade_size_coef[, "Std. Error"], p = clade_size_coef[, "Pr(>|t|)"],
                                     n_taxa = nrow(clade_size_E), R2 = summary(clade_size_model)$r.squared)
  
  # floor_excluded_contrast: coupled minus decoupled mean E without taxa at
  # a median fitted richness of one species
  floor_taxa <- floor_check$Taxon[floor_check$median_richness <= 1]
  floor_excluded_E <- dplyr::filter(bifurcation_E, !Taxon %in% floor_taxa)
  floor_excluded_contrast <- group_contrast(floor_excluded_E) %>%
    dplyr::mutate(excluded_taxa = paste(floor_taxa, collapse = "; "),
                  p_permutation = permutation_test(floor_excluded_E, stratified = TRUE)$p_two_sided, .before = 1)
  
  cat("\n===== Richness floor in fitted cells =====\n"); print(floor_check, n = Inf, width = Inf)
  cat("\n===== E on coupling and log10 species number =====\n"); print(clade_size_table)
  cat("\n===== Group contrast without median-one taxa =====\n"); print(floor_excluded_contrast, width = Inf)
  
  # group_value: one column of the group-means table (default: mean E) for an estimator and group
  group_value <- function(estimator, group, field = "Mean_E") {
    group_means[[field]][group_means$Estimator == estimator & group_means$Group == group]
  }
  # bifurcation_values: numeric entries formatted so ranges and numbers share one column
  bifurcation_values <- function(estimator = "OLS") {
    num <- function(x) report_num(x)
    rows <- tibble::tribble(
      ~Quantity,                             ~Group,      ~Value,
      "mean E",                              "coupled",   num(group_value(estimator, "Coupled", "Mean_E")),
      "CI low",                              "coupled",   num(group_value(estimator, "Coupled", "CI_low")),
      "CI high",                             "coupled",   num(group_value(estimator, "Coupled", "CI_high")),
      "range",                               "coupled",   range_str(c(group_value(estimator, "Coupled", "Range_low"), group_value(estimator, "Coupled", "Range_high"))),
      "n",                                   "coupled",   as.character(group_value(estimator, "Coupled", "n")),
      "mean E",                              "decoupled", num(group_value(estimator, "Decoupled", "Mean_E")),
      "CI low",                              "decoupled", num(group_value(estimator, "Decoupled", "CI_low")),
      "CI high",                             "decoupled", num(group_value(estimator, "Decoupled", "CI_high")),
      "range",                               "decoupled", range_str(c(group_value(estimator, "Decoupled", "Range_low"), group_value(estimator, "Decoupled", "Range_high"))),
      "n",                                   "decoupled", as.character(group_value(estimator, "Decoupled", "n")))
    dplyr::mutate(rows, Quantity = if (estimator == "OLS") Quantity else paste0(Quantity, ", ", estimator))
  }
  manuscript_values_bifurcation <- dplyr::bind_rows(
    bifurcation_values("OLS"),
    tibble::tribble(
      ~Quantity,                             ~Group,     ~Value,
      "difference in means",                 "contrast", report_num(contrast_full$difference),
      "permutation p, realm-stratified",     "contrast", report_num(permutation_table$p_two_sided[permutation_table$test == "realm-stratified"]),
      "permutation p, unstratified",         "contrast", report_num(permutation_table$p_two_sided[permutation_table$test == "unstratified"]),
      "permutations enumerated, stratified", "contrast", as.character(permutation_table$n_permutations[permutation_table$test == "realm-stratified"]),
      "Welch p",                             "contrast", report_num(contrast_full$p_welch),
      "largest Welch p under leave-one-out", "contrast", report_num(max(leave_one_out$p_welch)),
      "coupled mean under leave-one-out",    "range",    range_str(c(loo_group_means$LOO_min[1], loo_group_means$LOO_max[1])),
      "decoupled mean under leave-one-out",  "range",    range_str(c(loo_group_means$LOO_min[2], loo_group_means$LOO_max[2])),
      "E on log10 species number, slope",    "clade size", report_num(clade_size_table$estimate[clade_size_table$term == "log10(n_species)"]),
      "E on log10 species number, SE",       "clade size", report_num(clade_size_table$SE[clade_size_table$term == "log10(n_species)"]),
      "coupling effect given species number", "clade size", report_num(clade_size_table$estimate[clade_size_table$term == "couplingdecoupled"]),
      "coupling effect SE",                  "clade size", report_num(clade_size_table$SE[clade_size_table$term == "couplingdecoupled"]),
      "species number range",                "clade size", paste(range(clade_size_E$n_species), collapse = " to "),
      "difference in means, median-one taxa excluded", "floor", report_num(floor_excluded_contrast$difference),
      "permutation p, median-one taxa excluded",       "floor", report_num(floor_excluded_contrast$p_permutation),
      "taxa excluded",                       "floor",    floor_excluded_contrast$excluded_taxa),
    purrr::map_dfr(setdiff(unique(group_means$Estimator), "OLS"), bifurcation_values))
  
  # identification_values: per estimator, the number of test-taxon fits whose
  # temperature effect raises the variance of log richness; for BYM2, the
  # taxa excluded on that criterion and the group means with every fit kept
  unidentified_count <- function(estimator) sum(!slope_identification$identified[slope_identification$Estimator == estimator])
  bym_fits <- dplyr::filter(slope_identification, Estimator == "BYM2")
  manuscript_values_identification <- dplyr::bind_rows(
    tibble::tibble(Quantity = "test-taxon fits with temperature effect raising variance",
                   Group = unique(slope_identification$Estimator),
                   Value = as.character(purrr::map_int(unique(slope_identification$Estimator), unidentified_count))),
    if (nrow(bym_fits)) tibble::tribble(
      ~Quantity,                               ~Group,      ~Value,
      "BYM2 taxa excluded as unidentified",    "all",       paste(bym_fits$Taxon[!bym_fits$identified], collapse = "; "),
      "largest spatial field variance ratio, retained BYM2 fits", "all", report_num(max(bym_fits$spatial_field_variance_ratio[bym_fits$identified])),
      "smallest spatial field variance ratio, excluded BYM2 fits", "all",
      if (any(!bym_fits$identified)) report_num(min(bym_fits$spatial_field_variance_ratio[!bym_fits$identified])) else NA_character_,
      "mean E, BYM2, no taxa excluded",        "coupled",   report_num(mean(bym_fits$E[bym_fits$coupling == "coupled"])),
      "n, BYM2, no taxa excluded",             "coupled",   as.character(sum(bym_fits$coupling == "coupled")),
      "mean E, BYM2, no taxa excluded",        "decoupled", report_num(mean(bym_fits$E[bym_fits$coupling == "decoupled"])),
      "n, BYM2, no taxa excluded",             "decoupled", as.character(sum(bym_fits$coupling == "decoupled"))))
  manuscript_values_bifurcation <- dplyr::bind_rows(manuscript_values_bifurcation, manuscript_values_identification)
  
  # ---- 9.6 Reference groups: plants and endotherms (Fig. 2F) ----
  plant_E_row <- dplyr::filter(ols_slopes, Taxon == "plant_rich") %>% dplyr::select(Realm, Taxon, E, CI_low, CI_high, n)
  endo_E_rows <- ols_slopes %>% dplyr::semi_join(endotherm_members, by = c("Taxon", "Realm")) %>%
    dplyr::select(Realm, Taxon, E, CI_low, CI_high, n)
  manuscript_values_reference <- dplyr::bind_rows(
    tibble::tibble(Quantity = c("E", "CI low", "CI high"), Group = "vascular plants",
                   Value = c(plant_E_row$E, plant_E_row$CI_low, plant_E_row$CI_high)),
    endo_E_rows %>% dplyr::transmute(Quantity = "E", Group = paste(tolower(Realm), Taxon), Value = E))
  
  # ---- 9.7 Paired contrasts (Fig. 3, Data S1): values from 5.4 ----
  contrast_table   <- if (exists("contrast_table"))   contrast_table   else read_sheet("stats_contrasts")
  contrast_summary <- if (exists("contrast_summary")) contrast_summary else read_sheet("stats_contrast_summary")
  contrasts_paired <- if (exists("contrasts_paired")) contrasts_paired else read_sheet("stats_contrasts_paired")
  contrast_value <- function(comparison, field) contrast_table[[field]][contrast_table$Comparison == comparison]
  # summary_delta_shared: shared-cell Delta E of the pairs entering the
  # summaries (all pairs except oceanic epipelagic against deep-sea teleosts)
  summary_delta_shared <- contrasts_paired$Delta_E_paired[contrasts_paired$taxon_decoupled != "teleost_rich_deep"]
  manuscript_values_contrasts <- tibble::tribble(
    ~Quantity,                              ~Group,                             ~Value,
    "number of contrasts",                  "all",                              as.integer(contrast_summary$n_pairs),
    "contrasts with coupled member higher", "all",                              as.integer(contrast_summary$n_positive),
    "mean Delta E",                         "all",                              contrast_summary$mean_DeltaE,
    "SE of mean Delta E",                   "all",                              contrast_summary$SE_DeltaE,
    "smallest Delta E",                     "all",                              contrast_summary$min_DeltaE,
    "largest Delta E",                      "all",                              contrast_summary$max_DeltaE,
    "binomial p",                           "all",                              contrast_summary$binomial_p,
    "mean Delta E, shared cells",           "all",                              mean(summary_delta_shared),
    "smallest Delta E, shared cells",       "all",                              min(summary_delta_shared),
    "largest Delta E, shared cells",        "all",                              max(summary_delta_shared),
    "Delta E",                              "pelagic vs benthic sharks",        contrast_value("Coastal pelagic sharks vs Coastal benthic sharks", "Delta_E"),
    "Delta E",                              "surface vs semifossorial lizards", contrast_value("Surface-active lizards vs Semifossorial lizards", "Delta_E"),
    "Delta E",                              "epipelagic vs deep-sea teleosts",  contrast_value("Oceanic epipelagic teleosts vs Deep-sea teleosts", "Delta_E"),
    "E",                                    "deep-sea teleosts, oceanic",       contrast_value("Oceanic epipelagic teleosts vs Deep-sea teleosts", "E_decoupled"),
    "Delta E, shared cells",                "frogs vs salamanders",             contrasts_paired$Delta_E_paired[contrasts_paired$Comparison == "Frogs vs Salamanders"],
    "E, shared cells",                      "salamanders",                      contrasts_paired$E_decoupled[contrasts_paired$Comparison == "Frogs vs Salamanders"],
    "E, shared cells",                      "frogs",                            contrasts_paired$E_coupled[contrasts_paired$Comparison == "Frogs vs Salamanders"],
    "Delta E",                              "frogs vs salamanders",             contrast_value("Frogs vs Salamanders", "Delta_E"),
    "Delta E",                              "other frogs vs toads",             contrast_value("Other frogs vs Toads", "Delta_E"),
    "E",                                    "other frogs",                      contrast_value("Other frogs vs Toads", "E_coupled"),
    "E",                                    "toads",                            contrast_value("Other frogs vs Toads", "E_decoupled"),
    "Delta E, shared cells",                "other frogs vs toads",             contrasts_paired$Delta_E_paired[contrasts_paired$Comparison == "Other frogs vs Toads"],
    "Delta E",                              "surface vs semifossorial snakes",  contrast_value("Surface-active snakes vs Semifossorial snakes", "Delta_E"),
    "Delta E, shared cells",                "surface vs semifossorial snakes",  contrasts_paired$Delta_E_paired[contrasts_paired$Comparison == "Surface-active snakes vs Semifossorial snakes"])
  
  # ---- 9.8 Thermal metric comparison (Methods) ----
  terra_metrics <- c("tempC", "temp_max", "temp_min", "temp_seasonality")
  thermal_metric_r2 <- purrr::pmap_dfr(dplyr::filter(clade_set, Realm == "Terrestrial"),
                                       function(Taxon, Realm, Thermy, Clade) {
                                         purrr::map_dfr(terra_metrics, function(metric) {
                                           m <- lm(reformulate(metric, paste0("log_", Taxon)), data = terra_df)
                                           tibble::tibble(Clade = Clade, Thermy = Thermy, Metric = metric, R2 = summary(m)$r.squared, n = nobs(m))
                                         })
                                       })
  thermal_metric_cor <- terra_df %>% dplyr::select(dplyr::all_of(terra_metrics)) %>%
    cor(use = "complete.obs") %>% as.data.frame() %>% tibble::rownames_to_column("Metric") %>% tibble::as_tibble()
  
  # ---- 9.8b Climate projections (Fig. 6): values from module 6 ----
  # Fold change in relative ectotherm richness, share of cells where
  # mammals outnumber the paired ectotherm group, ratio slope per degree C,
  # and scenario warming; read from the module 6 sheets when present
  projection_sheets <- c("stats_projection_fold_change", "stats_projection_ratios", "stats_projection_robustness", "stats_projection_warming")
  manuscript_values_projection <- if (all(projection_sheets %in% readxl::excel_sheets(xlsx_path))) {
    fold_change <- read_sheet("stats_projection_fold_change")
    ratio_share <- read_sheet("stats_projection_ratios")
    robustness  <- read_sheet("stats_projection_robustness")
    warming     <- read_sheet("stats_projection_warming")
    share_of <- function(layer) ratio_share$percent_mammal_dominant[ratio_share$layer == layer]
    dplyr::bind_rows(
      fold_change %>% dplyr::transmute(Quantity = "fold change in relative ectotherm richness", Group = paste(realm, scenario), Value = report_num(fold_change_toward_ectotherms)),
      fold_change %>% dplyr::transmute(Quantity = "geometric mean ratio, present", Group = realm, Value = report_num(ratio_present)) %>% dplyr::distinct(),
      tibble::tibble(Quantity = "percent of cells with more mammals than squamates", Group = c("Terrestrial present", "Terrestrial SSP2-4.5", "Terrestrial SSP5-8.5"),
                     Value = report_num(c(share_of("mammal_squamate_rich"), share_of("mammal_squam_ssp245"), share_of("mammal_squam_ssp585")))),
      tibble::tibble(Quantity = "percent of cells with more mammals than epipelagic teleosts", Group = c("Marine present", "Marine SSP2-4.5", "Marine SSP5-8.5"),
                     Value = report_num(c(share_of("marine_mammal_teleost_rich"), share_of("mammal_teleost_ssp245"), share_of("mammal_teleost_ssp585")))),
      robustness %>% dplyr::filter(ratio %in% c("mammal_squamate", "mammal_teleost")) %>%
        dplyr::transmute(Quantity = "log ratio slope per degree C, temperature only", Group = paste(realm, ratio), Value = report_num(slope_temp_uni)),
      warming %>% dplyr::transmute(Quantity = "mean warming across projected cells vs 1970-2000, deg C", Group = scenario,
                                   Value = sprintf("land %.1f, ocean %.1f", land_dT_vs_1970_2000, ocean_dSST_vs_1970_2000)))
  } else NULL
  
  # Share of land cells with more mammals than squamates, for all land and
  # by present temperature; read from the module 6 sheet when present
  manuscript_values_projection_temp <- if ("stats_projection_by_temp" %in% readxl::excel_sheets(xlsx_path)) {
    read_sheet("stats_projection_by_temp") %>%
      dplyr::transmute(Section = "Climate projections (Fig. 6)",
                       Quantity = "percent of land cells with more mammals than squamates, by present temperature",
                       Group = paste0(temperature_group, ", ", scenario), Value = report_num(percent_mammal_dominant))
  } else NULL
  
  # ---- 9.8c Robustness to species number and spatial extent (Methods) ----
  # Spatial extent, from 5.4: Delta E (coupled minus decoupled member) with
  # both members refitted on shared cells. Species number, from 5.5, on
  # each member's own cells: Delta E with all species under OLS and the
  # count model, the median Delta E with the larger member subsampled to
  # its partner's species number (count model), and the change in the
  # larger member's E from matching (E_change_from_matching). Across pairs:
  # pairs with Delta E > 0 and two-sided binomial p, mean, median, and
  # range of Delta E, and the median and largest absolute change from
  # matching. Pair sets: Fig. 3 within-clade pairs, all Fig. 3 pairs with
  # species ranges, and all rarefied pairs (adds the pairs reported in the
  # text). Within-clade pairs whose coupled members share species (the
  # three surface-active snake pairs) are also counted once. Only pairs
  # defined in contrast_pairs are summarized.
  robustness_sheets <- c("stats_rarefaction_draws", "stats_contrasts_paired", "stats_count_bifurcation")
  rarefaction_pairs_table <- NULL; rarefaction_across_pairs <- NULL; manuscript_values_robustness <- NULL
  if (all(robustness_sheets %in% readxl::excel_sheets(xlsx_path))) {
    rarefaction_pairs_table <- read_sheet("stats_rarefaction_draws") %>%
      dplyr::group_by(pair_id) %>%
      dplyr::summarize(larger_member = larger_member[1], taxon_larger = taxon_larger[1],
                       n_spp_larger = n_spp_larger[1], n_spp_matched = n_spp_matched[1], n_cells_larger = n_cells_larger[1],
                       E_ols_coupled = E_ols_coupled[1], E_ols_decoupled = E_ols_decoupled[1],
                       E_count_coupled = E_count_coupled[1], E_count_decoupled = E_count_decoupled[1],
                       E_larger_matched = median(E_larger_matched),
                       prop_draws_positive = mean(Delta_E_matched > 0),
                       Delta_E_matched = median(Delta_E_matched),
                       share_empty_cells = median(share_empty_cells), .groups = "drop") %>%
      dplyr::inner_join(dplyr::transmute(contrast_pairs, pair_id, Section, main_figure, in_summary, Comparison = paste(label_coupled, "vs", label_decoupled),
                                         Realm, taxon_coupled), by = "pair_id") %>%
      dplyr::mutate(Delta_E_ols = E_ols_coupled - E_ols_decoupled,
                    Delta_E_count = E_count_coupled - E_count_decoupled,
                    E_larger_all_species = ifelse(larger_member == "coupled", E_count_coupled, E_count_decoupled),
                    E_change_from_matching = E_larger_matched - E_larger_all_species) %>%
      dplyr::select(pair_id, Section, main_figure, in_summary, Comparison, Realm, dplyr::everything())
    
    # across_pairs: sign test and summary of Delta E across a set of pairs
    across_pairs <- function(delta, test) {
      tibble::tibble(test = test, n_pairs = length(delta), n_positive = sum(delta > 0),
                     binomial_p = binom.test(sum(delta > 0), length(delta))$p.value,
                     mean_Delta_E = mean(delta), median_Delta_E = median(delta),
                     min_Delta_E = min(delta), max_Delta_E = max(delta))
    }
    # pair_sets: rows of rarefaction_pairs_table in each reported set
    pair_sets <- list("Fig. 3 within-clade pairs" = with(rarefaction_pairs_table, main_figure & in_summary & Section == "within"),
                      "Fig. 3 pairs"              = with(rarefaction_pairs_table, main_figure & in_summary),
                      "all rarefied pairs"        = rarefaction_pairs_table$in_summary)
    # test_names: Delta E column of rarefaction_pairs_table -> reported test
    test_names <- c(Delta_E_ols     = "all species, OLS",
                    Delta_E_count   = "all species, count model",
                    Delta_E_matched = "matched species number, count model")
    rarefaction_across_pairs <- purrr::imap_dfr(pair_sets, function(in_set, set_name) {
      change <- abs(rarefaction_pairs_table$E_change_from_matching[in_set])
      purrr::imap_dfr(test_names, function(test, column) across_pairs(rarefaction_pairs_table[[column]][in_set], test)) %>%
        dplyr::mutate(pair_set = set_name, median_abs_change = median(change), max_abs_change = max(change), .before = 1)
    })
    
    # independent_test: Fig. 3 within-clade pairs with the three
    # surface-active snake pairs counted once (mean Delta E at matched
    # species number)
    independent_units <- rarefaction_pairs_table[pair_sets[["Fig. 3 within-clade pairs"]], ] %>%
      dplyr::group_by(taxon_coupled) %>%
      dplyr::summarize(Delta_E_matched = mean(Delta_E_matched), .groups = "drop")
    independent_test <- tibble::tibble(n_units = nrow(independent_units), n_positive = sum(independent_units$Delta_E_matched > 0),
                                       binomial_p = binom.test(sum(independent_units$Delta_E_matched > 0), nrow(independent_units))$p.value)
    
    # across_value: one field of rarefaction_across_pairs for a pair set and test
    across_value <- function(pair_set, test, field) {
      rarefaction_across_pairs[[field]][rarefaction_across_pairs$pair_set == pair_set & rarefaction_across_pairs$test == test]
    }
    # robustness_rows: manuscript values for one pair set
    robustness_rows <- function(pair_set) {
      dplyr::bind_rows(
        purrr::map_dfr(unname(test_names), function(test) {
          group <- paste0(pair_set, ", ", test)
          tibble::tribble(
            ~Quantity,                           ~Group, ~Value,
            "pairs with coupled member steeper", group,  paste(across_value(pair_set, test, "n_positive"), "of", across_value(pair_set, test, "n_pairs")),
            "binomial p",                        group,  report_num(across_value(pair_set, test, "binomial_p")),
            "mean Delta E",                      group,  report_num(across_value(pair_set, test, "mean_Delta_E")),
            "median Delta E",                    group,  report_num(across_value(pair_set, test, "median_Delta_E")),
            "range of Delta E",                  group,  range_str(c(across_value(pair_set, test, "min_Delta_E"), across_value(pair_set, test, "max_Delta_E"))))
        }),
        tibble::tribble(
          ~Quantity,                                                   ~Group,                         ~Value,
          "median absolute change in larger member's E from matching", paste0(pair_set, ", count model"), report_num(across_value(pair_set, test_names[[1]], "median_abs_change")),
          "largest absolute change in larger member's E from matching", paste0(pair_set, ", count model"), report_num(across_value(pair_set, test_names[[1]], "max_abs_change"))))
    }
    
    # Spatial extent: shared-cell refits from 5.4, all pairs
    contrasts_paired <- if (exists("contrasts_paired")) contrasts_paired else read_sheet("stats_contrasts_paired")
    shared_cells_all <- across_pairs(contrasts_paired$Delta_E_paired, "shared cells, OLS")
    count_bifurcation <- read_sheet("stats_count_bifurcation")
    manuscript_values_robustness <- dplyr::bind_rows(
      tibble::tribble(
        ~Quantity,                           ~Group,                           ~Value,
        "pairs with coupled member steeper", "all pairs, shared cells, OLS", paste(shared_cells_all$n_positive, "of", shared_cells_all$n_pairs),
        "binomial p",                        "all pairs, shared cells, OLS", report_num(shared_cells_all$binomial_p),
        "mean Delta E",                      "all pairs, shared cells, OLS", report_num(shared_cells_all$mean_Delta_E),
        "range of Delta E",                  "all pairs, shared cells, OLS", range_str(c(shared_cells_all$min_Delta_E, shared_cells_all$max_Delta_E))),
      purrr::map_dfr(names(pair_sets), robustness_rows),
      tibble::tribble(
        ~Quantity,                                                       ~Group,                                                         ~Value,
        "units with coupled member steeper, snake pairs counted once",   "Fig. 3 within-clade pairs, matched species number, count model", paste(independent_test$n_positive, "of", independent_test$n_units),
        "binomial p, snake pairs counted once",                          "Fig. 3 within-clade pairs, matched species number, count model", report_num(independent_test$binomial_p),
        "group difference in E",                                         "truncated Poisson",                                            report_num(count_bifurcation$difference[count_bifurcation$Estimator == "Truncated Poisson"]),
        "group difference Welch p",                                      "truncated Poisson",                                            report_num(count_bifurcation$p_welch[count_bifurcation$Estimator == "Truncated Poisson"])))
    cat("\n===== Rarefaction by pair (own cells; count model for matched fits) =====\n")
    rarefaction_pairs_table %>%
      dplyr::select(Comparison, main_figure, larger_member, n_spp_larger, n_spp_matched, Delta_E_ols, Delta_E_count,
                    E_change_from_matching, Delta_E_matched, prop_draws_positive, share_empty_cells) %>%
      dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 3))) %>% print(n = Inf, width = Inf)
    cat("\n===== Rarefaction across pairs =====\n")
    print(rarefaction_across_pairs %>% dplyr::mutate(dplyr::across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)
  }
  
  # ---- 9.8d Grain size (Methods): values from module 5.7 ----
  # Difference between coupled and decoupled terrestrial taxa, the largest
  # change in any test taxon's E from the 48.25 km grain, and E of land
  # mammals and land birds, at each grain
  manuscript_values_grain <- if ("stats_grain_groups" %in% readxl::excel_sheets(xlsx_path)) {
    grain_groups <- read_sheet("stats_grain_groups")
    dplyr::bind_rows(
      grain_groups %>% dplyr::transmute(Quantity = "coupled minus decoupled E, terrestrial", Group = paste(grain_km, "km"), Value = report_num(difference)),
      grain_groups %>% dplyr::filter(grain_km > 50) %>%
        dplyr::transmute(Quantity = "largest change in a taxon's E from 48.25 km", Group = paste(grain_km, "km"), Value = report_num(max_abs_change_from_base)),
      if ("max_abs_change_endotherms" %in% names(grain_groups)) dplyr::bind_rows(
        grain_groups %>% dplyr::filter(grain_km > 50) %>%
          dplyr::transmute(Quantity = "largest change in land mammal or bird E from 48.25 km", Group = paste(grain_km, "km"), Value = report_num(max_abs_change_endotherms)),
        grain_groups %>% dplyr::transmute(Quantity = "E, land mammals", Group = paste(grain_km, "km"), Value = report_num(E_mammals)),
        grain_groups %>% dplyr::transmute(Quantity = "E, land birds",   Group = paste(grain_km, "km"), Value = report_num(E_birds))))
  } else NULL
  
  # ---- 9.8e Productivity and thermal sensitivity (Results) ----
  # Coefficient on log NPP from the main-text multivariate OLS fits for the
  # test taxa and endotherms, by group; and, for terrestrial taxa, the
  # interaction of warmth (centered, sign-reversed 1/kT) with centered log
  # NPP: positive values mean productivity predicts richness more strongly
  # in warm cells
  npp_taxa <- dplyr::bind_rows(dplyr::select(bifurcation_members, Taxon, Realm, coupling),
                               dplyr::mutate(endotherm_members, coupling = "endotherm"))
  npp_effects <- purrr::map_dfr(c(Terrestrial = "lm_terra_onekT", Coastal = "lm_coastal_onekT", Oceanic = "lm_oceanic_onekT"),
                                ~ read_sheet(.x) %>% dplyr::select(Taxon, Beta_log_npp, log_npp_CI_low, log_npp_CI_high), .id = "Realm") %>%
    dplyr::inner_join(npp_taxa, by = c("Taxon", "Realm"))
  npp_interaction <- purrr::map_dfr(dplyr::filter(npp_taxa, Realm == "Terrestrial")$Taxon, function(taxon) {
    d <- terra_df %>%
      dplyr::select(log_rich = dplyr::all_of(paste0("log_", taxon)), one_kT, log_precip, log_npp, elevation_sd) %>%
      tidyr::drop_na() %>%
      dplyr::mutate(warmth = -(one_kT - mean(one_kT)), log_npp_c = log_npp - mean(log_npp))
    fit <- lm(log_rich ~ warmth * log_npp_c + log_precip + elevation_sd, data = d)
    ci <- confint(fit)["warmth:log_npp_c", ]
    tibble::tibble(Taxon = taxon, Realm = "Terrestrial", interaction = coef(fit)[["warmth:log_npp_c"]],
                   interaction_CI_low = ci[[1]], interaction_CI_high = ci[[2]], n_interaction = nobs(fit))
  })
  stats_npp_effects <- dplyr::left_join(npp_effects, npp_interaction, by = c("Taxon", "Realm")) %>%
    dplyr::select(Realm, Taxon, coupling, dplyr::everything()) %>% dplyr::arrange(Realm, coupling, Taxon)
  stats_npp_groups <- stats_npp_effects %>% dplyr::group_by(Realm, coupling) %>%
    dplyr::summarize(mean_npp_coefficient = mean(Beta_log_npp), mean_interaction = mean(interaction), n = dplyr::n(), .groups = "drop")
  terrestrial_npp <- dplyr::filter(stats_npp_effects, Realm == "Terrestrial")
  terrestrial_npp_groups <- dplyr::filter(stats_npp_groups, Realm == "Terrestrial")
  manuscript_values_npp <- dplyr::bind_rows(
    terrestrial_npp_groups %>% dplyr::transmute(Quantity = "mean coefficient on log NPP, terrestrial", Group = coupling, Value = report_num(mean_npp_coefficient)),
    terrestrial_npp %>% dplyr::filter(coupling != "decoupled") %>%
      dplyr::transmute(Quantity = "warmth x productivity interaction", Group = Taxon, Value = report_num(interaction)),
    terrestrial_npp_groups %>% dplyr::filter(coupling == "decoupled") %>%
      dplyr::transmute(Quantity = "warmth x productivity interaction, mean", Group = "decoupled", Value = report_num(mean_interaction)))
  cat("\n===== Productivity effects by group =====\n")
  print(stats_npp_groups %>% dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3))), width = Inf)
  
  # ---- 9.9 Write ----
  manuscript_values_all <- dplyr::bind_rows(
    manuscript_values_ratio %>% dplyr::transmute(Section = "Endotherm-to-ectotherm ratio (Fig. 1)", Quantity, Group, Value = report_num(Value)),
    manuscript_values_ratio_checks %>% dplyr::transmute(Section = "Ratio: cells without ectotherms and linearity (Methods)", Quantity, Group, Value),
    manuscript_values_clades %>% dplyr::transmute(Section = "Clade richness vs temperature (supporting figures)", Quantity, Group, Value),
    manuscript_values_bifurcation %>% dplyr::transmute(Section = "Bifurcation test (Fig. 2)", Quantity, Group, Value),
    manuscript_values_reference %>% dplyr::transmute(Section = "Reference groups (Fig. 2F)", Quantity, Group, Value = report_num(Value)),
    manuscript_values_contrasts %>% dplyr::transmute(Section = "Paired contrasts (Fig. 3)", Quantity, Group,
                                                     Value = ifelse(Quantity %in% c("number of contrasts", "contrasts with coupled member higher"),
                                                                    as.character(as.integer(Value)), report_num(Value))),
    if (!is.null(manuscript_values_robustness)) manuscript_values_robustness %>% dplyr::mutate(Section = "Robustness to species richness and extent (Methods)") %>%
      dplyr::select(Section, Quantity, Group, Value),
    if (!is.null(manuscript_values_grain)) manuscript_values_grain %>% dplyr::mutate(Section = "Grain size (Methods)") %>%
      dplyr::select(Section, Quantity, Group, Value),
    manuscript_values_npp %>% dplyr::mutate(Section = "Productivity and thermal sensitivity (Results)") %>%
      dplyr::select(Section, Quantity, Group, Value),
    if (!is.null(manuscript_values_projection)) manuscript_values_projection %>% dplyr::mutate(Section = "Climate projections (Fig. 6)") %>%
      dplyr::select(Section, Quantity, Group, Value),
    manuscript_values_projection_temp)
  
  cat("\n===== Manuscript values =====\n")
  print(manuscript_values_all, n = Inf, width = Inf)
  
  stats_sheets <- list(
    stats_manuscript_values    = manuscript_values_all,
    stats_ratio_tempC          = ratio_tempC_table,
    stats_partial_r2_ratio     = partial_r2_ratio,
    stats_ratio_zero_cells     = ratio_zero_cells,
    stats_ratio_linearity      = ratio_linearity,
    stats_elevation_ratio      = elevation_ratio,
    stats_clade_slopes         = clade_slopes,
    stats_partial_r2_clades    = partial_r2_clades,
    stats_slope_table          = slope_table_all,
    stats_slope_identification = slope_identification,
    stats_aggregate_E          = aggregate_E_table,
    stats_bifurcation_set      = bifurcation_members,
    stats_group_means          = group_means,
    stats_permutation          = permutation_table,
    stats_leave_one_out        = loo_table,
    stats_floor_check          = floor_check,
    stats_clade_size           = clade_size_table,
    stats_floor_excluded       = floor_excluded_contrast,
    stats_rarefaction_pairs    = rarefaction_pairs_table,
    stats_rarefaction_across   = rarefaction_across_pairs,
    stats_npp_effects          = stats_npp_effects,
    stats_thermal_metrics      = thermal_metric_r2,
    stats_thermal_metric_cor   = thermal_metric_cor)
  stats_sheets <- purrr::compact(stats_sheets)
  for (nm in names(stats_sheets)) write_sheet(nm, stats_sheets[[nm]])
  
  # ---- 9.10 Sheet index (first sheet of the workbook, Data S1) ----
  # sheet_index: contents of each sheet and where the manuscript uses it,
  # in workbook order
  sheet_index <- tibble::tribble(
    ~sheet, ~contents, ~manuscript,
    "stats_manuscript_values", "Every statistic reported in the Results and Methods, in manuscript order", "Results; Methods",
    "counts_species", "Species counts per clade, test taxon, and habitat group", "Results; figure panels",
    "counts_herp_traits", "Squamate species counts per test taxon from the Chen et al. (2025) habitat and fossoriality classification", "Methods: Terrestrial squamates",
    "counts_fish_bins", "Marine fish species counts per habitat bin for teleosts, sharks, and rays, with and without euphotic reef species", "Methods: Marine teleosts; Sharks and rays",
    "counts_marine_endo_bins", "Marine mammal and seabird species counts per group", "Methods: Data sources",
    "taxonomy_fish_classification", "Habitat assignment or exclusion of every marine fish family, with genus- and species-level exceptions, and species counts per habitat bin (n_excluded: species outside the depth limits or in excluded families; teleosts with a freshwater adult phase are removed before classification and not counted)", "Methods: Marine teleosts; Sharks and rays",
    "taxonomy_fish_species", "Habitat bin and FishBase habitat label of every marine fish species", "Methods: Marine teleosts; Sharks and rays",
    "taxonomy_marine_endo", "Marine mammal and seabird species and their inclusion in marine endotherm richness", "Methods: Data sources",
    "lm_terra_onekT", "Ordinary least squares fits of log richness on inverse temperature (1/kT) and covariates, terrestrial cells; E is the negative of the 1/kT coefficient", "Results; Figs. 2, S5, S6, S8",
    "lm_coastal_onekT", "Ordinary least squares fits of log richness on inverse temperature (1/kT) and covariates, coastal cells", "Results; Figs. 2, S5, S7",
    "lm_oceanic_onekT", "Ordinary least squares fits of log richness on inverse temperature (1/kT) and covariates, oceanic cells", "Results; Figs. 2, S5, S7",
    "gls_terra_onekT", "Spatial generalized least squares fits (exponential correlation at fixed ranges; medians across subsamples of cells), terrestrial cells", "Methods: Spatial autocorrelation; Fig. S4",
    "gls_coastal_onekT", "Spatial generalized least squares fits, coastal cells", "Methods: Spatial autocorrelation; Fig. S4",
    "gls_oceanic_onekT", "Spatial generalized least squares fits, oceanic cells", "Methods: Spatial autocorrelation; Fig. S4",
    "bym_terra_onekT", "BYM2 Bayesian spatial model fits (R-INLA), terrestrial cells", "Methods: Spatial autocorrelation; Fig. S4",
    "bym_coastal_onekT", "BYM2 Bayesian spatial model fits, coastal cells", "Methods: Spatial autocorrelation; Fig. S4",
    "bym_oceanic_onekT", "BYM2 Bayesian spatial model fits, oceanic cells", "Methods: Spatial autocorrelation; Fig. S4",
    "stats_ratio_tempC", "Slope per degree C, confidence interval, R2, and fold change of the log10 endotherm-to-ectotherm richness ratio, temperature-only and with covariates", "Results: Comparative diversity; Fig. 1",
    "stats_partial_r2_ratio", "Partial R2 of temperature and covariates for the richness ratios", "Results: Comparative diversity; Methods: Richness ratios under warming",
    "stats_ratio_zero_cells", "Cells holding endotherms but no ectotherms, and the ratio slope from a binomial model of species counts that retains them", "Methods: Richness calculation",
    "stats_ratio_linearity", "Slopes of the richness ratio within temperature bands, with covariates", "Fig. S12",
    "stats_elevation_ratio", "Endotherm-to-ectotherm richness ratio against elevation in land cells between 30 S and 30 N: slope, R2, and fold change over the elevation range, alone and with covariates", "Results: Comparative diversity; supporting elevation figure",
    "stats_clade_slopes", "Richness slope per degree C for major vertebrate clades", "Results: Comparative diversity",
    "stats_partial_r2_clades", "Partial R2 of temperature and covariates for the major ectothermic clades", "Results: Comparative diversity",
    "stats_aggregate_E", "Thermal sensitivity E of aggregate groups (ectotherms, endotherms, major clades) on land and at sea, with covariates and from temperature alone; marine fits across all cells include a coastal-oceanic term", "Results",
    "stats_slope_table", "Thermal sensitivity E with 95% intervals for every fitted taxon under each estimator", "Results; Fig. S4",
    "stats_slope_identification", "Identification check of BYM2 fits: change in the variance of richness after removing the fitted temperature effect", "Methods: Spatial autocorrelation",
    "stats_bifurcation_set", "The 16 test taxa, with realm and coupled or decoupled classification", "Results; Methods: Coupled-decoupled classification; Fig. 2",
    "stats_group_means", "Coupled and decoupled mean E with confidence intervals under each estimator", "Results; Figs. 2F, S4",
    "stats_permutation", "Exact permutation tests of the coupled-decoupled difference, across all taxa and within realm", "Results; Methods: Robustness",
    "stats_leave_one_out", "Group means with each test taxon omitted in turn", "Results; Methods: Robustness",
    "stats_count_models", "Thermal sensitivity from count models of richness (zero-truncated Poisson; empty cells retained) for test taxa and contrast members", "Methods: Spatial autocorrelation; Fig. S4",
    "stats_count_bifurcation", "Coupled-decoupled difference under the count models", "Methods: Robustness",
    "stats_floor_check", "Species per occupied cell and share of cells holding one or two species for each test taxon", "Methods: Robustness",
    "stats_clade_size", "Thermal sensitivity against species number across the 16 test taxa", "Methods: Robustness",
    "stats_floor_excluded", "Coupled-decoupled difference excluding the two taxa averaging about one species per cell", "Methods: Robustness",
    "stats_contrasts", "Paired contrasts: E of each member and Delta E from all-cell fits", "Results; Fig. 3",
    "stats_contrast_summary", "Summary across contrasts: mean Delta E, standard error, range, and binomial test", "Results; Fig. 3",
    "stats_contrasts_paired", "Paired contrasts with both members refit on the cells they share", "Results; Methods: Robustness",
    "stats_contrasts_paired_summary", "Summary across contrasts refit on shared cells", "Results; Methods: Robustness",
    "stats_rarefaction_draws", "Each subsampling draw of the species-richer member of each contrast to its partner's species number", "Methods: Robustness",
    "stats_rarefaction_pairs", "Per-contrast summaries of the subsampling draws", "Results; Methods: Robustness",
    "stats_rarefaction_across", "Summaries across contrasts of the species-number and shared-cell checks", "Methods: Robustness",
    "stats_predictor_checks", "Variance inflation factors, temperature metrics compared by AIC, residualized seasonality, and full-model versus temperature-only E", "Methods: Statistical model; Thermal predictor",
    "stats_thermal_metrics", "Fit of richness against alternative temperature metrics for each taxon", "Methods: Thermal predictor",
    "stats_thermal_metric_cor", "Correlations among temperature metrics across cells", "Methods: Thermal predictor",
    "stats_grain_sensitivity", "E of terrestrial test taxa, land mammals, and land birds at 48.25, 96.5, and 193 km grain", "Methods: Grain size",
    "stats_grain_groups", "Coupled-decoupled difference at each grain", "Methods: Grain size",
    "stats_soil_offset", "Soil (0-5 cm) against air temperature across land cells, and E of refuge taxa refit against soil temperature", "Results; Methods: Surface and experienced temperature",
    "stats_activity_time", "E of diurnal and nocturnal species within the two coupled squamate taxa", "Methods: Terrestrial squamates",
    "stats_freshwater_window", "E of aquatic snakes, turtles, and their contrast partners on all cells and on cells of 5-27 deg C mean annual air temperature, where lake surface and air temperatures align", "Methods: Surface and experienced temperature",
    "stats_taxon_extent", "Species number and latitudinal extent of each terrestrial taxon, used to apply the inclusion criteria", "Methods: Coupled-decoupled classification",
    "stats_npp_effects", "Productivity coefficients and temperature-by-productivity interactions per taxon", "Results",
    "stats_benthic_demersal", "Benthic and demersal teleosts refit on shared coastal cells", "Results; Methods: Surface and experienced temperature; Fig. S7",
    "stats_benthic_demersal_depths", "FishBase depth ranges of benthic and demersal teleosts and sharks", "Methods: Surface and experienced temperature",
    "stats_projection_warming", "Mean projected temperature anomaly relative to 1970-2000 by realm and scenario", "Methods: Richness ratios under warming; Fig. 6",
    "stats_projection_robustness", "Temperature-only and full-model fits of the projection ratios", "Methods: Richness ratios under warming",
    "stats_projection_ratios", "Present and projected ratio statistics per layer: geometric mean and share of cells where mammals outnumber the ectotherm group", "Results; Fig. 6",
    "stats_projection_fold_change", "Fold change in relative ectotherm richness under each scenario", "Results",
    "stats_projection_by_temp", "Projected change on land by present temperature band", "Results; Fig. S12")
  stopifnot(!anyDuplicated(sheet_index$sheet))
  
  # column_glossary: definition and unit of every column name in the workbook,
  # and of the codes used in the Taxon column (type "Taxon code")
  column_glossary <- tibble::tribble(
    ~type, ~term, ~definition, ~unit,
    "column", "Taxon", "Richness layer fitted (codes defined below under Taxon code); in taxonomy_fish_classification, the family, genus, or species; in stats_aggregate_E, the group fitted; in counts_fish_bins and counts_marine_endo_bins, the taxonomic group of the layer", "",
    "column", "Realm", "Terrestrial; Coastal (marine cells with at least 10% of their area shallower than 200 m); Oceanic (other marine cells); Marine (coastal and oceanic cells pooled)", "",
    "column", "coupling", "Classification of a test taxon: coupled (meets all three criteria for exposure to endothermic antagonists) or decoupled (fails at least one); blank for taxa outside the 16 test taxa; endotherm for land mammals and birds", "",
    "column", "Thermy", "ecto (ectotherm), endo (endotherm), plant, or ratio (richness ratio between two groups)", "",
    "column", "Estimator", "OLS (ordinary least squares); GLS (spatial generalized least squares at a 250 km correlation range); BYM2 (Bayesian spatial model); Truncated Poisson or Quasi-Poisson with zeros (count models)", "",
    "column", "Equation", "Model fitted: log(rich) is natural-log richness; corExp(x km) is an exponential spatial correlation at range x; bym2 is the BYM2 spatial random effect", "",
    "column", "Clade", "Vertebrate clade", "",
    "column", "Group", "Group of taxa summarized (coupled, decoupled, endotherms), or realm or set to which a manuscript value refers; in stats_soil_offset, refuge (taxon sheltering in soil or litter) or exposed", "",
    "column", "Section", "Manuscript section reporting a value; in contrast sheets, whether the two members belong to the same clade (within) or different clades (between)", "",
    "column", "Quantity", "Statistic reported in the manuscript", "",
    "column", "Value", "Value of the statistic as reported in the manuscript; in stats_predictor_checks, variance inflation factor (vif); AIC difference from the best metric (temperature_metric_AIC, best_metric_by_taxon); gain in adjusted R2 from residualized seasonality (seasonality); E with elevation SD or elevation range (elevation); temperature-only minus full-model E (covariate_shift)", "",
    "column", "label", "Display name of a taxon; in stats_predictor_checks, the best temperature metric (best_metric_by_taxon) or the full-model E (covariate_shift)", "",
    "column", "sheet", "Sheet name", "",
    "column", "contents", "Contents of the sheet", "",
    "column", "manuscript", "Manuscript section or figure that uses the sheet", "",
    "column", "Rank", "Taxonomic rank at which a habitat rule applies (family, genus, or species)", "",
    "column", "Order", "Taxonomic order", "",
    "column", "Family", "Taxonomic family", "",
    "column", "Species", "Species binomial", "",
    "column", "DemersPelag", "FishBase habitat label (DemersPelag field) of the species, as downloaded; assigned habitat bin is in column bin", "",
    "column", "bin", "Habitat bin: benthic, demersal, pelagic_neritic (coastal pelagic), pelagic_oceanic (oceanic pelagic), deep (bathydemersal or bathypelagic), or excluded; for seabirds, foraging mode", "",
    "column", "classification", "Family-level rule that assigned the family's species to habitat bins or excluded them (Methods: Marine teleosts; Sharks and rays)", "",
    "column", "n_benthic", "Species of the family assigned to the benthic bin", "species",
    "column", "n_demersal", "Species of the family assigned to the demersal bin", "species",
    "column", "n_deep", "Species of the family assigned to the deep bin", "species",
    "column", "n_pelagic", "Ray species assigned to the pelagic bin (rays are not divided into neritic and oceanic)", "species",
    "column", "n_pelagic_neritic", "Species of the family assigned to the coastal pelagic bin", "species",
    "column", "n_pelagic_oceanic", "Species of the family assigned to the oceanic pelagic bin", "species",
    "column", "n_excluded", "Species of the family outside the depth limits or in excluded families", "species",
    "column", "mapped", "TRUE if the species has a range map and enters marine endotherm richness", "",
    "column", "layer", "Name of a richness or richness-ratio raster layer", "",
    "column", "fitted", "TRUE if the habitat bin is fitted as a test taxon", "",
    "column", "domain", "counts_fish_bins: zone in which the bin is fitted (coastal or oceanic); stats_count_models: layer defining the cells where absence counts as zero richness", "",
    "column", "n_species", "Species in the taxon or group", "species",
    "column", "n_spp", "Species in the taxon or bin with range maps", "species",
    "column", "n_traits", "Species assigned to the taxon in the Chen et al. (2025) habitat classification", "species",
    "column", "Intercept", "Model intercept", "",
    "column", "Intercept_CI_low", "Lower 95% bound of the intercept", "",
    "column", "Intercept_CI_high", "Upper 95% bound of the intercept", "",
    "column", "Beta_one_kT", "Coefficient of inverse temperature 1/kT (k, Boltzmann constant, 8.617e-5 eV/K; T, mean annual temperature in K) in the model of log richness; E = -Beta_one_kT", "eV",
    "column", "one_kT_CI_low", "Lower 95% bound of Beta_one_kT", "eV",
    "column", "one_kT_CI_high", "Upper 95% bound of Beta_one_kT", "eV",
    "column", "one_kT_only", "Coefficient of 1/kT with temperature as the only predictor, on the same cells", "eV",
    "column", "one_kT_only_CI_low", "Lower 95% bound of one_kT_only", "eV",
    "column", "one_kT_only_CI_high", "Upper 95% bound of one_kT_only", "eV",
    "column", "Beta_log_npp", "Coefficient of log net primary productivity (land: 2001-2020 mean; sea: CbPM 2003-2022 mean)", "",
    "column", "log_npp_CI_low", "Lower 95% bound of Beta_log_npp", "",
    "column", "log_npp_CI_high", "Upper 95% bound of Beta_log_npp", "",
    "column", "Beta_log_precip", "Coefficient of log mean annual precipitation (WorldClim 2.1)", "",
    "column", "log_precip_CI_low", "Lower 95% bound of Beta_log_precip", "",
    "column", "log_precip_CI_high", "Upper 95% bound of Beta_log_precip", "",
    "column", "Beta_elevation_sd", "Coefficient of the standard deviation of elevation within the cell", "per m",
    "column", "elevation_sd_CI_low", "Lower 95% bound of Beta_elevation_sd", "per m",
    "column", "elevation_sd_CI_high", "Upper 95% bound of Beta_elevation_sd", "per m",
    "column", "R2", "Coefficient of determination of the fitted model (GLS: 1 - variance of residuals / variance of log richness)", "",
    "column", "Adj_R2", "Adjusted R2", "",
    "column", "Temp_Only_R2", "R2 of the model with temperature (1/kT) as the only predictor, on the same cells", "",
    "column", "Temperature_Only_R2", "BYM2: variance of log richness explained by the fitted intercept and temperature term of the full model (1 - var(log richness - temperature term) / var(log richness)); negative when the temperature term adds variance", "",
    "column", "Fixed_Effects_R2", "BYM2: variance of log richness explained by all fixed effects", "",
    "column", "Full_Model_R2", "BYM2: variance of log richness explained by fixed effects and the spatial random effect", "",
    "column", "Spatial_Effects_R2", "BYM2: variance of the spatial random effect divided by the variance of log richness (can exceed 1)", "",
    "column", "AIC", "Akaike information criterion", "",
    "column", "DIC", "Deviance information criterion", "",
    "column", "WAIC", "Widely applicable information criterion", "",
    "column", "resid_se", "Residual standard error", "",
    "column", "n", "Number of cells fitted; in stats_group_means, number of taxa", "",
    "column", "n_cells", "Number of cells", "cells",
    "column", "range_km", "Range of the exponential spatial correlation, fixed in each GLS fit", "km",
    "column", "n_subsample", "Cells in each GLS subsample", "cells",
    "column", "n_seeds", "Number of random subsamples per GLS fit; coefficients are medians across subsamples", "",
    "column", "E_seed_sd", "Standard deviation of E across GLS subsamples", "eV",
    "column", "E", "Thermal sensitivity of richness: negative of the 1/kT coefficient in the model of log richness", "eV",
    "column", "E_lo", "Lower 95% bound of E", "eV",
    "column", "E_hi", "Upper 95% bound of E", "eV",
    "column", "CI_low", "Lower 95% bound of the estimate in the same row", "",
    "column", "CI_high", "Upper 95% bound of the estimate in the same row", "",
    "column", "SE", "Standard error of the estimate in the same row", "",
    "column", "E_temp_only", "E with temperature as the only predictor (plus the coastal-oceanic term where present), on the same cells", "eV",
    "column", "E_coupled", "E of the coupled (more exposed) member of a contrast", "eV",
    "column", "E_decoupled", "E of the decoupled (less exposed) member of a contrast", "eV",
    "column", "E_lo_coupled", "Lower 95% bound of E_coupled", "eV",
    "column", "E_hi_coupled", "Upper 95% bound of E_coupled", "eV",
    "column", "E_lo_decoupled", "Lower 95% bound of E_decoupled", "eV",
    "column", "E_hi_decoupled", "Upper 95% bound of E_decoupled", "eV",
    "column", "SE_coupled", "Standard error of E_coupled", "eV",
    "column", "SE_decoupled", "Standard error of E_decoupled", "eV",
    "column", "n_coupled", "Number of coupled taxa; in contrast sheets, cells fitted for the coupled member", "",
    "column", "n_decoupled", "Number of decoupled taxa; in contrast sheets, cells fitted for the decoupled member", "",
    "column", "Delta_E", "Difference in E within a contrast: coupled minus decoupled member (stats_activity_time: diurnal minus nocturnal species, from the slope of their log richness ratio; stats_freshwater_window: more minus less vulnerable member)", "eV",
    "column", "Delta_E_lo", "Lower 95% bound of Delta_E", "eV",
    "column", "Delta_E_hi", "Upper 95% bound of Delta_E", "eV",
    "column", "SE_Delta_E", "Standard error of Delta_E from the two members' standard errors", "eV",
    "column", "Delta_E_paired", "Delta_E with both members refit on the cells they share", "eV",
    "column", "Delta_E_all_cells", "Delta_E from all-cell fits (as in stats_contrasts)", "eV",
    "column", "pair_id", "Contrast number", "",
    "column", "Comparison", "Contrast: coupled member vs decoupled member", "",
    "column", "label_coupled", "Display name of the coupled member", "",
    "column", "label_decoupled", "Display name of the decoupled member", "",
    "column", "taxon_coupled", "Taxon code of the coupled member", "",
    "column", "taxon_decoupled", "Taxon code of the decoupled member", "",
    "column", "subgroup", "Basis of the contrast: Refugia (decoupled member shelters in refuges), Defended (decoupled member has a temperature-independent defense), or No Asymmetry (decoupled member lacks the endotherm-ectotherm performance gap: plants, deep-sea teleosts)", "",
    "column", "main_figure", "TRUE if the contrast is shown in Fig. 3", "",
    "column", "in_summary", "TRUE if the contrast enters summaries across contrasts (all but epipelagic vs deep-sea teleosts)", "",
    "column", "n_shared", "Cells occupied by both members of a contrast", "cells",
    "column", "shared_temp_q05", "5th percentile of temperature across shared cells", "deg C",
    "column", "shared_temp_q95", "95th percentile of temperature across shared cells", "deg C",
    "column", "shared_abs_lat_q95", "95th percentile of absolute latitude across shared cells", "degrees",
    "column", "n_pairs", "Number of contrasts summarized", "",
    "column", "n_positive", "Contrasts with Delta_E > 0; in stats_count_models, cells with at least one species", "",
    "column", "mean_DeltaE", "Mean Delta_E across contrasts", "eV",
    "column", "SE_DeltaE", "Standard error of mean Delta_E across contrasts", "eV",
    "column", "min_DeltaE", "Smallest Delta_E across contrasts", "eV",
    "column", "max_DeltaE", "Largest Delta_E across contrasts", "eV",
    "column", "mean_DeltaE_all_cells", "Mean Delta_E across contrasts from all-cell fits", "eV",
    "column", "binomial_p", "Two-sided binomial (sign) test of the share of contrasts with Delta_E > 0", "",
    "column", "draw", "Subsampling draw number", "",
    "column", "larger_member", "Member of the contrast with more species (coupled or decoupled), subsampled to its partner's species number", "",
    "column", "taxon_larger", "Taxon code of the larger member", "",
    "column", "n_spp_larger", "Species in the larger member", "species",
    "column", "n_spp_matched", "Species drawn from the larger member (its partner's species number)", "species",
    "column", "n_cells_larger", "Cells occupied by the larger member", "cells",
    "column", "E_ols_coupled", "OLS E of the coupled member on its own occupied cells, all species", "eV",
    "column", "E_ols_decoupled", "OLS E of the decoupled member on its own occupied cells, all species", "eV",
    "column", "E_count_coupled", "Quasi-Poisson E of the coupled member on its own occupied cells, all species", "eV",
    "column", "E_count_decoupled", "Quasi-Poisson E of the decoupled member on its own occupied cells, all species", "eV",
    "column", "E_larger_matched", "Quasi-Poisson E of the larger member subsampled to n_spp_matched (median across draws in stats_rarefaction_pairs)", "eV",
    "column", "E_larger_all_species", "Quasi-Poisson E of the larger member with all species", "eV",
    "column", "E_change_from_matching", "E_larger_matched minus E_larger_all_species", "eV",
    "column", "Delta_E_matched", "Delta_E with the larger member subsampled (median across draws in stats_rarefaction_pairs)", "eV",
    "column", "Delta_E_ols", "Delta_E from OLS, all species, own cells", "eV",
    "column", "Delta_E_count", "Delta_E from the quasi-Poisson model, all species, own cells", "eV",
    "column", "prop_draws_positive", "Share of draws with Delta_E_matched > 0", "",
    "column", "share_empty_cells", "Share of the larger member's cells left without species after subsampling (median across draws in stats_rarefaction_pairs)", "",
    "column", "pair_set", "Set of contrasts summarized", "",
    "column", "test", "Delta_E measure summarized (stats_rarefaction_across) or permutation scheme (stats_permutation: unstratified, or labels permuted within realm)", "",
    "column", "mean_Delta_E", "Mean Delta_E across the contrasts of the set", "eV",
    "column", "median_Delta_E", "Median Delta_E across the contrasts of the set", "eV",
    "column", "min_Delta_E", "Smallest Delta_E in the set", "eV",
    "column", "max_Delta_E", "Largest Delta_E in the set", "eV",
    "column", "median_abs_change", "Median absolute E_change_from_matching across the set", "eV",
    "column", "max_abs_change", "Largest absolute E_change_from_matching across the set", "eV",
    "column", "E_ols", "OLS E on cells with at least one species", "eV",
    "column", "n_ols", "Cells in the OLS fit", "cells",
    "column", "E_trunc", "E from a zero-truncated Poisson model of richness on cells with at least one species", "eV",
    "column", "E_trunc_lo", "Lower 95% bound of E_trunc", "eV",
    "column", "E_trunc_hi", "Upper 95% bound of E_trunc", "eV",
    "column", "E_zeros", "E from a quasi-Poisson model of richness including cells of zero richness within the domain", "eV",
    "column", "E_zeros_lo", "Lower 95% bound of E_zeros", "eV",
    "column", "E_zeros_hi", "Upper 95% bound of E_zeros", "eV",
    "column", "n_domain", "Cells in the quasi-Poisson fit, including cells of zero richness", "cells",
    "column", "mean_coupled", "Mean E of coupled taxa", "eV",
    "column", "mean_decoupled", "Mean E of decoupled taxa", "eV",
    "column", "coupled_CI_low", "Lower 95% bound of mean_coupled (t distribution)", "eV",
    "column", "coupled_CI_high", "Upper 95% bound of mean_coupled (t distribution)", "eV",
    "column", "decoupled_CI_low", "Lower 95% bound of mean_decoupled (t distribution)", "eV",
    "column", "decoupled_CI_high", "Upper 95% bound of mean_decoupled (t distribution)", "eV",
    "column", "difference", "mean_coupled minus mean_decoupled", "eV",
    "column", "p_welch", "Two-sided Welch t-test of the coupled-decoupled difference", "",
    "column", "Mean_E", "Mean E of the group", "eV",
    "column", "Range_low", "Smallest E in the group", "eV",
    "column", "Range_high", "Largest E in the group", "eV",
    "column", "observed_diff", "Observed coupled minus decoupled mean E", "eV",
    "column", "n_permutations", "Number of label assignments enumerated", "",
    "column", "p_two_sided", "Share of assignments with an absolute difference at least as large as observed", "",
    "column", "p_one_sided", "Share of assignments with a difference at least as large as observed", "",
    "column", "null_q025", "2.5th percentile of the permutation distribution", "eV",
    "column", "null_q975", "97.5th percentile of the permutation distribution", "eV",
    "column", "dropped_taxon", "Test taxon omitted (none: all 16 included)", "",
    "column", "dropped_group", "Group of the omitted taxon", "",
    "column", "Full_mean", "Group mean E with all test taxa", "eV",
    "column", "LOO_min", "Smallest group mean E with one taxon omitted", "eV",
    "column", "LOO_max", "Largest group mean E with one taxon omitted", "eV",
    "column", "median_richness", "Median species per fitted cell", "species",
    "column", "frac_le1", "Share of fitted cells with one species", "",
    "column", "frac_le2", "Share of fitted cells with one or two species", "",
    "column", "frac_le5", "Share of fitted cells with five or fewer species", "",
    "column", "term", "Term of the regression of E on coupling and log10 species number", "",
    "column", "estimate", "Coefficient of the term", "",
    "column", "p", "p value of the term", "",
    "column", "n_taxa", "Number of taxa in the regression", "",
    "column", "excluded_taxa", "Test taxa omitted (median of one species per fitted cell)", "",
    "column", "p_permutation", "Exact permutation p, labels permuted within realm", "",
    "column", "temperature_term_R2", "Variance of log richness removed by the fitted temperature term (1 - var(log richness - temperature term) / var(log richness)); negative values mean the slope is not identified", "",
    "column", "spatial_field_variance_ratio", "BYM2: variance of the spatial field divided by the variance of log richness", "",
    "column", "identified", "FALSE if the fitted temperature term adds variance (BYM2 fits so marked are excluded)", "",
    "column", "Model", "Temperature only or Multivariate (with covariates); in stats_elevation_ratio, model as labeled", "",
    "column", "Use", "Where the fit is reported", "",
    "column", "Slope_log10C", "Change in log10 richness (stats_clade_slopes) or log10 richness ratio per degree C", "per deg C",
    "column", "CI_low_log10", "Lower 95% bound of the log10 slope or intercept", "",
    "column", "CI_high_log10", "Upper 95% bound of the log10 slope or intercept", "",
    "column", "Intercept_log10", "Intercept on the log10 scale (value at 0 deg C where temperature is the predictor)", "",
    "column", "Temp_range", "Range of temperature across fitted cells", "deg C",
    "column", "Fold_change", "Fold change in richness or richness ratio across Temp_range", "",
    "column", "Equation_label", "Fitted equation as shown in Fig. 1C", "",
    "column", "Equation_text", "Fitted equation as written in the text", "",
    "column", "R2_label", "R2 as shown in Fig. 1C", "",
    "column", "Predictor", "Model predictor (tempC or sst: temperature; log_npp, log_npp_cbpm: log productivity; log_precip; elevation_sd; zone_coastal_01: coastal or oceanic zone)", "",
    "column", "Partial_R2", "Adjusted partial R2 of the predictor", "",
    "column", "n_cells_with_endotherms", "Cells holding at least one endotherm species", "cells",
    "column", "n_cells_without_ectotherms", "Cells holding endotherms but no ectotherms", "cells",
    "column", "percent_without_ectotherms", "Percentage of cells with endotherms that have no ectotherms", "%",
    "column", "median_temperature_without_ectotherms", "Median temperature of cells without ectotherms", "deg C",
    "column", "count_slope_log10C_with_ectotherms", "Slope of log10 endotherm-to-ectotherm richness per degree C from a quasibinomial model of species counts, cells with ectotherms", "per deg C",
    "column", "count_slope_log10C_all_cells", "As count_slope_log10C_with_ectotherms, including cells without ectotherms", "per deg C",
    "column", "percent_change_in_slope", "Change in the count-model slope when cells without ectotherms are added", "%",
    "column", "Ratio", "Richness ratio (first group to second group)", "",
    "column", "Temperature_band", "Temperature band of the fitted cells", "",
    "column", "slope_log10_per_m", "Change in log10 endotherm-to-ectotherm richness ratio per meter of elevation", "per m",
    "column", "elevation_range_m", "Elevation range of the fitted cells", "m",
    "column", "fold_change_over_range", "Fold change in the ratio across elevation_range_m", "",
    "column", "block", "Part of a combined sheet; see the item and value definitions for each block", "",
    "column", "item", "stats_predictor_checks: predictor (vif), temperature metric (temperature_metric_AIC), statistic (seasonality, elevation), or taxon (best_metric_by_taxon, covariate_shift)", "",
    "column", "Metric", "Temperature metric: tempC (mean annual temperature), temp_max (maximum temperature of the warmest month), temp_min (minimum temperature of the coldest month), temp_seasonality (WorldClim BIO4)", "",
    "column", "tempC", "Correlation with mean annual temperature", "",
    "column", "temp_max", "Correlation with maximum temperature of the warmest month", "",
    "column", "temp_min", "Correlation with minimum temperature of the coldest month", "",
    "column", "temp_seasonality", "Correlation with temperature seasonality", "",
    "column", "grain_km", "Grid cell width", "km",
    "column", "E_change_from_base", "E minus E at 48.25 km grain", "eV",
    "column", "E_reported", "E at the 48.25 km grain from the main analysis (lm_terra_onekT)", "eV",
    "column", "n_cells_reported", "Cells in the main-analysis fit", "cells",
    "column", "E_minus_reported", "E minus E_reported", "eV",
    "column", "min_coupled", "Smallest E among coupled taxa", "eV",
    "column", "max_decoupled", "Largest E among decoupled taxa", "eV",
    "column", "max_abs_change_from_base", "Largest absolute E_change_from_base among test taxa", "eV",
    "column", "median_cells", "Median cells per fit", "cells",
    "column", "max_abs_change_endotherms", "Largest absolute E_change_from_base of land mammals and birds", "eV",
    "column", "E_mammals", "E of land mammals", "eV",
    "column", "E_birds", "E of land birds", "eV",
    "column", "scale", "Temperature scale of the soil-on-air regression: deg_C or one_kT (1/kT)", "",
    "column", "slope", "Slope of soil on air temperature", "",
    "column", "slope_lo", "Lower 95% bound of the slope", "",
    "column", "slope_hi", "Upper 95% bound of the slope", "",
    "column", "zone", "Air temperature zone: cold (below 5 deg C), temperate (5-20 deg C), warm (above 20 deg C)", "",
    "column", "mean_offset_c", "Mean soil minus air temperature", "deg C",
    "column", "b_taxon", "Slope of soil on air temperature (1/kT scale) across the cells the taxon occupies", "",
    "column", "b_taxon_r2", "R2 of that regression", "",
    "column", "E_air", "E against air temperature", "eV",
    "column", "E_soil_corrected", "E against soil temperature: E_air / b_taxon for refuge taxa; E_air for exposed taxa", "eV",
    "column", "E_soil_corrected_lo", "Lower 95% bound of E_soil_corrected", "eV",
    "column", "E_soil_corrected_hi", "Upper 95% bound of E_soil_corrected", "eV",
    "column", "n_species_diurnal", "Diurnal species (SquamBase 1.0)", "species",
    "column", "n_species_nocturnal", "Nocturnal species (SquamBase 1.0)", "species",
    "column", "E_diurnal", "E of diurnal species on the cells they occupy", "eV",
    "column", "E_diurnal_lo", "Lower 95% bound of E_diurnal", "eV",
    "column", "E_diurnal_hi", "Upper 95% bound of E_diurnal", "eV",
    "column", "n_cells_diurnal", "Cells occupied by diurnal species", "cells",
    "column", "E_nocturnal", "E of nocturnal species on the cells they occupy", "eV",
    "column", "E_nocturnal_lo", "Lower 95% bound of E_nocturnal", "eV",
    "column", "E_nocturnal_hi", "Upper 95% bound of E_nocturnal", "eV",
    "column", "n_cells_nocturnal", "Cells occupied by nocturnal species", "cells",
    "column", "E_shared_diurnal", "E of diurnal species on cells holding both groups", "eV",
    "column", "E_shared_nocturnal", "E of nocturnal species on cells holding both groups", "eV",
    "column", "n_cells_shared", "Cells holding both diurnal and nocturnal species", "cells",
    "column", "cells", "Cell set: all, or window (mean annual air temperature 5-27 deg C)", "",
    "column", "contrast", "Contrast", "",
    "column", "more_vulnerable", "Taxon code of the more exposed member", "",
    "column", "less_vulnerable", "Taxon code of the less exposed member", "",
    "column", "E_more", "E of the more exposed member", "eV",
    "column", "E_less", "E of the less exposed member", "eV",
    "column", "max_abs_lat", "Largest absolute latitude of an occupied cell", "degrees",
    "column", "abs_lat_q95", "95th percentile of absolute latitude across occupied cells", "degrees",
    "column", "frac_beyond_45", "Share of occupied cells beyond 45 degrees latitude", "",
    "column", "min_abs_lat", "Smallest absolute latitude of an occupied cell", "degrees",
    "column", "min_mean_temp", "Lowest mean annual temperature of an occupied cell", "deg C",
    "column", "temp_q05", "5th percentile of mean annual temperature across occupied cells", "deg C",
    "column", "temp_q95", "95th percentile of mean annual temperature across occupied cells", "deg C",
    "column", "max_mean_temp", "Highest mean annual temperature of an occupied cell", "deg C",
    "column", "interaction", "Coefficient of warmth (centered, sign-reversed 1/kT) x centered log NPP in a model of log richness; positive values mean productivity predicts richness more strongly in warm cells", "",
    "column", "interaction_CI_low", "Lower 95% bound of interaction", "",
    "column", "interaction_CI_high", "Upper 95% bound of interaction", "",
    "column", "n_interaction", "Cells in the interaction model", "cells",
    "column", "mean_npp_coefficient", "Mean Beta_log_npp across the group's taxa", "",
    "column", "mean_interaction", "Mean interaction across the group's taxa", "",
    "column", "min_depth_median_m", "Median of the species' shallowest recorded depth (FishBase)", "m",
    "column", "max_depth_q25_m", "25th percentile of the species' deepest recorded depth", "m",
    "column", "max_depth_median_m", "Median of the species' deepest recorded depth", "m",
    "column", "max_depth_q75_m", "75th percentile of the species' deepest recorded depth", "m",
    "column", "share_max_depth_le_50m", "Share of species with deepest recorded depth of 50 m or less", "",
    "column", "share_no_depth_record", "Share of species without a recorded maximum depth", "",
    "column", "scenario", "CMIP6 shared socioeconomic pathway (SSP1-2.6, SSP2-4.5, SSP5-8.5), or present", "",
    "column", "land_dT_vs_1970_2000", "Mean projected change in land air temperature relative to 1970-2000, over cells with a mammal-to-squamate ratio", "deg C",
    "column", "ocean_dSST_vs_1970_2000", "Mean projected change in sea surface temperature relative to 1970-2000, over cells with a mammal-to-teleost ratio", "deg C",
    "column", "slope_temp_uni", "Change in natural-log ratio per degree C, temperature only (used for projections)", "per deg C",
    "column", "slope_temp_full", "Change in natural-log ratio per degree C, with covariates", "per deg C",
    "column", "r2_uni", "R2, temperature only", "",
    "column", "r2_full", "R2, with covariates", "",
    "column", "partial_r2_temp", "Partial R2 of temperature: reduction in residual sum of squares from adding temperature to the covariate-only model", "",
    "column", "percent_mammal_dominant", "Percentage of cells where mammal species outnumber species of the ectotherm group", "%",
    "column", "geometric_mean", "Geometric mean of the ratio across cells", "",
    "column", "geometric_sd", "Geometric standard deviation of the ratio across cells", "",
    "column", "ratio_present", "Present geometric mean ratio", "",
    "column", "ratio_projected", "Projected geometric mean ratio", "",
    "column", "fold_change_toward_ectotherms", "Present divided by projected geometric mean ratio (values above 1: ectotherms gain relative to mammals)", "",
    "column", "temperature_group", "Land cells by present mean annual temperature", "",
    "column", "percent_of_land_cells", "Percentage of land cells in the temperature group", "%",
    "Taxon code", "*_rich", "Species richness per cell of the named group", "",
    "Taxon code", "exposed_*", "Surface-active (not fossorial, semifossorial, or aquatic) squamates; Chen et al. (2025)", "",
    "Taxon code", "semifossorial_*, fossorial_*, aquatic_*", "Squamates by habitat (Chen et al. 2025)", "",
    "Taxon code", "venomous_snake_rich", "Viperidae and Elapidae", "",
    "Taxon code", "toad_rich, other_frog_rich", "Bufonidae, and all other frogs", "",
    "Taxon code", "*_all", "All species of the clade retained in the marine analyses", "",
    "Taxon code", "*_benthic, *_demersal, *_pelagic_neritic, *_pelagic_oceanic, *_deep", "Marine habitat bins (see column bin)", "",
    "Taxon code", "*_noshreef", "Excluding euphotic reef species (reef-associated, deepest record 50 m or less)", "",
    "Taxon code", "ecto_rich, endo_rich", "Terrestrial ectotherms (reptiles and amphibians) and endotherms (mammals and birds)", "",
    "Taxon code", "marine_ecto_rich, marine_endo_rich", "Marine ectotherms (fishes) and endotherms (marine mammals and seabirds)", "",
    "Taxon code", "endo_ecto_rich, marine_endo_ecto_rich", "Ratio of endotherm to ectotherm richness", "",
    "Taxon code", "mammal_squamate_rich, mammal_reptile_rich", "Ratio of mammal to squamate (or reptile) richness", "",
    "Taxon code", "marine_mammal_teleost_rich, marine_mammal_shark_rich", "Ratio of marine mammal to epipelagic teleost (or shark) richness", "")
  stopifnot(!anyDuplicated(tolower(column_glossary$term)))
  
  # Index and glossary written first; sheets in index order, then any sheet without an entry
  wb <- openxlsx::loadWorkbook(xlsx_path)
  for (old_sheet in intersect(c("index", "glossary"), openxlsx::sheets(wb))) openxlsx::removeWorksheet(wb, old_sheet)
  workbook_sheets <- openxlsx::sheets(wb)
  index_rows <- dplyr::filter(sheet_index, sheet %in% workbook_sheets)
  unindexed  <- setdiff(workbook_sheets, sheet_index$sheet)
  if (length(unindexed)) warning("Sheets without an index entry: ", paste(unindexed, collapse = ", "))
  not_written <- setdiff(sheet_index$sheet, workbook_sheets)
  if (length(not_written)) cat("Indexed sheets not in the workbook (modules not yet run):", paste(not_written, collapse = ", "), "\n")
  # glossary_rows: each column name with the sheets that use it, then the taxon codes
  sheet_columns <- purrr::map(purrr::set_names(workbook_sheets),
                              ~ as.character(unlist(openxlsx::readWorkbook(wb, .x, rows = 1, colNames = FALSE))))
  # Column names are matched to glossary terms ignoring case (Realm and realm share one entry)
  undefined <- setdiff(unique(tolower(unlist(sheet_columns))), tolower(column_glossary$term[column_glossary$type == "column"]))
  if (length(undefined)) warning("Columns without a glossary entry: ", paste(undefined, collapse = ", "))
  glossary_rows <- column_glossary %>%
    dplyr::mutate(sheets = purrr::map_chr(term, function(t)
      paste(names(sheet_columns)[purrr::map_lgl(sheet_columns, ~ tolower(t) %in% tolower(.x))], collapse = ", "))) %>%
    dplyr::filter(type != "column" | sheets != "")
  index_rows <- dplyr::bind_rows(
    tibble::tibble(sheet = "glossary", contents = "Definitions and units of every column name, with the sheets that use it, and of the codes in the Taxon column",
                   manuscript = "All sheets"),
    index_rows)
  openxlsx::addWorksheet(wb, "index")
  openxlsx::writeData(wb, "index", index_rows)
  fit_col_widths(wb, "index", index_rows)
  openxlsx::addWorksheet(wb, "glossary")
  openxlsx::writeData(wb, "glossary", glossary_rows)
  fit_col_widths(wb, "glossary", glossary_rows)
  openxlsx::worksheetOrder(wb) <- match(c("index", "glossary", setdiff(index_rows$sheet, "glossary"), unindexed), openxlsx::sheets(wb))
  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
  clean_workbook(xlsx_path)
  
  # ---- 9.11 Supplementary tables S1-S3 -> Spatial_results/tables ----
  # LaTeX table bodies (tabular and notes) built from the workbook; captions
  # are written in the manuscript. Written when save_figures is TRUE.
  if (!exists("save_figures")) save_figures <- FALSE
  if (save_figures) {
    table_dir <- file.path(root, "Spatial_results", "tables")
    dir.create(table_dir, showWarnings = FALSE)
    
    # fmt_E: two significant figures with a typeset minus sign; fmt_ci: E (low, high); fmt_n: thousands separator
    fmt_E  <- function(v) ifelse(is.na(v), "--", sub("^-", "$-$", formatC(signif(v, 2), format = "fg", digits = 2, flag = "#")))
    fmt_ci <- function(e, lo, hi) ifelse(is.na(e), "--", sprintf("%s (%s, %s)", fmt_E(e), fmt_E(lo), fmt_E(hi)))
    fmt_n  <- function(v) formatC(v, format = "d", big.mark = ",")
    # fmt_p: p values below 0.001 in scientific notation
    fmt_p  <- function(p) if (p >= 0.001) formatC(p, format = "fg", digits = 2) else {
      e <- floor(log10(p)); sprintf("%.1f \\times 10^{%d}", p / 10^e, e) }
    indent <- function(level) ifelse(level == 0, "", sprintf("\\hspace{%dem}", level))
    
    # ols_E: E with covariates (95% CI, R2, cells) and temperature-only E from an OLS sheet (NA when absent)
    lm_sheets <- list(Terrestrial = read_sheet("lm_terra_onekT"), Coastal = read_sheet("lm_coastal_onekT"),
                      Oceanic = read_sheet("lm_oceanic_onekT"))
    ols_E <- function(realm, taxon) {
      r <- dplyr::filter(lm_sheets[[realm]], Taxon == taxon)
      if (!nrow(r)) return(tibble::tibble(E = NA_real_, lo = NA_real_, hi = NA_real_, R2 = NA_real_, n = NA_real_, E_temp = NA_real_))
      tibble::tibble(E = -r$Beta_one_kT, lo = -r$one_kT_CI_high, hi = -r$one_kT_CI_low, R2 = r$R2, n = r$n, E_temp = -r$one_kT_only)
    }
    species_n <- tibble::deframe(read_sheet("counts_species"))
    fish_layer_n <- tibble::deframe(dplyr::select(read_sheet("counts_fish_bins"), layer, n_spp))
    aggregate_E <- read_sheet("stats_aggregate_E")
    pooled_E <- function(taxon) dplyr::filter(aggregate_E, Realm == "Marine", Taxon == taxon)
    
    # Table S1A: land, OLS by clade
    land_rows <- tibble::tribble(
      ~level, ~label,            ~count_label,             ~taxon,
      0, "Ectotherms",           "Terrestrial ectotherms", "ecto_rich",
      1, "Reptiles",             "Reptiles",               "reptile_rich",
      2, "Squamates",            "Squamates",              "squamate_rich",
      2, "Turtles",              "Turtles",                "turtle_rich",
      1, "Amphibians",           "Amphibians",             "amphibian_rich",
      2, "Frogs",                "Frogs",                  "frog_rich",
      2, "Salamanders",          "Salamanders",            "salamander_rich",
      0, "Endotherms",           "Terrestrial endotherms", "endo_rich",
      1, "Mammals",              "Mammals",                "mammal_rich",
      1, "Birds",                "Birds",                  "bird_rich",
      0, "Vascular plants",      "Vascular plants",        "plant_rich")
    table_s1_land <- purrr::pmap_chr(land_rows, function(level, label, count_label, taxon) {
      e <- ols_E("Terrestrial", taxon)
      sprintf("%s%s & %s & %s & %s & %.2f & %s \\\\", indent(level), if (level == 0) sprintf("\\textbf{%s}", label) else label,
              fmt_n(species_n[[count_label]]), fmt_E(e$E_temp), fmt_E(e$E), e$R2, fmt_n(e$n))
    })
    
    # Table S1B: sea, OLS in coastal cells, oceanic cells, and all cells (with a coastal-oceanic term)
    marine_rows <- tibble::tribble(
      ~level, ~label,                       ~species,                          ~pooled,      ~coastal,                ~oceanic,
      0, "Ectotherms",                      species_n[["Marine ectotherms"]],  "ectotherms", "marine_ecto_rich",      "marine_ecto_rich",
      1, "Teleosts",                        species_n[["Teleosts"]],           "teleosts",   "teleost_rich_all",      "teleost_rich_all",
      2, "Excluding shallow reef$^{a}$",    unname(fish_layer_n["teleost_rich_noshreef"]), NA, "teleost_rich_noshreef", NA,
      1, "Sharks",                          species_n[["Sharks"]],             "sharks",     "shark_rich_all",        "shark_rich_all",
      2, "Excluding shallow reef$^{a}$",    species_n[["Coastal sharks"]],     NA,           "shark_rich_noshreef",   NA,
      1, "Rays$^{b}$",                      species_n[["Rays"]],               NA,           "ray_rich_all",          NA,
      2, "Excluding shallow reef$^{a}$",    species_n[["Coastal rays"]],       NA,           "ray_rich_noshreef",     NA,
      0, "Endotherms",                      species_n[["Marine endotherms"]],  "endotherms", "marine_endo_rich",      "marine_endo_rich",
      1, "Marine mammals",                  species_n[["Marine mammals"]],     "mammals",    "mammal_rich_all",       "mammal_rich_all",
      1, "Seabirds",                        species_n[["Seabirds"]],           "birds",      "bird_rich_all",         "bird_rich_all")
    table_s1_sea <- purrr::pmap_chr(marine_rows, function(level, label, species, pooled, coastal, oceanic) {
      p  <- if (is.na(pooled)) tibble::tibble(E = NA_real_, E_temp_only = NA_real_) else pooled_E(pooled)
      co <- ols_E("Coastal", if (is.na(coastal)) "" else coastal)
      oc <- ols_E("Oceanic", if (is.na(oceanic)) "" else oceanic)
      sprintf("%s%s & %s & %s & %s & %s & %s & %s & %s \\\\", indent(level), if (level == 0) sprintf("\\textbf{%s}", label) else label,
              if (is.na(species)) "--" else fmt_n(species),
              fmt_E(co$E_temp), fmt_E(co$E), fmt_E(oc$E_temp), fmt_E(oc$E), fmt_E(p$E_temp_only), fmt_E(p$E))
    })
    cells_all <- pooled_E("ectotherms")$n
    # Both panels span the text width so their edges and panel labels align
    table_s1 <- c(
      "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lrrrrr@{}}", "\\multicolumn{6}{@{}l}{\\textbf{A}\\quad Land} \\\\", "\\toprule",
      " & & \\multicolumn{2}{c}{$E$} & & \\\\", "\\cmidrule(lr){3-4}",
      "Group & Species & Temperature only & With covariates & $R^2$ & Cells \\\\", "\\midrule",
      table_s1_land, "\\bottomrule", "\\end{tabular*}",
      "", "\\vspace{1.5em}", "",
      "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lrrrrrrr@{}}", "\\multicolumn{8}{@{}l}{\\textbf{B}\\quad Sea} \\\\", "\\toprule",
      " & & \\multicolumn{2}{c}{Coastal} & \\multicolumn{2}{c}{Oceanic} & \\multicolumn{2}{c}{All cells} \\\\",
      "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(l){7-8}",
      "Group & Species & Temp. & Cov. & Temp. & Cov. & Temp. & Cov. \\\\", "\\midrule",
      table_s1_sea, "\\bottomrule", "\\end{tabular*}",
      "", "\\begin{minipage}{\\textwidth}\\footnotesize\\vspace{0.4em}",
      sprintf("Cells: %s coastal, %s oceanic, %s in all (fewer for taxa absent from some cells). Clade rows include shallow-reef specialists.\\\\",
              fmt_n(ols_E("Coastal", "marine_ecto_rich")$n), fmt_n(ols_E("Oceanic", "marine_ecto_rich")$n), fmt_n(cells_all)),
      "$^{a}$ Excluding shallow-reef specialists (reef-associated species not recorded below 50 m).\\\\",
      "$^{b}$ Rays were fitted in coastal cells only.", "\\end{minipage}")
    
    # Table S2: the 16 test taxa under four estimators
    test_labels <- c(exposed_lizard_rich = "Surface-active lizards", exposed_snake_rich = "Surface-active snakes",
                     teleost_rich_pelagic_neritic = "Coastal pelagic teleosts", shark_rich_pelagic_neritic_noshreef = "Coastal pelagic sharks",
                     teleost_rich_pelagic_oceanic = "Oceanic epipelagic teleosts", semifossorial_lizard_rich = "Semifossorial lizards",
                     semifossorial_snake_rich = "Semifossorial snakes", fossorial_snake_rich = "Fossorial snakes",
                     aquatic_snake_rich = "Aquatic snakes", venomous_snake_rich = "Venomous snakes", turtle_rich = "Turtles",
                     frog_rich = "Frogs", salamander_rich = "Salamanders", teleost_rich_benthic_noshreef = "Coastal benthic teleosts",
                     shark_rich_benthic_noshreef = "Coastal benthic sharks", ray_rich_benthic_noshreef = "Coastal benthic rays")
    # failed_criterion: coupling criterion each decoupled test taxon fails (2 exposure, 3 defense)
    failed_criterion <- c(venomous_snake_rich = "3", turtle_rich = "3")
    realm_sheet <- c(Terrestrial = "terra", Coastal = "coastal", Oceanic = "oceanic")
    # spatial_E: E from a GLS (250 km range) or BYM2 sheet; spatial_ci: the same E with its 95% interval
    spatial_row <- function(estimator, realm, taxon) {
      r <- read_sheet(sprintf("%s_%s_onekT", estimator, realm_sheet[[realm]])) %>% dplyr::filter(Taxon == taxon)
      if (estimator == "gls") r <- dplyr::filter(r, range_km == 250)
      r[1, ]
    }
    spatial_E  <- function(estimator, realm, taxon) -spatial_row(estimator, realm, taxon)$Beta_one_kT
    spatial_ci <- function(estimator, realm, taxon) {
      r <- spatial_row(estimator, realm, taxon)
      fmt_ci(-r$Beta_one_kT, -r$one_kT_CI_high, -r$one_kT_CI_low)
    }
    bym_identified <- read_sheet("stats_slope_identification") %>% dplyr::filter(Estimator == "BYM2") %>%
      dplyr::select(Taxon, identified) %>% tibble::deframe()
    count_E <- read_sheet("stats_count_models") %>% dplyr::select(Taxon, E_trunc) %>% tibble::deframe()
    test_set <- read_sheet("stats_bifurcation_set")
    table_s2_rows <- unlist(lapply(c("coupled", "decoupled"), function(group) {
      members <- dplyr::filter(test_set, coupling == group)
      c(sprintf("\\multicolumn{9}{l}{\\textit{%s}} \\\\", tools::toTitleCase(group)),
        purrr::pmap_chr(members, function(Taxon, Realm, coupling) {
          o <- ols_E(Realm, Taxon)
          criterion <- if (coupling == "coupled") "--" else if (Taxon %in% names(failed_criterion)) failed_criterion[[Taxon]] else "2"
          sprintf("\\hspace{1em}%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", test_labels[[Taxon]], Realm, criterion,
                  fmt_n(species_n[[test_labels[[Taxon]]]]), fmt_E(o$E_temp), fmt_E(o$E), spatial_ci("gls", Realm, Taxon),
                  if (isTRUE(bym_identified[[Taxon]])) fmt_E(spatial_E("bym", Realm, Taxon)) else "--$^{\\dagger}$",
                  fmt_E(count_E[[Taxon]]))
        }))
    }))
    group_means_table <- read_sheet("stats_group_means")
    group_mean_value <- function(estimator, group, column = "Mean_E") group_means_table[[column]][group_means_table$Estimator == estimator & group_means_table$Group == group]
    estimators <- c("OLS", "GLS", "BYM2", "Truncated Poisson")
    # temp_only_mean: mean temperature-only OLS E of the coupled or decoupled test taxa
    temp_only_mean <- function(group) mean(purrr::pmap_dbl(dplyr::filter(test_set, coupling == group)[, c("Taxon", "Realm")],
                                                           function(Taxon, Realm) ols_E(Realm, Taxon)$E_temp))
    table_s2_means <- c(
      vapply(c("Coupled", "Decoupled"), function(group) sprintf("%s mean (%d taxa) & & & & %s & %s & %s & %s \\\\", group, group_mean_value("OLS", group, "n"),
                                                                fmt_E(temp_only_mean(tolower(group))),
                                                                fmt_ci(group_mean_value("OLS", group), group_mean_value("OLS", group, "CI_low"), group_mean_value("OLS", group, "CI_high")),
                                                                fmt_ci(group_mean_value("GLS", group), group_mean_value("GLS", group, "CI_low"), group_mean_value("GLS", group, "CI_high")),
                                                                paste(fmt_E(vapply(estimators[-(1:2)], group_value, numeric(1), group = group)), collapse = " & ")), character(1)),
      sprintf("Difference & & & & %s & %s \\\\", fmt_E(temp_only_mean("coupled") - temp_only_mean("decoupled")), paste(fmt_E(vapply(estimators, group_value, numeric(1), group = "Coupled") -
                                                                                                                               vapply(estimators, group_value, numeric(1), group = "Decoupled")), collapse = " & ")))
    permutation <- read_sheet("stats_permutation")
    perm_value <- function(test, column) permutation[[column]][permutation$test == test]
    table_s2 <- c(
      "\\begin{threeparttable}", "\\begin{tabular}{@{}lllrrllrr@{}}", "\\toprule",
      " & & & & \\multicolumn{2}{c}{OLS} & & & \\\\", "\\cmidrule(lr){5-6}",
      "Taxon & Realm & Criterion & Species & Temp. only & With covariates & GLS (95\\% CI) & BYM2 & Truncated Poisson \\\\", "\\midrule",
      table_s2_rows, "\\midrule", table_s2_means, "\\bottomrule", "\\end{tabular}",
      "\\begin{tablenotes}\\footnotesize",
      sprintf("\\item[$\\dagger$] Confounded with the spatial field: the field offsets the temperature effect (Methods); value in Data S1, excluded from the group means (BYM2 means over %d coupled and %d decoupled taxa).",
              group_mean_value("BYM2", "Coupled", "n"), group_mean_value("BYM2", "Decoupled", "n")),
      sprintf("\\item Exact permutation of the coupled labels: $p = %s$ across all 16 taxa (%s assignments) and $p = %s$ within realm (%s assignments).",
              fmt_p(perm_value("unstratified", "p_two_sided")), fmt_n(perm_value("unstratified", "n_permutations")),
              fmt_p(perm_value("realm-stratified", "p_two_sided")), fmt_n(perm_value("realm-stratified", "n_permutations"))),
      "\\end{tablenotes}", "\\end{threeparttable}")
    
    # Table S3: paired contrasts, all cells and shared cells
    contrasts_all    <- read_sheet("stats_contrasts")
    contrasts_shared <- read_sheet("stats_contrasts_paired")
    contrast_basis <- c(Defended = "Defense (3)", Refugia = "Refuge (2)", `No Asymmetry` = "Asymmetry (1)")
    contrast_row <- function(id, basis = NULL) {
      r <- dplyr::filter(contrasts_all, pair_id == id); s <- dplyr::filter(contrasts_shared, pair_id == id)
      sprintf("\\hspace{1em}%s vs.\\ %s & %s & %s & %s & %s & %s & %s \\\\", r$label_coupled, r$label_decoupled,
              if (is.null(basis)) contrast_basis[[r$subgroup]] else basis, r$Realm, fmt_E(r$E_coupled), fmt_E(r$E_decoupled),
              fmt_E(r$Delta_E), fmt_E(s$Delta_E_paired))
    }
    # contrast_order: within-clade then between-clade pairs; the deep-sea comparison follows separately
    summary_pairs <- dplyr::filter(contrasts_all, in_summary) %>%
      dplyr::arrange(match(Realm, c("Terrestrial", "Coastal", "Oceanic")), label_coupled, pair_id)
    within_ids  <- summary_pairs$pair_id[summary_pairs$Section == "within"]
    between_ids <- summary_pairs$pair_id[summary_pairs$Section == "between"]
    reference_id <- contrasts_all$pair_id[!contrasts_all$in_summary]
    contrast_summary_all    <- read_sheet("stats_contrast_summary")
    contrast_summary_shared <- read_sheet("stats_contrasts_paired_summary")
    table_s3 <- c(
      "\\begin{threeparttable}", "\\begin{tabular}{@{}lllrrrr@{}}", "\\toprule",
      " & & & \\multicolumn{2}{c}{$E$} & \\multicolumn{2}{c}{$\\Delta E$} \\\\", "\\cmidrule(lr){4-5}\\cmidrule(l){6-7}",
      "Contrast (more vs.\\ less vulnerable) & Basis & Realm & More & Less & All cells & Shared cells \\\\", "\\midrule",
      "\\multicolumn{7}{l}{\\textit{Within clades}} \\\\", vapply(within_ids, contrast_row, character(1)),
      "\\multicolumn{7}{l}{\\textit{Between clades}} \\\\", vapply(between_ids, contrast_row, character(1)), "\\midrule",
      sprintf("Mean $\\pm$ SE (%d contrasts) & & & & & %s $\\pm$ %s & %s \\\\", contrast_summary_all$n_pairs,
              fmt_E(contrast_summary_all$mean_DeltaE), fmt_E(contrast_summary_all$SE_DeltaE), fmt_E(contrast_summary_shared$mean_DeltaE)),
      "\\midrule", sprintf("\\multicolumn{7}{l}{\\textit{Reference comparison (not among the %d contrasts)}} \\\\", contrast_summary_all$n_pairs),
      vapply(reference_id, contrast_row, character(1), basis = "Thermal regime"), "\\bottomrule", "\\end{tabular}",
      "\\begin{tablenotes}\\footnotesize",
      sprintf("\\item The more vulnerable member had the higher $E$ in %d of %d contrasts on all cells (two-sided binomial $p = %s$) and in %d of %d on shared cells. Deep-sea teleosts inhabit water of nearly uniform temperature; their comparison with epipelagic teleosts does not contrast vulnerability under a shared thermal regime.",
              contrast_summary_all$n_positive, contrast_summary_all$n_pairs, fmt_p(contrast_summary_all$binomial_p),
              contrast_summary_shared$n_positive, contrast_summary_shared$n_pairs),
      "\\end{tablenotes}", "\\end{threeparttable}")
    
    writeLines(table_s1, file.path(table_dir, "table_s1.tex"))
    writeLines(table_s2, file.path(table_dir, "table_s2.tex"))
    writeLines(table_s3, file.path(table_dir, "table_s3.tex"))
    cat("Wrote Tables S1-S3 to", table_dir, "\n")
  }
}