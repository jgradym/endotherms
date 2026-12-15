#!/bin/bash
# 0_range_rasters.sh
# ---------------------------------------------------------------
# Terrestrial species richness rasters from range polygons.
#
# Step 1 (run_project):   projects range-polygon shapefiles to the
#   Behrmann equal-area projection and writes one GeoPackage per clade.
# Step 2 (run_dissolve):   merges each species' range features (resident,
#   breeding, non-breeding; native, reintroduced) into one feature per
#   species, so a species is counted once per cell. Applied to the clades
#   in dissolve_clades; only species with more than one feature are
#   repaired and merged, the rest pass through unchanged.
# Step 3 (run_rasterize): burns every species range additively (any
#   overlap with a cell counts as presence) to give species per cell, one
#   richness raster per clade on the 48.25 km analysis grid
#   (720 x 304 cells; identical to grid_terra_48km in spatial_analysis.R).
#   With make_coarse=true, 96.5 km (2x) and 193 km (4x) versions are
#   also written.
#
# Range filter (IUCN / BirdLife attribute codes), applied to every
# clade that carries them:
#   origin   1 native, 2 reintroduced
#   presence 1 extant, 2 probably extant, 4 possibly extinct
#   seasonal 1 resident, 2 breeding, 3 non-breeding
# Birds are counted on resident and breeding ranges only (seasonal 1, 2),
# the convention for avian richness maps; mammals and amphibians on
# seasonal 1-3. Passage ranges (4) are excluded throughout.
# GARD reptile polygons carry no such codes and are not filtered.
# Marine birds and marine reptiles are excluded by species list.
#
# Requires GDAL (ogr2ogr, ogrinfo, gdal_rasterize, gdal_edit.py, gdal_calc.py).
# Run once, in Terminal:
#   export PREDATION_DATA_ROOT="<path to data root>"
#   chmod +x 0_range_rasters.sh; ./0_range_rasters.sh
# Clade names given as arguments restrict every enabled step to those
# clades, and a switch can be set for one run from the command line, e.g.
#   run_project=true ./0_range_rasters.sh birds
# Outputs: Richness_Distributions/rangepolygons/<clade>.gpkg          (step 1)
#          Richness_Distributions/rangepolygons/<clade>_species.gpkg  (step 2)
#          Richness_Distributions/richnessrasters/<clade>_richness.tif (step 3)
# ---------------------------------------------------------------
set -e

# ---------------- switches ----------------
# Defaults; a value already set in the environment takes precedence
run_project=${run_project:-false}
run_dissolve=${run_dissolve:-true}
run_rasterize=${run_rasterize:-true}
make_coarse=${make_coarse:-false}

# Clades processed in steps 2-3 (gpkg file names without extension) and
# the species-name field of each; layer_name and geom_column read the
# layer and geometry-column names of a gpkg
clades=(gymnophiona caudata anura1 anura2 reptiles squamates turtles crocodile birds mammals)
# Clades whose sources split a species across several range polygons
# (IUCN, BirdLife); GARD reptiles have one polygon per species
dissolve_clades=(gymnophiona caudata anura1 anura2 birds mammals)
needs_dissolve() { [[ " ${dissolve_clades[*]} " == *" $1 "* ]]; }
# only_clades: clades named on the command line (all clades when none);
# wanted is true for a clade the run includes
only_clades=("$@")
wanted() { [ ${#only_clades[@]} -eq 0 ] || [[ " ${only_clades[*]} " == *" $1 "* ]]; }
for clade in "${only_clades[@]}"; do
  [[ " ${clades[*]} " == *" ${clade} "* ]] || { echo "Unknown clade: ${clade}"; exit 1; }
done
layer_name() { ogrinfo -ro -q "$1" | head -1 | sed 's/^1: //; s/ (.*//'; }
geom_column() { ogrinfo -ro -so "$1" "$2" | grep -i "Geometry Column" | sed 's/.*= *//'; }
species_field() {
  case "$1" in
    birds) echo SCINAME ;;
    reptiles|squamates|turtles|crocodile) echo Binomial ;;
    *) echo sci_name ;;
  esac
}

# ---------------- paths ----------------
# root: data root folder, shared with spatial_analysis.R. Set the
# environment variable PREDATION_DATA_ROOT before running
root="${PREDATION_DATA_ROOT:?Set PREDATION_DATA_ROOT to the data root folder}"
[ -d "${root}" ] || { echo "Data root not found: ${root}"; exit 1; }

inpath="${root}/Richness_Distributions/rangepolygons_raw"
polygonpath="${root}/Richness_Distributions/rangepolygons"
outpath="${root}/Richness_Distributions/richnessrasters"
specieslistpath="${root}/Richness_Distributions/marine_spp"
mkdir -p "${polygonpath}" "${outpath}"

# Behrmann equal-area projection (lat_ts = 30)
ceaproj="+proj=cea +lat_ts=30 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Analysis grid extent (xmin ymin xmax ymax, m); divides evenly at 48250, 96500, 193000 m
extent="-17367530 -7325770 17372470 7342230"

# ===============================================================
# Step 1. Project range polygons to GeoPackage
# ===============================================================
if [ "${run_project}" = true ]; then

  # Marine species excluded from the terrestrial layers; one quoted name per line
  marine_birds=$(tail -n +2 "${specieslistpath}/marine_bird_spp.csv" | sed "s/\(.*\)/'\1'/g" | paste -sd, -)
  marine_reptiles=$(tail -n +2 "${specieslistpath}/marine_reptiles.csv" | sed "s/\(.*\)/'\1'/g" | paste -sd, -)

  # Range filters: IUCN shapefiles (lower-case fields; resident, breeding,
  # and non-breeding ranges) and the BirdLife geodatabase (upper-case
  # fields; resident and breeding ranges)
  filters="origin IN (1, 2) AND presence IN (1, 2, 4) AND seasonal IN (1, 2, 3)"
  bird_filters="ORIGIN IN (1, 2) AND PRESENCE IN (1, 2, 4) AND SEASONAL IN (1, 2)"

  gard="${inpath}/Reptiles/doi_10_5061_dryad_83s7k__v20171009/GARD1.1_dissolved_ranges/modeled_reptiles.shp"

  # project_clade <output name> <source layer> <source file> <SQL where clause>
  # Output layer named after the clade
  project_clade() {
    wanted "${1}" || return 0
    echo "== projecting ${1}"
    rm -f "${polygonpath}/${1}.gpkg"
    ogr2ogr -of GPKG -nln "${1}" -nlt MULTIPOLYGON -progress -t_srs "${ceaproj}" \
      -sql "SELECT * FROM ${2} WHERE ${4}" \
      "${polygonpath}/${1}.gpkg" "${3}"
  }

  # Amphibians (IUCN)
  project_clade caudata     CAUDATA     "${inpath}/CAUDATA/CAUDATA.shp"         "${filters}"
  project_clade anura1      ANURA_PART1 "${inpath}/ANURA/ANURA_PART1.shp"       "${filters}"
  project_clade anura2      ANURA_PART2 "${inpath}/ANURA/ANURA_PART2.shp"       "${filters}"
  project_clade gymnophiona GYMNOPHIONA "${inpath}/GYMNOPHIONA/GYMNOPHIONA.shp" "${filters}"

  # Reptiles (GARD 1.1; marine species excluded, no attribute codes)
  project_clade reptiles  modeled_reptiles "${gard}" "Binomial NOT IN (${marine_reptiles})"
  project_clade squamates modeled_reptiles "${gard}" "Binomial NOT IN (${marine_reptiles}) AND \"Group\" IN ('lizard', 'worm lizard', 'snake')"
  project_clade turtles   modeled_reptiles "${gard}" "Binomial NOT IN (${marine_reptiles}) AND \"Group\" = 'turtle'"
  project_clade crocodile modeled_reptiles "${gard}" "Binomial NOT IN (${marine_reptiles}) AND \"Group\" = 'croc'"

  # Endotherms
  project_clade birds   All_Species              "${inpath}/BOTW_2017/BOTW.gdb" \
                        "SCINAME NOT IN (${marine_birds}) AND ${bird_filters}"
  project_clade mammals MAMMALS_TERRESTRIAL_ONLY "${inpath}/MAMMALS_TERRESTRIAL_ONLY/MAMMALS_TERRESTRIAL_ONLY.shp" \
                        "${filters}"
fi

# ===============================================================
# Step 2. Dissolve range features to one feature per species
# ===============================================================
if [ "${run_dissolve}" = true ]; then
  for clade in "${dissolve_clades[@]}"; do
    wanted "${clade}" || continue
    field=$(species_field "${clade}")
    src="${polygonpath}/${clade}.gpkg"
    layer=$(layer_name "${src}")
    geomcol=$(geom_column "${src}" "${layer}")
    echo "== dissolving ${clade} (layer ${layer}, geometry ${geomcol}) by ${field}"
    rm -f "${polygonpath}/${clade}_species.gpkg"
    ogr2ogr -f GPKG -nln "${clade}" -nlt MULTIPOLYGON -dialect sqlite \
      -sql "SELECT ${field} AS species, \"${geomcol}\" AS geom FROM \"${layer}\" WHERE ${field} IN (SELECT ${field} FROM \"${layer}\" GROUP BY ${field} HAVING COUNT(*) = 1) UNION ALL SELECT ${field} AS species, ST_Union(ST_MakeValid(\"${geomcol}\")) AS geom FROM \"${layer}\" WHERE ${field} IN (SELECT ${field} FROM \"${layer}\" GROUP BY ${field} HAVING COUNT(*) > 1) GROUP BY ${field}" \
      "${polygonpath}/${clade}_species.gpkg" "${src}"
    nfeat=$(ogrinfo -ro -al -so "${polygonpath}/${clade}_species.gpkg" | grep -i "Feature Count" | tr -d -c 0-9)
    nspec=$(ogrinfo -ro -q -dialect sqlite -sql "SELECT COUNT(DISTINCT ${field}) AS n FROM \"${layer}\"" "${src}" | grep "n (Integer)" | tr -d -c 0-9)
    echo "   ${nfeat} species features (${nspec} distinct names in source)"
    [ "${nfeat}" = "${nspec}" ] || { echo "   COUNT MISMATCH: ${clade}"; exit 1; }
  done
fi

# ===============================================================
# Step 3. Rasterize species ranges and sum to richness
# ===============================================================
if [ "${run_rasterize}" = true ]; then

  # rasterize_clade <gpkg name>
  # Every species adds 1 to each cell it touches (-add -at). Reads the step 2
  # output (one feature per species) for clades in dissolve_clades, else the
  # projected gpkg (one feature per species). Unburned cells hold 0; no
  # NoData is set.
  rasterize_clade() {
    local clade=$1
    local src="${polygonpath}/${clade}.gpkg"
    needs_dissolve "${clade}" && src="${polygonpath}/${clade}_species.gpkg"
    local nfeatures
    nfeatures=$(ogrinfo -ro -al -so "${src}" | grep -i "Feature Count" | tr -d -c 0-9)
    echo "== rasterizing ${clade}: ${nfeatures} features"

    local res_list=(48250)
    local suffix_list=("")
    if [ "${make_coarse}" = true ]; then
      res_list=(48250 96500 193000)
      suffix_list=("" "_2x" "_4x")
    fi

    for k in "${!res_list[@]}"; do
      local rich="${outpath}/${clade}_richness${suffix_list[$k]}.tif"
      gdal_rasterize -add -burn 1 -at -init 0 -ot Int16 -of GTiff -co COMPRESS=LZW \
        -tr "${res_list[$k]}" "${res_list[$k]}" -te ${extent} \
        "${src}" "${rich}" > /dev/null
      gdal_edit.py -unsetnodata "${rich}"
      local maxval
      maxval=$(gdalinfo -stats "${rich}" | grep STATISTICS_MAXIMUM | tr -d -c 0-9.)
      echo "   ${rich##*/}: maximum species per cell = ${maxval}"
      [ -n "${maxval}" ] && [ "${maxval%.*}" -gt 0 ] || { echo "   EMPTY RASTER: ${rich}"; exit 1; }
    done
    echo "   done: ${clade}"
  }

  for clade in "${clades[@]}"; do
    wanted "${clade}" || continue
    rasterize_clade "${clade}"
  done

  # Anura is split across two source files; sum the parts
  if wanted anura1 && wanted anura2; then
  for sfx in "" $([ "${make_coarse}" = true ] && echo "_2x _4x"); do
    gdal_calc.py -A "${outpath}/anura1_richness${sfx}.tif" -B "${outpath}/anura2_richness${sfx}.tif" \
      --outfile="${outpath}/anura_richness${sfx}.tif" --calc="A+B" --type=Int16 --NoDataValue=none \
      --overwrite --quiet
  done
  fi
fi

echo "Done."