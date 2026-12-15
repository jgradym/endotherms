#!/usr/bin/env bash
# 0_cbpm_npp.sh
# ---------------------------------------------------------------
# Marine net primary production (NPP) input: Carbon-based Productivity
# Model (CBPM) monthly HDF files (Oregon State Ocean Productivity,
# 1080 x 2160 equirectangular, mg C m^-2 d^-1) to a 2003-2022 mean GeoTIFF.
#
# Step 1: HDF -> georeferenced GeoTIFF (EPSG:4326, global extent)
# Step 2: annual means
# Step 3: multi-year mean across annual means
#
# Requires GDAL with the HDF4 driver and Python with rasterio and numpy.
# Run once, in Terminal:
#   export PREDATION_DATA_ROOT="<path to data root>"
#   chmod +x 0_cbpm_npp.sh; ./0_cbpm_npp.sh
# Output, read by module 1.2 (marine_env) of spatial_analysis.R:
#   Spatial_data/marine/npp/cpbm/cbpm_npp_2003_2022_mean.tif
# ---------------------------------------------------------------
set -euo pipefail

# ---------------- paths ----------------
# root: data root folder, shared with spatial_analysis.R. Set the
# environment variable PREDATION_DATA_ROOT before running
root="${PREDATION_DATA_ROOT:?Set PREDATION_DATA_ROOT to the data root folder}"
[ -d "${root}" ] || { echo "Data root not found: ${root}"; exit 1; }
cbpm_dir="${root}/Spatial_data/marine/npp/cpbm"
IN_ROOT="${cbpm_dir}/npp_cbpm_hdf"                 # cbpm.m.YYYY/ subfolders with .hdf
TIF_DIR="${cbpm_dir}/npp_cbpm_tif"                 # YYYY/ subfolders with per-file GeoTIFFs
ANNUAL_DIR="${cbpm_dir}/npp_cbpm_annual"           # annual means (written by this script)
FINAL_TIF="${cbpm_dir}/cbpm_npp_2003_2022_mean.tif"
YEARS_START=2003
YEARS_END=2022

GTIFF_CO="-co COMPRESS=LZW -co PREDICTOR=2 -co TILED=YES -co BIGTIFF=IF_SAFER"

mkdir -p "${TIF_DIR}" "${ANNUAL_DIR}"

# ---------------- dependency checks ----------------
command -v gdalinfo >/dev/null 2>&1 || { echo "gdalinfo not found"; exit 1; }
command -v gdal_translate >/dev/null 2>&1 || { echo "gdal_translate not found"; exit 1; }
python3 -c "import rasterio, numpy" 2>/dev/null || {
  echo "Python packages missing: conda install -c conda-forge rasterio numpy"; exit 1; }
gdalinfo --formats | grep -qi "HDF4.*HDF4 Image" || {
  echo "HDF4 driver not detected by GDAL"; exit 1; }

# ---------------- helper: per-cell mean over any number of rasters ----------------
STACK_MEAN="${cbpm_dir}/stack_mean.py"
cat > "${STACK_MEAN}" <<'PY'
import sys, warnings, numpy as np, rasterio
from rasterio.errors import NotGeoreferencedWarning
warnings.filterwarnings("ignore", category=NotGeoreferencedWarning)

# Usage: stack_mean.py out.tif in1.tif in2.tif ...
out, ins = sys.argv[1], sys.argv[2:]
if not ins:
    raise SystemExit("No input rasters.")

with rasterio.open(ins[0]) as src0:
    profile = src0.profile.copy()
profile.update(count=1, dtype="float32", compress="lzw", tiled=True,
               BIGTIFF="IF_SAFER", nodata=np.nan)

sum_arr = count_arr = None
for fp in ins:
    with rasterio.open(fp) as src:
        arr = src.read(1, masked=True)
    if sum_arr is None:
        sum_arr = np.zeros(arr.shape, dtype=np.float64)
        count_arr = np.zeros(arr.shape, dtype=np.uint32)
    m = ~arr.mask
    sum_arr[m] += arr.data[m]
    count_arr[m] += 1

with np.errstate(invalid="ignore", divide="ignore"):
    mean = (sum_arr / count_arr).astype("float32")
mean[count_arr == 0] = np.nan

with rasterio.open(out, "w", **profile) as dst:
    dst.write(mean, 1)
PY

# ---------------- step 1: HDF -> GeoTIFF ----------------
for Y in $(seq "${YEARS_START}" "${YEARS_END}"); do
  IN_YEAR="${IN_ROOT}/cbpm.m.${Y}"
  OUT_YEAR="${TIF_DIR}/${Y}"
  mkdir -p "${OUT_YEAR}"
  [ -d "${IN_YEAR}" ] || { echo "Skip ${Y}: ${IN_YEAR} not found"; continue; }

  shopt -s nullglob
  for H in "${IN_YEAR}"/cbpm.*.hdf; do
    OUT_TIF="${OUT_YEAR}/$(basename "${H}" .hdf).tif"
    [ -s "${OUT_TIF}" ] && continue
    gdal_translate "${H}" "${OUT_TIF}" -of GTiff \
      -a_srs EPSG:4326 -a_ullr -180 90 180 -90 ${GTIFF_CO} > /dev/null
  done
  echo "[${Y}] HDF -> GeoTIFF complete"
done

# ---------------- step 2: annual means ----------------
for Y in $(seq "${YEARS_START}" "${YEARS_END}"); do
  OUT_ANNUAL="${ANNUAL_DIR}/cbpm_annual_mean_${Y}.tif"
  [ -s "${OUT_ANNUAL}" ] && continue
  shopt -s nullglob
  files=("${TIF_DIR}/${Y}"/cbpm.*.tif)
  [ ${#files[@]} -eq 0 ] && { echo "No GeoTIFFs for ${Y}"; continue; }
  echo "[${Y}] annual mean of ${#files[@]} files"
  python3 "${STACK_MEAN}" "${OUT_ANNUAL}" "${files[@]}"
done

# ---------------- step 3: multi-year mean ----------------
ANNUALS=()
for Y in $(seq "${YEARS_START}" "${YEARS_END}"); do
  A="${ANNUAL_DIR}/cbpm_annual_mean_${Y}.tif"
  [ -s "${A}" ] && ANNUALS+=("${A}")
done
[ ${#ANNUALS[@]} -ge 2 ] || { echo "Fewer than two annual rasters; no multi-year mean"; exit 1; }

echo "Multi-year mean of ${#ANNUALS[@]} years -> ${FINAL_TIF}"
python3 "${STACK_MEAN}" "${FINAL_TIF}" "${ANNUALS[@]}"
echo "Done."
