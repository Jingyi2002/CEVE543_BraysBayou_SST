#!/usr/bin/env bash
# Reproduce all figures and tables of the paper.
#
# Usage (from CEVE_543/code, inside the ceve543 conda environment):
#   bash run_all.sh data       # 01-07  download AORC, process HCFCD gauges, build grids/domains/series
#   bash run_all.sh rainyday   # 09     all RainyDay SST runs used in the paper (about 1 day, sequential)
#   bash run_all.sh figures    # 08, 10-18  Figures 1-7 and Tables 1-4 (about 15 min)
#   bash run_all.sh all        # the three stages in order
#
# Set PY to use a specific interpreter, e.g. PY=/opt/anaconda3/envs/ceve543/bin/python bash run_all.sh all
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python}
YEARS=$(seq 2002 2024)

stage_data() {
  $PY 01_download_aorc.py $YEARS               # AORC v1.1 native grid, monthly files (~13 GB download)
  $PY 01_download_aorc.py --first-hour 2025    # last hour of 2024 in the hour-ending convention
  $PY 02_hcfcd_to_hourly.py $YEARS             # HCFCD 5-min workbooks -> hourly UTC
  $PY 02b_gauge_metadata.py                    # gauge locations, in-basin flags, distances
  $PY 03_qc_time_alignment.py 2016 2017        # gauge vs AORC lag correlation -> time offset (0 h)
  $PY 04_coarsen_aorc.py $YEARS                # 4 x 4 block mean -> 3.5-km grid, RainyDay inputs
  $PY 05_domains.py                            # D100 / D200 / D300 transposition domains
  $PY 06_extract_aorc_series.py                # AORC point and basin series at both resolutions
  $PY 07_gauge_screening.py                    # gauge outages and gauge-year validity
}

stage_rainyday() {
  R="$PY 09_rainyday_runs.py"
  ALL="72 24 12 6 3 1"
  # Baseline (Table 1, row 1): D200, catalog ranked by 72-h depth, m = 460
  $R catalog   --domain D200 --area basin --catdur 72 --m 460
  $R durations --catalog cat_D200_basin_72h_m460 --durations $ALL --nreal 100
  # E2: Harvey removed. 460 and 412 are RainyDay's storm file numbers (= 461 - rank) of the two Harvey
  # windows, ranks 1 and 49 in tables/intermediate/catalog_cat_D200_basin_72h_m460.csv (written by 12).
  $R durations --catalog cat_D200_basin_72h_m460 --durations $ALL --nreal 100 --exclude 460 412 --suffix _noharvey
  # E1: smaller and larger domains
  for D in D100 D300; do
    $R catalog   --domain $D --area basin --catdur 72 --m 460
    $R durations --catalog cat_${D}_basin_72h_m460 --durations $ALL --nreal 100
  done
  # E3: catalog ranked by 24-h depth (serves durations up to 24 h only)
  $R catalog   --domain D200 --area basin --catdur 24 --m 460
  $R durations --catalog cat_D200_basin_24h_m460 --durations 24 12 6 3 1 --nreal 100
  # E4: catalog size
  for M in 230 1000; do
    $R catalog   --domain D200 --area basin --catdur 72 --m $M
    $R durations --catalog cat_D200_basin_72h_m$M --durations $ALL --nreal 100
  done
}

stage_figures() {
  $PY 08_historical_idf.py                     # annual maxima, GEV (L-moments), bootstrap, Thiessen
  $PY 10_domain_diagnostics.py                 # mean annual maxima on the 3.5-km grid, distance to coast
  $PY 11_figures_historical.py                 # Figures 1, 2, 3
  $PY 12_rainyday_postprocess.py               # catalog diagnostics, SST return levels
  $PY 13_figures_rainyday.py                   # Figure 4
  $PY 14_footprint_homogeneity.py              # basin-footprint annual maxima at every admissible position
  $PY 15_hist_harvey_sensitivity.py            # AORC GEV with and without 2017
  $PY 16_harvey_diagnostics.py                 # Figure 6, Harvey share of the simulated tail
  $PY 17_sensitivity_figures.py                # Figures 5 and 7
  $PY 18_report_tables.py                      # Tables 1-4
}

case "${1:-}" in
  data)     stage_data ;;
  rainyday) stage_rainyday ;;
  figures)  stage_figures ;;
  all)      stage_data; stage_rainyday; stage_figures ;;
  *)        echo "usage: bash run_all.sh {data|rainyday|figures|all}"; exit 1 ;;
esac
echo "run_all.sh ${1}: done"
