# Extreme rainfall frequency and SST sensitivity in Brays Bayou, Houston

This folder contains the code for my CEVE 543 final project. The project estimates rainfall
depth-frequency curves for the Brays Bayou watershed (above USGS gauge 08075000) in three ways: from
HCFCD rain gauges, from the AORC gridded precipitation record, and from stochastic storm transposition
(SST) with RainyDay. It then tests how the SST estimates change with the transposition domain, the
removal of Hurricane Harvey, the duration used to rank catalog storms, and the catalog size.

The scripts produce all figures (Figures 1–7) and tables (Tables 1–4) in the paper. Figure S1 is a flowchart I drew by hand.

## Setup

The code was run on macOS with the conda environment in `environment_ceve543.yml`:

```bash
conda env create -f environment_ceve543.yml
conda activate ceve543
```

This folder has to stay inside the RainyDay repository, because `09_rainyday_runs.py` calls RainyDay
from `../Source`.

## Data

AORC v1.1 is downloaded automatically from the public NOAA bucket on AWS (`s3://noaa-nws-aorc-v1-1-1km`)
by `01_download_aorc.py`. The HCFCD 5-minute rainfall workbooks (one file per year, 2002–2024, 2.1 GB)
are kept outside git and go in `data/gauges/Historial Rainfall Data/` before running. The gauge location
file and the watershed boundary are included in `data/gauges/` and `data/gis/`.

## Running everything

All steps are collected in `code/run_all.sh`. To reproduce the paper from scratch:

```bash
cd code
bash run_all.sh all
```

This runs three stages in order, and each stage can also be run on its own:

```bash
bash run_all.sh data       # download AORC and prepare all inputs (several hours, mostly downloading)
bash run_all.sh rainyday   # the 47 RainyDay runs used in the paper (about 25 hours in total)
bash run_all.sh figures    # all figures and tables (about 15 minutes)
```

**To regenerate all figures and tables, run `bash run_all.sh figures`.** This needs the outputs of the
first two stages, i.e. `data/processed/` and `results/rainyday/`. Since the RainyDay stage takes about a
day, it only needs to be run once; after that the figures and tables can be remade in a few minutes.

To use a specific interpreter, set `PY`, e.g.
`PY=/opt/anaconda3/envs/ceve543/bin/python bash run_all.sh figures`.

The results are deterministic: RainyDay fixes its random seed (`np.random.seed(0)`) and the bootstrap in
the GEV analysis uses `seed = 0`, so rerunning gives the same numbers.

## Figures and tables

Figures are saved in `figures/` as PNG and PDF, and the four paper tables are saved in `tables/` as CSV.
Tables that one script writes and a later script reads, such as the fitted return levels or the storm
catalogs, are kept in `tables/intermediate/`.

| Paper | File | Script |
|---|---|---|
| Figure 1 | `figures/fig1_study_area` | `11_figures_historical.py` |
| Figure 2 | `figures/fig2_coast_gradient` | `11_figures_historical.py` |
| Figure 3 | `figures/fig3_point_ratios` | `11_figures_historical.py` |
| Figure 4 | `figures/fig4_basin_idf` | `13_figures_rainyday.py` |
| Figure 5 | `figures/fig5_sensitivity_heatmap` | `17_sensitivity_figures.py` |
| Figure 6 | `figures/fig6_harvey` | `16_harvey_diagnostics.py` |
| Figure 7 | `figures/fig7_footprint_hist` | `17_sensitivity_figures.py` |
| Tables 1–4 | `tables/table1_configurations.csv` … `tables/table4_change_ranges.csv` | `18_report_tables.py` |

## Description of the scripts

The scripts are numbered in the order they run. Shared settings (paths, study period, durations and
return periods) are in `config.py`, and the helper modules are `aorc_qc.py` (removes corrupted AORC
hours), `idf_utils.py` (annual maxima, GEV fitting with L-moments, bootstrap) and `plot.py`.

Scripts 01–07 prepare the data. `01` downloads AORC for the study region at its native 0.8-km
resolution. `02` converts the HCFCD 5-minute records to hourly totals in UTC, and `02b` locates the
gauges relative to the watershed. `03` checks the timing between gauges and AORC by lag correlation and
confirms that no time shift is needed. `04` applies the AORC quality control and averages 4 × 4 cells to
the 3.5-km grid used by RainyDay. `05` builds the D100, D200 and D300 transposition domains, `06` extracts
the AORC series at each gauge and over the watershed, and `07` screens the gauge records for outages.

Script 08 fits the GEV distribution to the annual maxima of the gauge and AORC series, both at the
11 point gauges and for the watershed average, with bootstrap intervals.

Script 09 runs RainyDay. Each SST configuration is one catalog run followed by one run per duration,
each with 1,000 synthetic years and 100 realizations. The configurations are those in Table 1:

| Configuration | RainyDay catalog | Durations (h) |
|---|---|---|
| Baseline | `cat_D200_basin_72h_m460` | 1, 3, 6, 12, 24, 72 |
| Smaller / larger domain | `cat_D100_basin_72h_m460`, `cat_D300_basin_72h_m460` | 1, 3, 6, 12, 24, 72 |
| Harvey excluded | baseline catalog with storms 460 and 412 excluded | 1, 3, 6, 12, 24, 72 |
| 24-h ranked catalog | `cat_D200_basin_24h_m460` | 1, 3, 6, 12, 24 |
| Smaller / larger catalog | `cat_D200_basin_72h_m230`, `cat_D200_basin_72h_m1000` | 1, 3, 6, 12, 24, 72 |

Storms 460 and 412 are the two Harvey windows in the baseline catalog (ranks 1 and 49 in
`tables/intermediate/catalog_cat_D200_basin_72h_m460.csv`). The runtime and memory of each run are
logged in `results/rainyday/run_log.csv`.

Scripts 10–18 make the figures and tables. `10` computes the mean annual maxima on the 3.5-km grid used
in Figure 2, and `12` reads the RainyDay output and computes the SST return levels. `14` moves the
watershed footprint to every admissible position in the domains for Figure 7, and `15` refits the AORC
GEV without 2017 for Figure 6. The remaining scripts draw the figures and write the tables listed above.
