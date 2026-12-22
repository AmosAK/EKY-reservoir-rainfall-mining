# Rainfall and surface mining as drivers of satellite-derived water clarity in Eastern Kentucky coalfield reservoirs, 2017–2026

Data and code for:

> Akwemoh, A.F.; Gyawali, B.R.; Basnet, U.; Adhikari, S.; Satyal, A.; Oyebode, O.; Zourarakis, D.P. *Rainfall and Surface Mining as Drivers of
> Satellite-Derived Water Clarity in Eastern Kentucky Coalfield Reservoirs, 2017–2026.*

The analysis relates station-level Sentinel-2 and Landsat 8/9 turbidity and Secchi depth at 12 reservoirs to
PRISM antecedent rainfall and to two measures of mining in each delineated watershed (surface-mine permit
coverage and SkyTruth's annual satellite-mapped mine land), using mixed-effects
models with small-sample inference, storm-recovery comparisons, trend tests and power analysis. Version 1.1.0 adds
watershed-mean rainfall, propagation of the satellite retrieval uncertainty, inflow discharge at four USGS gauges,
reservoir residence time, distance-weighted mining and the risk of post-storm turbidity spikes.

## Quick start

```bash
pip install -r requirements.txt
python run_all.py          # about 25 minutes (13_retrieval_uncertainty.py takes ~20); writes results/ and figures/
```

`run_all.py` first runs `scripts/00_get_inputs.py`, which downloads the input satellite series (below) and checks
their SHA-256 checksums.

## Input satellite data (not part of this archive)

The water-quality series come from a separate, archived dataset:

- Akwemoh, A.F.; Gyawali, B.R.; Basnet, U.; Zourarakis, D.P. Data and code for: Transferring Sentinel-2 and Landsat 8/9
  water-quality retrievals to data-scarce Appalachian coalfield reservoirs, version 1.2.1. Zenodo.
  https://doi.org/10.5281/zenodo.24413005 (files `data/eky_timeseries_sentinel2.csv`,
  `data/eky_timeseries_landsat89.csv`, `data/eky_stations.csv`).

They are downloaded into `data/paper1/`. Without internet access, copy those three files there by hand.

## Contents

| Path | What it is |
|---|---|
| `data/eky_prism_antecedent_by_image.csv` | PRISM rainfall over the preceding 1–30 days, 7-day temperature and days since a ≥ 25 mm day, for every station-date of both sensors |
| `data/eky_prism_watershed_daily.csv` | Daily PRISM precipitation and temperature averaged over each of the 12 watersheds, 2016–2026, from `earth_engine/eky_prism_watershed.js` |
| `data/eky_usgs_daily_discharge.csv` | USGS daily mean discharge (cfs) at seven gauges, 2016–2026 (NWIS, https://doi.org/10.5066/F7P55KJN); four upstream gauges are used |
| `data/eky_distance_weighted_mining.csv` | SkyTruth mine land per watershed, unweighted and weighted by distance to the stations (`provenance/distance_weighting.py`) |
| `data/eky_prism_daily.csv` | Daily PRISM precipitation and temperature at the 37 stations, 2016–2026 (Figure 3) |
| `data/eky_watershed_mining.csv` | % of each StreamStats watershed under Kentucky (+ current Virginia, Fishtrap) mine permits: all, surface, underground, active, issued since 2010 |
| `data/eky_watershed_mining_KYonly.csv` | Same, Kentucky permits only |
| `data/eky_watershed_mining_ArcGIS_vs_Python.csv` | Independent ArcGIS Pro check (agreement within 0.01 points) |
| `data/eky_skytruth_mining.csv` | SkyTruth mine land per watershed: ever (1985–2024), 2015–2024, only before 2000, median first/last year (Table S2) |
| `data/eky_skytruth_mining_by_year.csv` | % of each watershed mapped by SkyTruth as active mine land, each year 1985–2024 |
| `data/eky_watershed_nlcd.csv` | NLCD pixel counts per class in each watershed (2001, 2011, 2019, 2021), from `earth_engine/eky_nlcd_landcover.js` |
| `data/eky_watershed_landcover.csv` | Land-cover shares per watershed and year (forest, developed, barren, shrub/herbaceous, agriculture, water/wetland) |
| `data/eky_buffer_mining.csv` | % of land under permits within 5, 10 and 20 km of the stations |
| `data/eky_watershed_check.csv` | Watershed areas, outlets and station containment |
| `data/eky_reservoir_morphology_NID.csv` | Dam and reservoir characteristics from the National Inventory of Dams (Table S1) |
| `data/va_fishtrap_permit_classification.csv` | How each Virginia permit in the Fishtrap watershed was classed |
| `gis/eky_reservoir_watersheds.gpkg` | 12 StreamStats watersheds (EPSG:5070) |
| `gis/eky_station_10km_buffers.gpkg` | 10 km buffers around each reservoir's stations |
| `gis/va_current_permits_fishtrap.gpkg` | Current Virginia coal permits in the Fishtrap watershed |
| `earth_engine/eky_nlcd_landcover.js` | Google Earth Engine script that exports NLCD land-cover pixel counts for the 12 watersheds |
| `earth_engine/eky_prism_watershed.js` | Google Earth Engine script that exports daily PRISM averaged over each watershed (polygons embedded) |
| `earth_engine/eky_prism_drivers.js` | Google Earth Engine script that exports daily PRISM at the 37 stations |
| `scripts/` | Analysis scripts (below) |
| `provenance/` | Scripts that produced the derived inputs (need the raw downloads listed in each header) |
| `results/` | Every table in the paper as CSV |
| `figures/` | Figures 1–7 and S1–S4 |

## Scripts and outputs

Result file names keep the numbering of an earlier draft: `table2_*` is Table 3 in the paper, `table3_*` Table 4, and so on up to `table9_*` = Table 10; `table_landcover_by_watershed.csv` is Table 2; `tableS2*` files are Table S5 in the supplement.

| Script | Paper item | Output |
|---|---|---|
| `01_reservoir_summary.py` | Table 1; Section 3.1 correlations | `table1_reservoirs.csv`, `lake_level_spearman.csv`, `mining_vs_watershed_area.csv`, `between_lake_spread.csv` |
| `02_mixed_models.py` | Tables 3, 4, 6, 8 | `table2_mining_level_models.csv`, `table3_rain_models.csv`, `rain_effect_predictions.csv`, `table5_trend_structure.csv`, `overall_trend_terms.csv`, `table7_power_mde.csv`, `trend_interaction_buffer.csv` |
| `03_storm_recovery.py` | Table 5, Figure 7 | `table4_storm_recovery.csv`, `turbidity_by_rain_class_S2.csv` |
| `04_trends.py` | Table 7 | `table6_mann_kendall.csv`, `trend_slopes_vs_mining.csv` |
| `05_robustness.py` | Table 9, Table S5 | `table8_cloud_sensitivity.csv`, `tableS2A`–`tableS2E_*.csv` |
| `06_figures.py` | Figures 2–7, S1–S4 | `figures/*.png` |
| `08_landcover.py` | Table S5 panel D, Table S3 | `tableS2D_landcover.csv`, `landcover_vs_mining.csv`, `data/eky_watershed_landcover.csv` |
| `07_active_mining.py` | Table 10 | `table9_active_mining_within.csv`, `table9_active_mining_leave_one_out.csv` |
| `10_other_sources.py` | Section 3.5 other sources (forest loss, years since mining, roads, slope, soil K factor, carbonate bedrock), Table S5 panel D additions, 5 km buffer check, developed-land change | `other_sources_vs_mining.csv`, `tableS2D_other_sources.csv`, `buffer5_mining_level.csv`, `developed_change.csv` |
| `11_rain_landcover.py` | Table 2 (land cover by watershed); Section 3.2 rain response by reservoir, land cover and watershed size; Table S6 | `table_landcover_by_watershed.csv`, `rain_effect_by_reservoir.csv`, `rain_effect_vs_landcover_spearman.csv`, `rain_x_landcover.csv`, `rain_x_watershed_size.csv` |
| `12_watershed_rainfall.py` | Section 3.7, Table 11 rows 1–2 | `watershed_vs_station_rain.csv`, `watershed_station_rain_correlation.csv` |
| `13_retrieval_uncertainty.py` (+ `mc_worker.py`) | Sections 2.6 and 3.7, Table 11 rows 3–4 | `retrieval_uncertainty_draws.csv`, `retrieval_uncertainty_mc.csv` |
| `14_inflow_discharge.py` | Section 3.8 inflow discharge | `discharge_vs_rain_models.csv`, `gauge_runoff.csv` |
| `15_residence_time.py` | Section 3.8 residence time (run after 14) | `residence_time.csv`, `residence_time_models.csv` |
| `16_distance_weighted_mining.py` | Section 3.8 distance-weighted mining | `distance_weighted_mining_models.csv` |
| `17_exceedance.py` | Section 3.8, Table 12 | `exceedance_by_rain.csv`, `exceedance_gee.csv` |
| `09_coauthor_checks.py` | t(9) p-values in Tables 4 and 6, Table 5 CIs, Table 7 without 2026, Table S5 nesting and in-domain checks, Table 10 BH, Cranks Creek in-domain share by year | `check_A`–`check_H_*.csv` |

SkyTruth data (MTM_Annual_Extent, updated 4 November 2025) come from https://www.skytruth.org/mtr-data-files/;
`provenance/skytruth_mining.py` turns the yearly GeoTIFFs (EPSG:5072 folder) into the two SkyTruth CSVs. The rasters
themselves are not redistributed here. SkyTruth data are © SkyTruth, licensed under the Apache License 2.0;
see `LICENSE-DATA.md`.

Forest loss outside mine land comes from Hansen Global Forest Change v1.12 via `provenance/forest_loss.py`; road density and slope from `earth_engine/eky_roads_slope.js` (`data/eky_watershed_roads_slope.csv`). Mean soil K factor (`data/eky_watershed_soils_k.csv`) and bedrock lithology shares (`data/eky_watershed_geology_sgmc.csv`) were computed in ArcGIS Pro; the raw tool outputs and the steps are in `provenance/` (see `provenance/arcgis_soils_geology.md`). Land cover on mined land by time since mining (Table S4) comes from `provenance/skytruth_lastyear.py` and `provenance/minedland_landcover.py`, using Annual NLCD Collection 1.1 for 2024 exported with `earth_engine/eky_annual_nlcd_latest_export.js` (`data/eky_minedland_landcover.csv`), with legacy NLCD 2021 (`earth_engine/eky_nlcd2021_export.js`) as a comparison (`data/eky_minedland_landcover_nlcd2021.csv`).

Figure 1 was drawn in ArcGIS Pro from `gis/` and `data/eky_watershed_mining.csv`. Figure 2 (workflow) is drawn by `06_figures.py`. Figure 3 is drawn by `06_figures.py` from
`data/eky_prism_daily.csv`.

## Methods in brief

- In-domain filter: a station-date is used when turbidity and Secchi depth are both in-domain. TSS is not analysed (it could not be validated locally).
- Models: `log10(Y) ~ log(1+P7) + log(1+P1) + season + temperature + year (+ mining terms)`, reservoir random intercept
  (and random slope where stated), station variance component; REML; best converged fit of L-BFGS, Powell and
  Nelder–Mead.
- Watershed rainfall: as station rainfall, but from `data/eky_prism_watershed_daily.csv` (`common.load_ws`).
- Retrieval uncertainty: 200 draws per scenario from each retrieval's 10th–90th percentile interval (split normal, log10 scale), with and without a shared error per reservoir; Rubin's rules.
- Mining terms: *t* test on 9 df (11 reservoirs − 2). Cave Run is excluded from the models (25 in-domain
  Sentinel-2 dates).

## Licence

Code: MIT (`LICENSE`). Data in `data/` and `gis/`: CC BY 4.0 (`LICENSE-DATA.md`).
