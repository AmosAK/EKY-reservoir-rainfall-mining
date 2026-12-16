# Soils and geology (ArcGIS Pro)

Watershed boundaries: `gis/` (EKY_reservoir_watersheds), zone field `lake`.

## Soil erodibility (K factor)
1. Source: Esri Living Atlas image service "USA SSURGO - Erodibility Factor" (USDA NRCS gridded SSURGO, 30 m, December 2025 publication; K factor not adjusted for rock fragments, Kf; values stored as K x 100).
2. Spatial Analyst > Extract by Mask: input = the image service, mask = EKY_reservoir_watersheds;
   environments: output coordinate system = that of the watersheds, cell size = 30 m. Output soils_k_eky2.tif (NoData where SSURGO has no K value).
3. Zonal Statistics as Table: zones = watersheds (`lake`), value raster = soils_k_eky2.tif, statistics = All, ignore NoData.
   Raw output: `EKY_soils_k_zonal.csv`. Divided by 100 and coverage computed against StreamStats areas -> `data/eky_watershed_soils_k.csv` (coverage 92-100%).

## Geology
1. Source: USGS State Geologic Map Compilation (SGMC; Horton et al., 2017, https://doi.org/10.3133/ds1052), layer SGMC_Geology,
   which covers both Kentucky and Virginia (the KGS 1:500,000 map stops at the state line, missing part of Fishtrap).
2. Select By Location (intersect watersheds) > Export Features (sgmc_eky).
3. Tabulate Intersection: zones = watersheds (`lake`), class features = sgmc_eky, class field = GENERALIZED_LITH.
   Raw output: `EKY_geology_sgmc_tabulate.csv`. Only the PERCENTAGE column is used (the AREA column was computed in
   Web Mercator and is inflated by about 1.6x; percentages are unaffected). Pivoted to `data/eky_watershed_geology_sgmc.csv`.
