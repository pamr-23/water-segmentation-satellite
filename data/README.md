# Data

No imagery or derived rasters are stored in this repository. Scenes are free
and fetched on demand as windowed Cloud-Optimized GeoTIFF crops; this file
records exactly which scene was used so anyone can reproduce the work.

## Sources

- Sentinel-2 Level-2A via Earth Search STAC (no paid account), Planetary
  Computer, or Copernicus Data Space (free registration).
- Landsat 8/9 Collection 2 Level-2 via Earth Search / Planetary Computer
  STAC, or USGS EarthExplorer (free registration).
- Secondary references only: JRC Global Surface Water, ESA WorldCover.

## Scenes used

| Date (UTC) | Scene ID | AOI | Tile cloud cover | Scaling |
|---|---|---|---:|---|
| 2026-12-25 15:21:30 | `S2B_18NYM_20261225_1_L2A` | Laguna de Tota, Boyacá, Colombia; bbox WGS84 `[-72.992, 5.485, -72.835, 5.595]` | 18.84% | Earth Search `earthsearch:boa_offset_applied=true`, so reflectance = DN × 0.0001 |

Bands read as AOI crops only: B03 green (10 m), B11 SWIR (20 m, bilinear to
10 m), and SCL (20 m, nearest-neighbour to 10 m). Invalid SCL classes:
0, 1, 3, 8, 9, 10, 11.
