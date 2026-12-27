# Satellite Water Segmentation

Developing a reproducible Sentinel-2/Landsat water-segmentation pipeline combining NDWI/MNDWI baselines, spatial validation, and a Random Forest classifier to map surface-water change.

> **Status: under construction (Phase 1).** No results are published yet. Every figure and metric will be added only after it is measured and validated on real scenes.

## Why this project

I am an environmental engineer working in hydrology and automation. I have used GIS, Landsat, and Google Earth Engine for water-quality modelling in hydrographic basins. This project is my step from classic GIS into machine learning: first interpretable spectral indices, then a simple classifier, always with honest validation.

## Roadmap

1. **Phase 1 — Spectral indices (current):** NDWI and MNDWI from free Sentinel-2 Level-2A and Landsat 8/9 Collection 2 Level-2 imagery, with cloud masking and a fixed threshold baseline.
2. **Phase 2 — Validation:** independent manual labels, spatial test blocks, confusion matrix, F1 and IoU for the water class.
3. **Phase 3 — Machine learning:** Random Forest compared fairly against the index baselines on the same test set.
4. **Phase 4 — Before/after map:** two dates compared only on pixels valid in both, with sources and limitations stated.

## Method (Phase 1)

Water absorbs short-wave infrared (SWIR) strongly while reflecting some green light, so:

```
MNDWI = (Green - SWIR1) / (Green + SWIR1)
NDWI  = (Green - NIR)   / (Green + NIR)
```

Pixels with MNDWI > 0 are classified as water in the baseline. Bands:

| Sensor | Green | NIR | SWIR1 | Quality |
|---|---|---|---|---|
| Sentinel-2 L2A | B03 | B08 | B11 | SCL |
| Landsat 8/9 C2 L2 | SR_B3 | SR_B5 | SR_B6 | QA_PIXEL |

Data are free: Sentinel-2 and Landsat via Earth Search / Planetary Computer STAC catalogues, Copernicus Data Space, or USGS EarthExplorer. Scene IDs and parameters will be recorded here; full scenes are never committed to this repository.

## Repository structure

```
src/water_segmentation/   # index functions
tests/                    # synthetic exactness tests
data/                     # data notes only; imagery stays out of Git
```

## Run the tests

```bash
python -m pip install -r requirements.txt
python -m pytest tests/ -q
```

The tests include a hand-computed 5x5 synthetic case proving the MNDWI calculation is exact (within float32 tolerance), plus edge cases for zero denominators and invalid pixels.

## Limitations

- Turbid water, aquatic vegetation, shadows, and mixed edge pixels can confuse index thresholds.
- Cloud cover in Colombia limits usable dates; unobserved pixels are reported as such, never as water loss.
- Index results depend on sensor resolution; Sentinel-2 MNDWI is computed on a declared common grid.

## Author

Paula Murcia — environmental engineer (UNAL), GIS & data.
