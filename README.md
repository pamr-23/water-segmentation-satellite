# Satellite Water Segmentation

Developing a reproducible Sentinel-2/Landsat water-segmentation pipeline combining NDWI/MNDWI baselines, spatial validation, and a Random Forest classifier to map surface-water change.

> **Status: Phase 1 first real result published.** Independent validation and machine learning are still pending; no accuracy claim is made yet.

## First real result — Laguna de Tota, Colombia

Sentinel-2B Level-2A scene `S2B_18NYM_20261225_1_L2A` (2026-12-25) was read as a free Earth Search COG crop over Laguna de Tota, Boyacá. B11 was resampled from 20 m to the 10 m B03 grid, clouds/shadows were masked with SCL, and water was classified with MNDWI > 0.

- **Water area:** **53.71 km²** on valid pixels.
- **Valid pixels:** 86.65% of the AOI; 13.35% invalid (cloud/shadow/other SCL), reported as unobserved, not as non-water.
- **Sanity check only:** SCL water class sums 53.92 km². This is not independent validation.
- Full method, metadata, limitations, and figure: [`outputs/phase1_laguna_de_tota/`](outputs/phase1_laguna_de_tota/README.md).

![Laguna de Tota MNDWI Phase 1](outputs/phase1_laguna_de_tota/laguna_de_tota_mndwi_phase1.png)

## Why this project

I am an environmental engineer working in hydrology and automation. I have used GIS, Landsat, and Google Earth Engine for water-quality modelling in hydrographic basins. This project is my step from classic GIS into machine learning: first interpretable spectral indices, then a simple classifier, always with honest validation.

## Roadmap

1. **Phase 1 — Spectral indices (first result done):** MNDWI from free Sentinel-2 Level-2A imagery, cloud masking, fixed threshold baseline, area on valid pixels.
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

Data are free: Sentinel-2 and Landsat via Earth Search / Planetary Computer STAC catalogues, Copernicus Data Space, or USGS EarthExplorer. Scene IDs and parameters are recorded in [`data/README.md`](data/README.md); full scenes and derived rasters are never committed to this repository.

### Geospatial specification

- Inputs: B03 `(1224, 1746)` `uint16`; native B11/SCL `(612, 873)` `uint16`/`uint8`, resampled to `(1224, 1746)`.
- Outputs: reflectance and MNDWI `(1224, 1746)` `float32`; valid/water masks `(1224, 1746)` `bool`.
- Complexity: vectorized NumPy, no Python pixel loop; `O(N)` time and memory for `N = 2,137,104` pixels.
- Synthetic test: known 5×5 green/SWIR matrices checked against exact rational MNDWI values; threshold `> 0` gives exactly 5 water pixels.

## Repository structure

```
src/water_segmentation/   # index functions
scripts/run_phase1.py     # reproducible Laguna de Tota Phase 1 run
outputs/                  # summary figure, metadata, and report only
tests/                    # synthetic exactness tests
data/                     # data notes only; imagery stays out of Git
```

## Reproduce Phase 1

```bash
python -m pip install -r requirements.txt
python scripts/run_phase1.py
```

The script searches Earth Search STAC, reads only the AOI window from the COGs, writes the figure and metadata under `outputs/phase1_laguna_de_tota/`, and regenerates derived GeoTIFF crops locally.

## Run the tests

```bash
python -m pip install -r requirements.txt pytest
python -m pytest tests/ -q
```

The tests include a hand-computed 5x5 synthetic case proving the MNDWI calculation is exact (within float32 tolerance), plus edge cases for zero denominators and invalid pixels.

## Limitations

- Resampling B11 from 20 m to 10 m does not create true 10 m detail.
- Turbid water, aquatic vegetation, shadows, and mixed edge pixels can confuse index thresholds.
- Cloud cover in Colombia limits usable dates; unobserved pixels are reported as such, never as water loss.
- No independent validation yet; SCL agreement is only a sanity check from the same Sentinel-2 product.

## Author

Paula Murcia — environmental engineer (UNAL), GIS & data.
