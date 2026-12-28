"""Phase 1: Sentinel-2 MNDWI water segmentation for Laguna de Tota, Colombia.

Geospatial specification (Paula's rule)
----------------------------------------
Inputs read as windowed COG crops:
  B03 green DN: shape (H, W), dtype uint16, 10 m.
  B11 SWIR DN: native shape (H/2, W/2), dtype uint16, 20 m, resampled to (H, W).
  SCL classes: native shape (H/2, W/2), dtype uint8, 20 m, nearest-neighbour to (H, W).
Outputs:
  reflectance B03/B11: shape (H, W), dtype float32.
  valid mask and water mask: shape (H, W), dtype bool.
  MNDWI: shape (H, W), dtype float32, NaN where invalid/denominator zero.
Complexity: all raster algebra is vectorized NumPy, O(N) time and O(N) memory
for N=H*W pixels; no Python loop over pixels. COG window reads are O(N).
Synthetic exactness test: see synthetic_5x5_test() below. It checks rational
MNDWI values and exactly 5 positive pixels with threshold > 0.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import rasterio
import requests
from matplotlib.colors import ListedColormap
from rasterio.enums import Resampling
from rasterio.transform import Affine
from rasterio.warp import transform_bounds
from rasterio.windows import from_bounds

AOI_NAME = "Laguna de Tota, Boyacá, Colombia"
AOI_BBOX_WGS84 = (-72.992, 5.485, -72.835, 5.595)  # min lon, min lat, max lon, max lat
SCENE_ID = "S2B_18NYM_20261225_1_L2A"
STAC_SEARCH = "https://earth-search.aws.element84.com/v1/search"
OUT = Path(__file__).resolve().parents[1] / "outputs" / "phase1_laguna_de_tota"
INVALID_SCL = np.array([0, 1, 3, 8, 9, 10, 11], dtype=np.uint8)  # nodata, saturated, shadow, clouds, cirrus, snow


def synthetic_5x5_test() -> dict:
    """Exact 5x5 MNDWI test.

    Input green/SWIR: shape (5, 5), dtype float64, values in hundredths.
    Output MNDWI: shape (5, 5), dtype float64; water mask bool.
    Vectorized O(N), N=25. Expected fractions are exact rationals; float64
    comparison tolerance is 1e-12. Threshold >0 gives exactly 5 water pixels.
    """
    green = np.array([[30,28,10,8,5],[32,30,12,9,6],[25,20,15,10,5],
                      [10,8,6,4,3],[5,4,3,2,1]], dtype=np.float64)
    swir = np.array([[10,12,20,22,25],[8,10,18,21,24],[5,20,15,20,15],
                     [20,22,24,26,27],[25,26,27,28,29]], dtype=np.float64)
    expected = np.array([
        [1/2, 2/5, -1/3, -7/15, -2/3],
        [3/5, 1/2, -1/5, -2/5, -3/5],
        [2/3, 0, 0, -1/3, -1/2],
        [-1/3, -7/15, -3/5, -11/15, -4/5],
        [-2/3, -11/15, -4/5, -13/15, -14/15],
    ], dtype=np.float64)
    result = (green - swir) / (green + swir)
    assert result.shape == (5, 5) and result.dtype == np.float64
    assert np.allclose(result, expected, rtol=0, atol=1e-12)
    assert int(np.count_nonzero(result > 0)) == 5
    return {"shape": [5, 5], "dtype": "float64", "water_pixels_gt_0": 5,
            "max_abs_error_vs_exact_fractions": float(np.max(np.abs(result - expected)))}


def fetch_scene() -> dict:
    payload = {
        "collections": ["sentinel-2-l2a"],
        "bbox": list(AOI_BBOX_WGS84),
        "datetime": "2026-12-20T00:00:00Z/2026-12-28T23:59:59Z",
        "limit": 20,
        "query": {"eo:cloud_cover": {"lt": 30}},
    }
    response = requests.post(STAC_SEARCH, json=payload, timeout=60)
    response.raise_for_status()
    features = response.json()["features"]
    for feature in features:
        if feature["id"] == SCENE_ID:
            return feature
    raise RuntimeError(f"Scene {SCENE_ID} not returned; got {[f['id'] for f in features]}")


def snapped_bounds(crs) -> tuple[float, float, float, float]:
    """AOI bounds in scene CRS snapped outward to the 20 m grid."""
    left, bottom, right, top = transform_bounds("EPSG:4326", crs, *AOI_BBOX_WGS84, densify_pts=21)
    return (math.floor(left / 20) * 20, math.floor(bottom / 20) * 20,
            math.ceil(right / 20) * 20, math.ceil(top / 20) * 20)


def read_crop(href: str, bounds, out_shape=None, resampling=Resampling.nearest):
    """Read only the AOI window from a COG. Output shape (H,W), source dtype."""
    with rasterio.open(href) as ds:
        window = from_bounds(*bounds, transform=ds.transform).round_offsets().round_lengths()
        array = ds.read(1, window=window, out_shape=out_shape, resampling=resampling)
        return array, ds.crs, ds.transform, window


def reflectance(dn: np.ndarray, asset: dict, boa_offset_applied: bool) -> np.ndarray:
    """DN (H,W) uint16 -> reflectance (H,W) float32, vectorized O(N).

    Earth Search marks this item earthsearch:boa_offset_applied=true and the
    crop values confirm it (water B03 median DN about 149, not about 1149), so
    reflectance = DN * scale. If the flag were false, asset offset is added.
    """
    band = asset["raster:bands"][0]
    scale = float(band.get("scale", 0.0001))
    offset = 0.0 if boa_offset_applied else float(band.get("offset", 0.0))
    out = dn.astype(np.float32) * np.float32(scale) + np.float32(offset)
    out[dn == 0] = np.nan
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    synthetic = synthetic_5x5_test()
    scene = fetch_scene()
    props = scene["properties"]
    assets = scene["assets"]

    # Open B03 first to get CRS and define the exact 10 m target grid.
    with rasterio.open(assets["green"]["href"]) as ds:
        crs = ds.crs
    bounds = snapped_bounds(crs)
    width = int(round((bounds[2] - bounds[0]) / 10))
    height = int(round((bounds[3] - bounds[1]) / 10))
    transform = Affine(10, 0, bounds[0], 0, -10, bounds[3])

    green_dn, _, _, green_window = read_crop(assets["green"]["href"], bounds)
    swir_dn, _, _, swir_window = read_crop(
        assets["swir16"]["href"], bounds, out_shape=(height, width),
        resampling=Resampling.bilinear)
    scl, _, _, scl_window = read_crop(
        assets["scl"]["href"], bounds, out_shape=(height, width),
        resampling=Resampling.nearest)
    assert green_dn.shape == swir_dn.shape == scl.shape == (height, width)

    boa_applied = bool(props.get("earthsearch:boa_offset_applied", False))
    green = reflectance(green_dn, assets["green"], boa_applied)
    swir = reflectance(swir_dn, assets["swir16"], boa_applied)

    valid = ~np.isin(scl, INVALID_SCL) & np.isfinite(green) & np.isfinite(swir)
    denominator = green + swir
    mndwi = np.full((height, width), np.nan, dtype=np.float32)
    computable = valid & (denominator != 0)
    mndwi[computable] = ((green[computable] - swir[computable]) /
                         denominator[computable]).astype(np.float32)
    water = computable & (mndwi > 0)

    pixel_area_km2 = 100 / 1_000_000
    n = height * width
    scl_classes, scl_counts = np.unique(scl, return_counts=True)
    metrics = {
        "aoi": AOI_NAME,
        "aoi_bbox_wgs84": list(AOI_BBOX_WGS84),
        "scene_id": scene["id"],
        "datetime_utc": props["datetime"],
        "platform": props.get("platform"),
        "tile": props.get("grid:code"),
        "tile_cloud_cover_percent": props.get("eo:cloud_cover"),
        "processing_baseline": props.get("s2:processing_baseline"),
        "earthsearch_boa_offset_applied": boa_applied,
        "reflectance_formula": "DN * 0.0001 (BOA offset already applied by Earth Search)" if boa_applied else "DN * scale + offset from asset metadata",
        "crs": str(crs),
        "bounds_projected_m": list(bounds),
        "shape_hw": [height, width],
        "pixel_size_m": 10,
        "n_pixels": int(n),
        "valid_pixels": int(valid.sum()),
        "valid_percent": float(valid.mean() * 100),
        "invalid_percent": float((~valid).mean() * 100),
        "water_pixels_mndwi_gt_0": int(water.sum()),
        "water_area_km2_valid_pixels_only": float(water.sum() * pixel_area_km2),
        "aoi_area_km2": float(n * pixel_area_km2),
        "scl_water_pixels_class_6": int((scl == 6).sum()),
        "scl_water_area_km2": float((scl == 6).sum() * pixel_area_km2),
        "mndwi_valid_min": float(np.nanmin(mndwi)),
        "mndwi_valid_median": float(np.nanmedian(mndwi)),
        "mndwi_valid_max": float(np.nanmax(mndwi)),
        "scl_class_percent": {str(int(k)): float(v / n * 100) for k, v in zip(scl_classes, scl_counts)},
        "windows": {"B03": [green_window.col_off, green_window.row_off, green_window.width, green_window.height],
                    "B11_native": [swir_window.col_off, swir_window.row_off, swir_window.width, swir_window.height],
                    "SCL_native": [scl_window.col_off, scl_window.row_off, scl_window.width, scl_window.height]},
        "assets": {k: assets[k]["href"] for k in ["green", "swir16", "scl"]},
        "synthetic_5x5_test": synthetic,
        "method": "B11 bilinear resampled 20 m -> 10 m; SCL nearest-neighbour 20 m -> 10 m; invalid SCL 0,1,3,8,9,10,11; MNDWI=(B03-B11)/(B03+B11); water if MNDWI>0 on valid pixels.",
        "limitations": "B11 resampling does not create true 10 m detail. Area counts only valid pixels; cloud/shadow pixels are unobserved, not non-water. No independent validation yet.",
    }

    # Save compact local rasters (crops only, never the full scene).
    profile = {"driver": "GTiff", "height": height, "width": width, "count": 1,
               "crs": crs, "transform": transform, "compress": "deflate"}
    for name, array, dtype, nodata in [
        ("B03_reflectance.tif", green, "float32", np.nan),
        ("B11_reflectance_10m.tif", swir, "float32", np.nan),
        ("SCL_10m.tif", scl, "uint8", 0),
        ("MNDWI.tif", mndwi, "float32", np.nan),
        ("water_mask.tif", water.astype(np.uint8), "uint8", 255),
        ("valid_mask.tif", valid.astype(np.uint8), "uint8", 255),
    ]:
        with rasterio.open(OUT / name, "w", dtype=dtype, nodata=nodata, **profile) as dst:
            dst.write(array.astype(dtype), 1)

    # Figure: before (B03), index (MNDWI), mask. Invalid pixels in grey.
    extent = [bounds[0] / 1000, bounds[2] / 1000, bounds[1] / 1000, bounds[3] / 1000]
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), constrained_layout=True)
    green_plot = np.ma.masked_where(~valid, green)
    im0 = axes[0].imshow(green_plot, cmap="gray", vmin=0, vmax=0.18, extent=extent, origin="upper")
    axes[0].set_title("Before: B03 green reflectance\n(valid pixels only)")
    fig.colorbar(im0, ax=axes[0], shrink=0.82, label="Reflectance")

    mndwi_plot = np.ma.masked_invalid(mndwi)
    cmap = plt.get_cmap("RdYlBu").copy(); cmap.set_bad("#bdbdbd")
    im1 = axes[1].imshow(mndwi_plot, cmap=cmap, vmin=-1, vmax=1, extent=extent, origin="upper")
    axes[1].set_title("MNDWI = (B03 - B11) / (B03 + B11)\ngrey = cloud/shadow/invalid")
    fig.colorbar(im1, ax=axes[1], shrink=0.82, label="MNDWI")

    classes = np.where(~valid, 2, np.where(water, 1, 0)).astype(np.uint8)
    im2 = axes[2].imshow(classes, cmap=ListedColormap(["#e8e3d5", "#1266a3", "#9e9e9e"]),
                         vmin=0, vmax=2, extent=extent, origin="upper", interpolation="nearest")
    axes[2].set_title(f"Water mask: MNDWI > 0\n{metrics['water_area_km2_valid_pixels_only']:.2f} km² on valid pixels")
    cbar = fig.colorbar(im2, ax=axes[2], shrink=0.82, ticks=[0, 1, 2])
    cbar.ax.set_yticklabels(["No water", "Water", "Invalid"])

    for ax in axes:
        ax.set_xlabel("Easting (km, EPSG:32618)")
        ax.set_ylabel("Northing (km)")
        ax.ticklabel_format(useOffset=False)
        ax.annotate("N", xy=(0.94, 0.94), xycoords="axes fraction", ha="center", va="center",
                    fontsize=11, fontweight="bold",
                    arrowprops=dict(arrowstyle="->", lw=1.2),
                    xytext=(0.94, 0.86), textcoords="axes fraction")
    fig.suptitle(f"{AOI_NAME} — Sentinel-2 L2A {props['datetime'][:10]} — {scene['id']}", fontsize=13)
    fig.savefig(OUT / "laguna_de_tota_mndwi_phase1.png", dpi=180)
    plt.close(fig)

    (OUT / "metadata.json").write_text(json.dumps(metrics, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(metrics, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    ca = os.environ.get("SSL_CERT_FILE")
    if ca:
        with rasterio.Env(GDAL_CURL_CA_BUNDLE=ca):
            main()
    else:
        main()
