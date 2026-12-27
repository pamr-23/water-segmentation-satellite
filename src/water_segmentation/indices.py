"""Spectral water indices: NDWI and MNDWI.

Both indices share the normalized-difference form (A - B) / (A + B):

- NDWI  = (Green - NIR)   / (Green + NIR)
- MNDWI = (Green - SWIR1) / (Green + SWIR1)

Water reflects some green light but absorbs near- and short-wave
infrared, so water pixels give positive values while land gives
negative values.
"""

import numpy as np


def _normalized_difference(a, b, valid=None):
    """Normalized difference (a - b) / (a + b), pixel by pixel.

    Dimensions:
        a, b: input arrays, shape (H, W), dtype float32 (surface
            reflectance, same grid and shape).
        valid: optional boolean mask, shape (H, W), dtype bool;
            True marks pixels usable for analysis (not cloud, shadow,
            or nodata). None means every pixel is usable.
        Output: shape (H, W), dtype float32. NaN where the pixel is
            invalid or the denominator a + b is zero.

    Complexity:
        Fully vectorized NumPy arithmetic, no Python loop over pixels.
        Time and memory are O(N) for N = H * W pixels, so doubling the
        image side quadruples the work. For very large scenes, process
        in windows to bound memory.

    Synthetic test:
        tests/test_indices.py checks a hand-computed 5x5 case against
        exact fractions (e.g. (30-10)/(30+10) = 1/2) within float32
        tolerance 1e-7, plus zero-denominator and invalid-pixel cases.
    """
    a = np.asarray(a, dtype=np.float32)
    b = np.asarray(b, dtype=np.float32)
    if a.shape != b.shape:
        raise ValueError(f"shape mismatch: {a.shape} vs {b.shape}")

    denominator = a + b
    usable = denominator != 0
    if valid is not None:
        valid = np.asarray(valid, dtype=bool)
        if valid.shape != a.shape:
            raise ValueError(f"valid shape {valid.shape} != {a.shape}")
        usable = usable & valid

    out = np.full(a.shape, np.nan, dtype=np.float32)
    np.divide(a - b, denominator, out=out, where=usable)
    return out


def mndwi(green, swir1, valid=None):
    """Modified Normalized Difference Water Index.

    Dimensions:
        green, swir1: shape (H, W), dtype float32 surface reflectance
            (Sentinel-2 B03/B11 or Landsat SR_B3/SR_B6, common grid).
        valid: optional shape (H, W), dtype bool.
        Output: shape (H, W), dtype float32 in [-1, 1] for physical
            reflectances; NaN where invalid or denominator is zero.

    Complexity:
        Vectorized, O(N) time and memory for N = H * W pixels.

    Synthetic test:
        5x5 exact-fraction case in tests/test_indices.py; the strict
        rule MNDWI > 0 marks exactly 5 of the 25 pixels as water.
    """
    return _normalized_difference(green, swir1, valid)


def ndwi(green, nir, valid=None):
    """Normalized Difference Water Index.

    Dimensions:
        green, nir: shape (H, W), dtype float32 surface reflectance
            (Sentinel-2 B03/B08 or Landsat SR_B3/SR_B5, common grid).
        valid: optional shape (H, W), dtype bool.
        Output: shape (H, W), dtype float32; NaN where invalid or
            denominator is zero.

    Complexity:
        Vectorized, O(N) time and memory for N = H * W pixels.

    Synthetic test:
        First-row exact fractions [5/7, 3/5, -3/7, -5/9, -5/7] in
        tests/test_indices.py.
    """
    return _normalized_difference(green, nir, valid)


def water_mask(index, threshold=0.0):
    """Classify water where an index exceeds a threshold.

    Dimensions:
        index: shape (H, W), dtype float32 (NDWI or MNDWI output).
        threshold: scalar float; baseline rule uses 0.0.
        Output: shape (H, W), dtype bool; True = water. NaN pixels
            (invalid/unobserved) are False here and must be tracked
            with the valid mask separately, never read as "not water"
            in change detection.

    Complexity:
        Vectorized comparison, O(N) time and memory for N pixels.

    Synthetic test:
        Applied to the 5x5 MNDWI case it returns exactly the 5 known
        water positions (tests/test_indices.py).
    """
    index = np.asarray(index, dtype=np.float32)
    return index > threshold
