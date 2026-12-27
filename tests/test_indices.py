"""Synthetic exactness tests for NDWI/MNDWI.

Reflectances are written as integer hundredths (30 means 0.30).
The normalized difference is homogeneous, so scaling both bands by
100 does not change the result, and every expected value below is an
exact fraction computed by hand. Production output is float32, so
comparisons use tolerance 1e-7 (fractions like 1/3 are not exactly
representable in binary floating point).
"""

import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from water_segmentation.indices import mndwi, ndwi, water_mask

GREEN = np.array(
    [
        [30, 28, 10, 8, 5],
        [32, 30, 12, 9, 6],
        [25, 20, 15, 10, 5],
        [10, 8, 6, 4, 3],
        [5, 4, 3, 2, 1],
    ],
    dtype=np.float32,
) / 100

SWIR1 = np.array(
    [
        [10, 12, 20, 22, 25],
        [8, 10, 18, 21, 24],
        [5, 20, 15, 20, 15],
        [20, 22, 24, 26, 27],
        [25, 26, 27, 28, 29],
    ],
    dtype=np.float32,
) / 100

EXPECTED_MNDWI = np.array(
    [
        [Fraction(1, 2), Fraction(2, 5), Fraction(-1, 3), Fraction(-7, 15), Fraction(-2, 3)],
        [Fraction(3, 5), Fraction(1, 2), Fraction(-1, 5), Fraction(-2, 5), Fraction(-3, 5)],
        [Fraction(2, 3), Fraction(0), Fraction(0), Fraction(-1, 3), Fraction(-1, 2)],
        [Fraction(-1, 3), Fraction(-7, 15), Fraction(-3, 5), Fraction(-11, 15), Fraction(-4, 5)],
        [Fraction(-2, 3), Fraction(-11, 15), Fraction(-4, 5), Fraction(-13, 15), Fraction(-14, 15)],
    ],
    dtype=float,
)

EXPECTED_WATER = np.array(
    [
        [1, 1, 0, 0, 0],
        [1, 1, 0, 0, 0],
        [1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0],
    ],
    dtype=bool,
)


def test_mndwi_5x5_exact_fractions():
    result = mndwi(GREEN, SWIR1)
    assert result.shape == (5, 5)
    assert result.dtype == np.float32
    np.testing.assert_allclose(result, EXPECTED_MNDWI, rtol=0, atol=1e-7)


def test_water_mask_marks_exactly_five_pixels():
    mask = water_mask(mndwi(GREEN, SWIR1), threshold=0.0)
    assert mask.dtype == bool
    assert mask.sum() == 5
    np.testing.assert_array_equal(mask, EXPECTED_WATER)


def test_ndwi_first_row_exact_fractions():
    green = np.array([[30, 28, 10, 8, 5]], dtype=np.float32) / 100
    nir = np.array([[5, 7, 25, 28, 30]], dtype=np.float32) / 100
    expected = np.array(
        [[Fraction(5, 7), Fraction(3, 5), Fraction(-3, 7), Fraction(-5, 9), Fraction(-5, 7)]],
        dtype=float,
    )
    np.testing.assert_allclose(ndwi(green, nir), expected, rtol=0, atol=1e-7)


def test_zero_denominator_is_nan_not_zero():
    green = np.array([[0.0, 0.2]], dtype=np.float32)
    swir1 = np.array([[0.0, 0.1]], dtype=np.float32)
    result = mndwi(green, swir1)
    assert np.isnan(result[0, 0])
    assert result[0, 1] == pytest.approx(1 / 3, abs=1e-7)


def test_invalid_pixels_are_nan_and_excluded_from_mask():
    valid = np.ones((5, 5), dtype=bool)
    valid[0, 0] = False  # cloud over a known water pixel
    result = mndwi(GREEN, SWIR1, valid=valid)
    assert np.isnan(result[0, 0])
    assert water_mask(result).sum() == 4


def test_shape_mismatch_raises():
    with pytest.raises(ValueError):
        mndwi(np.zeros((2, 2), dtype=np.float32), np.zeros((3, 3), dtype=np.float32))
