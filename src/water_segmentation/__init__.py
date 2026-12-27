"""Satellite water segmentation: spectral indices first, ML next."""

from .indices import mndwi, ndwi, water_mask

__all__ = ["mndwi", "ndwi", "water_mask"]
