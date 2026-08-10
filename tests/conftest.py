"""Shared synthetic fixtures.

Every array here is generated, never fetched: the suite must run with no
network and no API quota. The shapes and value ranges deliberately mimic real
data (background thousands of counts, a bright source, a NaN border where a
drizzle product has no coverage) so the tests exercise the same code paths a
real render does.
"""

from __future__ import annotations

import numpy as np
import pytest
from astropy.io.fits import Header
from astropy.table import Table


def synthetic_band(
    shape: tuple[int, int] = (64, 64),
    background: float = 1200.0,
    peak: float = 45000.0,
    seed: int = 0,
    nan_border: bool = True,
) -> np.ndarray:
    """A fake FITS-like array: gaussian source on a noisy background.

    With ``nan_border``, the top-left corner is NaN — the cheap stand-in for a
    real coverage gap, which is what poisoned the M8 percentile calculation.
    """
    rng = np.random.default_rng(seed)
    data = rng.normal(background, 50, shape)
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    cy, cx = shape[0] // 2, shape[1] // 2
    r2 = (yy - cy) ** 2 + (xx - cx) ** 2
    data += peak * np.exp(-r2 / (2 * (shape[0] / 8) ** 2))
    if nan_border:
        data[:5, :5] = np.nan
    return data


def offset_band(shape=(64, 64), dy=0, dx=0, seed=1, **kw) -> np.ndarray:
    """A synthetic band whose source sits ``(dy, dx)`` from centre.

    Used to fake misregistration: two bands from different instruments whose
    peaks do not land on the same pixel.
    """
    base = synthetic_band(shape=shape, seed=seed, nan_border=False, **kw)
    return np.roll(np.roll(base, dy, axis=0), dx, axis=1)


def flat_band(shape=(64, 64), value: float = 1000.0) -> np.ndarray:
    """Zero-variance data — the divide-by-zero trap."""
    return np.full(shape, value, dtype=float)


def all_nan_band(shape=(64, 64)) -> np.ndarray:
    """Total coverage gap."""
    return np.full(shape, np.nan)


def saturated_band(shape=(64, 64), value: float = 65535.0) -> np.ndarray:
    """Everything at the detector ceiling."""
    return np.full(shape, value, dtype=float)


def outlier_band(shape=(64, 64), faint=800.0, bright=1000.0, n_giants=6, seed=3):
    """A broad faint population plus a handful of extreme outliers.

    This is the M13 shape: thousands of faint cluster stars sitting near
    ``faint``, and a few bright giants orders of magnitude above them. The
    percentile chosen for vmax decides whether the faint population survives.
    """
    rng = np.random.default_rng(seed)
    data = rng.normal(faint, 40, shape)
    data += rng.normal(bright, 200, shape).clip(0) * 0.05  # faint star field
    flat = data.ravel()
    idx = rng.choice(flat.size, n_giants, replace=False)
    flat[idx] = faint * 300.0  # the giants
    return flat.reshape(shape)


def wcs_header(shape=(64, 64), crval1=202.5, crval2=47.2, cdelt=-0.001) -> Header:
    """A minimal valid TAN WCS header for reprojection tests."""
    h = Header()
    h["NAXIS"] = 2
    h["NAXIS1"], h["NAXIS2"] = shape[1], shape[0]
    h["CTYPE1"], h["CTYPE2"] = "RA---TAN", "DEC--TAN"
    h["CRPIX1"], h["CRPIX2"] = shape[1] / 2, shape[0] / 2
    h["CRVAL1"], h["CRVAL2"] = crval1, crval2
    h["CDELT1"], h["CDELT2"] = cdelt, -cdelt
    h["CUNIT1"], h["CUNIT2"] = "deg", "deg"
    return h


def aitoff_header(shape=(64, 128)) -> Header:
    """An all-sky Aitoff header in galactic coordinates, as SkyView returns it.

    2:1 frame centred on l=0, CDELT set so the width spans 360 degrees — the
    exact geometry ``--all-sky`` requests. Roughly 36% of this frame falls
    outside the projection and has no valid world coordinate at all.
    """
    h = Header()
    h["NAXIS"] = 2
    h["NAXIS1"], h["NAXIS2"] = shape[1], shape[0]
    h["CTYPE1"], h["CTYPE2"] = "GLON-AIT", "GLAT-AIT"
    h["CRPIX1"], h["CRPIX2"] = shape[1] / 2 + 0.5, shape[0] / 2 + 0.5
    h["CRVAL1"], h["CRVAL2"] = 0.0, 0.0
    h["CDELT1"], h["CDELT2"] = -360.0 / shape[1], 360.0 / shape[1]
    h["CUNIT1"], h["CUNIT2"] = "deg", "deg"
    return h


def all_sky_band(shape=(64, 128), valid=None, background=50.0, seed=0) -> np.ndarray:
    """A synthetic all-sky frame with a bright plane and ZERO corners.

    The corners are 0 rather than NaN, which is the whole point: that is how
    SkyView returns out-of-projection pixels, so ``clean_data`` cannot spot
    them and every percentile silently includes them.
    """
    rng = np.random.default_rng(seed)
    data = rng.normal(background, 8, shape).clip(0)
    yy = np.mgrid[0:shape[0], 0:shape[1]][0]
    mid = shape[0] / 2
    data += 150.0 * np.exp(-((yy - mid) ** 2) / (2 * (shape[0] / 12) ** 2))
    if valid is not None:
        data[~valid] = 0.0
    return data


def obs_table(rows: list[dict]) -> Table:
    """Build a MAST-shaped observations table from plain dicts.

    Only the columns ``choose_footprint`` actually reads are included.
    """
    cols = ["instrument_name", "proposal_id", "s_ra", "s_dec", "filters", "t_exptime"]
    return Table({c: [r[c] for r in rows] for c in cols})


@pytest.fixture
def band():
    return synthetic_band()


@pytest.fixture
def rgb_bands():
    """Three bands on a common grid, blue faintest — a plausible galaxy field."""
    return (
        synthetic_band(peak=45000, seed=1, nan_border=False),
        synthetic_band(peak=30000, seed=2, nan_border=False),
        synthetic_band(peak=18000, seed=3, nan_border=False),
    )
