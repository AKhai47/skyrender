"""Unit tests for render.py — normalize, clean_data, PNG encoding, contact sheets.

Pure array-in/array-out logic, so everything here is synthetic and fast.
"""

from __future__ import annotations

import io

import numpy as np
import pytest
from PIL import Image

from skyrender import render
from tests.conftest import all_nan_band, flat_band, saturated_band, synthetic_band

STRETCHES = ["linear", "sqrt", "log", "asinh", "sinh", "power"]
INTERVALS = ["minmax", "zscale", "percentile"]


def _norm(data, stretch="linear", interval="minmax", **kw):
    if interval == "percentile":
        kw.setdefault("percentile", 99.0)
    return render.normalize(data, stretch=stretch, interval=interval, **kw)


# --------------------------------------------------------------------------
# normalize: output domain
# --------------------------------------------------------------------------

@pytest.mark.parametrize("stretch", STRETCHES)
def test_every_stretch_outputs_unit_range(stretch):
    out = _norm(synthetic_band(nan_border=False), stretch=stretch)
    assert out.shape == (64, 64)
    assert np.isfinite(out).all(), f"{stretch} leaked NaN/inf"
    assert out.min() >= 0.0 and out.max() <= 1.0


@pytest.mark.parametrize("interval", INTERVALS)
def test_every_interval_outputs_unit_range(interval):
    out = _norm(synthetic_band(nan_border=False), interval=interval)
    assert np.isfinite(out).all()
    assert out.min() >= 0.0 and out.max() <= 1.0


@pytest.mark.parametrize("stretch", STRETCHES)
def test_stretches_handle_negative_data(stretch):
    """Background-subtracted survey data legitimately goes negative."""
    data = np.linspace(-500, 500, 4096).reshape(64, 64)
    out = _norm(data, stretch=stretch)
    assert np.isfinite(out).all()
    assert out.min() >= 0.0 and out.max() <= 1.0


def test_manual_interval_maps_bounds_to_zero_and_one():
    data = np.linspace(0, 100, 4096).reshape(64, 64)
    out = render.normalize(data, "linear", "manual", vmin=0.0, vmax=100.0)
    assert out.min() == pytest.approx(0.0)
    assert out.max() == pytest.approx(1.0)


# --------------------------------------------------------------------------
# normalize: clipping behaviour
# --------------------------------------------------------------------------

def test_percentile_clips_where_minmax_does_not():
    """The point of a percentile interval is to saturate outliers; minmax can't.

    minmax stretches exactly one pixel to 1.0 (the max). percentile(99) should
    saturate roughly the top 1% instead — that's the whole reason it beats
    minmax on data with a bright core.
    """
    data = synthetic_band(nan_border=False)
    mm = _norm(data, interval="minmax")
    pct = _norm(data, interval="percentile", percentile=99.0)

    frac_mm = float(np.mean(mm >= 1.0))
    frac_pct = float(np.mean(pct >= 1.0))

    assert frac_mm < 0.001
    assert frac_pct > frac_mm
    assert 0.005 < frac_pct < 0.05  # ~1%, with slack for the gaussian core


def test_lower_percentile_clips_more():
    data = synthetic_band(nan_border=False)
    hi = float(np.mean(_norm(data, interval="percentile", percentile=99.5) >= 1.0))
    lo = float(np.mean(_norm(data, interval="percentile", percentile=98.0) >= 1.0))
    assert lo > hi


# --------------------------------------------------------------------------
# normalize: argument validation
# --------------------------------------------------------------------------

def test_unknown_stretch_raises_value_error():
    with pytest.raises(ValueError, match="Unknown stretch"):
        render.normalize(flat_band(), "nope", "minmax")


def test_unknown_interval_raises_value_error():
    with pytest.raises(ValueError, match="Unknown interval"):
        render.normalize(flat_band(), "linear", "nope")


def test_manual_without_bounds_raises():
    with pytest.raises(ValueError, match="vmin and vmax are both required"):
        render.normalize(flat_band(), "linear", "manual")


@pytest.mark.parametrize("bounds", [{"vmin": 0.0}, {"vmax": 1.0}])
def test_manual_with_only_one_bound_raises(bounds):
    with pytest.raises(ValueError, match="vmin and vmax are both required"):
        render.normalize(flat_band(), "linear", "manual", **bounds)


def test_percentile_without_value_raises():
    with pytest.raises(ValueError, match="percentile is required"):
        render.normalize(flat_band(), "linear", "percentile")


# --------------------------------------------------------------------------
# normalize: degenerate input
# --------------------------------------------------------------------------

def test_flat_input_does_not_produce_nan():
    """Zero variance is the divide-by-zero trap; it must yield a valid image."""
    for interval in INTERVALS:
        out = _norm(flat_band(), interval=interval)
        assert np.isfinite(out).all(), f"{interval} produced NaN on flat input"


def test_saturated_input_does_not_produce_nan():
    for interval in INTERVALS:
        out = _norm(saturated_band(), interval=interval)
        assert np.isfinite(out).all()


@pytest.mark.parametrize("interval", INTERVALS)
def test_all_nan_input_raises_rather_than_returning_garbage(interval):
    """Pins the *actual* contract: normalize() requires cleaned input.

    normalize()'s docstring states NaN/inf are cleaned upstream by clean_data().
    Given raw all-NaN it raises out of numpy/astropy rather than silently
    returning a garbage array. The error is low-level rather than friendly —
    that is the current contract, recorded here so a change to it is visible.
    """
    with pytest.raises((ValueError, IndexError)):
        _norm(all_nan_band(), interval=interval)


# --------------------------------------------------------------------------
# clean_data
# --------------------------------------------------------------------------

def test_clean_data_replaces_nan_with_finite_minimum():
    data = synthetic_band()  # has a NaN corner
    assert not np.isfinite(data).all()
    cleaned = render.clean_data(data)
    assert np.isfinite(cleaned).all()
    finite_min = float(data[np.isfinite(data)].min())
    assert cleaned[:5, :5] == pytest.approx(finite_min)


def test_clean_data_replaces_infinities():
    data = synthetic_band(nan_border=False)
    data[0, 0], data[0, 1] = np.inf, -np.inf
    cleaned = render.clean_data(data)
    assert np.isfinite(cleaned).all()


def test_clean_data_on_all_nan_yields_zeros():
    """No finite pixel to derive a fill from, so it falls back to 0.0."""
    cleaned = render.clean_data(all_nan_band())
    assert np.isfinite(cleaned).all()
    assert cleaned == pytest.approx(0.0)


def test_clean_data_leaves_finite_data_untouched():
    data = synthetic_band(nan_border=False)
    assert render.clean_data(data) == pytest.approx(data)


# --------------------------------------------------------------------------
# PNG encoding
# --------------------------------------------------------------------------

def test_to_png_bytes_round_trips_as_grayscale():
    norm = _norm(synthetic_band(nan_border=False))
    img = Image.open(io.BytesIO(render.to_png_bytes(norm)))
    assert img.format == "PNG"
    assert img.mode == "L"
    assert img.size == (64, 64)  # PIL reports (width, height)


def test_to_png_bytes_flips_vertically():
    """FITS origin is bottom-left, PNG is top-left — the flip is mandatory."""
    norm = np.zeros((8, 8))
    norm[0, :] = 1.0  # bright row at FITS-bottom
    arr = np.array(Image.open(io.BytesIO(render.to_png_bytes(norm))))
    assert arr[-1, :].mean() > 200  # ends up at PNG-bottom
    assert arr[0, :].mean() < 55


def test_to_png_bytes_invert_reverses_tone():
    norm = np.full((8, 8), 0.25)
    plain = np.array(Image.open(io.BytesIO(render.to_png_bytes(norm))))
    inverted = np.array(Image.open(io.BytesIO(render.to_png_bytes(norm, invert=True))))
    assert plain.mean() < 100 < inverted.mean()


def test_to_png_bytes_clips_out_of_range_values():
    """Values outside [0,1] must clamp, not wrap around to the wrong tone."""
    norm = np.array([[-5.0, 5.0], [0.5, 0.5]])
    arr = np.array(Image.open(io.BytesIO(render.to_png_bytes(norm))))
    assert arr.min() == 0 and arr.max() == 255


def test_to_png_bytes_rgb_round_trips():
    rgb = np.zeros((16, 16, 3), dtype=np.uint8)
    rgb[..., 0] = 255  # pure red
    img = Image.open(io.BytesIO(render.to_png_bytes_rgb(rgb)))
    assert img.mode == "RGB"
    assert img.size == (16, 16)
    assert np.array(img)[..., 0].mean() == 255
    assert np.array(img)[..., 1].mean() == 0


# --------------------------------------------------------------------------
# contact sheet
# --------------------------------------------------------------------------

def test_contact_sheet_tiles_cells_into_a_grid():
    png = render.to_png_bytes(_norm(synthetic_band(nan_border=False)))
    cells = [(f"cell{i}", png) for i in range(8)]
    sheet = Image.open(io.BytesIO(render.build_contact_sheet(cells, columns=4)))
    assert sheet.size == (4 * 256, 2 * (256 + 18))


def test_contact_sheet_handles_a_partial_final_row():
    png = render.to_png_bytes(_norm(synthetic_band(nan_border=False)))
    sheet = Image.open(io.BytesIO(render.build_contact_sheet(
        [(f"c{i}", png) for i in range(5)], columns=4)))
    assert sheet.size == (4 * 256, 2 * (256 + 18))
