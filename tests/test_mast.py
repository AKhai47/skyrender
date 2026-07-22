"""Unit tests for MAST filter/product selection logic.

These cover the pure decision functions that decide which filters become R/G/B
and which downloaded products belong to a filter — the logic most prone to
silent, image-ruining bugs (a white-light "total" product sneaking into a color
channel, or a false-color triple masquerading as true color). No network: the
query/download paths are exercised by real end-to-end runs, not here.
"""

import numpy as np
import pytest
from scipy import ndimage

from skyrender.mast import (
    MastError,
    _detector_angle,
    _fill_fraction,
    _pick_rgb,
    _product_matches_filter,
    _rotate_frame,
)


def test_pick_rgb_clean_bvi_is_true_color():
    filters, false_color, mapping = _pick_rgb({"F435W": 100, "F555W": 100, "F814W": 100})
    assert filters == ["F814W", "F555W", "F435W"]  # R, G, B
    assert false_color is False
    assert mapping == "broadband-bvi"


def test_pick_rgb_alternate_optical_still_true_color():
    filters, false_color, _ = _pick_rgb({"F475W": 50, "F606W": 50, "F814W": 50})
    assert filters == ["F814W", "F606W", "F475W"]
    assert false_color is False


def test_pick_rgb_three_of_one_channel_falls_to_false_color_spread():
    # All three are blue-ish broadband; no clean R/G/B, so spread by wavelength.
    filters, false_color, mapping = _pick_rgb({"F435W": 1, "F438W": 1, "F475W": 1})
    assert false_color is True
    assert mapping == "broadband-spread"
    assert filters[0] == "F475W" and filters[-1] == "F435W"  # longest R, shortest B


def test_pick_rgb_single_filter_is_single_band():
    filters, false_color, mapping = _pick_rgb({"F814W": 100})
    assert filters == ["F814W"]
    assert false_color is False
    assert mapping == "single"


def test_pick_rgb_no_usable_filters_raises():
    with pytest.raises(MastError):
        _pick_rgb({"FQ889N": 100})  # not a filter we know how to map


def test_pick_rgb_canonical_hubble_palette_sho():
    # SII -> R, Ha -> G, OIII -> B, regardless of what else is present.
    filters, false_color, mapping = _pick_rgb(
        {"F673N": 100, "F656N": 100, "F502N": 100, "F487N": 100, "F547M": 100}
    )
    assert filters == ["F673N", "F656N", "F502N"]
    assert false_color is True
    assert mapping == "narrowband-SHO"


def test_pick_rgb_narrowband_without_sii_falls_back_to_wavelength_spread():
    # M8's real WFC3/UVIS set: no SII, so NII stands in for R.
    filters, false_color, mapping = _pick_rgb(
        {"F502N": 9600, "F656N": 8400, "F658N": 8400, "F547M": 1200}
    )
    assert filters == ["F658N", "F656N", "F502N"]  # NII -> R, Ha -> G, OIII -> B
    assert false_color is True
    assert mapping == "narrowband-spread"


def test_pick_rgb_prefers_broadband_triple_over_narrowband():
    filters, _false, mapping = _pick_rgb(
        {"F435W": 1, "F555W": 1, "F814W": 1, "F673N": 1, "F656N": 1, "F502N": 1}
    )
    assert mapping == "broadband-bvi"
    assert filters == ["F814W", "F555W", "F435W"]


def test_pick_rgb_two_narrowband_is_not_enough_for_a_palette():
    filters, _false, mapping = _pick_rgb({"F656N": 500, "F502N": 100})
    assert mapping == "single"
    assert filters == ["F656N"]  # deepest line


def test_product_matches_filter_accepts_named_filter():
    assert _product_matches_filter("hst_10452_24_acs_wfc_f814w_j97c24_drc.fits", "F814W")


def test_product_matches_filter_rejects_total_and_detection():
    assert not _product_matches_filter("hst_11675_04_acs_wfc_total_jb4t04_drz.fits", "F814W")
    assert not _product_matches_filter("hst_10182_acs_wfc_detection_drz.fits", "F435W")


def test_product_matches_filter_rejects_a_different_filter():
    assert not _product_matches_filter("hst_x_acs_wfc_f555w_y_drc.fits", "F814W")


def test_product_matches_filter_accepts_single_exposure_without_token():
    # Per-exposure products carry no filter token; the obs was already masked
    # to this filter upstream, so they must be accepted.
    assert _product_matches_filter("j90zpc020_drc.fits", "F814W")


def _tilted_exposure(tilt_deg: float) -> np.ndarray:
    """A rectangular 'exposure' tilted inside a north-up frame, as drizzle leaves it."""
    rect = np.zeros((200, 260), dtype=np.float32)
    rect[20:180, 30:230] = 1.0
    tilted = ndimage.rotate(rect, tilt_deg, reshape=True, order=0,
                            mode="constant", cval=0.0)
    return np.where(tilted > 0.5, 1.0, np.nan).astype(np.float32)


def test_fill_fraction_detects_the_tilted_diamond():
    axis_aligned = _tilted_exposure(0.0)
    tilted = _tilted_exposure(30.0)
    mask = lambda a: (np.isfinite(a) & (a != 0.0)).astype(np.float32)
    assert _fill_fraction(mask(axis_aligned)) > 0.98   # already fills its box
    assert _fill_fraction(mask(tilted)) < 0.85         # wastes corners


@pytest.mark.parametrize("tilt", [12.0, -20.0, 33.0])
def test_detector_angle_recovers_the_tilt_and_fills_the_frame(tilt):
    tilted = _tilted_exposure(tilt)
    angle = _detector_angle(tilted)
    # Should undo the tilt (opposite sign, within the search resolution).
    assert angle == pytest.approx(-tilt, abs=2.0)
    restored = _rotate_frame(tilted, angle)
    mask = (np.isfinite(restored) & (restored != 0.0)).astype(np.float32)
    assert _fill_fraction(mask) > 0.95


def test_detector_angle_is_a_noop_for_already_aligned_data():
    assert _detector_angle(_tilted_exposure(0.0)) == pytest.approx(0.0, abs=1.0)
