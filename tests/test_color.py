"""Unit tests for color.py — alignment, black points, compositing.

The interesting assertions here are about *relative* channel brightness. That
is the property Lupton compositing exists to preserve, and losing it is what
produced the wrong-dominant-colour renders recorded in TUNING_NOTES.md.
"""

from __future__ import annotations

import numpy as np
import pytest

from skyrender import color as color_mod
from tests.conftest import (
    aitoff_header,
    all_sky_band,
    flat_band,
    offset_band,
    synthetic_band,
    wcs_header,
)


def _dominant_channel(rgb_u8: np.ndarray) -> int:
    return int(np.argmax([rgb_u8[..., i].mean() for i in range(3)]))


# --------------------------------------------------------------------------
# synthesize_green
# --------------------------------------------------------------------------

def test_synthesize_green_is_the_documented_average():
    blue = np.full((4, 4), 10.0)
    red = np.full((4, 4), 20.0)
    assert color_mod.synthesize_green(blue, red) == pytest.approx(15.0)


def test_synthesize_green_respects_the_weight():
    blue = np.full((4, 4), 0.0)
    red = np.full((4, 4), 100.0)
    assert color_mod.synthesize_green(blue, red, blue_weight=0.25) == pytest.approx(75.0)
    assert color_mod.synthesize_green(blue, red, blue_weight=1.0) == pytest.approx(0.0)


def test_synthesize_green_preserves_shape():
    b, r = synthetic_band(nan_border=False), synthetic_band(seed=9, nan_border=False)
    assert color_mod.synthesize_green(b, r).shape == b.shape


# --------------------------------------------------------------------------
# estimate_black_point / estimate_stretch
# --------------------------------------------------------------------------

def test_black_point_tracks_background_not_the_bright_source():
    """A sigma-clipped median must ignore the galaxy core, or the sky goes coloured.

    The estimate sits slightly above the nominal background because the source's
    gaussian wings cover the whole synthetic frame — that is real flux, not
    error. What matters is that it tracks the sky, not the 45000-count peak.
    """
    background, peak = 1200.0, 45000.0
    bp = color_mod.estimate_black_point(
        synthetic_band(background=background, peak=peak, nan_border=False)
    )
    assert bp == pytest.approx(background, rel=0.20)
    assert bp < peak * 0.05


def test_black_point_is_far_below_the_raw_maximum():
    data = synthetic_band(nan_border=False)
    assert color_mod.estimate_black_point(data) < data.max() / 10


def test_stretch_scales_with_the_data_units():
    """The whole point: the same sigma_multiple must work on differently-scaled data."""
    faint = synthetic_band(background=1.0, peak=40.0, seed=4, nan_border=False)
    bright = faint * 1000.0
    s_faint = color_mod.estimate_stretch(faint, 67.0)
    s_bright = color_mod.estimate_stretch(bright, 67.0)
    assert s_bright == pytest.approx(s_faint * 1000.0, rel=0.05)


def test_stretch_is_proportional_to_the_multiple():
    data = synthetic_band(nan_border=False)
    assert color_mod.estimate_stretch(data, 20.0) == pytest.approx(
        2 * color_mod.estimate_stretch(data, 10.0)
    )


# --------------------------------------------------------------------------
# check_alignment
# --------------------------------------------------------------------------

def test_alignment_passes_for_identical_grids():
    data = synthetic_band(nan_border=False)
    assert color_mod.check_alignment([data, data.copy()]) is True


def test_alignment_fails_for_a_shifted_band():
    ref = synthetic_band(seed=1, nan_border=False)
    assert color_mod.check_alignment([ref, offset_band(dy=8, dx=8, seed=1)]) is False


def test_alignment_tolerates_a_sub_threshold_shift():
    """A 1px shift is within registration tolerance and must not fail the check."""
    ref = synthetic_band(seed=1, nan_border=False)
    assert color_mod.check_alignment(
        [ref, offset_band(dy=1, dx=0, seed=1)], max_offset_px=2.0
    ) is True


def test_alignment_checks_every_band_not_just_the_second():
    ref = synthetic_band(seed=1, nan_border=False)
    good = synthetic_band(seed=2, nan_border=False)
    bad = offset_band(dy=9, dx=9, seed=1)
    assert color_mod.check_alignment([ref, good, bad]) is False


# --------------------------------------------------------------------------
# align_bands (reprojection)
# --------------------------------------------------------------------------

def test_align_bands_puts_everything_on_the_reference_grid():
    ref = synthetic_band(shape=(48, 48), nan_border=False)
    other = synthetic_band(shape=(64, 64), seed=7, nan_border=False)
    aligned = color_mod.align_bands([
        (ref, wcs_header(shape=(48, 48))),
        (other, wcs_header(shape=(64, 64))),
    ])
    assert len(aligned) == 2
    assert all(a.shape == ref.shape for a in aligned)


def test_align_bands_returns_the_reference_untouched():
    ref = synthetic_band(nan_border=False)
    aligned = color_mod.align_bands([
        (ref, wcs_header()), (synthetic_band(seed=2, nan_border=False), wcs_header())
    ])
    assert aligned[0] is ref


def test_align_bands_cleans_nan_introduced_at_unmapped_edges():
    """reproject leaves NaN where the source doesn't cover the target grid."""
    ref = synthetic_band(nan_border=False)
    # Offset the other band's sky position so part of the grid is unmapped.
    shifted_header = wcs_header(crval1=202.53)
    aligned = color_mod.align_bands([
        (ref, wcs_header()),
        (synthetic_band(seed=2, nan_border=False), shifted_header),
    ])
    assert np.isfinite(aligned[1]).all(), "NaN survived into an aligned band"


# --------------------------------------------------------------------------
# composite_lupton
# --------------------------------------------------------------------------

def test_lupton_returns_uint8_rgb_of_the_right_shape(rgb_bands):
    r, g, b = rgb_bands
    out = color_mod.composite_lupton(r, g, b, stretch=500.0, q=8.0)
    assert out.shape == (64, 64, 3)
    assert out.dtype == np.uint8


def test_lupton_preserves_which_channel_is_brightest():
    """The core contract. Losing this is the inverted-dominant-colour bug.

    A red-dominant field must composite to a red-dominant image; Lupton's shared
    intensity stretch is what guarantees it.
    """
    bright = synthetic_band(peak=60000, seed=1, nan_border=False)
    dim = synthetic_band(peak=6000, seed=1, nan_border=False)
    rgb = color_mod.composite_lupton(bright, dim, dim, stretch=500.0, q=8.0)
    assert _dominant_channel(rgb) == 0  # R

    rgb_blue = color_mod.composite_lupton(dim, dim, bright, stretch=500.0, q=8.0)
    assert _dominant_channel(rgb_blue) == 2  # B


def test_lupton_does_not_wash_out_to_pure_white():
    """One dominant channel must not drag the whole frame to 255,255,255.

    A saturated *core* is correct — that's the brightest part of the source.
    Washout means the empty sky goes white too, so that's what is asserted.
    """
    dominant = synthetic_band(peak=90000, seed=1, nan_border=False)
    faint = synthetic_band(peak=3000, seed=2, nan_border=False)
    rgb = color_mod.composite_lupton(dominant, faint, faint, stretch=500.0, q=8.0)

    assert rgb[:8, :8].max() < 255, "background sky saturated to white"
    fully_white = float(np.mean(np.all(rgb == 255, axis=-1)))
    assert fully_white < 0.20, f"{fully_white:.0%} of the frame is pure white"


def test_lupton_per_channel_minimum_is_accepted(rgb_bands):
    r, g, b = rgb_bands
    mins = [color_mod.estimate_black_point(c) for c in (r, g, b)]
    out = color_mod.composite_lupton(r, g, b, stretch=500.0, q=8.0, minimum=mins)
    assert out.shape == (64, 64, 3)
    assert np.isfinite(out).all()


def test_lupton_subtracting_the_background_darkens_the_sky():
    """Per-channel black points exist to stop the sky carrying a colour cast."""
    r, g, b = (synthetic_band(peak=20000, seed=s, nan_border=False) for s in (1, 2, 3))
    mins = [color_mod.estimate_black_point(c) for c in (r, g, b)]
    with_bp = color_mod.composite_lupton(r, g, b, stretch=500.0, q=8.0, minimum=mins)
    without = color_mod.composite_lupton(r, g, b, stretch=500.0, q=8.0)
    corner = (slice(0, 8), slice(0, 8))  # background, away from the central source
    assert with_bp[corner].mean() < without[corner].mean()


def test_lupton_rejects_mismatched_channel_shapes():
    a = synthetic_band(shape=(64, 64), nan_border=False)
    b = synthetic_band(shape=(32, 32), nan_border=False)
    with pytest.raises(Exception):
        color_mod.composite_lupton(a, b, b, stretch=500.0, q=8.0)


# --------------------------------------------------------------------------
# composite_manual
# --------------------------------------------------------------------------

def test_manual_returns_uint8_rgb(rgb_bands):
    r, g, b = rgb_bands
    out = color_mod.composite_manual(r, g, b, "linear", "percentile", 99.0)
    assert out.shape == (64, 64, 3)
    assert out.dtype == np.uint8


def test_manual_loses_relative_channel_brightness():
    """Documents *why* lupton is the default rather than manual.

    Independent per-channel normalization rescales each channel to its own
    full range, so a channel that was 10x brighter than the others comes out
    comparable to them. That is the mechanism behind the inverted-dominant-
    colour render described in TUNING_NOTES.md — recorded here as a known
    property, not asserted as correct behaviour.
    """
    bright = synthetic_band(peak=60000, seed=1, nan_border=False)
    dim = synthetic_band(peak=6000, seed=1, nan_border=False)

    lupton = color_mod.composite_lupton(bright, dim, dim, stretch=500.0, q=8.0)
    manual = color_mod.composite_manual(bright, dim, dim, "linear", "percentile", 99.0)

    def ratio(rgb):
        return rgb[..., 0].mean() / max(rgb[..., 1].mean(), 1e-9)

    assert ratio(lupton) > 1.5, "lupton should keep R clearly dominant"
    assert ratio(manual) == pytest.approx(1.0, abs=0.25), (
        "manual is expected to flatten the channel ratio"
    )


def test_manual_propagates_normalize_validation_errors():
    r = g = b = flat_band()
    with pytest.raises(ValueError, match="Unknown stretch"):
        color_mod.composite_manual(r, g, b, "nope", "percentile", 99.0)


# --------------------------------------------------------------------------
# projection_valid_mask — the out-of-projection corners of an all-sky frame
# --------------------------------------------------------------------------

def test_valid_mask_is_none_for_an_ordinary_tan_cutout():
    """A gnomonic cutout fills its frame, so callers should skip masking."""
    assert color_mod.projection_valid_mask(wcs_header()) is None


def test_valid_mask_flags_the_aitoff_corners_and_keeps_the_centre():
    mask = color_mod.projection_valid_mask(aitoff_header())
    assert mask is not None
    ny, nx = mask.shape
    assert mask[ny // 2, nx // 2], "frame centre must be on the sky"
    for corner in [(0, 0), (0, -1), (-1, 0), (-1, -1)]:
        assert not mask[corner], f"corner {corner} should be outside the projection"


def test_aitoff_valid_fraction_is_two_over_pi():
    """Pins the geometry: an all-sky AIT frame is 2/pi valid, ~36% wasted.

    Worth pinning as a number because it is the reason masking matters at all
    — a third of the frame is not data.
    """
    mask = color_mod.projection_valid_mask(aitoff_header(shape=(128, 256)))
    assert mask.mean() == pytest.approx(2 / np.pi, abs=0.01)


def test_unmasked_zero_corners_skew_the_background_statistics():
    """The bug this mask exists to prevent, in miniature.

    Regression guard: on real Mellinger data the fake zeros moved the median
    from 48.6 down to 30.6 and inflated sigma. Assert the direction of both.
    """
    header = aitoff_header()
    mask = color_mod.projection_valid_mask(header)
    data = all_sky_band(valid=mask)

    whole_frame = np.median(data)
    valid_only = np.median(data[mask])

    assert valid_only > whole_frame, "zero corners must drag the median down"
    assert data[~mask].max() == 0.0, "fixture sanity: corners really are zero"


# --------------------------------------------------------------------------
# composite_shared — one curve for all three channels
# --------------------------------------------------------------------------

def test_shared_preserves_relative_channel_brightness():
    """The property that distinguishes shared from manual.

    Same setup as test_manual_loses_relative_channel_brightness: one curve for
    every channel must keep R dominant, where per-channel normalization does
    not.
    """
    bright = synthetic_band(peak=60000, seed=1, nan_border=False)
    dim = synthetic_band(peak=6000, seed=1, nan_border=False)

    shared = color_mod.composite_shared(bright, dim, dim, "linear", 25.0, 100.0)
    ratio = shared[..., 0].mean() / max(shared[..., 1].mean(), 1e-9)
    assert ratio > 1.5, "shared should keep R clearly dominant"


def test_shared_scales_every_channel_identically():
    """Equal inputs must give equal outputs — i.e. grey stays grey."""
    band = synthetic_band(seed=4, nan_border=False)
    rgb = color_mod.composite_shared(band, band, band, "linear", 25.0, 100.0)
    assert np.array_equal(rgb[..., 0], rgb[..., 1])
    assert np.array_equal(rgb[..., 1], rgb[..., 2])


def test_shared_writes_masked_pixels_black():
    header = aitoff_header()
    mask = color_mod.projection_valid_mask(header)
    band = all_sky_band(valid=mask)

    rgb = color_mod.composite_shared(band, band, band, "linear", 25.0, 100.0, valid=mask)
    assert rgb[~mask].max() == 0, "out-of-projection pixels must render black"
    assert rgb[mask].max() > 0, "the sky itself must not be blanked"


def test_shared_takes_its_interval_from_valid_pixels_only():
    """The masked and unmasked composites must actually differ.

    If the mask were ignored, the zero corners would sit in the percentile
    sample and pull vmin down, brightening the real sky.
    """
    header = aitoff_header()
    mask = color_mod.projection_valid_mask(header)
    band = all_sky_band(valid=mask)

    masked = color_mod.composite_shared(band, band, band, "linear", 25.0, 100.0, valid=mask)
    unmasked = color_mod.composite_shared(band, band, band, "linear", 25.0, 100.0)

    assert masked[mask].mean() < unmasked[mask].mean(), (
        "ignoring the corners lowers vmin, which brightens the sky"
    )


def test_shared_rejects_a_degenerate_interval():
    flat = flat_band()
    with pytest.raises(ValueError, match="interval is empty"):
        color_mod.composite_shared(flat, flat, flat, "linear", 25.0, 100.0)


def test_shared_rejects_data_with_no_finite_pixels():
    nan = np.full((8, 8), np.nan)
    with pytest.raises(ValueError, match="No finite pixels"):
        color_mod.composite_shared(nan, nan, nan, "linear", 25.0, 100.0)
