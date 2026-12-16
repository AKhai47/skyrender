"""Regression tests for bugs already found by visual inspection.

Every bug below cost real debugging time once, and every one of them was
caught by a human looking at a PNG and noticing it was wrong — not by a test.
These pin them down so they cannot come back silently. See TUNING_NOTES.md for
the original diagnoses.

One test per bug. If you are tempted to relax an assertion here, read the
docstring first: the numbers are not arbitrary.
"""

from __future__ import annotations

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy import units as u

from skyrender import color as color_mod
from skyrender.cli import (
    MAST_NARROWBAND_HI_PCT,
    MAST_SINGLE_BAND_HI_PCT,
    _asinh_valid,
)
from skyrender.mast import _product_matches_filter, choose_footprint

from tests.conftest import obs_table, offset_band, outlier_band, synthetic_band


# --------------------------------------------------------------------------
# Bug 1: mixed-instrument speckle
# --------------------------------------------------------------------------
# Phase 3. Building an RGB triple from two different instruments produced a
# composite where each channel's stars landed on different pixels — the image
# read as coloured speckle rather than white stars. check_alignment() is the
# guard; it must actually fire on misregistered input.

def test_misregistered_channels_are_rejected():
    """A channel offset well beyond tolerance must fail the alignment check."""
    ref = synthetic_band(seed=1, nan_border=False)
    shifted = offset_band(dy=9, dx=7, seed=1)  # ~11px away, tolerance is 2px
    assert color_mod.check_alignment([ref, shifted], max_offset_px=2.0) is False


def test_coaligned_channels_pass_the_check():
    """Bands sharing a pixel grid must pass — the guard can't be trivially strict.

    Different peak brightness per channel is normal (redder stars are brighter
    in I than in B) and must not be mistaken for misregistration.
    """
    ref = synthetic_band(peak=45000, seed=1, nan_border=False)
    same_grid = synthetic_band(peak=18000, seed=2, nan_border=False)
    assert color_mod.check_alignment([ref, same_grid], max_offset_px=2.0) is True


# --------------------------------------------------------------------------
# Bug 2: the same "total" product feeding two channels
# --------------------------------------------------------------------------
# HAP products include white-light `total` and `detection` images carrying no
# filter token. A "largest matching file" rule selected the same total product
# for more than one channel, so R and G were byte-identical and the composite
# lost its colour.

@pytest.mark.parametrize("filt", ["F435W", "F555W", "F814W"])
def test_white_light_total_product_matches_no_filter(filt):
    """A `total` product must be rejected for every filter, not just some."""
    assert not _product_matches_filter(
        "hst_11675_04_acs_wfc_total_jb4t04_drz.fits", filt
    )


def test_one_product_cannot_satisfy_two_different_channels():
    """No single named product may match two filters — that's the identical-channel bug."""
    product = "hst_10452_24_acs_wfc_f814w_j97c24_drc.fits"
    matches = [f for f in ("F814W", "F555W", "F435W") if _product_matches_filter(product, f)]
    assert matches == ["F814W"]


# --------------------------------------------------------------------------
# Bug 3: empty blue channel from merged footprints
# --------------------------------------------------------------------------
# Clustering observations by sky position alone merged two proposals whose
# fields only barely intersected. The merged group looked like it had a full
# B/V/I triple, but after reprojection and cropping the filter contributed by
# the other proposal covered none of the kept region — a black channel.
# The fix groups by (instrument, proposal_id) *before* clustering by position.

def test_filters_split_across_proposals_do_not_form_a_triple():
    """Three filters spread over two proposals must not be selected as one RGB triple."""
    target = SkyCoord(202.47 * u.deg, 47.2 * u.deg)
    # Same instrument, same patch of sky, but two distinct programs.
    obs = obs_table([
        {"instrument_name": "ACS/WFC", "proposal_id": "10452",
         "s_ra": 202.47, "s_dec": 47.20, "filters": "F814W", "t_exptime": 1000.0},
        {"instrument_name": "ACS/WFC", "proposal_id": "10452",
         "s_ra": 202.47, "s_dec": 47.20, "filters": "F555W", "t_exptime": 1000.0},
        {"instrument_name": "ACS/WFC", "proposal_id": "99999",
         "s_ra": 202.4705, "s_dec": 47.2005, "filters": "F435W", "t_exptime": 1000.0},
    ])

    _foot, filters, _false, _center, _mapping = choose_footprint(
        obs, target, forced_filter=None, forced_instrument=None
    )

    assert len(filters) == 1, (
        f"selected {filters} across proposals; the triple must come from one "
        "program at one pointing or a channel can end up empty"
    )


def test_filters_within_one_proposal_do_form_a_triple():
    """The guard must not be so strict that a legitimate single-program triple is lost."""
    target = SkyCoord(202.47 * u.deg, 47.2 * u.deg)
    obs = obs_table([
        {"instrument_name": "ACS/WFC", "proposal_id": "10452",
         "s_ra": 202.47, "s_dec": 47.20, "filters": f, "t_exptime": 1000.0}
        for f in ("F814W", "F555W", "F435W")
    ])

    _foot, filters, false_color, _center, mapping = choose_footprint(
        obs, target, forced_filter=None, forced_instrument=None
    )

    assert filters == ["F814W", "F555W", "F435W"]
    assert false_color is False
    assert mapping == "broadband-bvi"


# --------------------------------------------------------------------------
# Bug 4: NaN-poisoned percentiles (the M8 washout)
# --------------------------------------------------------------------------
# A drizzled HST frame rotated north-up is a tilted rectangle inside a NaN
# border — up to half the array. Filling NaN with the array minimum *before*
# computing vmin/vmax put vmin at the fill value, so the real data occupied a
# sliver at the top of the range and the frame rendered near-white.

def _half_nan_frame():
    data = synthetic_band(shape=(64, 64), seed=5, nan_border=False)
    data[:32, :] = np.nan  # half the frame has no coverage
    return data


def test_scaling_stats_ignore_the_nan_border():
    """vmin/vmax must come from finite pixels only, not from a min-filled array."""
    data = _half_nan_frame()
    _norm, vmin, vmax = _asinh_valid(data, MAST_SINGLE_BAND_HI_PCT)

    finite = data[np.isfinite(data)]
    assert vmin == pytest.approx(float(np.median(finite)))
    assert vmax == pytest.approx(float(np.percentile(finite, MAST_SINGLE_BAND_HI_PCT)))


def test_nan_heavy_frame_does_not_wash_out():
    """The rendered frame must not be dominated by near-white pixels.

    This is the symptom as seen by eye: M8 came out a bright white wash. The
    naive min-filled percentile is included as a contrast so the test documents
    what the wrong answer actually looked like.
    """
    data = _half_nan_frame()
    norm, _vmin, _vmax = _asinh_valid(data, MAST_SINGLE_BAND_HI_PCT)

    # The NaN border is filled at vmin, so it renders black, not white.
    border = norm[:32, :]
    assert border.max() == pytest.approx(0.0, abs=1e-9)

    # And the real data is not slammed against the top of the range.
    assert float(np.mean(norm)) < 0.5


def test_nan_border_is_filled_not_propagated():
    """No NaN may survive into the normalized output — PNG conversion can't take it."""
    for pct in (MAST_SINGLE_BAND_HI_PCT, MAST_NARROWBAND_HI_PCT):
        norm, _, _ = _asinh_valid(_half_nan_frame(), pct)
        assert np.isfinite(norm).all()


# --------------------------------------------------------------------------
# Bug 5: vmax too aggressive crushed the faint population (M13)
# --------------------------------------------------------------------------
# In a globular cluster field a few bright giants sit far out in the tail
# (M13: p99.9 ~= 240 vs p99 ~= 25). Clipping at p99.9 spent the whole display
# range on those giants and crushed the thousands of faint cluster stars to
# black — the cluster stopped looking like a cluster. p99 lets the giants
# saturate and spends the range on the population that shows the structure.

def test_p99_keeps_the_faint_population_visible_where_p999_did_not():
    data = outlier_band()
    faint = data < np.percentile(data, 99.0)  # the cluster population

    norm_p99, _, vmax_p99 = _asinh_valid(data, 99.0)
    norm_p999, _, vmax_p999 = _asinh_valid(data, 99.9)

    # The giants really are far out in the tail — that's what makes this a trap.
    assert vmax_p999 > vmax_p99 * 5

    mean_p99 = float(np.mean(norm_p99[faint]))
    mean_p999 = float(np.mean(norm_p999[faint]))

    assert mean_p99 > mean_p999 * 2, (
        f"faint population at p99 ({mean_p99:.4f}) should be markedly brighter "
        f"than at p99.9 ({mean_p999:.4f})"
    )
    assert mean_p99 > 0.05, "faint population is crushed to black"


def test_single_band_default_percentile_is_p99():
    """The tuned default itself — changing it is what the bug was."""
    assert MAST_SINGLE_BAND_HI_PCT == 99.0


# --------------------------------------------------------------------------
# Bug 6: bug 4 again, on the colour path
# --------------------------------------------------------------------------
# The single-band and narrowband paths took their stats from finite pixels, but
# broadband Lupton measured black points and stretch on the min-filled arrays.

@pytest.mark.parametrize("fill", [np.nan, 0.0])
def test_hst_color_stats_ignore_the_empty_border(monkeypatch, tmp_path, fill):
    from skyrender import cli

    rng = np.random.default_rng(6)
    channels = []
    for label in ("F814W", "F555W", "F435W"):
        data = rng.normal(1.0, 0.2, (200, 200))
        data[:, :110] = fill
        channels.append((data, None, label))

    seen = {}

    def spy(r, g, b, stretch, q, minimum):
        seen.update(stretch=stretch, minimum=minimum)
        return np.zeros((*r.shape, 3), dtype=np.uint8)

    monkeypatch.setattr(cli.color_mod, "composite_lupton", spy)
    cli._save_mast(
        "M51", "M51", SkyCoord(202.47 * u.deg, 47.2 * u.deg), channels,
        {"palette_mapping": "broadband-bvi"}, "linear", "percentile", 99.0, tmp_path,
    )

    assert seen["minimum"] == pytest.approx([1.0, 1.0, 1.0], abs=0.03)
    expected = cli.MAST_LUPTON_STRETCH_SIGMA_MULTIPLE * 0.2
    assert seen["stretch"] == pytest.approx(expected, rel=0.1)


# --------------------------------------------------------------------------
# Bug 7: the reference HST product was reprojected onto its own grid
# --------------------------------------------------------------------------

def test_reference_product_is_not_reprojected_onto_itself(monkeypatch, tmp_path):
    from astropy.io import fits
    from skyrender import mast as mast_mod
    from tests.conftest import wcs_header

    data = synthetic_band(shape=(32, 32), nan_border=False).astype(np.float32)
    header = fits.Header(wcs_header((32, 32)))
    path = tmp_path / "ref.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(data, header, name="SCI")]).writeto(path)

    def forbidden(*_a, **_kw):
        raise AssertionError("reference product was reprojected")

    monkeypatch.setattr(mast_mod, "reproject_interp", forbidden)
    combined, _header = mast_mod._stack_filter([path], None)
    np.testing.assert_array_equal(combined, data)
