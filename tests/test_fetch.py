from urllib.error import HTTPError

import numpy as np
import pytest
from astropy import units as u

from skyrender import cli
from skyrender import fetch as fetch_mod

from skyrender.fetch import FetchError, _geometry_kwargs, fetch
from skyrender.resolve import resolve


# --------------------------------------------------------------------------
# _geometry_kwargs — pure, no network
# --------------------------------------------------------------------------

def test_square_mode_still_sends_size_as_a_radius():
    """Pins the long-standing factor of two.

    astroquery doubles ``radius`` into SkyView's size, so --size 30 has always
    meant a 60 arcmin field. Every tuned default and gallery render assumes it;
    this test exists so nobody "fixes" it by accident.
    """
    kw = _geometry_kwargs(30.0, 1024, None)
    assert kw["radius"] == 30.0 * u.arcmin
    assert "width" not in kw and "height" not in kw
    assert kw["pixels"] == "1024"


def test_explicit_field_sends_width_and_height_verbatim():
    """field_arcmin is the FULL extent — no doubling, unlike size_arcmin."""
    kw = _geometry_kwargs(0, 2048, (360 * 60.0, 180 * 60.0))
    assert kw["width"] == 360 * 60.0 * u.arcmin
    assert kw["height"] == 180 * 60.0 * u.arcmin
    assert "radius" not in kw


def test_explicit_field_scales_pixels_to_keep_them_square():
    kw = _geometry_kwargs(0, 2048, (360 * 60.0, 180 * 60.0))
    assert kw["pixels"] == "2048,1024"


def test_non_square_field_ratio_is_honoured():
    kw = _geometry_kwargs(0, 900, (30.0, 10.0))
    assert kw["pixels"] == "900,300"


def test_field_pixel_count_never_rounds_to_zero():
    """A very wide, very short field must still have at least one row."""
    kw = _geometry_kwargs(0, 10, (10000.0, 1.0))
    assert kw["pixels"] == "10,1"


@pytest.mark.parametrize("field", [(0.0, 180.0), (360.0, 0.0), (-1.0, 10.0)])
def test_non_positive_field_dimensions_are_rejected(field):
    with pytest.raises(FetchError, match="must be positive"):
        _geometry_kwargs(0, 1024, field)


# --------------------------------------------------------------------------
# coverage gap vs. failed request
# --------------------------------------------------------------------------

def _skyview_raising(monkeypatch, exc):
    def boom(**_kw):
        raise exc

    monkeypatch.setattr(fetch_mod.SkyView, "get_images", boom)


def test_404_is_a_coverage_gap(monkeypatch):
    _skyview_raising(monkeypatch, HTTPError("http://x", 404, "Not Found", {}, None))
    with pytest.raises(FetchError, match="No coverage") as info:
        fetch_mod.fetch_multi(None, ["SDSSr"], 5, 64)
    assert not isinstance(info.value, fetch_mod.ServiceError)


@pytest.mark.parametrize("exc", [
    TimeoutError("read timed out"),
    ConnectionError("connection reset"),
    HTTPError("http://x", 503, "Service Unavailable", {}, None),
])
def test_timeouts_and_outages_are_service_errors(monkeypatch, exc):
    _skyview_raising(monkeypatch, exc)
    with pytest.raises(fetch_mod.ServiceError):
        fetch_mod.fetch_multi(None, ["SDSSr"], 5, 64)
    with pytest.raises(fetch_mod.ServiceError):
        fetch_mod.fetch(None, "SDSSr", 5, 64)


def test_unknown_survey_name_is_not_reported_as_an_outage(monkeypatch):
    _skyview_raising(monkeypatch, ValueError("Survey is not among the surveys hosted"))
    with pytest.raises(FetchError, match="rejected") as info:
        fetch_mod.fetch(None, "DSS2 Redd", 5, 64)
    assert not isinstance(info.value, fetch_mod.ServiceError)


@pytest.mark.parametrize("error, says_no_coverage", [
    (FetchError("No coverage"), True),
    (fetch_mod.ServiceError("read timed out"), False),
])
def test_sdss_fallback_only_claims_no_coverage_when_true(
    monkeypatch, capsys, error, says_no_coverage
):
    def fake(coord, surveys, *_a, **_kw):
        if surveys == cli.SDSS_BANDS:
            raise error
        return [(np.ones((4, 4)), {}) for _ in surveys]

    monkeypatch.setattr(fetch_mod, "fetch_multi", fake)
    _channels, meta = cli._fetch_color_bands(None, 5, 4, "natural", None)
    out = capsys.readouterr()
    assert meta["palette"] == "natural-dss"
    assert ("No SDSS coverage" in out.out) is says_no_coverage
    assert (meta["fallback_reason"] is None) is says_no_coverage


# --------------------------------------------------------------------------
# live SkyView (network)
# --------------------------------------------------------------------------

def test_fetch_m51_returns_valid_2d_array():
    coord, _ = resolve("M51")
    data, header = fetch(coord, survey="DSS2 Red", size_arcmin=30, pixels=256)

    assert data.ndim == 2
    assert data.shape == (256, 256)
    assert np.isfinite(data).all()
    assert data.var() > 0
    assert header
