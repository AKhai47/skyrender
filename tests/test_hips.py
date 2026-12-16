"""hips2fits source: response handling and CLI wiring. No network."""

from __future__ import annotations

import io
import json

import numpy as np
import pytest
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from PIL import Image
from typer.testing import CliRunner

from skyrender import cli, hips
from skyrender.fetch import FetchError, ServiceError
from tests.conftest import synthetic_band, wcs_header

COORD = SkyCoord(202.4696 * u.deg, 47.1953 * u.deg)


class FakeResponse:
    def __init__(self, data=None, status=200, text=""):
        self.status_code = status
        self.text = text
        buf = io.BytesIO()
        if data is not None:
            fits.PrimaryHDU(data).writeto(buf)
        self.content = buf.getvalue()


@pytest.fixture
def serve(monkeypatch):
    sent = []

    def install(response):
        def fake_get(url, params, timeout):
            sent.append(params)
            if isinstance(response, Exception):
                raise response
            return response

        monkeypatch.setattr(hips.requests, "get", fake_get)
        return sent

    return install


def test_size_is_a_radius_like_skyview(serve):
    sent = serve(FakeResponse(synthetic_band(shape=(16, 16), nan_border=False)))
    hips.fetch_hips(COORD, "CDS/P/2MASS/K", 30, 16)
    assert sent[0]["fov"] == pytest.approx(1.0)


def test_science_hips_is_2d_and_keeps_nans(serve):
    data = synthetic_band(shape=(16, 16), nan_border=False)
    data[:4] = np.nan
    serve(FakeResponse(data))
    out, _ = hips.fetch_hips(COORD, "x", 5, 16)
    assert out.shape == (16, 16)
    assert np.isnan(out[:4]).all()


def test_colour_hips_is_returned_as_rgb_with_alpha_blacked_out(serve):
    planes = np.full((4, 8, 8), 200, dtype=np.uint8)
    planes[3, 0] = 0
    serve(FakeResponse(planes))
    out, _ = hips.fetch_hips(COORD, "x", 5, 8)
    assert out.shape == (8, 8, 3) and out.dtype == np.uint8
    assert not out[0].any() and (out[1:] == 200).all()


def test_all_nan_is_a_coverage_gap(serve):
    serve(FakeResponse(np.full((8, 8), np.nan)))
    with pytest.raises(FetchError, match="no coverage") as info:
        hips.fetch_hips(COORD, "x", 5, 8)
    assert not isinstance(info.value, ServiceError)


def test_unknown_id_points_at_the_id_list(serve):
    serve(FakeResponse(status=400, text="Unknown HiPS"))
    with pytest.raises(FetchError, match="hips/list"):
        hips.fetch_hips(COORD, "nope", 5, 8)


@pytest.mark.parametrize("response", [
    requests.Timeout("slow"), requests.ConnectionError("down"), FakeResponse(status=503),
])
def test_timeouts_and_outages_are_service_errors(serve, response):
    serve(response)
    with pytest.raises(ServiceError):
        hips.fetch_hips(COORD, "x", 5, 8)


# -- CLI wiring ---------------------------------------------------------------

@pytest.fixture
def stub(monkeypatch):
    monkeypatch.setattr(cli, "resolve", lambda t: (COORD, "M51"))

    def install(data):
        monkeypatch.setattr(
            cli.hips_mod, "fetch_hips",
            lambda *a, **kw: (data.copy(), wcs_header((32, 32))),
        )

    return install


def _run(args, out):
    return CliRunner().invoke(cli.render_app, ["M51", *args, "--out", str(out)])


def _sidecar(out):
    return json.loads(next(out.rglob("*.json")).read_text(encoding="utf-8"))


def test_one_science_id_renders_grayscale(stub, tmp_path):
    stub(synthetic_band(shape=(32, 32), nan_border=False))
    result = _run(["--hips", "CDS/P/2MASS/K"], tmp_path)
    assert result.exit_code == 0, result.output
    assert Image.open(next(tmp_path.rglob("*.png"))).mode == "L"
    assert _sidecar(tmp_path)["source"] == "hips2fits"
    assert _sidecar(tmp_path)["survey"] == "CDS/P/2MASS/K"


def test_partial_coverage_warns_and_limits_ignore_the_gap(stub, monkeypatch, tmp_path):
    data = np.random.default_rng(3).normal(1000, 10, (32, 32))
    data[:16] = np.nan
    stub(data)
    seen = {}
    real = cli.render.interval_limits

    def spy(values, *a):
        seen["finite"] = bool(np.isfinite(values).all())
        seen["n"] = values.size
        return real(values, *a)

    monkeypatch.setattr(cli.render, "interval_limits", spy)
    result = _run(["--hips", "x"], tmp_path)
    assert result.exit_code == 0, result.output
    assert "50% of the frame is outside" in result.output
    assert seen == {"finite": True, "n": 512}


def test_colour_id_is_saved_as_is(stub, tmp_path):
    stub(np.full((32, 32, 3), 77, dtype=np.uint8))
    result = _run(["--hips", "CDS/P/DSS2/color"], tmp_path)
    assert result.exit_code == 0, result.output
    image = np.asarray(Image.open(next(tmp_path.rglob("*.png"))))
    assert image.shape == (32, 32, 3) and (image == 77).all()


def test_three_ids_make_a_composite(stub, tmp_path):
    stub(synthetic_band(shape=(32, 32), nan_border=False))
    result = _run(["--hips", "a,b,c"], tmp_path)
    assert result.exit_code == 0, result.output
    meta = _sidecar(tmp_path)
    assert meta["palette"] == "hips"
    assert meta["bands"] == {"R": "a", "G": "b", "B": "c"}


@pytest.mark.parametrize("args, message", [
    (["--hips", "a,b"], "one HiPS id, or three"),
    (["--hips", "a", "--color"], "needs three ids"),
    (["--hips", "a", "--mast"], "can't be combined with --mast"),
    (["--hips", "a", "--bands", "x,y,z"], "can't be combined with --bands"),
    (["--hips", "a", "--all-sky"], "can't be combined with --all-sky"),
])
def test_invalid_combinations_are_clean_errors(stub, tmp_path, args, message):
    result = _run(args, tmp_path)
    assert result.exit_code == 1
    assert message in result.output
    assert not list(tmp_path.rglob("*.png"))


def test_bands_in_different_units_are_balanced(monkeypatch, tmp_path):
    """Pan-STARRS g comes back ~500x the scale of r and i; unbalanced, it renders solid blue."""
    base = np.random.default_rng(4).normal(0, 1, (32, 32))
    scales = {"i": 1.0, "r": 1.0, "g": 500.0}
    monkeypatch.setattr(cli, "resolve", lambda t: (COORD, "M51"))
    monkeypatch.setattr(
        cli.hips_mod, "fetch_hips",
        lambda coord, hips_id, *a: (base * scales[hips_id], wcs_header((32, 32))),
    )
    seen = {}

    def spy(r, g, b, stretch, q, minimum):
        seen["stds"] = [float(np.std(c)) for c in (r, g, b)]
        return np.zeros((*r.shape, 3), dtype=np.uint8)

    monkeypatch.setattr(cli.color_mod, "composite_lupton", spy)
    result = _run(["--hips", "i,r,g"], tmp_path)
    assert result.exit_code == 0, result.output
    assert seen["stds"][2] == pytest.approx(seen["stds"][0], rel=0.05)


def test_constant_red_band_does_not_crash(monkeypatch, tmp_path):
    flat = np.zeros((32, 32))
    flat[5, 5] = 8.0
    noise = np.random.default_rng(5).normal(0, 1, (32, 32))
    data = {"x": flat, "h": noise, "j": noise}
    monkeypatch.setattr(cli, "resolve", lambda t: (COORD, "M51"))
    monkeypatch.setattr(
        cli.hips_mod, "fetch_hips",
        lambda coord, hips_id, *a: (data[hips_id].copy(), wcs_header((32, 32))),
    )
    result = _run(["--hips", "x,h,j"], tmp_path)
    assert result.exit_code == 0, result.output
    assert _sidecar(tmp_path)["composite_params"]["stretch"] > 0


def _partial():
    data = np.random.default_rng(6).normal(1000, 10, (32, 32))
    data[:20] = np.nan
    return data


@pytest.mark.parametrize("ids", ["x", "a,b,c"])
def test_stats_use_covered_pixels_only(stub, monkeypatch, tmp_path, ids):
    stub(_partial())
    seen = []
    real = cli.stats_mod.compute_stats
    monkeypatch.setattr(
        cli.stats_mod, "compute_stats",
        lambda v: seen.append((v.size, bool(np.isfinite(v).all()))) or real(v),
    )
    result = _run(["--hips", ids, "--stats"], tmp_path)
    assert result.exit_code == 0, result.output
    assert seen and all(item == (12 * 32, True) for item in seen)


def test_shared_composite_uses_covered_pixels_only(stub, monkeypatch, tmp_path):
    stub(_partial())
    seen = {}

    def spy(r, g, b, **kw):
        seen["valid"] = int(kw["valid"].sum())
        return np.zeros((*r.shape, 3), dtype=np.uint8)

    monkeypatch.setattr(cli.color_mod, "composite_shared", spy)
    result = _run(["--hips", "a,b,c", "--composite", "shared"], tmp_path)
    assert result.exit_code == 0, result.output
    assert 0 < seen["valid"] <= 12 * 32


def test_manual_composite_limits_use_covered_pixels_only(stub, tmp_path):
    stub(_partial())
    result = _run(
        ["--hips", "a,b,c", "--composite", "manual", "--interval", "minmax"], tmp_path
    )
    assert result.exit_code == 0, result.output
    for lo, hi in _sidecar(tmp_path)["composite_params"]["per_channel_limits"]:
        assert 950 < lo < hi < 1050
