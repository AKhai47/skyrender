"""JWST source: filter/file selection, streamed reading, and CLI wiring. No network."""

from __future__ import annotations

import io
import json

import numpy as np
import pytest
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from typer.testing import CliRunner

from skyrender import cli, jwst


# --- filter choice ---------------------------------------------------------


def test_wavelength_from_filter_name():
    assert jwst.wavelength_microns("F090W") == pytest.approx(0.9)
    assert jwst.wavelength_microns("F2550W") == pytest.approx(25.5)
    assert jwst.wavelength_microns("F444W;F470N") is None


def test_picks_longest_middle_shortest():
    filters, mapping = jwst.pick_filters(
        ["F090W", "F150W", "F200W", "F277W", "F356W", "F444W"]
    )
    assert filters == ["F444W", "F200W", "F090W"]
    assert mapping == "infrared-spread"


def test_miri_triple():
    filters, _ = jwst.pick_filters(["F770W", "F1000W", "F1500W"])
    assert filters == ["F1500W", "F1000W", "F770W"]


def test_narrowband_and_filter_pairs_are_not_auto_picked():
    filters, _ = jwst.pick_filters(
        ["F090W", "F187N", "F200W", "F444W", "F444W;F470N", "F470N"]
    )
    assert filters == ["F444W", "F200W", "F090W"]


def test_two_filters_give_single_band():
    filters, mapping = jwst.pick_filters(["F150W", "F444W"])
    assert len(filters) == 1 and mapping == "single"


def test_no_usable_filters():
    with pytest.raises(jwst.MastError):
        jwst.pick_filters(["F187N"])


# --- pointing and file choice ----------------------------------------------


def _obs(rows):
    """rows: (instrument, program, filter, exptime, ra, dec, visit)"""
    return Table(rows=[
        (inst, prop, filt, t, ra, dec, f"jw-{visit}_{filt.lower()}",
         f"mast:JWST/product/jw-{visit}_{filt.lower()}_i2d.fits")
        for inst, prop, filt, t, ra, dec, visit in rows
    ], names=["instrument_name", "proposal_id", "filters", "t_exptime",
              "s_ra", "s_dec", "obs_id", "dataURL"])


TARGET = SkyCoord(10 * u.deg, 10 * u.deg)
NIRCAM, MIRI = "NIRCAM/IMAGE", "MIRI/IMAGE"


def test_prefers_nircam_at_the_same_distance():
    obs = _obs(
        [(MIRI, "1", f, 999, 10, 10, "o2") for f in ["F770W", "F1000W", "F1500W"]]
        + [(NIRCAM, "1", f, 100, 10, 10, "o1") for f in ["F090W", "F200W", "F444W"]]
    )
    _rows, filters, _m, _c = jwst.choose_footprint(obs, TARGET, None, None)
    assert filters == ["F444W", "F200W", "F090W"]


def test_instrument_can_be_forced():
    obs = _obs(
        [(MIRI, "1", f, 1, 10, 10, "o2") for f in ["F770W", "F1000W", "F1500W"]]
        + [(NIRCAM, "1", f, 1, 10, 10, "o1") for f in ["F090W", "F200W", "F444W"]]
    )
    _rows, filters, _m, _c = jwst.choose_footprint(obs, TARGET, None, "miri")
    assert filters == ["F1500W", "F1000W", "F770W"]


def test_prefers_the_pointing_on_target():
    obs = _obs(
        [(NIRCAM, "1", f, 9999, 10, 10.04, "o1") for f in ["F090W", "F200W", "F444W"]]
        + [(NIRCAM, "2", f, 10, 10, 10, "o2") for f in ["F115W", "F277W", "F444W"]]
    )
    rows, _f, _m, _c = jwst.choose_footprint(obs, TARGET, None, None)
    assert set(rows["proposal_id"]) == {"2"}


def test_forced_filter_not_present():
    obs = _obs([(NIRCAM, "1", "F200W", 1, 10, 10, "o1")])
    with pytest.raises(jwst.MastError, match="F444W"):
        jwst.choose_footprint(obs, TARGET, "f444w", None)


def test_files_come_from_one_visit_even_if_another_is_deeper():
    filters = ["F1500W", "F1000W", "F770W"]
    obs = _obs(
        [(MIRI, "1", f, 2000, 10, 10, "o2") for f in filters]
        + [(MIRI, "1", "F1000W", 2500, 10, 10, "o6")]
    )
    files = jwst.pick_files(obs, filters)
    assert all("-o2_" in uri for uri in files.values())


def test_filter_missing_from_main_visit_comes_from_another():
    obs = _obs([
        (NIRCAM, "1", "F444W", 100, 10, 10, "o4"),
        (NIRCAM, "1", "F200W", 100, 10, 10, "o4"),
        (NIRCAM, "1", "F115W", 100, 10, 10, "o904"),
    ])
    files = jwst.pick_files(obs, ["F444W", "F200W", "F115W"])
    assert "o904" in files["F115W"]


# --- binning ---------------------------------------------------------------


def test_bin_rows_averages_valid_pixels_only():
    rows = np.array([[2.0, 4.0, np.nan, 0.0], [6.0, 0.0, np.nan, 0.0]], np.float32)
    out = jwst.bin_rows(rows, 2)
    assert out[0] == pytest.approx(4.0)  # mean of 2, 4, 6; the zero is a gap
    assert np.isnan(out[1])


def test_bin_rows_handles_width_not_divisible_by_factor():
    out = jwst.bin_rows(np.ones((3, 10), np.float32), 3)
    assert out.shape == (4,)


def _header(nx, ny):
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [150.0, 2.0]
    w.wcs.crpix = [nx / 2, ny / 2]
    w.wcs.cdelt = [-1e-4, 1e-4]
    return w.to_header()


@pytest.mark.parametrize("factor", [2, 3, 7])
def test_binned_header_keeps_pixels_on_the_same_sky(factor):
    header = _header(420, 210)
    out = jwst.binned_header(header, factor, (210 // factor, 420 // factor))
    # Centre of output pixel (5, 4) is the centre of its block in the original.
    ox, oy = 5, 4
    sky_binned = WCS(out).pixel_to_world(ox, oy)
    sky_full = WCS(header).pixel_to_world(
        ox * factor + (factor - 1) / 2, oy * factor + (factor - 1) / 2
    )
    assert sky_binned.separation(sky_full).arcsec < 1e-3


# --- streamed reading ------------------------------------------------------


def _i2d_bytes(data):
    sci = fits.ImageHDU(data.astype(np.float32), header=_header(*data.shape[::-1]), name="SCI")
    buf = io.BytesIO()
    fits.HDUList([fits.PrimaryHDU(), sci, fits.ImageHDU(data, name="ERR")]).writeto(buf)
    return buf.getvalue()


class _Response:
    def __init__(self, content, status=206, fail_after=None):
        self.content = content
        self.status_code = status
        self._fail_after = fail_after

    def raise_for_status(self):
        pass

    def close(self):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        pass

    def iter_content(self, chunk_size):
        step = 1000  # deliberately not aligned to rows
        for i in range(0, len(self.content), step):
            if self._fail_after is not None and i >= self._fail_after:
                raise requests.ConnectionError("dropped")
            yield self.content[i:i + step]


def _serve(monkeypatch, blob, drop_first_stream_after=None):
    calls = []

    def fake_get(url, headers=None, timeout=None, stream=False):
        start, last = map(int, headers["Range"].removeprefix("bytes=").split("-"))
        calls.append((start, last, stream))
        fail = None
        if stream and drop_first_stream_after is not None:
            if sum(1 for c in calls if c[2]) == 1:
                fail = drop_first_stream_after
        return _Response(blob[start:last + 1], fail_after=fail)

    monkeypatch.setattr(jwst.requests, "get", fake_get)
    return calls


@pytest.fixture
def mosaic():
    rng = np.random.default_rng(0)
    return rng.uniform(1, 2, size=(203, 317)).astype(np.float32)


def test_streamed_read_matches_a_direct_block_average(monkeypatch, mosaic):
    _serve(monkeypatch, _i2d_bytes(mosaic))
    out, header, mb = jwst.read_sci_binned("http://x/f.fits", max_side=80)
    factor = 4
    assert out.shape == (51, 80)
    assert out[3, 7] == pytest.approx(
        mosaic[12:16, 28:32].mean(), rel=1e-5
    )
    assert header["NAXIS1"] == 80 and header["NAXIS2"] == 51
    assert mb == pytest.approx(mosaic.nbytes / 1e6)


def test_small_image_is_returned_at_full_size(monkeypatch, mosaic):
    _serve(monkeypatch, _i2d_bytes(mosaic))
    out, _h, _mb = jwst.read_sci_binned("http://x/f.fits", max_side=1000)
    np.testing.assert_allclose(out, mosaic)


def test_only_the_science_plane_is_requested(monkeypatch, mosaic):
    blob = _i2d_bytes(mosaic)
    calls = _serve(monkeypatch, blob)
    jwst.read_sci_binned("http://x/f.fits", max_side=80)
    streamed = [(a, b) for a, b, stream in calls if stream]
    assert len(streamed) == 1
    assert streamed[0][1] - streamed[0][0] + 1 == mosaic.nbytes


def test_dropped_connection_resumes(monkeypatch, mosaic):
    calls = _serve(monkeypatch, _i2d_bytes(mosaic), drop_first_stream_after=100_000)
    out, _h, _mb = jwst.read_sci_binned("http://x/f.fits", max_side=1000)
    np.testing.assert_allclose(out, mosaic)
    streams = [c for c in calls if c[2]]
    assert len(streams) == 2 and streams[1][0] > streams[0][0]


def test_server_without_range_support_is_refused(monkeypatch):
    monkeypatch.setattr(
        jwst.requests, "get", lambda *a, **k: _Response(b"", status=200)
    )
    with pytest.raises(jwst.MastError, match="multi-GB"):
        jwst.read_sci_binned("http://x/f.fits", max_side=80)


def test_file_url_uses_s3_when_mast_knows_the_path(monkeypatch):
    uri = "mast:JWST/product/a_i2d.fits"

    class R:
        def raise_for_status(self):
            pass

        def json(self):
            return {uri: {"path": "/jwst/public/a_i2d.fits"}}

    monkeypatch.setattr(jwst.requests, "get", lambda *a, **k: R())
    assert jwst.file_url(uri) == jwst.S3_ROOT + "/jwst/public/a_i2d.fits"


def test_file_url_falls_back_to_mast(monkeypatch):
    def down(*a, **k):
        raise requests.ConnectionError()

    monkeypatch.setattr(jwst.requests, "get", down)
    assert jwst.file_url("mast:JWST/product/a_i2d.fits").startswith(jwst.MAST_DOWNLOAD_URL)


# --- saturated stars -------------------------------------------------------


def test_small_interior_hole_is_a_saturated_star():
    valid = np.ones((200, 200), bool)
    valid[50:53, 50:53] = False
    holes = jwst.fill_saturated_holes(valid)
    assert holes[51, 51] and holes.sum() == 9


def test_large_gaps_and_edges_are_not_filled():
    valid = np.ones((200, 200), bool)
    valid[80:120, 80:120] = False  # big interior gap
    valid[:, :5] = False  # mosaic edge
    assert not jwst.fill_saturated_holes(valid).any()


# --- CLI -------------------------------------------------------------------


runner = CliRunner()
COORDS = "10 10"


@pytest.fixture
def stub_build(monkeypatch):
    seen = {}

    def install(n_channels=3):
        def fake(coord, **kwargs):
            seen.update(kwargs)
            rng = np.random.default_rng(1)
            names = ["F444W", "F200W", "F090W"][:n_channels]
            channels = [
                (rng.uniform(1, 2, (40, 60)).astype(np.float32), None, f) for f in names
            ]
            return channels, {"source": "MAST/JWST", "filters_rgb": names}

        monkeypatch.setattr(jwst, "build_channels", fake)
        return seen

    return install


def _sidecar(tmp_path):
    [path] = tmp_path.rglob("*.json")
    return json.loads(path.read_text())


def test_cli_color_render(tmp_path, stub_build):
    seen = stub_build()
    result = runner.invoke(cli.render_app, [COORDS, "--jwst", "--out", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert seen["max_side"] == cli.JWST_DEFAULT_PIXELS
    side = _sidecar(tmp_path)
    assert side["composite"] == "infrared"
    assert side["bands_rgb"] == ["F444W", "F200W", "F090W"]


def test_cli_single_filter_implies_jwst(tmp_path, stub_build):
    seen = stub_build(n_channels=1)
    result = runner.invoke(
        cli.render_app, [COORDS, "--jwst-filter", "F444W", "--out", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    assert seen["forced_filter"] == "F444W"
    assert _sidecar(tmp_path)["composite"] == "grayscale"


def test_cli_pixels_is_passed_through(tmp_path, stub_build):
    seen = stub_build()
    result = runner.invoke(
        cli.render_app, [COORDS, "--jwst", "--pixels", "4000", "--out", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    assert seen["max_side"] == 4000


@pytest.mark.parametrize("extra", [
    ["--mast"], ["--color"], ["--stats"], ["--invert"], ["--all-sky"],
    ["--hips", "CDS/P/2MASS/K"], ["--survey", "2MASS-K"],
])
def test_cli_rejects_flags_that_do_not_apply(extra, stub_build):
    stub_build()
    result = runner.invoke(cli.render_app, [COORDS, "--jwst", *extra])
    assert result.exit_code == 1
    assert "--jwst can't be combined" in result.output


def test_cli_reports_no_coverage(monkeypatch, tmp_path):
    def none_here(coord, **kwargs):
        raise jwst.MastError("no JWST imaging at this position.")

    monkeypatch.setattr(jwst, "build_channels", none_here)
    result = runner.invoke(cli.render_app, [COORDS, "--jwst", "--out", str(tmp_path)])
    assert result.exit_code == 1
    assert "no JWST imaging" in result.output
    assert not list(tmp_path.rglob("*.png"))
