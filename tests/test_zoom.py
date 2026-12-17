"""`skyrender zoom`: alignment, framing, camera, encoding, CLI. No network."""

from __future__ import annotations

import json
import math

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.fits import Header
from astropy.wcs import WCS
from scipy import ndimage
from typer.testing import CliRunner

from skyrender import cli, mast, zoom
from skyrender.fetch import FetchError, ServiceError


CENTER = SkyCoord(150 * u.deg, 2 * u.deg)


# --- the Hubble filter that was missing ------------------------------------


def test_f657n_counts_as_h_alpha():
    filters, _false, mapping = mast._pick_rgb(
        {"F502N": 16000.0, "F657N": 9600.0, "F673N": 14400.0}
    )
    assert filters == ["F673N", "F657N", "F502N"]
    assert mapping == "narrowband-SHO"


def test_cropped_header_keeps_pixels_on_the_same_sky():
    header = zoom.tan_header(CENTER, 400, 1e-4)
    cropped = mast._cropped_header(header, slice(30, 300), slice(55, 350))
    a = WCS(header).pixel_to_world(55 + 12, 30 + 7)
    b = WCS(cropped).pixel_to_world(12, 7)
    assert a.separation(b).arcsec < 1e-6


# --- layers ----------------------------------------------------------------


def test_feathered_is_zero_outside_and_one_deep_inside():
    valid = np.zeros((100, 100), bool)
    valid[20:80, 20:80] = True
    alpha = zoom.feathered(valid, 10)
    assert alpha[5, 5] == 0
    assert alpha[50, 50] == pytest.approx(1)
    assert 0 < alpha[50, 24] < 1


def test_tan_header_is_centred():
    header = zoom.tan_header(CENTER, 101, 1e-3)
    assert WCS(header).pixel_to_world(50, 50).separation(CENTER).arcsec < 1e-6


def test_survey_extents_halve_and_reach_the_end_framing():
    extents = zoom.survey_extents(0.04)
    assert extents[0] > zoom.START_WIDTH_DEG * zoom.DIAGONAL
    assert all(b == pytest.approx(a / 2) for a, b in zip(extents, extents[1:]))
    assert extents[-1] < 0.04 * 2


def test_one_failed_survey_layer_is_skipped(monkeypatch):
    def fake(coord, hips_id, radius_arcmin, pixels):
        extent = radius_arcmin / 30
        if 5 < extent < 10:
            raise ServiceError("timed out")
        header = zoom.tan_header(coord, 64, extent / 64)
        return np.full((64, 64, 3), 80, np.uint8), header

    monkeypatch.setattr(zoom.hips_mod, "fetch_hips", fake)
    layers = zoom.fetch_survey_layers(CENTER, 1.0)
    assert len(layers) == len(zoom.survey_extents(1.0)) - 1
    assert layers[0].label == "The Milky Way"
    assert layers[-1].label == "Digitized Sky Survey"


def test_no_opening_image_is_an_error(monkeypatch):
    def down(*a):
        raise ServiceError("down")

    monkeypatch.setattr(zoom.hips_mod, "fetch_hips", down)
    with pytest.raises(FetchError, match="opening"):
        zoom.fetch_survey_layers(CENTER, 1.0)


# --- putting telescope images on the shared grid ---------------------------


def test_project_puts_a_star_where_the_wcs_says():
    header = zoom.tan_header(CENTER, 300, 1e-4)
    rgb = np.zeros((300, 300, 3), np.uint8)
    rgb[200:210, 90:100] = 255
    scope = zoom.Telescope(rgb, np.ones((300, 300), bool), header, "test")
    out, valid = zoom.project(scope, CENTER, 300 * 1e-4, 300)
    y, x = ndimage.center_of_mass(out[..., 0])
    assert (y, x) == pytest.approx((204.5, 94.5), abs=0.6)
    assert valid[150, 150]


def _starfield(shift=(0, 0)):
    rng = np.random.default_rng(3)
    image = np.zeros((400, 400), np.float32)
    ys, xs = rng.integers(60, 340, size=(2, 250))
    image[ys + shift[0], xs + shift[1]] = 4000
    image = np.clip(ndimage.gaussian_filter(image, 1.5), 0, 255)
    return np.dstack([image.astype(np.uint8)] * 3)


def test_measure_shift_finds_a_pointing_error():
    everywhere = np.ones((400, 400), bool)
    moving = _starfield(shift=(-9, 14))
    dy, dx = zoom.measure_shift(_starfield(), everywhere, moving, everywhere, 30)
    assert (dy, dx) == (9, -14)


def test_measure_shift_declines_without_stars():
    everywhere = np.ones((400, 400), bool)
    blank = np.zeros((400, 400, 3), np.uint8)
    assert zoom.measure_shift(blank, everywhere, blank, everywhere, 30) == (0, 0)


# --- choosing the closing shot ---------------------------------------------


def test_framing_of_an_upright_rectangle():
    mask = np.zeros((300, 300), bool)
    mask[100:190, 70:230] = True  # 160 x 90: exactly 16:9
    row, col, width, roll = zoom.best_framing(mask)
    assert (row, col) == pytest.approx((145, 150), abs=8)
    assert width == pytest.approx(160, rel=0.08)
    assert abs(roll) < math.radians(6)


@pytest.mark.parametrize("tilt", [-40, 30])
def test_framing_follows_a_tilted_rectangle(tilt):
    yy, xx = np.mgrid[0:300, 0:300] - 150.0
    t = math.radians(tilt)
    along = xx * math.cos(t) + yy * math.sin(t)
    across = -xx * math.sin(t) + yy * math.cos(t)
    mask = (np.abs(along) < 112) & (np.abs(across) < 63)
    row, col, width, roll = zoom.best_framing(mask)
    assert math.degrees(roll) == pytest.approx(tilt, abs=6)
    assert (row, col) == pytest.approx((150, 150), abs=12)
    assert width == pytest.approx(224, rel=0.12)


def test_framing_needs_something_to_frame():
    with pytest.raises(ValueError):
        zoom.best_framing(np.zeros((50, 50), bool))


# --- camera ----------------------------------------------------------------


def test_camera_starts_wide_and_upright():
    shot = zoom.shot_at(0.0, 0.04, 0.6)
    assert shot.width == pytest.approx(zoom.START_WIDTH_DEG)
    assert shot.roll == 0 and shot.crossfade == 0


def test_camera_arrives_on_the_closing_shot():
    shot = zoom.shot_at(zoom.T_ZOOM, 0.04, 0.6)
    assert shot.width == pytest.approx(0.04)
    assert shot.roll == pytest.approx(0.6)


def test_crossfade_is_finished_before_the_end():
    assert zoom.shot_at(zoom.T_FIRST, 0.04, 0).crossfade == 0
    assert zoom.shot_at(zoom.T_FADE, 0.04, 0).crossfade == 1


def test_camera_only_ever_moves_in_and_never_jumps():
    widths = [zoom.shot_at(t, 0.04, 0.6).width for t in np.linspace(0, 1, 800)]
    ratios = np.array(widths[1:]) / np.array(widths[:-1])
    assert (ratios <= 1 + 1e-12).all()
    assert ratios.min() > 0.95


def _dot_layer():
    rgb = np.zeros((400, 400, 3), np.uint8)
    rgb[195:206, 295:306] = 255  # 100 px along +x from the centre
    return zoom.make_layer(rgb, np.ones((400, 400), np.float32), 1e-3, "dot")


@pytest.mark.parametrize("roll_deg, expected", [
    (0, (100, 200)),   # (row, col) of the dot in the frame
    (90, (0, 100)),
])
def test_draw_layer_scale_and_roll(roll_deg, expected):
    from PIL import Image

    canvas = Image.new("RGB", (300, 200))
    shot = zoom.Shot(width=0.3, roll=math.radians(roll_deg), crossfade=0)
    zoom.draw_layer(canvas, _dot_layer(), shot, 1.0)
    lit = np.asarray(canvas)[..., 0] > 100
    if roll_deg == 0:
        row, col = ndimage.center_of_mass(lit)
        assert (row, col) == pytest.approx((100, 250), abs=2)
    else:
        # Turned a quarter, the dot moves off the horizontal axis to the edge.
        assert not lit[95:105, 240:260].any()
        assert lit[:12, 140:160].any()


def test_zero_opacity_draws_nothing():
    from PIL import Image

    canvas = Image.new("RGB", (300, 200))
    zoom.draw_layer(canvas, _dot_layer(), zoom.Shot(0.3, 0, 0), 0.0)
    assert not np.asarray(canvas).any()


@pytest.mark.parametrize("width, text", [
    (40, "40 degrees across"), (0.5, "30 arcminutes across"), (0.04, "2.4 arcminutes across"),
])
def test_width_caption(width, text):
    assert zoom.describe_width(width) == text


# --- encoding --------------------------------------------------------------


def _flat_layer(value, label):
    rgb = np.full((256, 256, 3), value, np.uint8)
    return zoom.make_layer(rgb, np.ones((256, 256), np.float32), 100 / 256, label)


def test_writes_a_playable_mp4(tmp_path):
    import imageio_ffmpeg

    path = tmp_path / "out.mp4"
    frames = zoom.write_video(path, 1.0, 10, (320, 180), [_flat_layer(90, "sky")], [], 0.3, 0.0)
    assert frames == 10
    reader = imageio_ffmpeg.read_frames(str(path))
    info = next(reader)
    assert tuple(info["size"]) == (320, 180)
    assert sum(1 for _ in reader) == 10


def test_a_failed_render_does_not_leave_half_a_video(tmp_path, monkeypatch):
    def boom(*args):
        raise RuntimeError("boom")

    monkeypatch.setattr(zoom, "render_frame", boom)
    path = tmp_path / "out.mp4"
    with pytest.raises(RuntimeError):
        zoom.write_video(path, 1.0, 10, (320, 180), [_flat_layer(90, "sky")], [], 0.3, 0.0)
    assert not path.exists()


# --- CLI -------------------------------------------------------------------


runner = CliRunner()


@pytest.fixture
def offline_cli(monkeypatch):
    seen = {}

    def no_hubble(coord, **kwargs):
        seen["hubble"] = kwargs
        raise mast.MastError("no HST imaging at this position.")

    from skyrender import jwst

    def no_jwst(coord, **kwargs):
        seen["jwst"] = kwargs
        raise jwst.MastError("no JWST imaging at this position.")

    def surveys(center, end_width, log):
        seen["end_width"] = end_width
        return [_flat_layer(90, "sky")]

    monkeypatch.setattr(mast, "build_channels", no_hubble)
    monkeypatch.setattr(jwst, "build_channels", no_jwst)
    monkeypatch.setattr(zoom, "fetch_survey_layers", surveys)
    return seen


def test_cli_falls_back_to_surveys_only(tmp_path, offline_cli):
    result = runner.invoke(cli.zoom_app, [
        "150 2", "--seconds", "4", "--fps", "10", "--height", "240", "--out", str(tmp_path),
    ])
    assert result.exit_code == 0, result.output
    assert "No Hubble for this one" in result.output
    assert "No James Webb for this one" in result.output
    assert offline_cli["end_width"] == zoom.SURVEY_ONLY_END_DEG
    assert offline_cli["hubble"]["frame"] == offline_cli["jwst"]["frame"] == "sky"
    assert len(list(tmp_path.rglob("*.mp4"))) == 1
    [sidecar] = tmp_path.rglob("*.json")
    assert json.loads(sidecar.read_text())["telescopes"] == []


def test_cli_telescopes_can_be_turned_off(tmp_path, offline_cli):
    result = runner.invoke(cli.zoom_app, [
        "150 2", "--no-hubble", "--no-jwst", "--seconds", "4", "--fps", "10",
        "--height", "240", "--out", str(tmp_path),
    ])
    assert result.exit_code == 0, result.output
    assert "hubble" not in offline_cli and "jwst" not in offline_cli


def test_nickname_resolves_without_a_name_service(tmp_path, offline_cli):
    result = runner.invoke(cli.zoom_app, [
        "Pillars of Creation", "--no-hubble", "--no-jwst", "--seconds", "4", "--fps", "10",
        "--height", "240", "--out", str(tmp_path),
    ])
    assert result.exit_code == 0, result.output
    assert "RA=274.71" in result.output


# --- picking the Hubble visit that contains the target -----------------------


def _square(ra, dec, half):
    pts = [(ra - half, dec - half), (ra + half, dec - half),
           (ra + half, dec + half), (ra - half, dec + half)]
    return "POLYGON ICRS " + " ".join(f"{a} {b}" for a, b in pts)


def test_target_margin_inside_outside_and_unreadable():
    from skyrender.mast import _target_margin

    target = SkyCoord(10 * u.deg, 0 * u.deg)
    assert _target_margin(_square(10, 0, 0.05), target) == pytest.approx(3.0, abs=0.01)
    assert _target_margin(_square(10.1, 0, 0.05), target) == pytest.approx(-3.0, abs=0.01)
    assert _target_margin("--", target) is None


def test_target_margin_across_ra_zero():
    from skyrender.mast import _target_margin

    target = SkyCoord(0.01 * u.deg, 0 * u.deg)
    region = "POLYGON 359.95 -0.05 0.05 -0.05 0.05 0.05 359.95 0.05"
    assert _target_margin(region, target) == pytest.approx(2.4, abs=0.01)


def test_download_prefers_the_visit_containing_the_target(monkeypatch, tmp_path):
    from astropy.table import Table
    from astroquery.mast import Observations

    from skyrender import mast

    obs = Table({
        "obs_id": ["offset", "centred"],
        "filters": ["F657N", "F657N"],
        "t_exptime": [3000.0, 1200.0],
        "calib_level": [3, 3],
        "s_region": [_square(10.1, 0, 0.05), _square(10, 0, 0.05)],
    })
    products = Table({
        "obs_id": ["offset", "centred"],
        "productFilename": ["a_f657n_drc.fits", "b_f657n_drc.fits"],
        "size": [500_000_000, 300_000_000],
    })
    chosen = []

    def download(row, **_kw):
        chosen.append(str(row["obs_id"]))
        path = tmp_path / str(row["productFilename"])
        path.write_bytes(b"x")
        return Table({"Status": ["COMPLETE"], "Local Path": [str(path)]})

    monkeypatch.setattr(Observations, "get_product_list", lambda rows: products)
    monkeypatch.setattr(Observations, "filter_products", lambda p, **_kw: p)
    monkeypatch.setattr(Observations, "download_products", download)

    target = SkyCoord(10 * u.deg, 0 * u.deg)
    mast._download_products(obs, ["F657N"], tmp_path, 1, target=target)
    mast._download_products(obs, ["F657N"], tmp_path, 1)
    assert chosen == ["centred", "offset"]


# --- auto exposure -----------------------------------------------------------


def test_expose_leaves_a_dark_frame_alone():
    from PIL import Image

    from skyrender import zoom

    frame = Image.new("RGB", (240, 135), (40, 40, 40))
    assert zoom.expose(frame).getpixel((5, 5)) == (40, 40, 40)


def test_expose_pulls_a_burned_out_frame_down():
    from PIL import Image

    from skyrender import zoom

    frame = Image.new("RGB", (240, 135), (170, 170, 170))
    out = zoom.expose(frame).getpixel((5, 5))[0]
    assert out == pytest.approx(255 * zoom.EXPOSURE_TARGET, abs=6)


def test_expose_dims():
    from PIL import Image

    from skyrender import zoom

    frame = Image.new("RGB", (240, 135), (80, 80, 80))
    assert zoom.expose(frame, dim=0.5).getpixel((5, 5)) == (40, 40, 40)


def test_expose_survives_a_pure_white_frame():
    from PIL import Image

    from skyrender import zoom

    frame = Image.new("RGB", (240, 135), (255, 255, 255))
    assert zoom.expose(frame).size == (240, 135)


def test_hand_picked_framing_overrides_the_automatic_one():
    from skyrender import zoom

    size = 400
    header = zoom.tan_header(SkyCoord(10 * u.deg, 5 * u.deg), size, 0.1 / size)
    scope = zoom.Telescope(
        np.full((size, size, 3), 90, np.uint8), np.ones((size, size), bool),
        header, "James Webb, infrared",
    )
    center, end_width, roll, layers = zoom.build_telescope_layers(
        [scope], framing=(10.01, 5.0, 3.0, -45.0)
    )
    assert center.ra.deg == pytest.approx(10.01)
    assert end_width == pytest.approx(0.05)
    assert roll == pytest.approx(-math.pi / 4)
    assert len(layers) == 1
