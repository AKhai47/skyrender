"""CLI argument parsing and error paths.

No network: ``resolve`` and ``fetch`` are stubbed. The grayscale path is run
end to end into a temp directory, and the JSON sidecar is read back to confirm
what the CLI actually passed downstream — the sidecar is the render's own
record of its parameters, so asserting on it tests parsing and provenance at
once.

Full end-to-end runs against live SkyView/MAST are deliberately out of scope
(see TESTING_SPEC.md); nothing here hits the wire.
"""

from __future__ import annotations

import json

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy import units as u
from typer.testing import CliRunner

from skyrender import cli
from skyrender.resolve import ResolutionError
from tests.conftest import synthetic_band, wcs_header

runner = CliRunner()


@pytest.fixture
def no_network(monkeypatch):
    """Stub out the two functions that would otherwise hit the network."""
    calls = {}

    def fake_resolve(target):
        calls["resolve"] = target
        return SkyCoord(202.4696 * u.deg, 47.1953 * u.deg), "NGC 5194"

    def fake_fetch(coord, survey, size, pixels, *a, **kw):
        calls["fetch"] = {
            "survey": survey, "size": size, "pixels": pixels,
            "ra": coord.ra.deg, "dec": coord.dec.deg,
        }
        return synthetic_band(shape=(32, 32), nan_border=False), wcs_header((32, 32))

    monkeypatch.setattr(cli, "resolve", fake_resolve)
    monkeypatch.setattr(cli.fetch_mod, "fetch", fake_fetch)
    return calls


def _sidecar(out_dir):
    """The single JSON sidecar written under a temp gallery root."""
    found = list(out_dir.rglob("*.json"))
    assert len(found) == 1, f"expected exactly one sidecar, got {found}"
    return json.loads(found[0].read_text(encoding="utf-8"))


def _run(args, out_dir):
    return runner.invoke(cli.render_app, [*args, "--out", str(out_dir)])


# --------------------------------------------------------------------------
# defaults
# --------------------------------------------------------------------------

def test_defaults_are_the_tuned_values(no_network, tmp_path):
    result = _run(["M51"], tmp_path)
    assert result.exit_code == 0, result.output
    meta = _sidecar(tmp_path)
    assert meta["stretch"] == cli.DEFAULT_STRETCH == "linear"
    assert meta["interval"] == cli.DEFAULT_INTERVAL == "percentile"
    assert meta["percentile"] == cli.DEFAULT_PERCENTILE == 99.0


def test_default_survey_and_geometry(no_network, tmp_path):
    _run(["M51"], tmp_path)
    assert no_network["fetch"] == {
        "survey": "DSS2 Red", "size": 30.0, "pixels": 1024,
        "ra": pytest.approx(202.4696), "dec": pytest.approx(47.1953),
    }


def test_a_render_writes_both_png_and_sidecar(no_network, tmp_path):
    _run(["M51"], tmp_path)
    assert len(list(tmp_path.rglob("*.png"))) == 1
    assert len(list(tmp_path.rglob("*.json"))) == 1


def test_target_is_passed_to_resolve(no_network, tmp_path):
    _run(["NGC 5194"], tmp_path)
    assert no_network["resolve"] == "NGC 5194"


# --------------------------------------------------------------------------
# individual flags
# --------------------------------------------------------------------------

@pytest.mark.parametrize("stretch", sorted(cli.VALID_STRETCHES))
def test_every_valid_stretch_is_accepted(no_network, tmp_path, stretch):
    result = _run(["M51", "--stretch", stretch], tmp_path)
    assert result.exit_code == 0, result.output
    assert _sidecar(tmp_path)["stretch"] == stretch


@pytest.mark.parametrize("interval", ["minmax", "zscale", "percentile"])
def test_every_valid_interval_is_accepted(no_network, tmp_path, interval):
    result = _run(["M51", "--interval", interval], tmp_path)
    assert result.exit_code == 0, result.output
    assert _sidecar(tmp_path)["interval"] == interval


def test_percentile_flag_is_recorded(no_network, tmp_path):
    _run(["M51", "--interval", "percentile", "--percentile", "99.5"], tmp_path)
    assert _sidecar(tmp_path)["percentile"] == 99.5


def test_manual_interval_records_bounds(no_network, tmp_path):
    _run(["M51", "--interval", "manual", "--vmin", "100", "--vmax", "5000"], tmp_path)
    meta = _sidecar(tmp_path)
    assert meta["interval"] == "manual"
    assert meta["vmin"] == 100.0 and meta["vmax"] == 5000.0


def test_bounds_are_not_recorded_for_non_manual_intervals(no_network, tmp_path):
    """vmin/vmax are meaningless unless the interval is manual; they must be null."""
    _run(["M51", "--interval", "minmax", "--vmin", "1", "--vmax", "2"], tmp_path)
    meta = _sidecar(tmp_path)
    assert meta["vmin"] is None and meta["vmax"] is None


def test_percentile_is_not_recorded_for_non_percentile_intervals(no_network, tmp_path):
    _run(["M51", "--interval", "minmax"], tmp_path)
    assert _sidecar(tmp_path)["percentile"] is None


def test_survey_size_and_pixels_reach_fetch(no_network, tmp_path):
    _run(["M51", "--survey", "SDSSr", "--size", "12.5", "--pixels", "256"], tmp_path)
    assert no_network["fetch"]["survey"] == "SDSSr"
    assert no_network["fetch"]["size"] == 12.5
    assert no_network["fetch"]["pixels"] == 256


def test_invert_is_recorded(no_network, tmp_path):
    _run(["M51", "--invert"], tmp_path)
    assert _sidecar(tmp_path)["inverted"] is True


def test_invert_defaults_off(no_network, tmp_path):
    _run(["M51"], tmp_path)
    assert _sidecar(tmp_path)["inverted"] is False


def test_out_directory_is_honoured(no_network, tmp_path):
    nested = tmp_path / "custom" / "place"
    _run(["M51"], nested)
    assert list(nested.rglob("*.png"))


def test_sidecar_records_resolved_identity(no_network, tmp_path):
    _run(["M51"], tmp_path)
    meta = _sidecar(tmp_path)
    assert meta["target_input"] == "M51"
    assert meta["resolved_name"] == "NGC 5194"
    assert meta["ra_deg"] == pytest.approx(202.4696)


# --------------------------------------------------------------------------
# early-exit flags
# --------------------------------------------------------------------------

def test_list_surveys_exits_cleanly_without_a_target(monkeypatch, tmp_path):
    called = []
    monkeypatch.setattr(cli.fetch_mod, "print_surveys", lambda: called.append(True))
    result = runner.invoke(cli.render_app, ["--list-surveys"])
    assert result.exit_code == 0
    assert called == [True]


def test_stats_prints_and_writes_nothing(no_network, tmp_path):
    result = _run(["M51", "--stats"], tmp_path)
    assert result.exit_code == 0
    assert not list(tmp_path.rglob("*.png"))
    assert not list(tmp_path.rglob("*.json"))


# --------------------------------------------------------------------------
# error paths
# --------------------------------------------------------------------------

def test_missing_target_is_a_clean_error():
    result = runner.invoke(cli.render_app, [])
    assert result.exit_code == 1
    assert "TARGET is required" in result.output


def test_unknown_stretch_is_a_clean_error(no_network, tmp_path):
    result = _run(["M51", "--stretch", "banana"], tmp_path)
    assert result.exit_code == 1
    assert "--stretch must be one of" in result.output
    assert not list(tmp_path.rglob("*.png"))


def test_unknown_interval_is_a_clean_error(no_network, tmp_path):
    result = _run(["M51", "--interval", "banana"], tmp_path)
    assert result.exit_code == 1
    assert "--interval must be one of" in result.output


@pytest.mark.parametrize("args", [
    ["--interval", "manual"],
    ["--interval", "manual", "--vmin", "10"],
    ["--interval", "manual", "--vmax", "10"],
])
def test_manual_interval_without_both_bounds_is_a_clean_error(no_network, tmp_path, args):
    result = _run(["M51", *args], tmp_path)
    assert result.exit_code == 1
    assert "requires both --vmin and --vmax" in result.output


def test_unknown_palette_is_a_clean_error(no_network, tmp_path):
    result = _run(["M51", "--palette", "banana"], tmp_path)
    assert result.exit_code == 1
    assert "--palette must be one of" in result.output


def test_unknown_composite_is_a_clean_error(no_network, tmp_path):
    result = _run(["M51", "--composite", "banana"], tmp_path)
    assert result.exit_code == 1
    assert "--composite must be one of" in result.output


def test_unknown_frame_is_a_clean_error(no_network, tmp_path):
    result = _run(["M51", "--frame", "banana"], tmp_path)
    assert result.exit_code == 1
    assert "--frame must be one of" in result.output


def test_unresolvable_target_is_a_clean_error(monkeypatch, tmp_path):
    def boom(target):
        raise ResolutionError("could not resolve 'Zorblax'")

    monkeypatch.setattr(cli, "resolve", boom)
    result = _run(["Zorblax"], tmp_path)
    assert result.exit_code == 1
    assert "could not resolve" in result.output
    assert not list(tmp_path.rglob("*.png"))


def test_fetch_failure_is_a_clean_error(no_network, monkeypatch, tmp_path):
    def boom(*a, **kw):
        raise cli.fetch_mod.FetchError("no coverage at this position")

    monkeypatch.setattr(cli.fetch_mod, "fetch", boom)
    result = _run(["M51"], tmp_path)
    assert result.exit_code == 1
    assert "no coverage" in result.output


def test_non_numeric_size_is_rejected_by_typer(tmp_path):
    result = _run(["M51", "--size", "big"], tmp_path)
    assert result.exit_code != 0


# --------------------------------------------------------------------------
# mode dispatch
# --------------------------------------------------------------------------

@pytest.fixture
def spy_color(monkeypatch):
    seen = {}
    monkeypatch.setattr(cli, "_render_color", lambda **kw: seen.update(kw))
    return seen


@pytest.fixture
def spy_mast(monkeypatch):
    seen = {}
    monkeypatch.setattr(cli, "_render_mast", lambda **kw: seen.update(kw))
    return seen


def test_color_flag_dispatches_to_the_color_path(no_network, spy_color, tmp_path):
    _run(["M51", "--color"], tmp_path)
    assert spy_color["palette"] == "natural"
    assert spy_color["composite"] == cli.DEFAULT_COMPOSITE


def test_bands_override_implies_color(no_network, spy_color, tmp_path):
    _run(["M51", "--bands", "2MASS-K,2MASS-H,2MASS-J"], tmp_path)
    assert spy_color["bands"] == "2MASS-K,2MASS-H,2MASS-J"


def test_non_default_palette_implies_color(no_network, spy_color, tmp_path):
    _run(["M51", "--palette", "infrared"], tmp_path)
    assert spy_color["palette"] == "infrared"


def test_composite_override_implies_color(no_network, spy_color, tmp_path):
    _run(["M51", "--composite", "manual"], tmp_path)
    assert spy_color["composite"] == "manual"


def test_mast_flag_dispatches_to_the_mast_path(no_network, spy_mast, tmp_path):
    _run(["M51", "--mast"], tmp_path)
    assert spy_mast["frame"] == cli.DEFAULT_FRAME == "detector"
    assert spy_mast["mast_filter"] is None


def test_mast_filter_implies_mast(no_network, spy_mast, tmp_path):
    _run(["M51", "--mast-filter", "F814W"], tmp_path)
    assert spy_mast["mast_filter"] == "F814W"


def test_mast_instrument_implies_mast(no_network, spy_mast, tmp_path):
    _run(["M51", "--mast-instrument", "ACS"], tmp_path)
    assert spy_mast["mast_instrument"] == "ACS"


def test_frame_sky_reaches_the_mast_path(no_network, spy_mast, tmp_path):
    _run(["M51", "--mast", "--frame", "sky"], tmp_path)
    assert spy_mast["frame"] == "sky"


def test_mast_takes_precedence_over_color(no_network, spy_mast, spy_color, tmp_path):
    """--mast is checked first; the color path must not also run."""
    _run(["M51", "--mast", "--color"], tmp_path)
    assert spy_mast, "mast path did not run"
    assert not spy_color, "color path ran as well as mast"


# --------------------------------------------------------------------------
# options in color and mast modes
# --------------------------------------------------------------------------

@pytest.mark.parametrize("mode", ["--color", "--mast"])
@pytest.mark.parametrize("flag", ["--stretch", "--interval"])
def test_stretch_and_interval_are_validated_in_every_mode(
    no_network, spy_color, spy_mast, tmp_path, mode, flag
):
    result = _run(["M51", mode, flag, "banana"], tmp_path)
    assert result.exit_code == 1
    assert f"{flag} must be one of" in result.output
    assert not spy_color and not spy_mast


@pytest.mark.parametrize("flag", ["--stats", "--invert"])
def test_unsupported_mast_options_are_rejected(no_network, spy_mast, tmp_path, flag):
    result = _run(["M51", "--mast", flag], tmp_path)
    assert result.exit_code == 1
    assert "aren't supported with --mast" in result.output
    assert not spy_mast


@pytest.fixture
def color_bands(no_network, monkeypatch):
    def fake_fetch_multi(coord, surveys, *a, **kw):
        return [
            (synthetic_band(shape=(32, 32), nan_border=False), wcs_header((32, 32)))
            for _ in surveys
        ]

    monkeypatch.setattr(cli.fetch_mod, "fetch_multi", fake_fetch_multi)


def test_color_stats_prints_each_band_and_writes_nothing(color_bands, tmp_path):
    result = _run(["M51", "--color", "--stats"], tmp_path)
    assert result.exit_code == 0, result.output
    for label in ("R: SDSSi", "G: SDSSr", "B: SDSSg"):
        assert label in result.output
    assert not list(tmp_path.rglob("*.png"))


def test_color_invert_inverts_the_image(color_bands, tmp_path):
    from PIL import Image

    assert _run(["M51", "--color"], tmp_path / "plain").exit_code == 0
    assert _run(["M51", "--color", "--invert"], tmp_path / "inv").exit_code == 0
    plain = np.asarray(Image.open(next((tmp_path / "plain").rglob("*.png"))))
    inverted = np.asarray(Image.open(next((tmp_path / "inv").rglob("*.png"))))
    np.testing.assert_array_equal(inverted, 255 - plain)
    assert _sidecar(tmp_path / "inv")["inverted"] is True


def test_color_manual_interval_passes_bounds_through(color_bands, tmp_path):
    result = _run(
        ["M51", "--composite", "manual", "--interval", "manual",
         "--vmin", "100", "--vmax", "5000"],
        tmp_path,
    )
    assert result.exit_code == 0, result.output
    params = _sidecar(tmp_path)["composite_params"]
    assert params["vmin"] == 100.0 and params["vmax"] == 5000.0


def test_color_manual_interval_needs_the_manual_composite(color_bands, tmp_path):
    result = _run(
        ["M51", "--color", "--interval", "manual", "--vmin", "1", "--vmax", "2"],
        tmp_path,
    )
    assert result.exit_code == 1
    assert "only works with --composite manual" in result.output


# --------------------------------------------------------------------------
# subcommands exist and parse
# --------------------------------------------------------------------------

def test_sweep_requires_a_target():
    result = runner.invoke(cli.sweep_app, [])
    assert result.exit_code != 0


def test_sweep_help_lists_the_grid():
    result = runner.invoke(cli.sweep_app, ["--help"])
    assert result.exit_code == 0


def test_random_app_help_is_available():
    result = runner.invoke(cli.random_app, ["--help"])
    assert result.exit_code == 0


def test_messier_catalog_is_complete():
    assert len(cli.MESSIER) == 110
    assert cli.MESSIER[0] == "M1" and cli.MESSIER[-1] == "M110"


# --------------------------------------------------------------------------
# grid overrides: --projection / --coordinates / --all-sky
# --------------------------------------------------------------------------

def test_grid_defaults_to_skyviews_own(no_network, tmp_path):
    """No override means None, recorded as None — not silently filled in."""
    _run(["M51"], tmp_path)
    meta = _sidecar(tmp_path)
    assert meta["projection"] is None
    assert meta["coordinates"] is None
    assert meta["field_arcmin"] is None
    assert meta["all_sky"] is False


def test_projection_and_coordinates_reach_the_sidecar(no_network, tmp_path):
    _run(["M51", "--projection", "Car", "--coordinates", "Galactic"], tmp_path)
    meta = _sidecar(tmp_path)
    assert meta["projection"] == "Car"
    assert meta["coordinates"] == "Galactic"


def test_unknown_projection_is_rejected(no_network, tmp_path):
    result = _run(["M51", "--projection", "Banana"], tmp_path)
    assert result.exit_code == 1
    assert "--projection must be one of" in result.output


def test_unknown_coordinate_frame_is_rejected(no_network, tmp_path):
    result = _run(["M51", "--coordinates", "Eucalyptus"], tmp_path)
    assert result.exit_code == 1
    assert "--coordinates must be one of" in result.output


def test_all_sky_sets_the_whole_sphere_geometry(no_network, spy_color, tmp_path):
    _run(["--all-sky", "--bands", "a,b,c"], tmp_path)
    assert spy_color["field_arcmin"] == cli.ALL_SKY_FIELD_ARCMIN
    assert spy_color["projection"] == cli.ALL_SKY_PROJECTION
    assert spy_color["coordinates"] == cli.ALL_SKY_COORDINATES
    assert spy_color["all_sky"] is True


def test_all_sky_defaults_to_the_shared_composite(no_network, spy_color, tmp_path):
    """Lupton is wrong for a finished all-sky mosaic — see TUNING_NOTES."""
    _run(["--all-sky", "--bands", "a,b,c"], tmp_path)
    assert spy_color["composite"] == cli.ALL_SKY_COMPOSITE == "shared"


def test_all_sky_still_honours_an_explicit_composite(no_network, spy_color, tmp_path):
    _run(["--all-sky", "--bands", "a,b,c", "--composite", "lupton"], tmp_path)
    assert spy_color["composite"] == "lupton"


def test_all_sky_still_honours_an_explicit_projection(no_network, spy_color, tmp_path):
    _run(["--all-sky", "--bands", "a,b,c", "--projection", "Car"], tmp_path)
    assert spy_color["projection"] == "Car"


def test_all_sky_makes_target_optional(no_network, spy_color, tmp_path):
    result = _run(["--all-sky", "--bands", "a,b,c"], tmp_path)
    assert result.exit_code == 0, result.output
    assert spy_color["target"] == cli.ALL_SKY_TARGET_LABEL


def test_target_is_still_required_without_all_sky(tmp_path):
    result = _run([], tmp_path)
    assert result.exit_code == 1
    assert "TARGET is required" in result.output


def test_all_sky_and_mast_cannot_combine(tmp_path):
    result = _run(["--all-sky", "--mast"], tmp_path)
    assert result.exit_code == 1
    assert "can't combine" in result.output


def test_all_sky_without_target_centres_on_the_galactic_centre(
    no_network, spy_color, tmp_path
):
    _run(["--all-sky", "--bands", "a,b,c"], tmp_path)
    coord = spy_color["coord"]
    assert coord.galactic.l.deg == pytest.approx(0.0, abs=1e-6) or \
        coord.galactic.l.deg == pytest.approx(360.0, abs=1e-6)
    assert coord.galactic.b.deg == pytest.approx(0.0, abs=1e-6)


# --------------------------------------------------------------------------
# the galactic position placeholder
# --------------------------------------------------------------------------

def test_galactic_fetch_coord_carries_l_and_b_as_ra_and_dec():
    """astroquery stringifies any position as FK5 while SkyView reads it in the
    frame named by `coordinates`, so galactic requests must send l/b in the
    RA/Dec slots. Pins that deliberate mismatch."""
    target = SkyCoord(202.4696 * u.deg, 47.1953 * u.deg)
    placeholder = cli._galactic_position(target)
    assert placeholder.ra.deg == pytest.approx(target.galactic.l.deg)
    assert placeholder.dec.deg == pytest.approx(target.galactic.b.deg)


def test_galactic_placeholder_is_only_used_for_galactic_grids(no_network):
    coord, fetch_coord, _ = cli._resolve_for_grid(
        "M51", all_sky=False, coordinates=None
    )
    assert fetch_coord is coord, "an equatorial grid must send the real position"

    coord, fetch_coord, _ = cli._resolve_for_grid(
        "M51", all_sky=True, coordinates="Galactic"
    )
    assert fetch_coord is not coord
    assert fetch_coord.ra.deg == pytest.approx(coord.galactic.l.deg)


def test_galactic_grid_sends_the_placeholder_to_fetch(no_network, tmp_path):
    """End to end: the wire position for a galactic grid is l/b, but the
    sidecar still records the true RA/Dec."""
    _run(["M51", "--coordinates", "Galactic"], tmp_path)
    meta = _sidecar(tmp_path)
    sent = no_network["fetch"]

    assert sent["ra"] == pytest.approx(meta["galactic_l_deg"])
    assert sent["dec"] == pytest.approx(meta["galactic_b_deg"])
    assert meta["ra_deg"] == pytest.approx(202.4696)
    assert meta["dec_deg"] == pytest.approx(47.1953)
