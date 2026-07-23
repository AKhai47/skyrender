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
# known validation gap
# --------------------------------------------------------------------------

def test_stretch_is_not_validated_on_the_color_path(no_network, spy_color, tmp_path):
    """Documents a real inconsistency rather than asserting it is correct.

    --stretch / --interval are validated only after the mast and color branches
    have returned, so an invalid value passed alongside --color is not caught by
    the CLI. It reaches normalize() and raises there instead, which still fails
    the render but with a less friendly message and no exit-code guarantee.
    Recorded so that tightening it is a deliberate, visible change.
    """
    result = _run(["M51", "--color", "--stretch", "banana"], tmp_path)
    assert "--stretch must be one of" not in result.output
    assert spy_color["stretch"] == "banana"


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
