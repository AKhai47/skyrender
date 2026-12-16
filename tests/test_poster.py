"""Multiwavelength poster: source selection, layout, CLI wiring. No network."""

from __future__ import annotations

import io
import json

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from PIL import Image
from typer.testing import CliRunner

from skyrender import cli, poster
from skyrender.fetch import FetchError, ServiceError

COORD = SkyCoord(202.4696 * u.deg, 47.1953 * u.deg)
RADIO = poster.BANDS[-1]


def _science(shape=(64, 64)):
    return np.random.default_rng(1).normal(100, 10, shape)


@pytest.fixture
def surveys(monkeypatch):
    """Script what each HiPS id returns: an array, or an exception to raise."""
    answers = {}
    asked = []

    def fake(coord, hips_id, size, pixels, timeout=120.0):
        asked.append(hips_id)
        answer = answers.get(hips_id, _science((pixels, pixels)))
        if isinstance(answer, Exception):
            raise answer
        return answer, {}

    monkeypatch.setattr(poster.hips_mod, "fetch_hips", fake)
    return answers, asked


def test_bands_run_from_xray_to_radio():
    assert [b.name for b in poster.BANDS] == [
        "X-ray", "Ultraviolet", "Visible", "Near infrared", "Mid infrared", "Radio",
    ]


def test_first_source_with_data_wins(surveys):
    _answers, asked = surveys
    panel = poster.fetch_panel(COORD, RADIO, 8, 64)
    assert panel.source is RADIO.sources[0]
    assert asked == [RADIO.sources[0].hips_id]


@pytest.mark.parametrize("failure", [FetchError("no coverage"), ServiceError("timeout")])
def test_falls_back_to_the_next_source(surveys, failure):
    answers, _asked = surveys
    answers[RADIO.sources[0].hips_id] = failure
    panel = poster.fetch_panel(COORD, RADIO, 8, 64)
    assert panel.source is RADIO.sources[1]


def test_a_survey_that_misses_the_target_is_skipped(surveys):
    answers, _asked = surveys
    edge_only = np.full((64, 64), np.nan)
    edge_only[:8] = _science((8, 64))
    answers[RADIO.sources[0].hips_id] = edge_only
    assert poster.fetch_panel(COORD, RADIO, 8, 64).source is RADIO.sources[1]


def test_no_coverage_anywhere(surveys):
    answers, _asked = surveys
    for source in RADIO.sources:
        answers[source.hips_id] = FetchError("no coverage")
    panel = poster.fetch_panel(COORD, RADIO, 8, 64)
    assert panel.image is None and panel.problem == "No survey data here"


def test_an_outage_is_not_described_as_missing_data(surveys):
    answers, _asked = surveys
    for source in RADIO.sources:
        answers[source.hips_id] = FetchError("no coverage")
    answers[RADIO.sources[0].hips_id] = ServiceError("timeout")
    assert poster.fetch_panel(COORD, RADIO, 8, 64).problem == "Couldn't load, try again"


def test_colorize_runs_from_black_to_white():
    ramp = np.linspace(0, 1, 10000).reshape(100, 100)
    out = poster.colorize(ramp, (255, 120, 40))
    assert out.shape == (100, 100, 3) and out.dtype == np.uint8
    assert (out[0, 0] == 0).all()
    assert (out[-1, -1] >= 254).all()


def test_colorize_handles_uncovered_and_flat_pixels():
    data = _science()
    data[:10] = np.nan
    assert not poster.colorize(data, (10, 200, 10))[:10].any()
    mostly_flat = np.zeros((64, 64))
    mostly_flat[3, 3] = 5.0
    assert poster.colorize(mostly_flat, (10, 200, 10)).shape == (64, 64, 3)


def test_compose_lays_out_three_by_two_and_tolerates_a_missing_panel():
    image = np.full((200, 200, 3), 120, dtype=np.uint8)
    panels = [poster.Panel(b, image, b.sources[0]) for b in poster.BANDS[:5]]
    panels.append(poster.Panel(RADIO, None, None, "No survey data here"))
    sheet = Image.open(io.BytesIO(poster.compose(panels, "M51", "test", 200)))
    assert sheet.mode == "RGB"
    assert 600 < sheet.width < 700
    assert 400 < sheet.height < 600


# -- CLI ----------------------------------------------------------------------

@pytest.fixture
def resolved(monkeypatch):
    monkeypatch.setattr(cli, "resolve", lambda t: (COORD, "M51"))


def test_cli_writes_poster_and_sidecar(resolved, surveys, tmp_path):
    result = CliRunner().invoke(
        cli.poster_app, ["M51", "--pixels", "120", "--out", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    assert len(list(tmp_path.rglob("*.png"))) == 1
    meta = json.loads(next(tmp_path.rglob("*.json")).read_text(encoding="utf-8"))
    assert [p["band"] for p in meta["panels"]] == [b.name for b in poster.BANDS]


def test_cli_fails_cleanly_when_nothing_loads(resolved, surveys, tmp_path):
    answers, _asked = surveys
    for band in poster.BANDS:
        for source in band.sources:
            answers[source.hips_id] = ServiceError("down")
    result = CliRunner().invoke(cli.poster_app, ["M51", "--out", str(tmp_path)])
    assert result.exit_code == 1
    assert "no wavelength could be loaded" in result.output
    assert not list(tmp_path.rglob("*.png"))


def test_app_dispatches_the_poster_subcommand(monkeypatch):
    called = []
    monkeypatch.setattr(cli, "poster_app", lambda: called.append(list(cli.sys.argv)))
    monkeypatch.setattr(cli.sys, "argv", ["skyrender", "poster", "M51"])
    cli.app()
    assert called == [["skyrender", "M51"]]
