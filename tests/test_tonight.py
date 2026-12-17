"""`skyrender tonight`: place lookup, night planning, output, CLI. No network."""

from __future__ import annotations

from datetime import date, datetime
from zoneinfo import ZoneInfo

import numpy as np
import pytest
import requests
from typer.testing import CliRunner

from skyrender import cli, tonight


DENVER = tonight.Place("Denver, Colorado", 39.739, -104.985, "America/Denver")
DEC_16 = date(2026, 12, 16)


class _Response:
    def __init__(self, payload):
        self._payload = payload

    def raise_for_status(self):
        pass

    def json(self):
        return self._payload


def _answer(monkeypatch, payload):
    monkeypatch.setattr(tonight.requests, "get", lambda *a, **k: _Response(payload))


def _city(name, admin1, country, code, lat=1.0, lon=2.0):
    return {"name": name, "admin1": admin1, "country": country, "country_code": code,
            "latitude": lat, "longitude": lon, "timezone": "UTC"}


PORTLANDS = {"results": [
    _city("Portland", "Oregon", "United States", "US", 45.5, -122.7),
    _city("Portland", "Maine", "United States", "US", 43.7, -70.3),
    _city("Portland", "Victoria", "Australia", "AU", -38.3, 141.6),
]}


# --- finding the place -----------------------------------------------------


def test_bare_city_takes_the_first_match(monkeypatch):
    _answer(monkeypatch, PORTLANDS)
    assert tonight.find_place("Portland").lat == 45.5


@pytest.mark.parametrize("query, lat", [
    ("Portland, ME", 43.7), ("Portland, Maine", 43.7), ("Portland, Australia", -38.3),
])
def test_qualifier_picks_the_right_city(monkeypatch, query, lat):
    _answer(monkeypatch, PORTLANDS)
    assert tonight.find_place(query).lat == lat


def test_unknown_city(monkeypatch):
    _answer(monkeypatch, {})
    with pytest.raises(tonight.TonightError, match="couldn't find"):
        tonight.find_place("Xyzzyville")


def test_coordinates_work_offline(monkeypatch):
    def down(*a, **k):
        raise requests.ConnectionError()

    monkeypatch.setattr(tonight.requests, "get", down)
    place = tonight.find_place("39.7,-105.0")
    assert (place.lat, place.lon) == (39.7, -105.0)
    assert ZoneInfo(place.tz).utcoffset(datetime(2026, 12, 16)).total_seconds() == -7 * 3600


def test_impossible_coordinates():
    with pytest.raises(tonight.TonightError):
        tonight.find_place("120,40")


def test_a_dropped_connection_is_retried(monkeypatch):
    calls = []

    def flaky(*a, **k):
        calls.append(1)
        if len(calls) == 1:
            raise requests.ConnectTimeout()
        return _Response(PORTLANDS)

    monkeypatch.setattr(tonight.requests, "get", flaky)
    assert tonight.find_place("Portland").lat == 45.5
    assert len(calls) == 2


def test_service_down_suggests_coordinates(monkeypatch):
    def down(*a, **k):
        raise requests.ConnectionError()

    monkeypatch.setattr(tonight.requests, "get", down)
    with pytest.raises(tonight.TonightError, match="pass coordinates"):
        tonight.find_place("Denver")


# --- clouds ----------------------------------------------------------------


def test_cloud_cover_averages_only_the_dark_hours(monkeypatch):
    _answer(monkeypatch, {"hourly": {
        "time": ["2026-12-16T20:00", "2026-12-17T02:00", "2026-12-17T03:00", "2026-12-17T20:00"],
        "cloud_cover": [100, 10, 30, 100],
    }})
    tz = ZoneInfo(DENVER.tz)
    got = tonight.cloud_cover(
        DENVER, datetime(2026, 12, 16, 19, tzinfo=tz), datetime(2026, 12, 16, 20, tzinfo=tz)
    )
    assert got == 20


def test_cloud_cover_is_optional(monkeypatch):
    def down(*a, **k):
        raise requests.ConnectionError()

    monkeypatch.setattr(tonight.requests, "get", down)
    tz = ZoneInfo(DENVER.tz)
    assert tonight.cloud_cover(
        DENVER, datetime(2026, 12, 16, 19, tzinfo=tz), datetime(2026, 12, 17, 5, tzinfo=tz)
    ) is None


# --- planning the night ----------------------------------------------------


@pytest.fixture(scope="module")
def december():
    return tonight.plan_night(DENVER, DEC_16)


def test_dark_window_is_plausible(december):
    assert december.full_dark
    assert 17 <= december.start.hour <= 18
    assert 5 <= december.end.hour <= 6


def test_moon_is_about_first_quarter(december):
    assert 35 <= december.moon_percent <= 65


def test_winter_objects_are_up(december):
    names = {s.name for s in december.objects}
    assert {"Pleiades", "Orion Nebula"} <= names


def test_far_southern_objects_are_not_offered_in_denver(december):
    names = {s.name for s in december.objects}
    assert not names & {"Carina Nebula", "Large Magellanic Cloud", "47 Tucanae"}


def test_everything_offered_gets_reasonably_high(december):
    assert all(s.altitude >= 20 for s in december.objects)


def test_best_first(december):
    scores = [s.score for s in december.objects]
    assert scores == sorted(scores, reverse=True)


def test_southern_hemisphere_gets_southern_objects():
    sydney = tonight.Place("Sydney", -33.87, 151.21, "Australia/Sydney")
    names = {s.name for s in tonight.plan_night(sydney, DEC_16).objects}
    assert "Large Magellanic Cloud" in names


def test_midnight_sun():
    tromso = tonight.Place("Tromso", 69.65, 18.96, "Europe/Oslo")
    night = tonight.plan_night(tromso, date(2026, 6, 21))
    assert night.start is None
    assert "doesn't get dark" in tonight.describe(tromso, date(2026, 6, 21), night, None, 5)


def test_already_over():
    late = datetime(2026, 12, 17, 11, 0, tzinfo=ZoneInfo(DENVER.tz))
    night = tonight.plan_night(DENVER, DEC_16, not_before=late)
    assert night.objects == [] and night.planets == []


def test_not_before_drops_times_already_past():
    two_am = datetime(2026, 12, 17, 2, 0, tzinfo=ZoneInfo(DENVER.tz))
    night = tonight.plan_night(DENVER, DEC_16, not_before=two_am)
    assert night.objects
    assert all(s.best >= two_am for s in night.objects + night.planets)


@pytest.mark.parametrize("hour, expected", [(2, 15), (5, 15), (7, 16), (22, 16)])
def test_after_midnight_is_still_tonight(hour, expected):
    assert tonight.which_day(datetime(2026, 12, 16, hour)) == date(2026, 12, expected)


@pytest.mark.parametrize("azimuth, name", [
    (0, "north"), (359, "north"), (90, "east"), (180, "south"), (225, "southwest"),
])
def test_compass(azimuth, name):
    assert tonight.compass(azimuth) == name


def test_moon_text():
    times = [datetime(2026, 12, 16, h) for h in (20, 21, 22, 23)]
    assert tonight._moon_text(np.array([5, 4, -1, -5]), times) == "sets around 10:00 PM"
    assert tonight._moon_text(np.array([-5, 4, 9, 15]), times) == "rises around 9:00 PM"
    assert tonight._moon_text(np.array([5, 4, 3, 2]), times) == "up all night"


# --- CLI -------------------------------------------------------------------


runner = CliRunner()


@pytest.fixture
def offline_cli(monkeypatch):
    fetched = []
    monkeypatch.setattr(tonight, "find_place", lambda q: DENVER)
    monkeypatch.setattr(tonight, "cloud_cover", lambda *a: 12)

    def fake_fetch(coord, hips_id, radius, pixels):
        fetched.append((hips_id, radius, pixels))
        from astropy.io.fits import Header
        return np.full((20, 20, 3), 90, np.uint8), Header()

    monkeypatch.setattr(cli.hips_mod, "fetch_hips", fake_fetch)
    return fetched


def test_cli_lists_and_renders(tmp_path, offline_cli):
    result = runner.invoke(cli.tonight_app, [
        "Denver", "--date", "2026-12-16", "--pictures", "2", "--out", str(tmp_path),
    ])
    assert result.exit_code == 0, result.output
    assert "Tonight in Denver, Colorado" in result.output
    assert "about 12%, looks good" in result.output
    assert len(offline_cli) == 2
    assert len(list(tmp_path.rglob("*.png"))) == 2


def test_cli_no_pictures(tmp_path, offline_cli):
    result = runner.invoke(cli.tonight_app, [
        "Denver", "--date", "2026-12-16", "--pictures", "0", "--out", str(tmp_path),
    ])
    assert result.exit_code == 0, result.output
    assert offline_cli == []


def test_cli_one_failed_picture_does_not_stop_the_rest(tmp_path, offline_cli, monkeypatch):
    working = cli.hips_mod.fetch_hips
    calls = []

    def first_fails(*args):
        calls.append(1)
        if len(calls) == 1:
            raise cli.fetch_mod.ServiceError("timed out")
        return working(*args)

    monkeypatch.setattr(cli.hips_mod, "fetch_hips", first_fails)
    result = runner.invoke(cli.tonight_app, [
        "Denver", "--date", "2026-12-16", "--pictures", "2", "--out", str(tmp_path),
    ])
    assert result.exit_code == 0, result.output
    assert "couldn't get a picture" in result.output
    assert len(list(tmp_path.rglob("*.png"))) == 1


def test_cli_bad_date():
    result = runner.invoke(cli.tonight_app, ["Denver", "--date", "tomorrow"])
    assert result.exit_code == 1
    assert "2027-01-15" in result.output


def test_cli_unknown_place(monkeypatch):
    def nope(query):
        raise tonight.TonightError("couldn't find a place called 'x'.")

    monkeypatch.setattr(tonight, "find_place", nope)
    result = runner.invoke(cli.tonight_app, ["x"])
    assert result.exit_code == 1
    assert "couldn't find" in result.output
