"""Name lookup when SIMBAD is unavailable. No network."""

import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord

from skyrender import resolve as resolve_mod


@pytest.fixture
def simbad_down(monkeypatch):
    def boom(_target):
        raise OSError("404 Not Found")

    monkeypatch.setattr(resolve_mod.Simbad, "query_object", boom)


def test_falls_back_to_sesame(simbad_down, monkeypatch):
    m51 = SkyCoord(202.4696 * u.deg, 47.1953 * u.deg)
    monkeypatch.setattr(resolve_mod.SkyCoord, "from_name", lambda name: m51)
    coord, name = resolve_mod.resolve("M51")
    assert name == "M51"
    assert coord.ra.deg == pytest.approx(202.4696)


def test_both_failing_reports_the_simbad_error(simbad_down, monkeypatch):
    def also_down(_name):
        raise OSError("sesame down")

    monkeypatch.setattr(resolve_mod.SkyCoord, "from_name", also_down)
    with pytest.raises(resolve_mod.ResolutionError, match="SIMBAD lookup.*404"):
        resolve_mod.resolve("M51")


@pytest.mark.parametrize("empty", [None, []])
def test_unknown_name_does_not_fall_back(monkeypatch, empty):
    def forbidden(_name):
        raise AssertionError("Sesame was queried for a name SIMBAD answered")

    monkeypatch.setattr(resolve_mod.Simbad, "query_object", lambda _t: empty)
    monkeypatch.setattr(resolve_mod.SkyCoord, "from_name", forbidden)
    with pytest.raises(resolve_mod.ResolutionError, match="Could not resolve"):
        resolve_mod.resolve("Zorblax")
