"""What is worth looking at from a given place tonight.

City -> coordinates and cloud forecast come from Open-Meteo (free, no key).
Everything astronomical (darkness, altitudes, moon, planets) is computed
locally with astropy, and the object list is built in, so this doesn't depend
on SIMBAD being up.
"""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass
from datetime import date as Date
from datetime import datetime, time, timedelta, timezone
from typing import Optional
from zoneinfo import ZoneInfo

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time
from astropy.utils import iers


GEOCODE_URL = "https://geocoding-api.open-meteo.com/v1/search"
FORECAST_URL = "https://api.open-meteo.com/v1/forecast"
_TIMEOUT = (6, 15)  # connect, read
_ATTEMPTS = 3


def _get(url: str, params: dict):
    """GET with a couple of retries: a dropped connection is usually a one-off."""
    for attempt in range(1, _ATTEMPTS + 1):
        try:
            resp = requests.get(url, params=params, timeout=_TIMEOUT)
            resp.raise_for_status()
            return resp
        except (requests.ConnectionError, requests.Timeout):
            if attempt == _ATTEMPTS:
                raise


class TonightError(Exception):
    """Raised when the location can't be resolved."""


@dataclass(frozen=True)
class Place:
    label: str
    lat: float
    lon: float
    tz: str


@dataclass(frozen=True)
class SkyObject:
    name: str
    catalog_id: str
    kind: str
    ra: float  # degrees, J2000
    dec: float
    mag: float
    needs: str  # "eyes" | "binoculars" | "telescope"
    radius_arcmin: float  # framing for the rendered picture


E, B, T = "eyes", "binoculars", "telescope"

# Showpiece objects, both hemispheres, spread around the year.
OBJECTS = [
    SkyObject("Andromeda Galaxy", "M31", "galaxy", 10.685, 41.269, 3.4, E, 85),
    SkyObject("Triangulum Galaxy", "M33", "galaxy", 23.462, 30.660, 5.7, B, 38),
    SkyObject("Sculptor Galaxy", "NGC 253", "galaxy", 11.888, -25.288, 7.2, B, 17),
    SkyObject("Double Cluster", "NGC 869", "star cluster", 35.0, 57.14, 4.3, E, 32),
    SkyObject("Pleiades", "M45", "star cluster", 56.75, 24.117, 1.6, E, 60),
    SkyObject("Crab Nebula", "M1", "supernova remnant", 83.633, 22.014, 8.4, T, 6),
    SkyObject("Orion Nebula", "M42", "nebula", 83.822, -5.391, 4.0, E, 42),
    SkyObject("Large Magellanic Cloud", "LMC", "galaxy", 80.894, -69.756, 0.9, E, 260),
    SkyObject("M37", "M37", "star cluster", 88.074, 32.553, 6.2, B, 17),
    SkyObject("M35", "M35", "star cluster", 92.25, 24.333, 5.3, B, 22),
    SkyObject("Rosette Nebula", "NGC 2237", "nebula", 97.98, 4.95, 9.0, T, 48),
    SkyObject("Beehive Cluster", "M44", "star cluster", 130.1, 19.667, 3.7, E, 52),
    SkyObject("M67", "M67", "star cluster", 132.825, 11.8, 6.9, B, 19),
    SkyObject("Bode's Galaxy", "M81", "galaxy", 148.888, 69.065, 6.9, B, 16),
    SkyObject("Cigar Galaxy", "M82", "galaxy", 148.968, 69.680, 8.4, T, 9),
    SkyObject("Carina Nebula", "NGC 3372", "nebula", 161.265, -59.866, 3.0, E, 65),
    SkyObject("M65", "M65", "galaxy", 169.733, 13.092, 9.3, T, 7),
    SkyObject("Sombrero Galaxy", "M104", "galaxy", 189.998, -11.623, 8.0, T, 7),
    SkyObject("Jewel Box", "NGC 4755", "star cluster", 193.4, -60.37, 4.2, E, 11),
    SkyObject("Omega Centauri", "NGC 5139", "globular cluster", 201.697, -47.48, 3.9, E, 26),
    SkyObject("Centaurus A", "NGC 5128", "galaxy", 201.365, -43.019, 6.8, B, 16),
    SkyObject("Whirlpool Galaxy", "M51", "galaxy", 202.470, 47.195, 8.4, T, 8),
    SkyObject("M3", "M3", "globular cluster", 205.548, 28.377, 6.2, B, 11),
    SkyObject("Pinwheel Galaxy", "M101", "galaxy", 210.802, 54.349, 7.9, T, 16),
    SkyObject("M5", "M5", "globular cluster", 229.638, 2.081, 5.7, B, 13),
    SkyObject("M4", "M4", "globular cluster", 245.897, -26.526, 5.6, B, 19),
    SkyObject("Hercules Cluster", "M13", "globular cluster", 250.423, 36.460, 5.8, B, 12),
    SkyObject("Butterfly Cluster", "M6", "star cluster", 265.075, -32.25, 4.2, E, 19),
    SkyObject("Ptolemy Cluster", "M7", "star cluster", 268.463, -34.793, 3.3, E, 42),
    SkyObject("Trifid Nebula", "M20", "nebula", 270.596, -23.03, 6.3, B, 17),
    SkyObject("Lagoon Nebula", "M8", "nebula", 270.904, -24.387, 6.0, B, 37),
    SkyObject("Eagle Nebula", "M16", "nebula", 274.70, -13.807, 6.0, B, 21),
    SkyObject("Omega Nebula", "M17", "nebula", 275.196, -16.171, 6.0, B, 16),
    SkyObject("M22", "M22", "globular cluster", 279.10, -23.905, 5.1, B, 17),
    SkyObject("Wild Duck Cluster", "M11", "star cluster", 282.767, -6.267, 6.3, B, 11),
    SkyObject("Ring Nebula", "M57", "planetary nebula", 283.396, 33.029, 8.8, T, 3),
    SkyObject("Dumbbell Nebula", "M27", "planetary nebula", 299.902, 22.721, 7.5, B, 7),
    SkyObject("M15", "M15", "globular cluster", 322.493, 12.167, 6.2, B, 10),
    SkyObject("M2", "M2", "globular cluster", 323.363, -0.823, 6.5, B, 10),
    SkyObject("Helix Nebula", "NGC 7293", "planetary nebula", 337.411, -20.837, 7.6, B, 13),
    SkyObject("47 Tucanae", "NGC 104", "globular cluster", 6.024, -72.081, 4.1, E, 26),
]

PLANETS = ["venus", "jupiter", "saturn", "mars", "mercury"]

_US_STATES = {
    "al": "alabama", "ak": "alaska", "az": "arizona", "ar": "arkansas",
    "ca": "california", "co": "colorado", "ct": "connecticut", "de": "delaware",
    "dc": "district of columbia", "fl": "florida", "ga": "georgia", "hi": "hawaii",
    "id": "idaho", "il": "illinois", "in": "indiana", "ia": "iowa", "ks": "kansas",
    "ky": "kentucky", "la": "louisiana", "me": "maine", "md": "maryland",
    "ma": "massachusetts", "mi": "michigan", "mn": "minnesota", "ms": "mississippi",
    "mo": "missouri", "mt": "montana", "ne": "nebraska", "nv": "nevada",
    "nh": "new hampshire", "nj": "new jersey", "nm": "new mexico", "ny": "new york",
    "nc": "north carolina", "nd": "north dakota", "oh": "ohio", "ok": "oklahoma",
    "or": "oregon", "pa": "pennsylvania", "ri": "rhode island", "sc": "south carolina",
    "sd": "south dakota", "tn": "tennessee", "tx": "texas", "ut": "utah",
    "vt": "vermont", "va": "virginia", "wa": "washington", "wv": "west virginia",
    "wi": "wisconsin", "wy": "wyoming",
}

_LATLON = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*,\s*(-?\d+(?:\.\d+)?)\s*$")


def find_place(query: str) -> Place:
    """'Denver', 'Portland, ME', 'Paris, France' or '40.7,-74.0' -> Place."""
    m = _LATLON.match(query)
    if m:
        lat, lon = float(m.group(1)), float(m.group(2))
        if not (-90 <= lat <= 90 and -180 <= lon <= 180):
            raise TonightError("latitude must be -90..90 and longitude -180..180.")
        try:
            resp = _get(
                FORECAST_URL,
                {"latitude": lat, "longitude": lon, "timezone": "auto",
                        "forecast_days": 1},
            )
            tz = resp.json()["timezone"]
        except (requests.RequestException, ValueError, KeyError):
            # Offline: whole-hour solar time is close enough to label a night.
            offset = round(lon / 15)
            tz = f"Etc/GMT{-offset:+d}" if offset else "UTC"
        return Place(f"{lat:g}, {lon:g}", lat, lon, tz)

    city, _, qualifier = (part.strip() for part in query.partition(","))
    try:
        resp = _get(
                GEOCODE_URL,
                {"name": city, "count": 20, "language": "en", "format": "json"},
            )
        results = resp.json().get("results") or []
    except (requests.RequestException, ValueError) as exc:
        raise TonightError(
            f"couldn't look up '{city}' ({exc}). You can pass coordinates "
            'instead, e.g. skyrender tonight "40.7,-74.0"'
        ) from exc

    if qualifier:
        q = qualifier.lower()
        wanted = {q, _US_STATES.get(q, q)}
        results = [
            r for r in results
            if wanted & {str(r.get(k, "")).lower() for k in ("admin1", "country", "country_code")}
        ]
    if not results:
        raise TonightError(f"couldn't find a place called '{query}'. Check the spelling.")

    r = results[0]
    label = ", ".join(x for x in (r["name"], r.get("admin1") or r.get("country")) if x)
    return Place(label, float(r["latitude"]), float(r["longitude"]), r.get("timezone", "UTC"))


def cloud_cover(place: Place, start: datetime, end: datetime) -> Optional[int]:
    """Average forecast cloud cover (%) between two aware datetimes, or None."""
    try:
        resp = _get(
                FORECAST_URL,
                {
                "latitude": place.lat, "longitude": place.lon, "hourly": "cloud_cover",
                "timezone": "UTC",
                "start_date": start.astimezone(timezone.utc).date().isoformat(),
                "end_date": end.astimezone(timezone.utc).date().isoformat(),
            },
            )
        hourly = resp.json()["hourly"]
        values = [
            c for t, c in zip(hourly["time"], hourly["cloud_cover"])
            if c is not None
            and start - timedelta(minutes=30)
            <= datetime.fromisoformat(t).replace(tzinfo=timezone.utc)
            <= end + timedelta(minutes=30)
        ]
    except (requests.RequestException, ValueError, KeyError, TypeError):
        return None
    return round(sum(values) / len(values)) if values else None


@dataclass(frozen=True)
class Sighting:
    name: str
    best: datetime  # local
    altitude: float
    direction: str
    obj: Optional[SkyObject] = None  # None for planets
    score: float = 0.0


@dataclass(frozen=True)
class Night:
    start: Optional[datetime]  # local; None if it never gets dark
    end: Optional[datetime]
    full_dark: bool  # False when we had to settle for civil twilight
    moon_percent: int
    moon_up: str
    planets: list
    objects: list


_COMPASS = ["north", "northeast", "east", "southeast",
            "south", "southwest", "west", "northwest"]


def compass(azimuth_deg: float) -> str:
    return _COMPASS[int((azimuth_deg + 22.5) // 45) % 8]


def how_high(altitude_deg: float) -> str:
    if altitude_deg >= 70:
        return "almost straight up"
    if altitude_deg >= 45:
        return "high"
    if altitude_deg >= 25:
        return "halfway up"
    return "low"


def clock(when: datetime) -> str:
    return when.strftime("%I:%M %p").lstrip("0")


def _night_window(sun_alt: np.ndarray):
    """(slice of dark samples, full_dark) for the longest usable run of darkness."""
    for limit, full in ((-12.0, True), (-6.0, False)):
        dark = sun_alt < limit
        if dark.any():
            idx = np.flatnonzero(dark)
            runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
            run = max(runs, key=len)
            return slice(run[0], run[-1] + 1), full
    return None, False


def _moon_text(moon_alt: np.ndarray, times: list[datetime]) -> str:
    up = moon_alt > 0
    if up.all():
        return "up all night"
    if not up.any():
        return "below the horizon all night"
    changes = np.flatnonzero(np.diff(up.astype(int))) + 1
    first = changes[0]
    if up[0]:
        return f"sets around {clock(times[first])}"
    return f"rises around {clock(times[first])}"


def plan_night(
    place: Place, day: Date, not_before: Optional[datetime] = None
) -> Night:
    """Work out what is visible on the night that begins on ``day`` (local date).

    ``not_before`` drops the part of the night that has already happened.
    """
    tz = ZoneInfo(place.tz)
    noon = datetime.combine(day, time(12), tzinfo=tz).astimezone(timezone.utc)
    utc_times = [noon + timedelta(minutes=10 * i) for i in range(145)]
    local = [t.astimezone(tz) for t in utc_times]

    with iers.conf.set_temp("auto_download", False), \
         iers.conf.set_temp("auto_max_age", None), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        times = Time([t.replace(tzinfo=None) for t in utc_times], scale="utc")
        where = EarthLocation(lat=place.lat * u.deg, lon=place.lon * u.deg)
        frame = AltAz(obstime=times, location=where)

        sun = get_sun(times)
        sun_alt = sun.transform_to(frame).alt.deg
        window, full_dark = _night_window(sun_alt)

        moon = get_body("moon", times, where)
        mid = len(times) // 2
        elongation = moon[mid].separation(sun[mid], origin_mismatch="ignore").rad
        moon_percent = round(50 * (1 - np.cos(elongation)))
        moon_alt = moon.transform_to(frame).alt.deg

        if window is None:
            return Night(None, None, False, moon_percent, "", [], [])

        start, end = local[window][0], local[window][-1]
        usable = np.zeros(len(times), dtype=bool)
        usable[window] = True
        if not_before is not None:
            usable &= np.array([t >= not_before for t in local])
        idx = np.flatnonzero(usable)
        if idx.size == 0:
            return Night(start, end, full_dark, moon_percent, "", [], [])

        night_frame = AltAz(obstime=times[idx], location=where)
        night_local = [local[i] for i in idx]
        night_moon_alt = moon_alt[idx]

        def best_of(altaz, min_alt):
            alt = altaz.alt.deg
            i = int(np.argmax(alt))
            if alt[i] < min_alt:
                return None
            return i, float(alt[i]), compass(float(altaz.az.deg[i]))

        planets = []
        for name in PLANETS:
            body = get_body(name, times[idx], where)
            found = best_of(body.transform_to(night_frame), min_alt=10)
            if found:
                i, alt, direction = found
                planets.append(Sighting(name.capitalize(), night_local[i], alt, direction))

        objects = []
        for obj in OBJECTS:
            coord = SkyCoord(obj.ra * u.deg, obj.dec * u.deg)
            altaz = coord.transform_to(night_frame)
            found = best_of(altaz, min_alt=20)
            if not found or (altaz.alt.deg > 20).sum() < min(3, idx.size):
                continue
            i, alt, direction = found
            score = (10 - obj.mag) + alt / 15
            score -= {E: 0, B: 1.0, T: 3.0}[obj.needs]
            if night_moon_alt[i] > 0:
                # Moonlight washes out faint, fuzzy things; clusters mind less.
                fuzzy = 1.0 if "cluster" not in obj.kind else 0.4
                score -= 3.0 * fuzzy * moon_percent / 100
            objects.append(Sighting(obj.name, night_local[i], alt, direction, obj, score))

        objects.sort(key=lambda s: s.score, reverse=True)
        return Night(
            start, end, full_dark, moon_percent,
            _moon_text(moon_alt[window], local[window]), planets, objects,
        )


def which_day(now_local: datetime) -> Date:
    """The date 'tonight' started on. At 2 AM that is still yesterday."""
    day = now_local.date()
    return day - timedelta(days=1) if now_local.hour < 6 else day


def describe(place: Place, day: Date, night: Night, clouds: Optional[int], show: int) -> str:
    lines = [f"Tonight in {place.label}, {day.strftime('%a %b')} {day.day}", ""]
    if night.start is None:
        lines.append("It doesn't get dark here tonight (midnight sun or close to it).")
        return "\n".join(lines)

    label = "Dark from" if night.full_dark else "It never gets fully dark. Twilight from"
    lines.append(f"{label} {clock(night.start)} to {clock(night.end)}")
    moon = f"Moon: {night.moon_percent}% lit"
    lines.append(f"{moon}, {night.moon_up}" if night.moon_up else moon)
    if clouds is None:
        lines.append("Clouds: no forecast available")
    elif clouds < 30:
        lines.append(f"Clouds: about {clouds}%, looks good")
    elif clouds < 70:
        lines.append(f"Clouds: about {clouds}%, hit or miss")
    else:
        lines.append(f"Clouds: about {clouds}%, you probably won't see much")

    if night.planets:
        lines += ["", "Planets"]
        for p in night.planets:
            lines.append(
                f"  {p.name:10s} best {clock(p.best):>8s}   {how_high(p.altitude)} in the {p.direction}"
            )

    lines += ["", "Best things to look for"]
    if not night.objects:
        lines.append("  Nothing from the list gets high enough in the time that's left.")
    needs = {E: "just your eyes", B: "binoculars", T: "telescope"}
    for n, s in enumerate(night.objects[:show], 1):
        title = s.name if s.name == s.obj.catalog_id else f"{s.name} ({s.obj.catalog_id})"
        lines.append(f"  {n}. {title}, {s.obj.kind}")
        where = how_high(s.altitude)
        where = where if where == "almost straight up" else f"{where} in the {s.direction}"
        lines.append(f"     best {clock(s.best)}, {where}. {needs[s.obj.needs].capitalize()}.")
    return "\n".join(lines)
