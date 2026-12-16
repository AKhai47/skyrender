"""Target resolution: object name or coordinate string -> SkyCoord."""

from __future__ import annotations

from astropy import units as u
from astropy.coordinates import SkyCoord
from astroquery.simbad import Simbad


class ResolutionError(Exception):
    """Raised when a target name or coordinate string cannot be resolved."""


def _try_parse_coordinates(target: str) -> SkyCoord | None:
    # A bare decimal RA (e.g. "148.9 69.4") is valid — and silently wrong —
    # under hourangle,deg too (it just wraps), so an explicit "h" marker
    # decides which unit to try first rather than risk a wrong-but-valid
    # hourangle parse of what was meant as plain degrees.
    has_hour_marker = "h" in target.lower()
    unit_attempts = (
        [(u.hourangle, u.deg), (u.deg, u.deg)]
        if has_hour_marker
        else [(u.deg, u.deg), (u.hourangle, u.deg)]
    )
    for unit in unit_attempts:
        try:
            return SkyCoord(target, unit=unit)
        except Exception:
            continue
    return None


def resolve(target: str) -> tuple[SkyCoord, str]:
    """Resolve a target name or coordinate string to a SkyCoord.

    Returns (coord, resolved_name). resolved_name is the input target for
    coordinate input, or the SIMBAD main identifier for name input (the input
    target again if SIMBAD is unavailable and Sesame resolved it).

    Raises:
        ResolutionError: if a name is unknown to SIMBAD, or SIMBAD is
            unavailable and Sesame can't resolve the name either.
    """
    coord = _try_parse_coordinates(target)
    if coord is not None:
        return coord, target

    try:
        result = Simbad.query_object(target)
    except Exception as exc:
        # SIMBAD itself is down or busy. Sesame resolves the same names and
        # has its own mirrors, so an outage doesn't take out every render.
        try:
            return SkyCoord.from_name(target), target
        except Exception:
            raise ResolutionError(
                f"SIMBAD lookup for '{target}' failed: {exc}"
            ) from exc

    if result is None or len(result) == 0:
        raise ResolutionError(
            f"Could not resolve '{target}'. Check the spelling, or it may "
            "not be in SIMBAD. Coordinates (e.g. '13h29m52s +47d11m43s') "
            "always work directly."
        )

    row = result[0]
    ra_col = "RA" if "RA" in result.colnames else "ra"
    dec_col = "DEC" if "DEC" in result.colnames else "dec"
    main_id_col = "MAIN_ID" if "MAIN_ID" in result.colnames else "main_id"
    ra_val = row[ra_col]
    dec_val = row[dec_col]

    if result[ra_col].dtype.kind in "US":
        coord = SkyCoord(f"{ra_val} {dec_val}", unit=(u.hourangle, u.deg))
    else:
        coord = SkyCoord(ra=float(ra_val) * u.deg, dec=float(dec_val) * u.deg)

    main_id = row[main_id_col]
    resolved_name = main_id.decode() if isinstance(main_id, bytes) else str(main_id)

    return coord, resolved_name
