"""Imagery fetching: SkyCoord -> (data array, header)."""

from __future__ import annotations

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.fits import Header
from astroquery.skyview import SkyView
from astroquery.skyview import conf as skyview_conf


class FetchError(Exception):
    """Raised when imagery cannot be fetched or is unusable."""


def print_surveys() -> None:
    """Print the available SkyView surveys, grouped by category.

    SkyView.list_surveys() pretty-prints its own output and returns None
    (astroquery quirk) — there is no dict to hand back to the caller.
    """
    SkyView.list_surveys()


def fetch(
    coord: SkyCoord,
    survey: str,
    size_arcmin: float,
    pixels: int,
    timeout: float = 120.0,
) -> tuple[np.ndarray, Header]:
    """Fetch a FITS image from SkyView and return (data, header).

    Raises:
        FetchError: on empty results, network failure, or unusable data.
    """
    skyview_conf.timeout = timeout
    try:
        images = SkyView.get_images(
            position=coord,
            survey=[survey],
            radius=size_arcmin * u.arcmin,
            pixels=pixels,
        )
    except Exception as exc:
        raise FetchError(
            f"SkyView request failed for survey '{survey}': {exc}"
        ) from exc

    if not images:
        raise FetchError(
            f"Survey '{survey}' has no coverage at this position. "
            "Try a different survey — see --list-surveys."
        )

    hdu = images[0][0]
    data = hdu.data
    header = hdu.header

    if data is None:
        raise FetchError(f"Survey '{survey}' returned no image data.")

    finite = np.isfinite(data)
    if not finite.any() or np.nanmax(data) == np.nanmin(data):
        raise FetchError(
            f"Survey '{survey}' returned an empty/uniform image at this "
            "position — likely a coverage gap. Try a different survey."
        )

    return np.asarray(data, dtype=np.float64), header


def fetch_multi(
    coord: SkyCoord,
    surveys: list[str],
    size_arcmin: float,
    pixels: int,
    timeout: float = 120.0,
) -> list[tuple[np.ndarray, Header]]:
    """Fetch multiple bands in one SkyView call, returned in survey order.

    Raises:
        FetchError: if SkyView errors, or any requested band comes back
            missing/empty/uniform. Naming which band failed is the
            caller's job for coverage fallback — this just refuses to
            hand back a partial or garbage result silently.
    """
    skyview_conf.timeout = timeout
    try:
        images = SkyView.get_images(
            position=coord,
            survey=surveys,
            radius=size_arcmin * u.arcmin,
            pixels=pixels,
        )
    except Exception as exc:
        raise FetchError(
            f"SkyView request failed for surveys {surveys}: {exc}"
        ) from exc

    if len(images) < len(surveys):
        missing = surveys[len(images):]
        raise FetchError(
            f"No coverage for band(s) {missing} at this position."
        )

    results = []
    for survey, hdulist in zip(surveys, images):
        hdu = hdulist[0]
        data = hdu.data
        header = hdu.header

        if data is None:
            raise FetchError(f"Survey '{survey}' returned no image data.")

        finite = np.isfinite(data)
        if not finite.any() or np.nanmax(data) == np.nanmin(data):
            raise FetchError(
                f"Survey '{survey}' returned an empty/uniform image at this "
                "position — likely a coverage gap."
            )
        results.append((np.asarray(data, dtype=np.float64), header))

    return results
