"""Imagery fetching: SkyCoord -> (data array, header)."""

from __future__ import annotations

from urllib.error import HTTPError

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.fits import Header
from astroquery.skyview import SkyView
from astroquery.skyview import conf as skyview_conf


class FetchError(Exception):
    """Raised when imagery cannot be fetched or is unusable."""


class ServiceError(FetchError):
    """Raised when the request itself failed (timeout, outage, server error).

    Says nothing about coverage — callers must not report it as a gap.
    """


def _request_error(what: str, exc: Exception) -> FetchError:
    # SkyView signals "this survey doesn't cover that position" as a 404 on the
    # result file (seen live for SDSS at M31). Anything else is a failed request.
    if isinstance(exc, ValueError):
        # astroquery validates survey names before sending anything.
        return FetchError(f"SkyView rejected {what}: {exc}")
    if isinstance(exc, HTTPError) and exc.code == 404:
        return FetchError(f"No coverage for {what} at this position.")
    return ServiceError(
        f"SkyView request failed for {what}: {type(exc).__name__}: {exc}. "
        "The service may be slow or down; try again."
    )


def _geometry_kwargs(
    size_arcmin: float,
    pixels: int,
    field_arcmin: tuple[float, float] | None,
) -> dict:
    """Build SkyView's geometry arguments. Two mutually exclusive modes.

    Square (default, ``field_arcmin=None``): ``size_arcmin`` is passed as a
    *radius*, which astroquery doubles into SkyView's size — so the field is
    ``2 * size_arcmin`` across. That has been the behaviour since phase 1 and
    every tuned default and gallery render assumes it; don't "fix" it here.

    Explicit field: ``field_arcmin`` is the (width, height) of the *full*
    field, for frames that can't be square — an all-sky panorama is 360x180.
    A deliberately different name because the units differ from ``size_arcmin``
    in the factor-of-two sense above. The pixel count is scaled to match the
    aspect ratio so pixels stay square.
    """
    if field_arcmin is None:
        return {"radius": size_arcmin * u.arcmin, "pixels": str(pixels)}

    width_arcmin, height_arcmin = field_arcmin
    if width_arcmin <= 0 or height_arcmin <= 0:
        raise FetchError(
            f"Field dimensions must be positive, got {field_arcmin} arcmin."
        )
    pixels_y = max(1, round(pixels * height_arcmin / width_arcmin))
    return {
        "width": width_arcmin * u.arcmin,
        "height": height_arcmin * u.arcmin,
        "pixels": f"{pixels},{pixels_y}",
    }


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
    *,
    projection: str | None = None,
    coordinates: str | None = None,
    field_arcmin: tuple[float, float] | None = None,
) -> tuple[np.ndarray, Header]:
    """Fetch a FITS image from SkyView and return (data, header).

    projection/coordinates are passed straight through to SkyView (None =
    its defaults, Tan and J2000). See ``_geometry_kwargs`` for how
    size_arcmin and field_arcmin differ.

    Raises:
        FetchError: on empty results, network failure, or unusable data.
    """
    skyview_conf.timeout = timeout
    try:
        images = SkyView.get_images(
            position=coord,
            survey=[survey],
            projection=projection,
            coordinates=coordinates,
            **_geometry_kwargs(size_arcmin, pixels, field_arcmin),
        )
    except Exception as exc:
        raise _request_error(f"survey '{survey}'", exc) from exc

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
    *,
    projection: str | None = None,
    coordinates: str | None = None,
    field_arcmin: tuple[float, float] | None = None,
) -> list[tuple[np.ndarray, Header]]:
    """Fetch multiple bands in one SkyView call, returned in survey order.

    All bands share one request, so they come back on an identical grid —
    including the projection/coordinates overrides.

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
            projection=projection,
            coordinates=coordinates,
            **_geometry_kwargs(size_arcmin, pixels, field_arcmin),
        )
    except Exception as exc:
        raise _request_error(f"surveys {surveys}", exc) from exc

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
