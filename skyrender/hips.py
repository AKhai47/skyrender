"""CDS hips2fits fetching: SkyCoord + HiPS id -> (data array, header).

One HTTP endpoint in front of hundreds of surveys. Called directly rather than
through ``astroquery.hips2fits``, which needs matplotlib even for FITS output.

A HiPS comes back in one of two shapes: science pixels as a 2D array (rendered
like any SkyView band), or a finished colour image as a uint8 3D array (nothing
left to composite). Pixels outside a survey's footprint are NaN.
"""

from __future__ import annotations

import io

import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.fits import Header

from skyrender.fetch import FetchError, ServiceError

ENDPOINT = "https://alasky.cds.unistra.fr/hips-image-services/hips2fits"


def fetch_hips(
    coord: SkyCoord,
    hips_id: str,
    size_arcmin: float,
    pixels: int,
    timeout: float = 120.0,
) -> tuple[np.ndarray, Header]:
    """Fetch a north-up TAN cutout of one HiPS.

    ``size_arcmin`` is a radius, the same meaning --size has for SkyView, so
    switching source doesn't change the field.

    Returns (data, header). data is 2D float64 (NaN where uncovered), or
    HxWx3 uint8 for a colour HiPS.

    Raises:
        ServiceError: the request failed (timeout, outage, server error).
        FetchError: unknown HiPS id, or no coverage at this position.
    """
    icrs = coord.icrs
    params = {
        "hips": hips_id,
        "width": pixels,
        "height": pixels,
        "fov": 2 * size_arcmin / 60.0,
        "projection": "TAN",
        "coordsys": "icrs",
        "ra": icrs.ra.deg,
        "dec": icrs.dec.deg,
        "format": "fits",
    }
    try:
        response = requests.get(ENDPOINT, params=params, timeout=timeout)
    except requests.RequestException as exc:
        raise ServiceError(
            f"hips2fits request failed for '{hips_id}': {type(exc).__name__}: {exc}. "
            "The service may be slow or down; try again."
        ) from exc

    if response.status_code != 200:
        detail = " ".join(response.text.split())[:300]
        if response.status_code == 400:
            raise FetchError(
                f"hips2fits rejected '{hips_id}': {detail} "
                "Valid ids: https://aladin.cds.unistra.fr/hips/list"
            )
        raise ServiceError(
            f"hips2fits returned HTTP {response.status_code} for '{hips_id}': {detail}"
        )

    try:
        with fits.open(io.BytesIO(response.content)) as hdul:
            raw = hdul[0].data
            header = hdul[0].header.copy()
    except OSError as exc:
        raise ServiceError(
            f"hips2fits returned something that isn't FITS for '{hips_id}': {exc}"
        ) from exc

    if raw is None:
        raise FetchError(f"'{hips_id}' returned no image data.")

    if raw.ndim == 3:
        # Planes are R, G, B and sometimes alpha.
        rgb = np.moveaxis(raw[:3], 0, -1).astype(np.uint8)
        if raw.shape[0] == 4:
            rgb[raw[3] == 0] = 0
        if not rgb.any():
            raise FetchError(f"'{hips_id}' has no coverage at this position.")
        return rgb, header

    data = np.asarray(raw, dtype=np.float64)
    finite = data[np.isfinite(data)]
    if finite.size == 0 or finite.min() == finite.max():
        raise FetchError(f"'{hips_id}' has no coverage at this position.")
    return data, header
