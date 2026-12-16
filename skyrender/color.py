"""Multi-band alignment and RGB compositing. No network or filesystem concerns."""

from __future__ import annotations

import warnings

import numpy as np
from astropy.stats import sigma_clipped_stats
from astropy.visualization import make_lupton_rgb
from astropy.wcs import WCS
from reproject import reproject_interp

from skyrender import render


def projection_valid_mask(header: dict) -> np.ndarray | None:
    """True where the pixel grid actually lands on the sky, else None.

    An all-sky projection inscribes the sphere inside its bounding box, so the
    frame corners fall outside the projection altogether — for Aitoff that is
    1 - 2/pi, about 36% of the frame. SkyView fills those pixels with 0, which
    is indistinguishable by value from genuinely dark sky but is not data. Left
    in, they drag the sigma-clipped background down and pull every percentile
    with it: on the Mellinger all-sky mosaic they moved the R-channel median
    from 48.6 to 30.6 and inflated its sigma from 25.3 to 32.9.

    This is the same class of bug as the MAST drizzle NaN border (see
    TUNING_NOTES.md), and dangerous in a new way, because these pixels arrive
    as plausible-looking zeros rather than as NaN.

    Returns None when every pixel is valid — the normal Tan cutout case — so
    callers can skip masking entirely rather than carry an all-True array.
    """
    wcs = WCS(header)
    ny, nx = int(header["NAXIS2"]), int(header["NAXIS1"])
    yy, xx = np.mgrid[0:ny, 0:nx]
    with warnings.catch_warnings():
        # wcslib flags out-of-projection pixels rather than raising; astropy
        # surfaces that as NaN plus a warning we expect and are testing for.
        warnings.simplefilter("ignore")
        lon, lat = wcs.all_pix2world(xx.ravel(), yy.ravel(), 0)
    valid = (np.isfinite(lon) & np.isfinite(lat)).reshape(ny, nx)
    return None if valid.all() else valid


def align_bands(bands: list[tuple[np.ndarray, dict]]) -> list[np.ndarray]:
    """Reproject all bands onto the first band's WCS.

    Args:
        bands: (data, header) pairs, each already NaN/inf-cleaned. The
            first is the reference — its pixel grid is what the others
            get warped onto.

    Returns:
        Data arrays only, all on band[0]'s pixel grid, cleaned again to
        mop up NaNs reproject_interp introduces at unmapped edges.
    """
    ref_data, ref_header = bands[0]
    ref_wcs = WCS(ref_header)
    aligned = [ref_data]
    for data, header in bands[1:]:
        src_wcs = WCS(header)
        reprojected, _footprint = reproject_interp(
            (data, src_wcs), ref_wcs, shape_out=ref_data.shape
        )
        aligned.append(render.clean_data(reprojected))
    return aligned


def check_alignment(
    aligned: list[np.ndarray], window: int = 10, max_offset_px: float = 2.0
) -> bool:
    """Sanity check: does the reference band's brightest star land in the
    same place in the other bands?

    Comparing each band's own global brightest pixel is unreliable — the
    single brightest pixel is usually a *different* star per band (redder
    stars peak in longer-wavelength channels), which produces large
    "offsets" even when the bands are pixel-perfectly aligned. Instead,
    take the reference band's peak and look for the corresponding local
    peak within a small window in each other band.
    """
    ref = aligned[0]
    r0, c0 = np.unravel_index(np.nanargmax(ref), ref.shape)
    for a in aligned[1:]:
        r_lo, r_hi = max(0, r0 - window), min(a.shape[0], r0 + window + 1)
        c_lo, c_hi = max(0, c0 - window), min(a.shape[1], c0 + window + 1)
        sub = a[r_lo:r_hi, c_lo:c_hi]
        local_r, local_c = np.unravel_index(np.nanargmax(sub), sub.shape)
        offset = float(np.hypot(local_r - (r0 - r_lo), local_c - (c0 - c_lo)))
        if offset > max_offset_px:
            return False
    return True


def estimate_black_point(data: np.ndarray) -> float:
    """Sigma-clipped background level — used as a channel's Lupton black point.

    Lupton's ``minimum`` defaults to each channel's raw min, which is one
    outlier pixel, not the background. Mismatched per-channel black points
    show up as a color cast on the sky and colored speckle in faint,
    noise-dominated regions.
    """
    _, median, _ = sigma_clipped_stats(data)
    return float(median)


def estimate_stretch(reference_channel: np.ndarray, sigma_multiple: float) -> float:
    """Scale-invariant Lupton ``stretch`` from a channel's noise level.

    ``stretch`` shares units with the pixel data, so a fixed constant is
    wrong across band sets on wildly different flux scales — SDSS's
    calibrated nanomaggie units run ~0.001-10, DSS's raw counts run in
    the thousands. Deriving it from the reference channel's own
    sigma-clipped std makes the same sigma_multiple work everywhere.
    """
    _, _, std = sigma_clipped_stats(reference_channel)
    return sigma_multiple * float(std)


def synthesize_green(
    blue: np.ndarray, red: np.ndarray, blue_weight: float = 0.5
) -> np.ndarray:
    """Approximate a green channel from blue and red bands (e.g. DSS has no green)."""
    return blue_weight * blue + (1 - blue_weight) * red


def composite_lupton(
    r: np.ndarray,
    g: np.ndarray,
    b: np.ndarray,
    stretch: float,
    q: float,
    minimum: float | list[float] | None = None,
) -> np.ndarray:
    """Lupton asinh composite (SDSS's method). Returns a uint8 HxWx3 array.

    minimum: per-channel black point. Pass a [r, g, b] list (typically
    each channel's estimate_black_point()) rather than a flat scalar —
    channels have different background levels and a shared minimum
    produces a color cast and noisy speckle in faint regions.
    """
    return make_lupton_rgb(r, g, b, stretch=stretch, Q=q, minimum=minimum)


def composite_shared(
    r: np.ndarray,
    g: np.ndarray,
    b: np.ndarray,
    stretch: str,
    percentile_lo: float,
    percentile_hi: float,
    valid: np.ndarray | None = None,
) -> np.ndarray:
    """One identical curve across all three channels. Returns uint8 HxWx3.

    The hue-preserving composite, and the right one for a source that arrives
    already colour-balanced. ``composite_manual`` normalises each channel
    against its own interval, which rescales the channels relative to each
    other and so shifts hue — that is exactly why it inverted M42's dominant
    colour (TUNING_NOTES.md). ``composite_lupton`` additionally subtracts a
    per-channel black point. Both are the right thing for raw survey counts,
    where the channels have no shared calibration; both are the wrong thing for
    a finished mosaic like Mellinger, which is a published RGB image whose
    balance is already correct. Applying one curve leaves that balance alone.

    The interval is taken over all three channels together, again so that no
    channel is scaled differently from the others.

    valid: optional boolean mask. Percentiles are computed over those pixels
    only and everything outside is written black — see projection_valid_mask.
    """
    channels = [r, g, b]
    if valid is None:
        sample = np.stack(channels)
    else:
        sample = np.stack([c[valid] for c in channels])

    finite = sample[np.isfinite(sample)]
    if finite.size == 0:
        raise ValueError("No finite pixels to compute a shared interval from.")

    vmin = float(np.percentile(finite, percentile_lo))
    vmax = float(np.percentile(finite, percentile_hi))
    if vmax <= vmin:
        raise ValueError(
            f"Shared interval is empty: p{percentile_lo}={vmin} >= p{percentile_hi}={vmax}."
        )

    scaled = [
        render.normalize(c, stretch=stretch, interval="manual", vmin=vmin, vmax=vmax)
        for c in channels
    ]
    rgb = np.clip(np.stack(scaled, axis=-1) * 255.0, 0, 255).astype(np.uint8)
    if valid is not None:
        rgb[~valid] = 0
    return rgb


def composite_manual(
    r: np.ndarray,
    g: np.ndarray,
    b: np.ndarray,
    stretch: str,
    interval: str,
    percentile: float | None,
    vmin: float | None = None,
    vmax: float | None = None,
) -> np.ndarray:
    """Stretch each channel independently with normalize(), then stack.

    Returns a uint8 HxWx3 array.
    """
    channels = [
        render.normalize(
            c, stretch=stretch, interval=interval, percentile=percentile,
            vmin=vmin, vmax=vmax,
        )
        for c in (r, g, b)
    ]
    stacked = np.stack(channels, axis=-1)
    return np.clip(stacked * 255.0, 0, 255).astype(np.uint8)
