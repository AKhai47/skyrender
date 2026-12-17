"""MAST / Hubble fetch: a resolved coordinate -> stacked HST filter channels.

Fundamentally different from ``fetch.py`` (SkyView). SkyView is push-button:
coord + survey + size -> one cutout. MAST is a *catalog* — a query returns a
list of individual Hubble observations (program, instrument, filter, date),
each a science-grade but un-composited FITS file that must be downloaded,
aligned, and stacked.

This module owns that pipeline for the "best footprint" strategy: find the one
sky region around the target with the richest multi-filter coverage, pick an
R/G/B filter triple, download the drizzled science products, and combine
co-located exposures per filter. It returns channels in exactly the shape the
phase-2 color path already composites — so alignment and Lupton compositing are
reused from ``color.py`` unchanged.

It does NOT build a full-galaxy mosaic across tiles — a single ACS/WFC frame is
~3.4', smaller than these targets, so the result is a deep Hubble *field*, not
the whole-galaxy poster. See CAPABILITIES.md.
"""

from __future__ import annotations

import collections
import re
from pathlib import Path
from typing import Callable, Optional

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.fits import Header
from astropy.stats import sigma_clip
from astropy.wcs import WCS
from reproject import reproject_interp
from scipy import ndimage

from skyrender import color as color_mod


class MastError(Exception):
    """Raised when MAST has no usable imagery, or a download/load fails."""


# HST broadband filters we will build color from, mapped to approximate pivot
# wavelength in nm and to a coarse visual channel. Narrowband (e.g. F658N Ha)
# and medium bands are deliberately excluded from auto-selection — they make
# striking but false color; auto true-ish color wants broadband. The user can
# still force any single filter via --mast-filter.
_BROADBAND = {
    # blue
    "F435W": ("B", 435), "F438W": ("B", 438), "F450W": ("B", 450),
    "F475W": ("B", 475), "F475X": ("B", 475),
    # green / visual
    "F547M": ("G", 547), "F555W": ("G", 555), "F606W": ("G", 606),
    # red / near-IR optical
    "F625W": ("R", 625), "F775W": ("R", 775), "F814W": ("R", 814),
    "F850LP": ("R", 850),
}

# Preference within each channel, best first. Deeper-drilling fallback beyond
# these (any broadband, spread by wavelength) is handled in _pick_rgb.
_CHANNEL_PREF = {
    "R": ["F814W", "F775W", "F850LP", "F625W"],
    "G": ["F555W", "F606W", "F547M"],
    "B": ["F435W", "F475W", "F438W", "F450W", "F475X"],
}

# Narrowband emission-line filters -> (line, wavelength nm). Emission nebulae are
# often observed ONLY in these, so a broadband-only search finds nothing to make
# color from. Mapped by the "Hubble palette" convention: SII -> R, Ha -> G,
# OIII -> B (longest line to R, shortest to B), which is what makes the familiar
# gold-and-blue nebula images. This is false color by construction — these are
# isolated emission lines, not a visual spectrum.
_NARROWBAND = {
    "F469N": ("HeII", 469), "F487N": ("Hb", 487), "F502N": ("OIII", 502),
    "F631N": ("OI", 631), "F645N": ("cont", 645), "F656N": ("Ha", 656),
    "F657N": ("Ha", 657),  # WFC3/UVIS's Ha+NII filter (the 2014 Pillars of Creation)
    "F658N": ("NII", 658), "F660N": ("NII", 660), "F673N": ("SII", 673),
    "F953N": ("SIII", 953), "F128N": ("PaB", 1282), "F164N": ("FeII", 1644),
}


def _pick_narrowband(available: dict[str, float]):
    """Choose an R,G,B narrowband triple, Hubble-palette style.

    Returns (filters, mapping) or None if fewer than three narrowband filters.
    Prefers the canonical SII/Ha/OIII set; otherwise orders whatever lines are
    present by wavelength (longest -> R, shortest -> B), which is the same
    principle and degrades gracefully (e.g. NII standing in for SII).
    """
    nb = sorted(
        (f for f in available if f in _NARROWBAND),
        key=lambda f: _NARROWBAND[f][1],
    )
    if len(nb) < 3:
        return None
    by_line = {}
    for f in nb:
        by_line.setdefault(_NARROWBAND[f][0], f)
    sii, ha, oiii = by_line.get("SII"), by_line.get("Ha"), by_line.get("OIII")
    if sii and ha and oiii:
        return [sii, ha, oiii], "narrowband-SHO"
    return [nb[-1], nb[len(nb) // 2], nb[0]], "narrowband-spread"

_SCIENCE_SUBGROUPS = ["DRZ", "DRC"]  # drizzle-combined (aligned, CR-rejected)

# A single ACS/WFC drizzled science product is ~215 MB; WFPC2/WFC3 far less.
# Anything past this ceiling is a skycell/mosaic super-product, not one pointing.
_MAX_PRODUCT_BYTES = 600 * 1024 * 1024

_FILTER_TOKEN = re.compile(r"_f\d{3}[a-z]{1,2}_")  # e.g. _f814w_, _f160w_


def _product_matches_filter(name: str, filt: str) -> bool:
    """True if a product filename belongs to ``filt`` (not the white-light total).

    Association products include a per-filter drizzle AND a "total"/"detection"
    white-light combine of all filters. The latter is not filter-specific — it
    must never be used as a color channel (it makes two channels identical).
    Single-exposure products carry no filter token in the name but are already
    filter-specific (the observation was masked to this filter upstream).
    """
    n = name.lower()
    if "total" in n or "detection" in n:
        return False
    if f"_{filt.lower()}_" in n:
        return True
    return _FILTER_TOKEN.search(n) is None

# Instrument preference for auto-selection. A clean RGB triple must come from a
# SINGLE instrument at a SINGLE pointing (mixing e.g. a WFPC2 chip into an ACS
# frame gives a misaligned speckle composite). Higher = preferred: modern
# large-format cameras first, per the spec (ACS/WFC3 before WFPC2).
_INSTRUMENT_QUALITY = {
    "ACS/WFC": 6, "WFC3/UVIS": 6, "WFC3/IR": 5, "ACS/HRC": 4,
    "WFPC2/PC": 3, "WFPC2/WF": 3, "WFPC2": 3, "STIS/CCD": 2,
    "ACS/SBC": 1, "WFPC/PC": 1, "WFPC/WFC": 1,
}


def _echo(_msg: str) -> None:  # default no-op logger
    pass


def query_hst(
    coord: SkyCoord, radius_arcmin: float, log: Callable[[str], None] = _echo
):
    """Cone-search MAST for public HST image observations near ``coord``.

    Returns the astroquery result Table filtered to HST imaging that is public
    and has a sky position. Raises MastError if nothing usable comes back.
    """
    from astroquery.mast import Observations

    try:
        obs = Observations.query_criteria(
            coordinates=coord,
            radius=radius_arcmin * u.arcmin,
            obs_collection="HST",
            dataproduct_type="image",
        )
    except Exception as exc:  # network, service error
        raise MastError(f"MAST query failed: {exc}") from exc

    if obs is None or len(obs) == 0:
        raise MastError("no HST imaging at this position.")

    public = obs[obs["dataRights"] == "PUBLIC"]
    if len(public) == 0:
        raise MastError(
            "HST imaging exists here but all of it is still proprietary."
        )
    # Need a sky position to cluster on and calibrated (>=2) data.
    has_pos = np.isfinite(np.array(public["s_ra"], dtype=float)) & np.isfinite(
        np.array(public["s_dec"], dtype=float)
    )
    public = public[has_pos & (np.array(public["calib_level"], dtype=int) >= 2)]
    if len(public) == 0:
        raise MastError("no calibrated, positioned HST imaging here.")

    # Exclude HAP skycell super-mosaics (whole-tessellation-cell combined
    # products — multi-GB and far larger than a single pointing; they wreck both
    # footprint clustering and the download budget).
    not_skycell = np.array(["skycell" not in str(o).lower() for o in public["obs_id"]])
    public = public[not_skycell]
    if len(public) == 0:
        raise MastError("only skycell super-mosaics here; no single-pointing HST imaging.")

    log(f"  MAST: {len(public)} public HST image observations in field")
    return public


def _filters_exposure(rows) -> dict[str, float]:
    """Filter name -> total exposure time across the given observation rows."""
    exp: dict[str, float] = collections.defaultdict(float)
    for f, t in zip(rows["filters"], rows["t_exptime"]):
        try:
            exp[str(f)] += float(t)
        except (TypeError, ValueError):
            exp[str(f)] += 0.0
    return exp


def _cluster_by_position(obs, tol_arcmin: float = 0.75) -> list[list[int]]:
    """Greedily group observation rows into pointings by sky position.

    A "footprint" is a cluster of observations whose centers fall within
    ``tol_arcmin`` of each other — i.e. the same Hubble pointing imaged in
    several filters/visits. Tight enough (~0.75') to keep adjacent mosaic
    tiles separate while holding one tile's dithered visits together.
    """
    ras = np.array(obs["s_ra"], dtype=float)
    decs = np.array(obs["s_dec"], dtype=float)
    coords = SkyCoord(ras * u.deg, decs * u.deg)

    clusters: list[list[int]] = []
    centers: list[SkyCoord] = []
    for i in range(len(obs)):
        placed = False
        for c, center in enumerate(centers):
            if coords[i].separation(center).arcmin <= tol_arcmin:
                clusters[c].append(i)
                placed = True
                break
        if not placed:
            clusters.append([i])
            centers.append(coords[i])
    return clusters


def _pick_rgb(available: dict[str, float]) -> tuple[list[str], bool, str]:
    """Choose up to three filters for R,G,B from those available in a footprint.

    ``available`` maps filter name -> total exposure time. Returns
    (filters, false_color, mapping); filters is length 3 (R,G,B) when a triple
    is possible, else length 1. Tiers, in order:

      1. clean broadband B/V/I            -> true-ish color
      2. narrowband emission lines        -> Hubble palette (false color)
      3. any three broadband, by spread   -> false color
      4. deepest single filter            -> grayscale

    Narrowband outranks tier 3 deliberately: an emission nebula imaged in
    Ha/OIII/SII has no broadband triple, and its line images make a far better
    picture than three arbitrarily-spread broadbands.
    """
    # Tier 1: fill each visual channel from its preference list.
    chosen: dict[str, str] = {}
    for channel, prefs in _CHANNEL_PREF.items():
        for filt in prefs:
            if filt in available:
                chosen[channel] = filt
                break
    if len(chosen) == 3:
        return [chosen["R"], chosen["G"], chosen["B"]], False, "broadband-bvi"

    # Tier 2: narrowband emission-line palette.
    narrow = _pick_narrowband(available)
    if narrow is not None:
        filters, mapping = narrow
        return filters, True, mapping

    # Tier 3: any broadband present, spread across the wavelength range.
    bb = sorted(
        (f for f in available if f in _BROADBAND),
        key=lambda f: _BROADBAND[f][1],
    )
    if len(bb) >= 3:
        return [bb[-1], bb[len(bb) // 2], bb[0]], True, "broadband-spread"

    # Tier 4: single band, deepest exposure (broadband preferred over a line).
    pool = bb or [f for f in available if f in _NARROWBAND]
    if pool:
        deepest = max(pool, key=lambda f: available[f])
        return [deepest], False, "single"

    raise MastError("no usable HST filters available in the best footprint.")


def choose_footprint(
    obs,
    target_coord: SkyCoord,
    forced_filter: Optional[str],
    forced_instrument: Optional[str],
    log: Callable[[str], None] = _echo,
):
    """Select the richest single-instrument pointing and its filter set.

    The triple MUST come from one instrument at one pointing — mixing
    instruments/pointings produces a misaligned speckle composite. Groups by
    (instrument, position cluster), then scores each group by, in order:
    channels filled, true-color over false, instrument quality, proximity to the
    target center (so it lands on the galaxy's iconic core, not an offset
    photometry field), then total exposure.

    Returns (footprint_obs_table, filters, false_color, center_coord).
    """
    if forced_instrument:
        keep = np.array(
            [forced_instrument.upper() in str(i).upper() for i in obs["instrument_name"]]
        )
        obs = obs[keep]
        if len(obs) == 0:
            raise MastError(f"no HST imaging from instrument '{forced_instrument}' here.")

    # Group by (instrument, proposal_id): the RGB triple must share one program
    # at one pointing so the per-filter image footprints actually overlap.
    # Clustering by center alone can merge two programs whose fields barely
    # intersect, leaving a reprojected channel empty over the cropped region.
    inst_arr = np.array([str(i) for i in obs["instrument_name"]])
    prop_arr = np.array([str(p) for p in obs["proposal_id"]])
    groups = sorted({(i, p) for i, p in zip(inst_arr, prop_arr)})
    best = None  # (score_tuple, rows, filters, false_color, center)

    for inst, prop in groups:
        sub = obs[(inst_arr == inst) & (prop_arr == prop)]
        quality = _INSTRUMENT_QUALITY.get(inst, 0)
        for idx in _cluster_by_position(sub):
            rows = sub[idx]
            exp = _filters_exposure(rows)
            if forced_filter:
                ff = forced_filter.upper()
                if exp.get(ff, 0.0) <= 0:
                    continue
                filters, false_color, mapping = [ff], False, "forced"
            else:
                try:
                    filters, false_color, mapping = _pick_rgb(exp)
                except MastError:
                    continue
            total_exp = sum(exp.get(f, 0.0) for f in filters)
            center = _cluster_center(rows)
            # Proximity to target, bucketed to the arcmin so it dominates only
            # meaningfully-different offsets and lets exposure break near-ties.
            sep = target_coord.separation(center).arcmin
            score = (
                len(filters),
                0 if false_color else 1,
                quality,
                -round(sep),
                total_exp,
            )
            if best is None or score > best[0]:
                best = (score, rows, filters, false_color, center, mapping)

    if best is None:
        raise MastError("no single-instrument footprint here has usable HST imaging.")

    _score, foot, filters, false_color, center, mapping = best
    inst = str(foot["instrument_name"][0])
    sep = target_coord.separation(center).arcmin
    lines = ""
    if mapping.startswith("narrowband"):
        lines = " [" + ", ".join(
            f"{_NARROWBAND[f][0]}->{c}" for f, c in zip(filters, "RGB")
            if f in _NARROWBAND
        ) + "]"
    log(
        f"  MAST: best footprint = {inst}, {len(foot)} obs, filters -> {filters}, "
        f"{sep:.1f}' from center, mapping={mapping}{lines}"
    )
    return foot, filters, false_color, center, mapping


def _cluster_center(rows) -> SkyCoord:
    ra = float(np.mean(np.array(rows["s_ra"], dtype=float)))
    dec = float(np.mean(np.array(rows["s_dec"], dtype=float)))
    return SkyCoord(ra * u.deg, dec * u.deg)


def _load_sci(path: Path) -> tuple[np.ndarray, Header]:
    """Load the science array + header from an HST drizzled product.

    Drizzled products keep the image in a 'SCI' extension (the primary HDU is
    an empty header). Falls back to the first 2D image extension.
    """
    with fits.open(path, memmap=True) as hdul:
        sci = None
        for hdu in hdul:
            if getattr(hdu, "name", "") == "SCI" and hdu.data is not None:
                sci = hdu
                break
        if sci is None:
            for hdu in hdul:
                if hdu.data is not None and getattr(hdu.data, "ndim", 0) == 2:
                    sci = hdu
                    break
        if sci is None:
            raise MastError(f"no 2D science image in {path.name}")
        data = np.asarray(sci.data, dtype=np.float32)
        header = sci.header.copy()
    if not (WCS(header).has_celestial):
        raise MastError(f"{path.name} has no celestial WCS; cannot align.")
    return data, header


def _target_margin(s_region, coord: SkyCoord) -> Optional[float]:
    """How far inside an observation's footprint ``coord`` sits, in arcmin.

    Distance to the nearest edge of the ``s_region`` polygon, negative when the
    coordinate is outside it. None if there is no polygon to read.
    """
    best = None
    for part in str(s_region).upper().split("POLYGON")[1:]:
        try:
            v = np.array(part.replace("ICRS", "").replace("J2000", "").split(), dtype=float)
        except ValueError:
            continue
        if v.size < 6 or v.size % 2:
            continue
        x = ((v[0::2] - coord.ra.deg + 180) % 360 - 180) * np.cos(coord.dec.radian) * 60
        y = (v[1::2] - coord.dec.deg) * 60
        x1, y1 = np.roll(x, -1), np.roll(y, -1)
        dx, dy = x1 - x, y1 - y
        len2 = dx * dx + dy * dy
        t = np.clip(-(x * dx + y * dy) / np.where(len2 > 0, len2, 1), 0, 1)
        dist = float(np.hypot(x + t * dx, y + t * dy).min())
        crossing = (y > 0) != (y1 > 0)
        xi = x - y * dx / np.where(dy != 0, dy, 1)
        inside = int((crossing & (xi > 0)).sum()) % 2 == 1
        margin = dist if inside else -dist
        best = margin if best is None else max(best, margin)
    return best


def _download_products(
    footprint_obs, filters: list[str], tmpdir: Path, cap_per_filter: int,
    log: Callable[[str], None] = _echo, target: Optional[SkyCoord] = None,
) -> dict[str, list[Path]]:
    """Download drizzled science products for each filter, capped per filter.

    Returns filter -> list of local FITS paths (deepest exposures first).
    """
    from astroquery.mast import Observations

    result: dict[str, list[Path]] = {}
    for filt in filters:
        mask = np.array([str(f).upper() == filt.upper() for f in footprint_obs["filters"]])
        rows = footprint_obs[mask]
        if len(rows) == 0:
            continue
        # Deepest exposures first, and prefer higher calib_level.
        order = np.lexsort((
            -np.array(rows["t_exptime"], dtype=float),
            -np.array(rows["calib_level"], dtype=int),
        ))
        rows = rows[order]

        try:
            products = Observations.get_product_list(rows)
            # Prefer DRC (CTE-corrected drizzle); fall back to DRZ. Never both —
            # they are the same field and would double the download for nothing.
            sci = Observations.filter_products(
                products, productType="SCIENCE", extension="fits",
                productSubGroupDescription=["DRC"],
            )
            if len(sci) == 0:
                sci = Observations.filter_products(
                    products, productType="SCIENCE", extension="fits",
                    productSubGroupDescription=["DRZ"],
                )
        except Exception as exc:
            raise MastError(f"failed to list products for {filt}: {exc}") from exc

        if len(sci) == 0:
            log(f"  MAST: {filt}: no drizzled science product; skipping")
            continue

        # Keep only single-pointing-sized products: exclude anything above the
        # size ceiling (multi-GB skycell/mosaic monsters) or named skycell. A
        # single ACS/WFC drc is ~215 MB; WFPC2/WFC3 drz are tens of MB.
        def _size(r):
            try:
                return int(r["size"])
            except (TypeError, ValueError, KeyError):
                return 0
        sane = [
            i for i in range(len(sci))
            if _size(sci[i]) <= _MAX_PRODUCT_BYTES
            and "skycell" not in str(sci[i]["productFilename"]).lower()
            and _product_matches_filter(str(sci[i]["productFilename"]), filt)
        ]
        if not sane:
            log(f"  MAST: {filt}: no filter-specific drizzled product; skipping")
            continue
        # One program often tiles a target with several overlapping visits, and
        # the biggest file may not contain the target at all. Prefer the visit
        # with the target furthest inside it (to the nearest quarter arcminute),
        # then the largest = most complete single-tile drc.
        margins: dict[str, int] = {}
        if target is not None and "s_region" in rows.colnames:
            for row in rows:
                margin = _target_margin(row["s_region"], target)
                if margin is not None:
                    margins[str(row["obs_id"])] = round(margin * 4)

        def _rank(i):
            r = sci[i]
            obs_id = str(r["obs_id"]) if "obs_id" in sci.colnames else ""
            return (margins.get(obs_id, 0), _size(r))

        order = sorted(sane, key=_rank, reverse=True)
        seen: set[str] = set()
        picks = []
        for i in order:
            r = sci[i]
            name = str(r["productFilename"])
            if name in seen:
                continue
            seen.add(name)
            picks.append(r)
            if len(picks) >= cap_per_filter:
                break

        paths: list[Path] = []
        for r in picks:
            try:
                manifest = Observations.download_products(
                    r, download_dir=str(tmpdir), cache=True
                )
            except Exception as exc:
                raise MastError(f"download failed for {filt}: {exc}") from exc
            for m in manifest:
                if str(m["Status"]).upper() != "COMPLETE":
                    raise MastError(
                        f"{filt}: download status {m['Status']} for {m['Local Path']}"
                    )
                p = Path(str(m["Local Path"]))
                if not p.exists() or p.stat().st_size == 0:
                    raise MastError(f"{filt}: downloaded file missing/empty: {p}")
                paths.append(p)
        mb = sum(p.stat().st_size for p in paths) / 1e6
        log(f"  MAST: {filt}: {len(paths)} product(s), {mb:.0f} MB")
        result[filt] = paths
    return result


def _fill_fraction(mask: np.ndarray) -> float:
    """Fraction of the exposed region's bounding box that is actually exposed.

    1.0 means the data fills its frame; ~0.5 is the classic tilted-diamond
    drizzle footprint with empty corners.
    """
    occupied = mask > 0.5
    if not occupied.any():
        return 0.0
    rows = np.where(occupied.any(axis=1))[0]
    cols = np.where(occupied.any(axis=0))[0]
    box = (rows[-1] - rows[0] + 1) * (cols[-1] - cols[0] + 1)
    return float(occupied.sum()) / float(box)


def _detector_angle(data: np.ndarray, probe_size: int = 400) -> float:
    """Rotation (deg) that makes the exposed detector rectangle axis-aligned.

    Drizzled products are resampled north-up, so a detector that sat at some
    position angle on the sky lands as a *tilted* rectangle with large empty
    corners — the WCS itself is north-up, so it can't tell us the tilt. Instead
    recover it from the geometry of the exposed region: search for the rotation
    that maximises how much of the bounding box is filled. Optimising fill
    directly also means the returned angle is already in ``ndimage.rotate``'s
    own convention, so there is no sign ambiguity at the call site.

    Searched on a downsampled mask for speed, then refined.
    """
    valid = (np.isfinite(data) & (data != 0.0)).astype(np.float32)
    step = max(1, int(max(valid.shape) / probe_size))
    small = valid[::step, ::step]
    if small.sum() < 50:
        return 0.0

    def fill_for(angle: float) -> float:
        if abs(angle) < 1e-6:
            rotated = small
        else:
            rotated = ndimage.rotate(
                small, angle, reshape=True, order=0, mode="constant",
                cval=0.0, prefilter=False,
            )
        return _fill_fraction(rotated)

    coarse = max(np.arange(-45.0, 45.0, 1.0), key=fill_for)
    fine = max(np.arange(coarse - 1.0, coarse + 1.001, 0.25), key=fill_for)
    return float(fine)


def _rotate_frame(data: np.ndarray, angle: float) -> np.ndarray:
    """Rotate one channel, leaving off-frame pixels as NaN for the later crop."""
    return ndimage.rotate(
        data, angle, reshape=True, order=1, mode="constant",
        cval=np.nan, prefilter=False,
    )


def _crop_to_valid(data: np.ndarray) -> tuple[slice, slice]:
    """Bounding box of the exposed region (drizzle fills unexposed with 0/NaN).

    Returns row/col slices. Trims the large empty drizzle border so the science
    field fills the frame and background stats aren't biased by the fill value.
    """
    valid = np.isfinite(data) & (data != 0.0)
    if not valid.any():
        return slice(None), slice(None)
    rows = np.where(valid.any(axis=1))[0]
    cols = np.where(valid.any(axis=0))[0]
    return slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1)


def _cropped_header(header: Header, rows: slice, cols: slice) -> Header:
    """``header`` adjusted for an image cropped to ``[rows, cols]``."""
    out = header.copy()
    out["CRPIX1"] = out["CRPIX1"] - (cols.start or 0)
    out["CRPIX2"] = out["CRPIX2"] - (rows.start or 0)
    return out


def _stack_filter(
    paths: list[Path], ref_header: Optional[Header]
) -> tuple[np.ndarray, Header]:
    """Load, align, and sigma-clip-combine one filter's exposures.

    The first product defines the reference grid for this filter (or the given
    ref_header, to align every filter onto a shared grid). Multiple products are
    reprojected onto that grid and combined with a sigma-clipped mean to reject
    residual cosmic rays / chip gaps. drizzled products are already CR-rejected;
    this only matters when a footprint yields several associations.
    """
    first_data, first_header = _load_sci(paths[0])
    target_header = ref_header if ref_header is not None else first_header
    target_wcs = WCS(target_header)
    shape = (int(target_header["NAXIS2"]), int(target_header["NAXIS1"]))

    layers = []
    for i, p in enumerate(paths):
        if i == 0:
            data, header = first_data, first_header
            if ref_header is None:
                # This product *is* the reference grid; reprojecting it onto
                # itself would only cost time and soften it.
                layers.append(data)
                continue
        else:
            data, header = _load_sci(p)
        reproj, _ = reproject_interp((data, WCS(header)), target_wcs, shape_out=shape)
        layers.append(np.asarray(reproj, dtype=np.float32))

    if len(layers) == 1:
        combined = layers[0]
    else:
        cube = np.ma.stack([np.ma.masked_invalid(l) for l in layers])
        clipped = sigma_clip(cube, sigma=3.0, axis=0, masked=True)
        combined = np.ma.mean(clipped, axis=0).filled(np.nan).astype(np.float32)
    return combined, target_header


def build_channels(
    coord: SkyCoord,
    radius_arcmin: float = 3.0,
    forced_filter: Optional[str] = None,
    forced_instrument: Optional[str] = None,
    cap_per_filter: int = 1,
    frame: str = "detector",
    tmpdir: Optional[Path] = None,
    log: Callable[[str], None] = _echo,
):
    """Full MAST pipeline: coord -> aligned HST channels + provenance metadata.

    Returns (channels, meta):
      channels: list of (data, header, label) tuples. Length 3 in R,G,B order
        for color, or length 1 for single-band. Every channel is already on the
        R channel's pixel grid (ready for compositing) and cropped to the
        exposed field.
      meta: provenance dict (footprint center, per-filter products, stacking).
    """
    import tempfile

    if tmpdir is None:
        tmpdir = Path(tempfile.gettempdir()) / "skyrender_mast"
    tmpdir = Path(tmpdir)
    tmpdir.mkdir(parents=True, exist_ok=True)

    obs = query_hst(coord, radius_arcmin, log=log)
    footprint, filters, false_color, center, mapping = choose_footprint(
        obs, coord, forced_filter, forced_instrument, log=log
    )

    downloaded = _download_products(
        footprint, filters, tmpdir, cap_per_filter, log=log, target=coord
    )
    filters = [f for f in filters if f in downloaded]  # drop any that yielded nothing
    if not filters:
        raise MastError("no science products could be downloaded for this footprint.")

    # Reference grid = the R channel (first filter). Align every filter to it.
    ref_header: Optional[Header] = None
    channels = []
    stack_counts = {}
    for i, filt in enumerate(filters):
        combined, header = _stack_filter(downloaded[filt], ref_header)
        if ref_header is None:
            ref_header = header
        stack_counts[filt] = len(downloaded[filt])
        channels.append((combined, header, filt))

    # Framing. "sky" keeps the drizzle grid (north-up, tilted footprint, empty
    # corners); "detector" rotates back to the detector's own orientation so the
    # exposure fills the frame. One angle from the reference channel, applied to
    # all of them, so the channels stay registered with each other.
    rotation_deg = 0.0
    fill_before = _fill_fraction(
        (np.isfinite(channels[0][0]) & (channels[0][0] != 0.0)).astype(np.float32)
    )
    if frame == "detector":
        rotation_deg = _detector_angle(channels[0][0])
        if abs(rotation_deg) > 0.05:
            channels = [
                (_rotate_frame(d, rotation_deg), h, lbl) for (d, h, lbl) in channels
            ]

    # Crop all channels to the reference field's exposed bounding box.
    ref_data = channels[0][0]
    rsl, csl = _crop_to_valid(ref_data)
    if frame == "sky":
        channels = [(d, _cropped_header(h, rsl, csl), lbl) for (d, h, lbl) in channels]
    channels = [(d[rsl, csl], h, lbl) for (d, h, lbl) in channels]

    cropped_ref = channels[0][0]
    fill_after = _fill_fraction(
        (np.isfinite(cropped_ref) & (cropped_ref != 0.0)).astype(np.float32)
    )
    log(
        f"  MAST: frame={frame}"
        + (f", rotated {rotation_deg:+.2f} deg" if rotation_deg else "")
        + f", frame fill {fill_before:.0%} -> {fill_after:.0%}"
    )

    instruments = sorted({str(i) for i in footprint["instrument_name"]})
    programs = sorted({str(p) for p in footprint["proposal_id"]})
    obs_ids = [str(o) for o in footprint["obs_id"]]

    meta = {
        "source": "MAST/HST",
        "footprint_center": {"ra_deg": center.ra.deg, "dec_deg": center.dec.deg},
        "instruments": instruments,
        "proposal_ids": programs,
        "filters_rgb": filters,
        "false_color": false_color,
        "palette_mapping": mapping,
        "emission_lines_rgb": (
            {c: _NARROWBAND[f][0] for f, c in zip(filters, "RGB") if f in _NARROWBAND}
            if mapping.startswith("narrowband") else None
        ),
        "single_band": len(filters) == 1,
        "stack_counts": stack_counts,
        "n_obs_in_footprint": int(len(footprint)),
        "selection": (
            "forced" if (forced_filter or forced_instrument) else "auto-heuristic"
        ),
        "frame": frame,
        "frame_rotation_deg": rotation_deg,
        "frame_fill_fraction": round(fill_after, 4),
        "wcs_valid_for_pixels": frame == "sky",
        "mast_obs_ids": obs_ids[:40],
        "provenance_note": (
            "Drizzled (calib_level>=2) HST science products, MAST-combined per "
            "association; co-located products sigma-clip-stacked. Single deep "
            "footprint, not a full-galaxy mosaic."
        ),
    }
    return channels, meta
