"""MAST / JWST fetch: a resolved coordinate -> aligned infrared filter channels.

Same archive as ``mast.py`` (Hubble), with one difference that shapes the whole
module: JWST mosaics are enormous. A single NIRCam filter of the Eagle Nebula
is a 5.4 GB file, so "download it, then open it" is not an option. Instead the
science image is read straight out of the public file with HTTP range requests
(MAST mirrors public JWST data on S3, which honours them) and block-averaged
down to the output size while it streams. The error/weight/variance planes,
which are most of the file, are never transferred, and nothing touches disk.
"""

from __future__ import annotations

import math
import re
import warnings
from typing import Callable, Optional
from urllib.parse import quote

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.fits import Header
from astropy.wcs import WCS, FITSFixedWarning
from reproject import reproject_interp
from scipy import ndimage

from skyrender import mast as mast_mod
from skyrender import render
from skyrender.mast import MastError


S3_ROOT = "https://stpubdata.s3.amazonaws.com"
PATH_LOOKUP_URL = "https://mast.stsci.edu/api/v0.1/path_lookup/"
MAST_DOWNLOAD_URL = "https://mast.stsci.edu/api/v0.1/Download/file"

# MAST instrument_name -> preference. NIRCam (0.6-5 microns) is sharp and full of
# stars; MIRI (5-28 microns) sees mostly dust. Other imagers are left out.
INSTRUMENTS = {"NIRCAM/IMAGE": 2, "MIRI/IMAGE": 1}

# JWST filter names carry their wavelength: F200W is 2.00 microns, F2550W 25.5.
_FILTER_NAME = re.compile(r"^F(\d{3,4})(W2|W|M|N|C)?$")
# Wide and medium bands. Narrowband, coronagraphic and the double-wide W2
# filters are only used when asked for by name.
_AUTO_KINDS = {"W", "M"}

_BLOCK = 2880
_TIMEOUT = 60


def _echo(_msg: str) -> None:  # default no-op logger
    pass


def wavelength_microns(filt: str) -> Optional[float]:
    m = _FILTER_NAME.match(filt.upper())
    return int(m.group(1)) / 100.0 if m else None


def _auto_usable(filt: str) -> bool:
    m = _FILTER_NAME.match(filt.upper())
    return bool(m) and m.group(2) in _AUTO_KINDS


def pick_filters(available) -> tuple[list[str], str]:
    """Choose filters for R,G,B: longest, the one nearest the middle, shortest.

    "Middle" is measured in log wavelength, so 0.9 / 2.0 / 4.4 microns is evenly
    spaced. Returns (filters, mapping); one filter when there aren't three.
    """
    usable = sorted(
        {f.upper() for f in available if _auto_usable(f)}, key=wavelength_microns
    )
    if not usable:
        raise MastError("no usable JWST filters in this pointing.")
    if len(usable) < 3:
        return [usable[len(usable) // 2]], "single"
    blue, red = usable[0], usable[-1]
    middle = math.sqrt(wavelength_microns(blue) * wavelength_microns(red))
    green = min(
        usable[1:-1], key=lambda f: abs(math.log(wavelength_microns(f) / middle))
    )
    return [red, green, blue], "infrared-spread"


def query_jwst(
    coord: SkyCoord, radius_arcmin: float, log: Callable[[str], None] = _echo
):
    """Cone-search MAST for public, fully combined (level 3) JWST images."""
    from astroquery.mast import Observations

    try:
        obs = Observations.query_criteria(
            coordinates=coord,
            radius=radius_arcmin * u.arcmin,
            obs_collection="JWST",
            dataproduct_type="image",
            calib_level=3,
        )
    except Exception as exc:  # network, service error
        raise MastError(f"MAST query failed: {exc}") from exc

    if obs is None or len(obs) == 0:
        raise MastError("no JWST imaging at this position.")

    public = obs[obs["dataRights"] == "PUBLIC"]
    if len(public) == 0:
        raise MastError("JWST imaging exists here but all of it is still proprietary.")

    keep = np.array([
        str(i).upper() in INSTRUMENTS and str(url).endswith("_i2d.fits")
        for i, url in zip(public["instrument_name"], public["dataURL"])
    ], dtype=bool)
    keep &= np.isfinite(np.array(public["s_ra"], dtype=float))
    keep &= np.isfinite(np.array(public["s_dec"], dtype=float))
    public = public[keep]
    if len(public) == 0:
        raise MastError("no combined NIRCam or MIRI images here.")

    log(f"  MAST: {len(public)} public JWST images in field")
    return public


def choose_footprint(
    obs,
    target_coord: SkyCoord,
    forced_filter: Optional[str],
    forced_instrument: Optional[str],
    log: Callable[[str], None] = _echo,
):
    """Pick one instrument, one program, one pointing, and its filters.

    Scored by: a full colour set, then closeness to the target, then NIRCam over
    MIRI, then exposure time. Returns (rows, filters, mapping, center).
    """
    if forced_instrument:
        keep = np.array(
            [forced_instrument.upper() in str(i).upper() for i in obs["instrument_name"]],
            dtype=bool,
        )
        obs = obs[keep]
        if len(obs) == 0:
            raise MastError(f"no JWST imaging from instrument '{forced_instrument}' here.")

    inst_arr = np.array([str(i).upper() for i in obs["instrument_name"]])
    prop_arr = np.array([str(p) for p in obs["proposal_id"]])
    best = None

    for inst, prop in sorted(set(zip(inst_arr, prop_arr))):
        sub = obs[(inst_arr == inst) & (prop_arr == prop)]
        for idx in mast_mod._cluster_by_position(sub):
            rows = sub[idx]
            exp = mast_mod._filters_exposure(rows)
            if forced_filter:
                ff = forced_filter.upper()
                if ff not in exp:
                    continue
                filters, mapping = [ff], "forced"
            else:
                try:
                    filters, mapping = pick_filters(exp)
                except MastError:
                    continue
            center = mast_mod._cluster_center(rows)
            score = (
                len(filters),
                -round(target_coord.separation(center).arcmin),
                INSTRUMENTS.get(inst, 0),
                sum(exp.get(f, 0.0) for f in filters),
            )
            if best is None or score > best[0]:
                best = (score, rows, filters, mapping, center)

    if best is None:
        if forced_filter:
            raise MastError(f"no JWST image in filter {forced_filter.upper()} here.")
        raise MastError("no single JWST pointing here has usable filters.")

    _score, rows, filters, mapping, center = best
    log(
        f"  MAST: best pointing = {rows['instrument_name'][0]}, program "
        f"{rows['proposal_id'][0]}, filters -> {filters}, "
        f"{target_coord.separation(center).arcmin:.1f}' from center, mapping={mapping}"
    )
    return rows, filters, mapping, center


def pick_files(rows, filters: list[str]) -> dict[str, str]:
    """Filter -> MAST URI, taking as many filters as possible from one visit.

    A program often revisits the same spot at a different roll angle. Choosing
    the deepest file per filter independently can pair two visits whose frames
    only partly overlap, so the visit that has the most of the wanted filters
    wins first; exposure time breaks ties and fills in anything it lacks.
    """
    visits = [str(o).split("_")[0] for o in rows["obs_id"]]
    names = [str(f).upper() for f in rows["filters"]]
    times = np.array(rows["t_exptime"], dtype=float)

    def rank(visit):
        mine = [i for i, v in enumerate(visits) if v == visit and names[i] in filters]
        return len({names[i] for i in mine}), float(times[mine].sum())

    home = max(sorted(set(visits)), key=rank)
    out = {}
    for filt in filters:
        candidates = [i for i, n in enumerate(names) if n == filt]
        best = max(candidates, key=lambda i: (visits[i] == home, times[i]))
        out[filt] = str(rows["dataURL"][best])
    return out


def file_url(data_uri: str) -> str:
    """Public URL for a MAST product: the S3 copy if there is one (~15x faster)."""
    try:
        resp = requests.get(PATH_LOOKUP_URL, params={"uri": data_uri}, timeout=_TIMEOUT)
        resp.raise_for_status()
        path = resp.json()[data_uri].get("path")
    except (requests.RequestException, ValueError, KeyError):
        path = None
    if path:
        return S3_ROOT + path
    return f"{MAST_DOWNLOAD_URL}?uri={quote(data_uri, safe='')}"


def _get_range(url: str, start: int, stop: int, stream: bool = False):
    """GET bytes [start, stop) of url, insisting on a real partial response."""
    try:
        resp = requests.get(
            url,
            headers={"Range": f"bytes={start}-{stop - 1}"},
            timeout=_TIMEOUT,
            stream=stream,
        )
        resp.raise_for_status()
    except requests.RequestException as exc:
        raise MastError(f"could not read JWST file: {exc}") from exc
    if resp.status_code != 206:
        resp.close()
        raise MastError(
            f"server ignored a partial-read request (HTTP {resp.status_code}); "
            "refusing to download a multi-GB file."
        )
    return resp


def _read_header(url: str, offset: int) -> tuple[Header, int]:
    """Read the FITS header starting at byte ``offset``. Returns (header, data_offset)."""
    raw = b""
    while True:
        chunk = _get_range(url, offset + len(raw), offset + len(raw) + 16 * _BLOCK).content
        if not chunk:
            raise MastError("truncated FITS header in JWST file.")
        start = len(raw)
        raw += chunk
        for card in range(start, len(raw) - 79, 80):
            if raw[card:card + 8] == b"END     ":
                length = math.ceil((card + 80) / _BLOCK) * _BLOCK
                header = Header.fromstring(raw[:card + 80].decode("ascii"))
                return header, offset + length


def _data_bytes(header: Header) -> int:
    naxis = header.get("NAXIS", 0)
    if naxis == 0:
        return 0
    n = abs(header["BITPIX"]) // 8
    for i in range(1, naxis + 1):
        n *= header[f"NAXIS{i}"]
    n += header.get("PCOUNT", 0)
    return math.ceil(n / _BLOCK) * _BLOCK


def _find_sci(url: str) -> tuple[Header, int]:
    offset = 0
    for _ in range(12):
        header, data_offset = _read_header(url, offset)
        if str(header.get("EXTNAME", "")).strip() == "SCI":
            return header, data_offset
        offset = data_offset + _data_bytes(header)
    raise MastError("no SCI image in JWST file.")


def bin_rows(rows: np.ndarray, factor: int) -> np.ndarray:
    """Average a (factor, width) strip of pixels into one output row.

    Zero and NaN both mean "no data" in an i2d mosaic and are left out of the
    average; a block that is less than a quarter covered comes back NaN.
    """
    height, width = rows.shape
    out_w = math.ceil(width / factor)
    valid = np.isfinite(rows) & (rows != 0.0)
    pad = out_w * factor - width
    values = np.pad(np.where(valid, rows, 0.0), ((0, 0), (0, pad)))
    valid = np.pad(valid, ((0, 0), (0, pad)))
    total = values.reshape(height, out_w, factor).sum(axis=(0, 2), dtype=np.float64)
    count = valid.reshape(height, out_w, factor).sum(axis=(0, 2))
    out = np.full(out_w, np.nan, dtype=np.float32)
    ok = count >= max(1, factor * factor // 4)
    out[ok] = total[ok] / count[ok]
    return out


def binned_header(header: Header, factor: int, shape: tuple[int, int]) -> Header:
    """Celestial WCS header for ``header``'s image after factor x factor binning."""
    out = WCS(header).celestial.to_header()
    for axis in (1, 2):
        out[f"CRPIX{axis}"] = (out[f"CRPIX{axis}"] - 0.5) / factor + 0.5
        out[f"CDELT{axis}"] = out.get(f"CDELT{axis}", 1.0) * factor
    out["NAXIS1"] = shape[1]
    out["NAXIS2"] = shape[0]
    return out


def read_sci_binned(url: str, max_side: int, retries: int = 3):
    """Stream a JWST mosaic's science image, shrunk to at most ``max_side`` px.

    Returns (data float32 with NaN gaps, header, megabytes transferred). Memory
    use is one strip of rows plus the small output, whatever the file size.
    """
    header, data_offset = _find_sci(url)
    if header.get("BITPIX") != -32 or header.get("NAXIS") != 2:
        raise MastError("unexpected JWST science image format.")
    nx, ny = header["NAXIS1"], header["NAXIS2"]
    factor = max(1, math.ceil(max(nx, ny) / max_side))
    out = np.full((math.ceil(ny / factor), math.ceil(nx / factor)), np.nan, np.float32)

    row_bytes = nx * 4
    total = row_bytes * ny
    done_rows = 0
    failures = 0
    while done_rows < ny:
        buf = bytearray()
        try:
            resp = _get_range(
                url, data_offset + done_rows * row_bytes, data_offset + total, stream=True
            )
            with resp:
                for chunk in resp.iter_content(chunk_size=1 << 20):
                    buf += chunk
                    while done_rows < ny:
                        take = min(factor, ny - done_rows)
                        need = take * row_bytes
                        if len(buf) < need:
                            break
                        strip = np.frombuffer(bytes(buf[:need]), dtype=">f4")
                        out[done_rows // factor] = bin_rows(
                            strip.reshape(take, nx).astype(np.float32), factor
                        )
                        del buf[:need]
                        done_rows += take
            if done_rows < ny:
                raise MastError("JWST file read ended early.")
        except (MastError, requests.RequestException) as exc:
            # Resume from the last completed strip.
            failures += 1
            if failures > retries:
                raise MastError(f"could not finish reading JWST file: {exc}") from exc

    return out, binned_header(header, factor, out.shape), total / 1e6


def build_channels(
    coord: SkyCoord,
    radius_arcmin: float = 3.0,
    forced_filter: Optional[str] = None,
    forced_instrument: Optional[str] = None,
    max_side: int = 2048,
    frame: str = "detector",
    log: Callable[[str], None] = _echo,
):
    """Full JWST pipeline: coord -> aligned channels + provenance metadata.

    Returns (channels, meta) in the same shape as ``mast.build_channels``:
    (data, header, filter) tuples in R,G,B order, or one tuple for single band.
    """
    with warnings.catch_warnings():
        # astropy announces every date keyword it fills in from JWST headers.
        warnings.simplefilter("ignore", FITSFixedWarning)
        return _build_channels(
            coord, radius_arcmin, forced_filter, forced_instrument, max_side, frame, log
        )


def _build_channels(
    coord, radius_arcmin, forced_filter, forced_instrument, max_side, frame, log
):
    obs = query_jwst(coord, radius_arcmin, log=log)
    rows, filters, mapping, center = choose_footprint(
        obs, coord, forced_filter, forced_instrument, log=log
    )

    channels = []
    files = pick_files(rows, filters)
    ref_header: Optional[Header] = None
    for filt in filters:
        uri = files[filt]
        log(f"  MAST: {filt}: reading {uri.rsplit('/', 1)[-1]} ...")
        data, header, mb = read_sci_binned(file_url(uri), max_side)
        log(f"  MAST: {filt}: {mb:.0f} MB streamed -> {data.shape[1]}x{data.shape[0]} px")
        if ref_header is None:
            ref_header = header
        else:
            shape = (ref_header["NAXIS2"], ref_header["NAXIS1"])
            data, _ = reproject_interp((data, WCS(header)), WCS(ref_header), shape_out=shape)
            data = np.asarray(data, dtype=np.float32)
        channels.append((data, ref_header, filt))

    # Frame and crop on the sky every filter saw, not on any one filter.
    shared = np.logical_and.reduce([np.isfinite(d) for d, _h, _f in channels])
    if not shared.any():
        raise MastError("the JWST images for this pointing don't overlap.")

    rotation_deg = 0.0
    if frame == "detector":
        rotation_deg = mast_mod._detector_angle(np.where(shared, 1.0, np.nan))
        if abs(rotation_deg) > 0.05:
            channels = [
                (mast_mod._rotate_frame(d, rotation_deg), h, f) for d, h, f in channels
            ]
    shared = np.logical_and.reduce([np.isfinite(d) for d, _h, _f in channels])
    rsl, csl = mast_mod._crop_to_valid(np.where(shared, 1.0, np.nan))
    if frame == "sky":
        channels = [(d, mast_mod._cropped_header(h, rsl, csl), f) for d, h, f in channels]
    channels = [(d[rsl, csl], h, f) for d, h, f in channels]
    fill = mast_mod._fill_fraction(shared[rsl, csl].astype(np.float32))
    log(
        f"  MAST: frame={frame}"
        + (f", rotated {rotation_deg:+.2f} deg" if rotation_deg else "")
        + f", frame fill {fill:.0%}"
    )

    meta = {
        "source": "MAST/JWST",
        "footprint_center": {"ra_deg": center.ra.deg, "dec_deg": center.dec.deg},
        "instruments": sorted({str(i) for i in rows["instrument_name"]}),
        "proposal_ids": sorted({str(p) for p in rows["proposal_id"]}),
        "filters_rgb": filters,
        "wavelengths_microns": {f: wavelength_microns(f) for f in filters},
        "false_color": len(filters) == 3,
        "palette_mapping": mapping,
        "single_band": len(filters) == 1,
        "files": files,
        "max_side": max_side,
        "frame": frame,
        "frame_rotation_deg": rotation_deg,
        "frame_fill_fraction": round(fill, 4),
        "wcs_valid_for_pixels": False,
        "provenance_note": (
            "Level 3 JWST i2d mosaics from MAST, science plane block-averaged "
            "while streaming. Infrared; colors are assigned by wavelength."
        ),
    }
    return channels, meta


# Per-channel asinh clip points, as percentiles of each filter's valid pixels.
LO_PCT = 5.0
HI_PCT = 99.5


def to_image(channels):
    """Scale aligned channels for display.

    Returns (image, valid, per_channel). image is uint8 HxWx3 for three
    channels and a [0, 1] float array for one; valid marks the pixels every
    filter saw (saturated star cores count as seen).
    """
    scaled, per_channel = [], []
    # Outside the common area a color would be made of only one or two
    # channels, which shows up as colored slivers along the mosaic edges.
    common = None
    for data, _header, filt in channels:
        valid = np.isfinite(data) & (data != 0.0)
        if not valid.any():
            raise MastError(f"{filt} has no data in this frame.")
        lo, hi = (float(v) for v in np.percentile(data[valid], [LO_PCT, HI_PCT]))
        if not hi > lo:
            hi = lo + 1.0
        filled = np.where(valid, data, lo)
        holes = fill_saturated_holes(valid)
        filled[holes] = hi
        common = valid | holes if common is None else common & (valid | holes)
        scaled.append(
            render.normalize(filled, stretch="asinh", interval="manual", vmin=lo, vmax=hi)
        )
        per_channel.append({"filter": filt, "vmin": lo, "vmax": hi})

    if len(scaled) == 3:
        rgb = np.clip(np.stack(scaled, axis=-1) * 255.0, 0, 255).astype(np.uint8)
        rgb[~common] = 0
        return rgb, common, per_channel
    return scaled[0], common, per_channel


def fill_saturated_holes(valid: np.ndarray, max_fraction: float = 0.001) -> np.ndarray:
    """Mask of small NaN islands inside the image: saturated star cores.

    JWST leaves the centres of bright stars empty, which would render as black
    dots in the middle of the brightest things in the frame. Large gaps (module
    gaps, mosaic edges) are real missing sky and are not included.
    """
    holes = ndimage.binary_fill_holes(valid) & ~valid
    labels, n = ndimage.label(holes)
    if n == 0:
        return holes
    sizes = np.bincount(labels.ravel())
    small = sizes <= max(1, int(valid.size * max_fraction))
    small[0] = False
    return small[labels]
