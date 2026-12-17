"""Zoom video: from a wide view of the sky into a target, ending on Hubble and JWST.

The whole trick is putting every image on the same tangent plane. Each layer
(a survey cutout at some field of view, a Hubble mosaic, a JWST mosaic) is a
north-up TAN image centred on the same sky position, so getting from any layer
to any video frame is just a scale and a rotation. A frame is drawn by
stacking the layers coarse to fine, each fading in as the camera gets close
enough for it to matter.

Arrays here are in FITS orientation (row 0 is south) until a finished frame is
flipped for the video.
"""

from __future__ import annotations

import math
import warnings
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.fits import Header
from astropy.wcs import WCS, FITSFixedWarning
from astropy.wcs.utils import proj_plane_pixel_scales
from PIL import Image, ImageDraw, ImageFont
from reproject import reproject_interp
from scipy import ndimage

from skyrender import hips as hips_mod
from skyrender.fetch import FetchError


START_WIDTH_DEG = 55.0
ASPECT = 16 / 9
DIAGONAL = math.hypot(1, 1 / ASPECT)  # frame diagonal as a multiple of its width

WIDE_HIPS = "CDS/P/Mellinger/color"  # the Milky Way; soft below ~10 degrees
DEEP_HIPS = "CDS/P/DSS2/color"
WIDE_UNTIL_DEG = 12.0

LAYER_PIXELS = 2560
TELESCOPE_PIXELS = 4000
# Longest side asked of JWST: enough that the closing shot is sharp at 1080p.
JWST_PIXELS = 4800
# A telescope layer covers this many closing-shot diagonals at most, so its
# pixels are spent on what ends up on screen.
TELESCOPE_EXTENT = 1.5
# How far in from its edge a telescope image takes to reach full opacity, as a
# fraction of the grid. Wide, so it emerges from the survey instead of landing
# on it as a rectangle.
TELESCOPE_FEATHER = 0.045
# The first DSS layers replace a differently colored and much brighter survey,
# so they get longer crossfades (in doublings of zoom) than the layers after
# them. Coarsest first. Shorter, and the sky visibly dims in half a second.
HANDOFF_RAMPS = (2.6, 2.4, 1.4)
# Survey frames brighter than this (mean, 0-1) get pulled down to it. DSS
# plates are burned out inside bright nebulae and would otherwise turn the last
# seconds before Hubble into flat orange.
EXPOSURE_TARGET = 0.34
MAX_EXPOSURE_GAMMA = 4.0
# How much the survey dims behind a telescope image once that image has arrived.
SURVEY_DIM = 0.8
# Where the video ends when neither telescope has seen the target.
SURVEY_ONLY_END_DEG = 0.3

NICKNAMES = {
    "pillars of creation": "18h18m51s -13d50m00s",
    "cosmic cliffs": "10h36m53s -58d37m40s",
    "stephan's quintet": "22h35m57.5s +33d57m36s",
    "stephans quintet": "22h35m57.5s +33d57m36s",
}

# Hand-picked closing shots, where "the largest rectangle both telescopes cover"
# is not the photograph everyone knows: (ra deg, dec deg, width arcmin, roll deg).
FRAMINGS = {
    "pillars of creation": (274.7160, -13.8322, 4.05, -45.0),
}


def _echo(_msg: str) -> None:
    pass


@dataclass
class Layer:
    """One north-up TAN image centred on the zoom point."""

    mips: list  # RGBA PIL images, each half the size of the one before
    scale: float  # degrees per pixel of mips[0]
    label: str
    ramp: float = 0.8  # doublings of zoom over which a survey layer fades in

    @property
    def extent(self) -> float:
        return self.scale * self.mips[0].width


def make_layer(rgb: np.ndarray, alpha: np.ndarray, scale: float, label: str) -> Layer:
    rgba = np.dstack([rgb, np.clip(alpha * 255, 0, 255).astype(np.uint8)])
    mips = [Image.fromarray(rgba, "RGBA")]
    while min(mips[-1].size) >= 512:
        mips.append(mips[-1].reduce(2))
    return Layer(mips, scale, label)


def feathered(valid: np.ndarray, width_px: float) -> np.ndarray:
    """Alpha that is 0 outside ``valid`` and eases up to 1 ``width_px`` inside it."""
    padded = np.pad(valid, 1)
    dist = ndimage.distance_transform_edt(padded)[1:-1, 1:-1]
    t = np.clip(dist / width_px, 0, 1)
    return (t * t * (3 - 2 * t)).astype(np.float32)


def tan_header(center: SkyCoord, pixels: int, scale_deg: float) -> Header:
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [center.icrs.ra.deg, center.icrs.dec.deg]
    w.wcs.crpix = [(pixels + 1) / 2, (pixels + 1) / 2]
    w.wcs.cdelt = [-scale_deg, scale_deg]
    header = w.to_header()
    header["NAXIS1"] = header["NAXIS2"] = pixels
    return header


# --- survey layers ----------------------------------------------------------


def survey_extents(end_width_deg: float) -> list[float]:
    """Sizes (degrees) of the square survey cutouts, each half the one before."""
    out = [START_WIDTH_DEG * DIAGONAL * 1.08]
    while out[-1] / 2 > end_width_deg * 0.9:
        out.append(out[-1] / 2)
    return out


def fetch_survey_layers(
    center: SkyCoord, end_width_deg: float, log: Callable[[str], None] = _echo
) -> list[Layer]:
    def one(extent: float):
        wide = extent > WIDE_UNTIL_DEG
        hips_id = WIDE_HIPS if wide else DEEP_HIPS
        # DSS plates are about 1 arcsecond; no point asking for much finer.
        pixels = int(min(LAYER_PIXELS, max(512, extent * 3600 / 0.7)))
        pixels -= pixels % 16
        for attempt in (1, 2, 3):
            try:
                rgb, header = hips_mod.fetch_hips(center, hips_id, extent * 30, pixels)
                break
            except FetchError as exc:
                if attempt == 3:
                    log(f"  skipped the {extent:.3g} degree layer: {exc}")
                    return None
        scale = float(proj_plane_pixel_scales(WCS(header).celestial)[0])
        alpha = feathered(np.ones(rgb.shape[:2], bool), rgb.shape[0] * 0.08)
        label = "The Milky Way" if wide else "Digitized Sky Survey"
        return make_layer(rgb, alpha, scale, label)

    extents = survey_extents(end_width_deg)
    log(f"Fetching {len(extents)} survey images, {extents[0]:.0f} degrees down to "
        f"{extents[-1] * 60:.0f} arcminutes...")
    with ThreadPoolExecutor(max_workers=4) as pool:
        layers = list(pool.map(one, extents))
    if layers[0] is None:
        raise FetchError("couldn't get the opening wide-field image; try again in a minute.")
    layers = [layer for layer in layers if layer is not None]
    deep = [x for x in layers if x.label != layers[0].label]
    for layer, ramp in zip(deep, HANDOFF_RAMPS):
        layer.ramp = ramp
    return layers


# --- Hubble / JWST ----------------------------------------------------------


@dataclass
class Telescope:
    """A finished color image from one telescope, with its own WCS."""

    rgb: np.ndarray  # HxWx3 uint8, FITS orientation
    valid: np.ndarray  # HxW bool
    header: Header
    label: str


def _bin(rgb: np.ndarray, valid: np.ndarray, header: Header, factor: int):
    from skyrender.jwst import binned_header

    if factor <= 1:
        return rgb.astype(np.float32), valid.astype(np.float32), header
    h, w = valid.shape
    h2, w2 = h // factor, w // factor
    cut = (slice(0, h2 * factor), slice(0, w2 * factor))
    cover = valid[cut].reshape(h2, factor, w2, factor).astype(np.float32)
    count = cover.sum(axis=(1, 3))
    weighted = rgb[cut].astype(np.float32).reshape(h2, factor, w2, factor, 3)
    total = (weighted * cover[..., None]).sum(axis=(1, 3))
    mean = total / np.maximum(count, 1)[..., None]
    return mean, count / factor**2, binned_header(header, factor, (h2, w2))


def project(scope: Telescope, center: SkyCoord, extent_deg: float, pixels: int):
    """Put a telescope image on the shared grid. Returns (rgb uint8, valid bool)."""
    scale = extent_deg / pixels
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        source_scale = float(proj_plane_pixel_scales(WCS(scope.header).celestial)[0])
        rgb, cover, header = _bin(
            scope.rgb, scope.valid, scope.header, int(scale / source_scale)
        )
        target = WCS(tan_header(center, pixels, scale))
        shape = (pixels, pixels)
        source = WCS(header).celestial
        planes = []
        for i in range(3):
            plane, _ = reproject_interp((rgb[..., i], source), target, shape_out=shape)
            planes.append(np.nan_to_num(plane))
        mask, _ = reproject_interp((cover, source), target, shape_out=shape)
    out = np.clip(np.stack(planes, axis=-1), 0, 255).astype(np.uint8)
    return out, np.nan_to_num(mask) > 0.95


def measure_shift(
    reference: np.ndarray, ref_valid: np.ndarray,
    moving: np.ndarray, mov_valid: np.ndarray, max_shift_px: float,
) -> tuple[int, int]:
    """(dy, dx) to shift ``moving`` so its stars land on ``reference``'s.

    Hubble's absolute pointing can be off by an arcsecond or more, which would
    show up as a jump during the crossfade. Returns (0, 0) if there is no
    confident answer within ``max_shift_px``.
    """
    both = ref_valid & mov_valid
    if both.sum() < 10_000:
        return 0, 0

    def stars(rgb):
        lum = rgb.astype(np.float32).mean(axis=2)
        high = lum - ndimage.gaussian_filter(lum, 4)
        high = np.clip(high, 0, None)
        high[~ndimage.binary_erosion(both, iterations=6)] = 0
        return high

    a, b = stars(reference), stars(moving)
    cross = np.fft.rfft2(a) * np.conj(np.fft.rfft2(b))
    corr = ndimage.gaussian_filter(np.fft.irfft2(cross, s=a.shape), 1.5, mode="wrap")
    corr = np.fft.fftshift(corr)
    cy, cx = corr.shape[0] // 2, corr.shape[1] // 2
    r = int(max_shift_px)
    window = corr[cy - r:cy + r + 1, cx - r:cx + r + 1]
    peak = np.unravel_index(int(np.argmax(window)), window.shape)
    if window[peak] <= corr.mean() + 6 * corr.std():
        return 0, 0
    return int(peak[0] - r), int(peak[1] - r)


def best_framing(mask: np.ndarray, aspect: float = ASPECT, fill: float = 0.985):
    """Largest ``aspect`` rectangle, at any roll, that sits inside ``mask``.

    Returns (row, col, width_px, roll_rad): the rectangle's centre and width in
    mask pixels, and the angle of its long axis. Searched by rotating the mask;
    the row/col index images are rotated with it, which is how the answer gets
    back into unrotated coordinates.
    """
    if not mask.any():
        raise ValueError("empty mask")
    step = max(1, max(mask.shape) // 320)
    small = mask[::step, ::step]
    rows, cols = np.mgrid[0:small.shape[0], 0:small.shape[1]].astype(np.float32)

    def fits_at(integral, w):
        h = max(1, int(round(w / aspect)))
        H, W = integral.shape[0] - 1, integral.shape[1] - 1
        if w > W or h > H:
            return None
        sums = (integral[h:, w:] - integral[:-h, w:] - integral[h:, :-w] + integral[:-h, :-w])
        ok = sums >= fill * w * h
        if not ok.any():
            return None
        ys, xs = np.nonzero(ok)
        # Of the placements that fit, take the most central.
        i = int(np.argmin((ys - ys.mean()) ** 2 + (xs - xs.mean()) ** 2))
        return ys[i] + h // 2, xs[i] + w // 2

    best = None
    for angle in range(-90, 90, 5):
        rot = ndimage.rotate(small.astype(np.float32), angle, order=0, reshape=True)
        integral = np.pad(rot.cumsum(0, dtype=np.float64).cumsum(1), ((1, 0), (1, 0)))
        lo, hi, found = 0, rot.shape[1], None
        while lo < hi:
            mid = (lo + hi + 1) // 2
            spot = fits_at(integral, mid)
            if spot is None:
                hi = mid - 1
            else:
                lo, found = mid, spot
        if found is None:
            continue
        score = (lo, -abs(angle))
        if best is None or score > best[0]:
            r_rows = ndimage.rotate(rows, angle, order=1, reshape=True, mode="nearest")
            r_cols = ndimage.rotate(cols, angle, order=1, reshape=True, mode="nearest")
            y, x = found
            k = max(1, lo // 4)
            x0, x1 = max(x - k, 0), min(x + k, rot.shape[1] - 1)
            roll = math.atan2(r_rows[y, x1] - r_rows[y, x0], r_cols[y, x1] - r_cols[y, x0])
            best = (score, r_rows[y, x], r_cols[y, x], lo, roll)

    if best is None:
        raise ValueError("no rectangle fits in the mask")
    _score, row, col, width, roll = best
    # A rectangle looks the same upside down; take the smaller turn.
    if roll > math.pi / 2:
        roll -= math.pi
    elif roll < -math.pi / 2:
        roll += math.pi
    return float(row) * step, float(col) * step, float(width) * step, roll


def build_telescope_layers(
    scopes: list[Telescope], log: Callable[[str], None] = _echo,
    framing: Optional[tuple[float, float, float, float]] = None,
):
    """Line the telescope images up and work out the closing shot.

    ``scopes`` is in playback order (Hubble before JWST). ``framing`` overrides
    the automatic closing shot (see ``FRAMINGS``). Returns
    (center, end_width_deg, roll_rad, layers).
    """
    # First pass on a provisional grid, to find where the images overlap.
    anchor = scopes[-1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        wcs = WCS(anchor.header).celestial
        h, w = anchor.valid.shape
        middle = wcs.pixel_to_world((w - 1) / 2, (h - 1) / 2)
        extent = float(proj_plane_pixel_scales(wcs)[0]) * math.hypot(h, w) * 1.05

    n = 1200
    masks = [project(s, middle, extent, n) for s in scopes]
    shared = masks[-1][1]
    if len(scopes) == 2:
        dy, dx = measure_shift(*masks[1], *masks[0], max_shift_px=6 / 3600 / (extent / n))
        moved = ndimage.shift(masks[0][1], (dy, dx), order=0)
        overlap = shared & moved
        if overlap.sum() > 0.05 * shared.sum():
            shared = overlap
        else:
            log(f"  {scopes[0].label} and {scopes[1].label} barely overlap here; "
                f"using {scopes[1].label} only.")
            scopes = scopes[1:]

    # Frame inside the feathered edge, or the closing shot would show it.
    feather_px = TELESCOPE_FEATHER * n * 0.8
    inside = ndimage.distance_transform_edt(np.pad(shared, 1))[1:-1, 1:-1] > feather_px
    row, col, width_px, roll = best_framing(inside if inside.any() else shared)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        center = WCS(tan_header(middle, n, extent / n)).pixel_to_world(col, row)
    end_width = width_px * extent / n
    if framing is not None:
        ra, dec, width_arcmin, roll_deg = framing
        center = SkyCoord(ra * u.deg, dec * u.deg)
        end_width, roll = width_arcmin / 60, math.radians(roll_deg)

    # Second pass: every telescope image on the final grid, centred on the shot.
    final_extent = min(
        extent + 2 * float(center.separation(middle).deg),
        end_width * DIAGONAL * TELESCOPE_EXTENT,
    )
    pixels = TELESCOPE_PIXELS
    projected = [project(s, center, final_extent, pixels) for s in scopes]
    layers = []
    for i, (scope, (rgb, valid)) in enumerate(zip(scopes, projected)):
        if i < len(scopes) - 1:
            ref_rgb, ref_valid = projected[-1]
            dy, dx = measure_shift(
                ref_rgb, ref_valid, rgb, valid,
                max_shift_px=6 / 3600 / (final_extent / pixels),
            )
            if dy or dx:
                log(f"  lined {scope.label} up with {scopes[-1].label} "
                    f"(nudged {math.hypot(dy, dx) * final_extent / pixels * 3600:.1f} arcsec)")
                rgb = ndimage.shift(rgb, (dy, dx, 0), order=0)
                valid = ndimage.shift(valid, (dy, dx), order=0)
        alpha = feathered(valid, pixels * TELESCOPE_FEATHER)
        layers.append(make_layer(rgb, alpha, final_extent / pixels, scope.label))
    return center, end_width, roll, layers


# --- camera -----------------------------------------------------------------


def smooth(t: float) -> float:
    t = min(1.0, max(0.0, t))
    return t * t * t * (t * (6 * t - 15) + 10)


# Fractions of the video at which each part ends.
T_OPEN = 0.06
T_ZOOM = 0.68
T_FIRST = 0.78
T_FADE = 0.88


@dataclass(frozen=True)
class Shot:
    width: float  # frame width, degrees
    roll: float  # radians
    crossfade: float  # 0 = first telescope, 1 = second


def shot_at(t: float, end_width: float, end_roll: float) -> Shot:
    """Where the camera is at time t in [0, 1]."""
    if t <= T_ZOOM:
        p = smooth((t - T_OPEN) / (T_ZOOM - T_OPEN))
        width = START_WIDTH_DEG * (end_width / START_WIDTH_DEG) ** p
        roll = end_roll * smooth((p - 0.55) / 0.45)
    else:
        # A slow push in for the rest, so the picture never freezes.
        width = end_width * (1 - 0.09 * smooth((t - T_ZOOM) / (1 - T_ZOOM)))
        roll = end_roll
    return Shot(width, roll, smooth((t - T_FIRST) / (T_FADE - T_FIRST)))


def survey_opacity(layer: Layer, width: float) -> float:
    return smooth(math.log2(1.5 * layer.extent / (width * DIAGONAL)) / layer.ramp)


def arrival_opacity(width: float, end_width: float) -> float:
    return smooth(math.log2(3.2 * end_width / width) / 1.4)


def draw_layer(
    canvas: Image.Image, layer: Layer, shot: Shot, opacity: float
) -> None:
    if opacity <= 0.004:
        return
    w, h = canvas.size
    ratio = shot.width / w / layer.scale  # layer pixels per frame pixel
    level = min(len(layer.mips) - 1, max(0, math.ceil(math.log2(ratio / 1.5))))
    image = layer.mips[level]
    k = ratio / 2**level
    a, b = k * math.cos(shot.roll), -k * math.sin(shot.roll)
    d, e = -b, a
    coeffs = (
        a, b, image.width / 2 - a * w / 2 - b * h / 2,
        d, e, image.height / 2 - d * w / 2 - e * h / 2,
    )
    placed = image.transform((w, h), Image.Transform.AFFINE, coeffs,
                             resample=Image.Resampling.BICUBIC)
    mask = placed.getchannel("A")
    if opacity < 0.999:
        mask = mask.point(lambda v: int(v * opacity + 0.5))
    canvas.paste(placed.convert("RGB"), (0, 0), mask)


def expose(image: Image.Image, dim: float = 0.0) -> Image.Image:
    """Darken an over-bright frame with a gamma curve, then dim it by ``dim``.

    The gamma comes from the frame's own mean brightness, which changes smoothly
    as the camera moves, so the correction does too. Dark frames are untouched.
    """
    lum = image.convert("L")
    mean = float(np.asarray(lum.reduce(max(1, image.width // 120))).mean()) / 255
    gamma = 1.0
    if mean > EXPOSURE_TARGET:
        gamma = MAX_EXPOSURE_GAMMA
        if mean < 1:
            gamma = min(gamma, math.log(EXPOSURE_TARGET) / math.log(mean))
    if gamma == 1.0 and dim <= 0:
        return image
    # One gain per luminance level, applied to all three channels alike, so
    # darkening doesn't shift the color.
    level = np.maximum(np.arange(256), 1) / 255
    gain = ((1 - dim) * level ** (gamma - 1)).astype(np.float32)
    out = np.asarray(image, dtype=np.float32) * gain[np.asarray(lum)][..., None]
    return Image.fromarray(np.clip(out + 0.5, 0, 255).astype(np.uint8), "RGB")


def describe_width(width_deg: float) -> str:
    if width_deg >= 1.5:
        return f"{width_deg:.0f} degrees across"
    arcmin = width_deg * 60
    if arcmin >= 9.5:
        return f"{arcmin:.0f} arcminutes across"
    return f"{arcmin:.1f} arcminutes across"


def render_frame(
    t: float, size: tuple[int, int], surveys: list[Layer], scopes: list[Layer],
    end_width: float, end_roll: float,
) -> Image.Image:
    shot = shot_at(t, end_width, end_roll)
    canvas = Image.new("RGB", size)
    label = surveys[0].label
    for i, layer in enumerate(surveys):
        opacity = 1.0 if i == 0 else survey_opacity(layer, shot.width)
        draw_layer(canvas, layer, shot, opacity)
        if opacity > 0.5:
            label = layer.label

    arrive = arrival_opacity(shot.width, end_width) if scopes else 0.0
    canvas = expose(canvas, SURVEY_DIM * arrive)
    if scopes:
        if len(scopes) == 2:
            draw_layer(canvas, scopes[0], shot, arrive * (1 - shot.crossfade))
            draw_layer(canvas, scopes[1], shot, shot.crossfade)
            if shot.crossfade > 0.5:
                label = scopes[1].label
            elif arrive > 0.5:
                label = scopes[0].label
        else:
            draw_layer(canvas, scopes[0], shot, arrive)
            if arrive > 0.5:
                label = scopes[0].label

    # FITS orientation -> screen orientation, then the caption on top.
    frame = canvas.transpose(Image.Transpose.FLIP_TOP_BOTTOM)
    draw = ImageDraw.Draw(frame)
    h = size[1]
    big, small = max(12, h // 30), max(9, h // 46)
    x, y = h // 24, h - h // 24 - big - small
    for text, px, fill in ((label, big, (255, 255, 255)),
                           (describe_width(shot.width), small, (175, 175, 175))):
        draw.text((x, y), text, font=ImageFont.load_default(px), fill=fill,
                  stroke_width=max(1, px // 12), stroke_fill=(0, 0, 0))
        y += int(px * 1.3)
    return frame


def write_video(
    path: Path, seconds: float, fps: int, size: tuple[int, int],
    surveys: list[Layer], scopes: list[Layer], end_width: float, end_roll: float,
    log: Callable[[str], None] = _echo,
) -> int:
    """Render every frame and encode an H.264 MP4. Returns the frame count."""
    import imageio_ffmpeg

    total = max(2, int(round(seconds * fps)))
    writer = imageio_ffmpeg.write_frames(
        str(path), size, fps=fps, codec="libx264", pix_fmt_out="yuv420p",
        macro_block_size=2, output_params=["-crf", "18", "-movflags", "+faststart"],
    )
    writer.send(None)
    completed = False
    try:
        next_report = 0.1
        for n in range(total):
            frame = render_frame(n / (total - 1), size, surveys, scopes, end_width, end_roll)
            writer.send(frame.tobytes())
            if (n + 1) / total >= next_report:
                log(f"  {int(100 * (n + 1) / total)}%")
                next_report += 0.1
        completed = True
    finally:
        writer.close()
        if not completed:
            path.unlink(missing_ok=True)
    return total
