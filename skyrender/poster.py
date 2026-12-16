"""Multiwavelength poster: one target, six wavelengths, one image.

Each panel has an ordered list of HiPS candidates. The first one that covers
the target is used, so a survey with a partial footprint (Chandra, LOFAR) can
lead with a wider-coverage backup behind it. A panel where nothing works is
drawn as a labelled empty tile; one missing wavelength shouldn't cost the
other five.
"""

from __future__ import annotations

import io
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Optional

import numpy as np
from astropy.coordinates import SkyCoord
from PIL import Image, ImageDraw, ImageFont

from skyrender import hips as hips_mod
from skyrender.fetch import FetchError, ServiceError


@dataclass(frozen=True)
class Source:
    hips_id: str
    instrument: str
    wavelength: str


@dataclass(frozen=True)
class Band:
    name: str
    tint: tuple[int, int, int]  # used only when the HiPS is science pixels
    sources: tuple[Source, ...]


# Short to long wavelength. Order within a band is preference; the leading
# choices were picked by looking at every candidate on M51.
BANDS = (
    Band("X-ray", (90, 150, 255), (
        Source("cxc.harvard.edu/P/cda/hips/allsky/rgb", "Chandra", "0.2-2.5 nm"),
        Source("CDS/P/RASS", "ROSAT", "0.5-12 nm"),
    )),
    Band("Ultraviolet", (170, 120, 255), (
        Source("CDS/P/GALEXGR6_7/color", "GALEX", "150-230 nm"),
        Source("CDS/P/GALEXGR6_7/NUV", "GALEX", "230 nm"),
    )),
    Band("Visible", (255, 255, 255), (
        Source("CDS/P/DSS2/color", "DSS2", "400-700 nm"),
    )),
    Band("Near infrared", (255, 190, 140), (
        Source("CDS/P/2MASS/color", "2MASS", "1.2-2.2 microns"),
    )),
    Band("Mid infrared", (255, 120, 40), (
        Source("CDS/P/allWISE/W3", "WISE", "12 microns"),
    )),
    Band("Radio", (70, 230, 150), (
        Source("astron.nl/P/lotss_dr2_high", "LOFAR", "2 m"),
        Source("CDS/P/NVSS", "VLA (NVSS)", "21 cm"),
        Source("CDS/P/SUMSS", "MOST (SUMSS)", "36 cm"),
    )),
)


@dataclass
class Panel:
    band: Band
    image: Optional[np.ndarray]  # HxWx3 uint8, FITS row order; None if unavailable
    source: Optional[Source]
    problem: Optional[str] = None


def colorize(data: np.ndarray, tint: tuple[int, int, int]) -> np.ndarray:
    """Science pixels -> uint8 RGB on a black -> tint -> white ramp.

    Limits come from covered pixels only. asinh lifts faint arms and halos
    without flattening the core.
    """
    finite = data[np.isfinite(data)]
    lo, hi = np.percentile(finite, [30, 99.5])
    if not hi > lo:
        lo, hi = finite.min(), finite.max()
    t = np.clip((np.nan_to_num(data, nan=lo) - lo) / (hi - lo), 0, 1)
    t = np.arcsinh(t * 10) / np.arcsinh(10)

    knee = 0.7
    mid = np.asarray(tint, dtype=float)
    low = (t / knee)[..., None] * mid
    high = mid + ((t - knee) / (1 - knee))[..., None] * (255 - mid)
    return np.where((t < knee)[..., None], low, high).clip(0, 255).astype(np.uint8)


def _covers_target(data: np.ndarray) -> bool:
    """Is the middle of the frame, where the target is, mostly covered?"""
    h, w = data.shape[:2]
    middle = data[h * 3 // 8 : h * 5 // 8, w * 3 // 8 : w * 5 // 8]
    if data.ndim == 3:
        # A finished colour image is legitimately black in places (an X-ray
        # sky mostly is), and fetch_hips already rejects an all-black frame.
        return True
    return float(np.isfinite(middle).mean()) >= 0.5


def fetch_panel(coord: SkyCoord, band: Band, size_arcmin: float, pixels: int) -> Panel:
    service_failed = False
    for source in band.sources:
        try:
            data, _header = hips_mod.fetch_hips(
                coord, source.hips_id, size_arcmin, pixels, timeout=60.0
            )
        except ServiceError:
            service_failed = True
            continue
        except FetchError:
            continue
        if not _covers_target(data):
            continue
        image = data if data.ndim == 3 else colorize(data, band.tint)
        return Panel(band, image, source)
    problem = "Couldn't load, try again" if service_failed else "No survey data here"
    return Panel(band, None, None, problem)


def fetch_panels(coord: SkyCoord, size_arcmin: float, pixels: int) -> list[Panel]:
    with ThreadPoolExecutor(max_workers=len(BANDS)) as pool:
        return list(
            pool.map(lambda band: fetch_panel(coord, band, size_arcmin, pixels), BANDS)
        )


def compose(
    panels: list[Panel], title: str, subtitle: str, pixels: int, columns: int = 3
) -> bytes:
    """Lay the panels out under a title and return PNG bytes."""
    unit = pixels / 600
    gap = round(16 * unit)
    header = round(130 * unit)
    caption = round(78 * unit)
    footer = round(46 * unit)
    rows = -(-len(panels) // columns)

    def font(size: int):
        return ImageFont.load_default(size=max(8, round(size * unit)))

    width = columns * pixels + (columns + 1) * gap
    height = header + rows * (pixels + caption) + footer
    sheet = Image.new("RGB", (width, height), (8, 9, 14))
    draw = ImageDraw.Draw(sheet)

    draw.text(
        (width / 2, 58 * unit), title, font=font(60), fill=(245, 245, 250), anchor="mm"
    )
    draw.text(
        (width / 2, 108 * unit), subtitle, font=font(24), fill=(140, 145, 160), anchor="mm"
    )

    for i, panel in enumerate(panels):
        row, col = divmod(i, columns)
        x = gap + col * (pixels + gap)
        y = header + row * (pixels + caption)
        if panel.image is None:
            draw.rectangle(
                [x, y, x + pixels - 1, y + pixels - 1],
                fill=(16, 17, 24), outline=(48, 50, 62),
            )
            draw.text(
                (x + pixels / 2, y + pixels / 2), panel.problem or "",
                font=font(26), fill=(110, 115, 130), anchor="mm",
            )
        else:
            sheet.paste(Image.fromarray(np.flipud(panel.image)), (x, y))
        draw.text(
            (x + pixels / 2, y + pixels + 26 * unit), panel.band.name,
            font=font(32), fill=(235, 235, 242), anchor="mm",
        )
        if panel.source is not None:
            draw.text(
                (x + pixels / 2, y + pixels + 58 * unit),
                f"{panel.source.instrument}  ·  {panel.source.wavelength}",
                font=font(21), fill=(130, 135, 152), anchor="mm",
            )

    draw.text(
        (width / 2, height - 24 * unit), "Survey images via CDS hips2fits  ·  made with skyrender",
        font=font(18), fill=(90, 95, 110), anchor="mm",
    )

    buf = io.BytesIO()
    sheet.save(buf, format="PNG")
    return buf.getvalue()
