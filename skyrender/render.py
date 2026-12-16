"""array -> normalized array -> PNG bytes.

Free of any network or filesystem concerns. Takes an array and
parameters, returns an image.
"""

from __future__ import annotations

import io
import math

import numpy as np
from astropy.visualization import (
    AsinhStretch,
    LinearStretch,
    LogStretch,
    ManualInterval,
    MinMaxInterval,
    PercentileInterval,
    PowerStretch,
    SinhStretch,
    SqrtStretch,
    ZScaleInterval,
)
from PIL import Image, ImageDraw, ImageFont

_STRETCHES = {
    "linear": LinearStretch,
    "sqrt": SqrtStretch,
    "log": LogStretch,
    "asinh": AsinhStretch,
    "sinh": SinhStretch,
    "power": PowerStretch,
}
_INTERVALS = {"minmax", "zscale", "percentile", "manual"}


def clean_data(data: np.ndarray) -> np.ndarray:
    """Replace NaN/inf in survey data with the array minimum.

    Must run before normalize() — the stretch/interval classes in
    astropy.visualization produce garbage on NaN/inf input.
    """
    finite = data[np.isfinite(data)]
    fill = float(finite.min()) if finite.size else 0.0
    return np.nan_to_num(data, nan=fill, posinf=fill, neginf=fill)


def normalize(
    data: np.ndarray,
    stretch: str,
    interval: str,
    percentile: float | None = None,
    vmin: float | None = None,
    vmax: float | None = None,
) -> np.ndarray:
    """Map raw astronomical data to a [0, 1] float array for display.

    Astronomical survey data has enormous dynamic range — a galaxy core
    can be thousands of times brighter than its outer arms. A naive
    linear map to display range yields a black frame with a few white
    dots. Two transformations fix this, applied in order:

      1. INTERVAL — decide which input values map to black and white.
         Clips outliers so the bright core stops dominating the range.
      2. STRETCH — reshape the distribution between those two limits.
         Non-linear curves pull faint detail up into visibility.

    Everything needed is in `astropy.visualization`. Relevant classes:

      Intervals:  MinMaxInterval, ZScaleInterval, PercentileInterval,
                  ManualInterval
      Stretches:  LinearStretch, SqrtStretch, LogStretch, AsinhStretch,
                  SinhStretch, PowerStretch
      Combined:   ImageNormalize  (takes an interval and a stretch,
                  returns a callable that maps data -> [0, 1])

    Args:
        data: 2D array from the FITS primary HDU. NaN/inf already
            cleaned upstream.
        stretch: one of linear, sqrt, log, asinh, sinh, power
        interval: one of minmax, zscale, percentile, manual
        percentile: used when interval == "percentile"
        vmin: lower bound, used when interval == "manual"
        vmax: upper bound, used when interval == "manual"

    Returns:
        2D float array in [0, 1], same shape as input.

    Raises:
        ValueError: on an unrecognized stretch or interval name.
    """
    if stretch not in _STRETCHES:
        raise ValueError(f"Unknown stretch '{stretch}'. Must be one of {sorted(_STRETCHES)}.")
    if interval not in _INTERVALS:
        raise ValueError(f"Unknown interval '{interval}'. Must be one of {sorted(_INTERVALS)}.")

    if interval == "minmax":
        interval_obj = MinMaxInterval()
    elif interval == "zscale":
        interval_obj = ZScaleInterval()
    elif interval == "percentile":
        if percentile is None:
            raise ValueError("percentile is required when interval='percentile'.")
        interval_obj = PercentileInterval(percentile)
    else:
        if vmin is None or vmax is None:
            raise ValueError("vmin and vmax are both required when interval='manual'.")
        interval_obj = ManualInterval(vmin, vmax)

    # PowerStretch's exponent has no CLI knob; 2.0 is the conventional default.
    stretch_obj = PowerStretch(2.0) if stretch == "power" else _STRETCHES[stretch]()

    scaled = interval_obj(data)
    return stretch_obj(scaled)


def interval_limits(
    values: np.ndarray, interval: str, percentile: float
) -> tuple[float, float]:
    """(vmin, vmax) that a named automatic interval picks for ``values``."""
    interval_obj = {
        "minmax": MinMaxInterval,
        "zscale": ZScaleInterval,
        "percentile": lambda: PercentileInterval(percentile),
    }[interval]()
    vmin, vmax = interval_obj.get_limits(values)
    return float(vmin), float(vmax)


def to_png_bytes(normalized: np.ndarray, invert: bool = False) -> bytes:
    """Convert a [0, 1] normalized array to PNG bytes.

    Flips vertically (FITS origin is bottom-left; PNG is top-left) and
    applies inversion if requested.
    """
    image = np.flipud(normalized)
    if invert:
        image = 1.0 - image
    image_u8 = np.clip(image * 255.0, 0, 255).astype(np.uint8)
    buf = io.BytesIO()
    Image.fromarray(image_u8, mode="L").save(buf, format="PNG")
    return buf.getvalue()


def to_png_bytes_rgb(rgb_u8: np.ndarray) -> bytes:
    """Convert a uint8 HxWx3 array to PNG bytes, flipping vertically."""
    image = np.flipud(rgb_u8)
    buf = io.BytesIO()
    Image.fromarray(image, mode="RGB").save(buf, format="PNG")
    return buf.getvalue()


def build_contact_sheet(
    cells: list[tuple[str, bytes]],
    columns: int = 4,
    cell_size: int = 256,
    label_height: int = 18,
) -> bytes:
    """Tile labeled PNGs into one contact-sheet PNG.

    Args:
        cells: (label, png_bytes) pairs, in row-major order.
        columns: cells per row.
        cell_size: thumbnails are downsampled to fit this square.
        label_height: strip below each cell reserved for its label.

    Returns:
        PNG bytes of the assembled sheet.
    """
    rows = math.ceil(len(cells) / columns)
    sheet = Image.new(
        "L", (columns * cell_size, rows * (cell_size + label_height)), color=255
    )
    draw = ImageDraw.Draw(sheet)
    font = ImageFont.load_default()

    for idx, (label, png_bytes) in enumerate(cells):
        row, col = divmod(idx, columns)
        thumb = Image.open(io.BytesIO(png_bytes)).convert("L")
        thumb.thumbnail((cell_size, cell_size))

        cell_x = col * cell_size
        cell_y = row * (cell_size + label_height)
        paste_x = cell_x + (cell_size - thumb.width) // 2
        paste_y = cell_y + (cell_size - thumb.height) // 2
        sheet.paste(thumb, (paste_x, paste_y))
        draw.text((cell_x + 4, cell_y + cell_size + 2), label, fill=0, font=font)

    buf = io.BytesIO()
    sheet.save(buf, format="PNG")
    return buf.getvalue()
