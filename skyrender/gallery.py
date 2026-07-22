"""Gallery path construction and sidecar writing."""

from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from pathlib import Path

FITS_HEADER_KEYS = [
    "SURVEY",
    "NAXIS1",
    "NAXIS2",
    "CRVAL1",
    "CRVAL2",
    "CDELT1",
    "CDELT2",
    "CTYPE1",
    "CTYPE2",
    "BUNIT",
    "DATE-OBS",
    "TELESCOP",
    "INSTRUME",
]


def slugify(text: str) -> str:
    """Lowercase, strip spaces and punctuation."""
    text = re.sub(r"[^a-z0-9]+", "", text.strip().lower())
    return text or "x"


def build_paths(
    out_dir: Path,
    target: str,
    survey: str,
    stretch: str,
    interval: str,
    when: datetime,
) -> tuple[Path, Path]:
    """Return (png_path, json_path) for a render, creating parent dirs.

    Layout: gallery/YYYY-MM-DD/{target}_{survey}_{stretch}_{interval}_{HHMMSS}
    """
    date_dir = out_dir / when.strftime("%Y-%m-%d")
    date_dir.mkdir(parents=True, exist_ok=True)

    stem = "_".join(
        [
            slugify(target),
            slugify(survey),
            slugify(stretch),
            slugify(interval),
            when.strftime("%H%M%S"),
        ]
    )
    return date_dir / f"{stem}.png", date_dir / f"{stem}.json"


def build_sweep_dir(out_dir: Path, target: str, when: datetime) -> Path:
    """Return the dated sweep subfolder for a target/run, creating it.

    Layout: gallery/YYYY-MM-DD/{target}_sweep_{HHMMSS}/
    """
    date_dir = out_dir / when.strftime("%Y-%m-%d")
    sweep_dir = date_dir / f"{slugify(target)}_sweep_{when.strftime('%H%M%S')}"
    sweep_dir.mkdir(parents=True, exist_ok=True)
    return sweep_dir


def build_sweep_render_paths(
    sweep_dir: Path,
    target: str,
    survey: str,
    stretch: str,
    combo_label: str,
) -> tuple[Path, Path]:
    """Return (png_path, json_path) for one render inside a sweep folder.

    combo_label distinguishes interval variants sharing the same interval
    name (e.g. different percentile values), so filenames stay unique.
    """
    stem = "_".join(
        [slugify(target), slugify(survey), slugify(stretch), slugify(combo_label)]
    )
    return sweep_dir / f"{stem}.png", sweep_dir / f"{stem}.json"


def build_color_paths(
    out_dir: Path,
    target: str,
    palette: str,
    composite: str,
    when: datetime,
) -> tuple[Path, Path]:
    """Return (png_path, json_path) for a color render, creating parent dirs.

    Layout: gallery/YYYY-MM-DD/{target}_{palette}_{composite}_{HHMMSS}
    """
    date_dir = out_dir / when.strftime("%Y-%m-%d")
    date_dir.mkdir(parents=True, exist_ok=True)

    stem = "_".join(
        [
            slugify(target),
            slugify(palette),
            slugify(composite),
            when.strftime("%H%M%S"),
        ]
    )
    return date_dir / f"{stem}.png", date_dir / f"{stem}.json"


def write_sidecar(json_path: Path, metadata: dict) -> None:
    json_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")


def header_subset(header: dict) -> dict:
    """Pull a curated set of FITS header keys into JSON-safe form."""
    subset = {}
    for key in FITS_HEADER_KEYS:
        if key in header:
            value = header[key]
            if not isinstance(value, (str, int, float, bool)) and value is not None:
                value = str(value)
            subset[key] = value
    return subset


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
