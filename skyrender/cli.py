"""Argument parsing and orchestration only."""

from __future__ import annotations

import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

import numpy as np
import typer

from skyrender import color as color_mod
from skyrender import fetch as fetch_mod
from skyrender import gallery
from skyrender import render
from skyrender import stats as stats_mod
from skyrender.resolve import ResolutionError, resolve

render_app = typer.Typer(add_completion=False)
sweep_app = typer.Typer(add_completion=False)

VALID_STRETCHES = {"linear", "sqrt", "log", "asinh", "sinh", "power"}
VALID_INTERVALS = {"minmax", "zscale", "percentile", "manual"}
VALID_PALETTES = {"natural", "infrared", "uv"}
VALID_COMPOSITES = {"lupton", "manual"}

# Defaults tuned against real M31/M51/M42 sweeps — see TUNING_NOTES.md.
# zscale/asinh (the phase-1 defaults) blow out extended galaxies; linear
# with an aggressive percentile clip does not, and holds up on a filled-
# frame nebula too.
DEFAULT_STRETCH = "linear"
DEFAULT_INTERVAL = "percentile"
DEFAULT_PERCENTILE = 99.0

SWEEP_STRETCHES = ["linear", "sqrt", "log", "asinh"]
SWEEP_INTERVAL_COMBOS = [
    ("zscale", None),
    ("percentile", 99.5),
    ("percentile", 99.0),
    ("percentile", 98.0),
]

# Color defaults — tuned against real M31/M51/M42/M81 renders, see the
# color section of TUNING_NOTES.md.
DEFAULT_COMPOSITE = "lupton"
# stretch is derived per-render from the R channel's noise level (see
# color.estimate_stretch) rather than fixed — SDSS's nanomaggie units and
# DSS's raw counts differ by ~6 orders of magnitude, and a flat constant
# for both blows one of them out. Q is dimensionless and doesn't need this.
LUPTON_STRETCH_SIGMA_MULTIPLE = 67.0
LUPTON_Q = 4.0
DSS_GREEN_BLUE_WEIGHT = 0.5

SDSS_BANDS = ["SDSSi", "SDSSr", "SDSSg"]  # R, G, B — longest to shortest wavelength
DSS_BANDS = ["DSS2 Red", "DSS2 Blue"]  # no DSS green; synthesized below
INFRARED_BANDS = ["2MASS-K", "2MASS-H", "2MASS-J"]  # R, G, B
UV_BANDS = ["GALEX Near UV", "GALEX Far UV"]  # longer, shorter; no middle band

# MAST/HST (phase 3). Channels come back already aligned on the R grid, so the
# Lupton stretch multiple is derived per-render (scale-invariant) just like the
# survey color path; HST e-/s data sits on a different absolute scale than SDSS
# nanomaggies but the sigma-derived stretch adapts. Kept separate so tuning HST
# never disturbs the locked survey-color defaults. mult=8/Q=8 tuned by eye on a
# real M51 ACS/WFC BVI field: resolves the stellar populations and dust lanes
# without blowing the bright clusters (mult=67 from survey color was far too
# dark for HST's low e-/s pixel values; higher Q reads more asinh, lifting the
# faint disk stars into visibility). See TUNING_NOTES.md.
MAST_LUPTON_STRETCH_SIGMA_MULTIPLE = 8.0
MAST_LUPTON_Q = 8.0
MAST_RADIUS_ARCMIN = 3.0

# Framing for MAST renders. Drizzled products are resampled north-up, so a
# detector that sat at a position angle on the sky lands as a tilted rectangle
# wasting ~half the frame on empty corners. "detector" rotates back to the
# native orientation so the exposure fills the frame — the right default for
# pictures. "sky" keeps north-up (and keeps the WCS valid for the pixel grid).
VALID_FRAMES = {"sky", "detector"}
DEFAULT_FRAME = "detector"

# Upper clip for the NaN-safe asinh scaling, per render type. Single band uses
# p99 (see TUNING_NOTES: p99.9 let a few bright giants crush M13's cluster).
# Narrowband channels get a little more headroom — emission-line images are
# dominated by the nebula itself rather than by point sources.
MAST_SINGLE_BAND_HI_PCT = 99.0
MAST_NARROWBAND_HI_PCT = 99.5

# Messier catalog for `random`. Small and finite — a full-featured easter egg.
MESSIER = [f"M{n}" for n in range(1, 111)]


@render_app.command()
def main(
    target: Optional[str] = typer.Argument(
        None,
        help='Object name ("M51", "NGC 5194", "Andromeda") or coordinates '
        '("13h29m52s +47d11m43s")',
    ),
    survey: str = typer.Option("DSS2 Red", help="SkyView survey name"),
    size: float = typer.Option(30, help="Field of view in arcminutes"),
    pixels: int = typer.Option(1024, help="Output image size in pixels"),
    stretch: str = typer.Option(
        DEFAULT_STRETCH, help="One of: linear, sqrt, log, asinh, sinh, power"
    ),
    interval: str = typer.Option(
        DEFAULT_INTERVAL, help="One of: minmax, zscale, percentile, manual"
    ),
    percentile: float = typer.Option(
        DEFAULT_PERCENTILE, help="Used when --interval=percentile"
    ),
    vmin: Optional[float] = typer.Option(
        None, help="Lower bound for --interval=manual"
    ),
    vmax: Optional[float] = typer.Option(
        None, help="Upper bound for --interval=manual"
    ),
    invert: bool = typer.Option(
        False, help="Invert grayscale (dark stars on white)"
    ),
    out: Path = typer.Option(Path("gallery"), help="Override output directory"),
    list_surveys: bool = typer.Option(
        False, "--list-surveys", help="Print available SkyView surveys and exit"
    ),
    show_stats: bool = typer.Option(
        False,
        "--stats",
        help="Print the fetched pixel distribution and exit, without rendering",
    ),
    color: bool = typer.Option(
        False, "--color", help="Render a color composite. Auto-selects bands."
    ),
    bands: Optional[str] = typer.Option(
        None,
        help='Comma-separated survey list, R,G,B order. '
        'e.g. "2MASS-K,2MASS-H,2MASS-J". Implies --color.',
    ),
    palette: str = typer.Option(
        "natural", help="Named preset: natural, infrared, uv"
    ),
    composite: Optional[str] = typer.Option(
        None, help="lupton | manual. Default: whichever wins (lupton)."
    ),
    mast: bool = typer.Option(
        False, "--mast", help="Fetch Hubble (HST) imagery from MAST instead of a survey."
    ),
    mast_filter: Optional[str] = typer.Option(
        None, help="Force a single HST filter (e.g. F814W). Implies --mast, single-band."
    ),
    mast_instrument: Optional[str] = typer.Option(
        None, help="Restrict MAST to one instrument (e.g. ACS, WFC3). Implies --mast."
    ),
    frame: str = typer.Option(
        DEFAULT_FRAME,
        help="detector (native orientation, fills the frame) | sky (north-up). "
        "Affects --mast only; survey cutouts are already north-up and filled.",
    ),
) -> None:
    if list_surveys:
        fetch_mod.print_surveys()
        raise typer.Exit(0)

    if target is None:
        typer.echo("Error: TARGET is required (or use --list-surveys).", err=True)
        raise typer.Exit(1)

    if mast_filter is not None or mast_instrument is not None:
        mast = True

    if frame not in VALID_FRAMES:
        typer.echo(f"Error: --frame must be one of {sorted(VALID_FRAMES)}", err=True)
        raise typer.Exit(1)

    if mast:
        try:
            coord, resolved_name = resolve(target)
        except ResolutionError as exc:
            typer.echo(f"Error: {exc}", err=True)
            raise typer.Exit(1)
        typer.echo(
            f"Resolved '{target}' -> {resolved_name} "
            f"(RA={coord.ra.deg:.4f}, Dec={coord.dec.deg:.4f})"
        )
        _render_mast(
            target=target,
            resolved_name=resolved_name,
            coord=coord,
            mast_filter=mast_filter,
            mast_instrument=mast_instrument,
            stretch=stretch,
            interval=interval,
            percentile=percentile,
            frame=frame,
            out=out,
        )
        raise typer.Exit(0)

    if bands is not None or palette != "natural" or composite is not None:
        color = True
    if palette not in VALID_PALETTES:
        typer.echo(f"Error: --palette must be one of {sorted(VALID_PALETTES)}", err=True)
        raise typer.Exit(1)
    if composite is not None and composite not in VALID_COMPOSITES:
        typer.echo(
            f"Error: --composite must be one of {sorted(VALID_COMPOSITES)}", err=True
        )
        raise typer.Exit(1)

    if color:
        try:
            coord, resolved_name = resolve(target)
        except ResolutionError as exc:
            typer.echo(f"Error: {exc}", err=True)
            raise typer.Exit(1)

        typer.echo(
            f"Resolved '{target}' -> {resolved_name} "
            f"(RA={coord.ra.deg:.4f}, Dec={coord.dec.deg:.4f})"
        )

        _render_color(
            target=target,
            resolved_name=resolved_name,
            coord=coord,
            size=size,
            pixels=pixels,
            bands=bands,
            palette=palette,
            composite=composite or DEFAULT_COMPOSITE,
            stretch=stretch,
            interval=interval,
            percentile=percentile,
            out=out,
        )
        raise typer.Exit(0)

    if stretch not in VALID_STRETCHES:
        typer.echo(
            f"Error: --stretch must be one of {sorted(VALID_STRETCHES)}", err=True
        )
        raise typer.Exit(1)
    if interval not in VALID_INTERVALS:
        typer.echo(
            f"Error: --interval must be one of {sorted(VALID_INTERVALS)}", err=True
        )
        raise typer.Exit(1)
    if interval == "manual" and (vmin is None or vmax is None):
        typer.echo(
            "Error: --interval manual requires both --vmin and --vmax.", err=True
        )
        raise typer.Exit(1)

    try:
        coord, resolved_name = resolve(target)
    except ResolutionError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    typer.echo(
        f"Resolved '{target}' -> {resolved_name} "
        f"(RA={coord.ra.deg:.4f}, Dec={coord.dec.deg:.4f})"
    )

    try:
        data, header = fetch_mod.fetch(coord, survey, size, pixels)
    except fetch_mod.FetchError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    typer.echo(f"Fetched {data.shape[0]}x{data.shape[1]} image from '{survey}'.")

    cleaned = render.clean_data(data)
    data_min = float(np.nanmin(cleaned))
    data_max = float(np.nanmax(cleaned))

    if show_stats:
        typer.echo(stats_mod.format_stats(stats_mod.compute_stats(cleaned)))
        raise typer.Exit(0)

    normalized = render.normalize(
        cleaned,
        stretch=stretch,
        interval=interval,
        percentile=percentile if interval == "percentile" else None,
        vmin=vmin if interval == "manual" else None,
        vmax=vmax if interval == "manual" else None,
    )

    png_bytes = render.to_png_bytes(normalized, invert=invert)

    when = datetime.now(timezone.utc)
    png_path, json_path = gallery.build_paths(
        out, target, survey, stretch, interval, when
    )
    png_path.write_bytes(png_bytes)

    metadata = {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "survey": survey,
        "size_arcmin": size,
        "pixels": pixels,
        "stretch": stretch,
        "interval": interval,
        "percentile": percentile if interval == "percentile" else None,
        "vmin": vmin if interval == "manual" else None,
        "vmax": vmax if interval == "manual" else None,
        "inverted": invert,
        "rendered_utc": gallery.utc_now_iso(),
        "data_min": data_min,
        "data_max": data_max,
        "fits_header_subset": gallery.header_subset(header),
    }
    gallery.write_sidecar(json_path, metadata)

    typer.echo(f"Saved {png_path}")
    typer.echo(f"Saved {json_path}")


def _fetch_color_bands(coord, size, pixels, palette, bands_override):
    """Resolve a band plan and fetch it.

    Returns (channels, meta) where channels is a list of exactly three
    (data, header, survey_label) tuples in R, G, B order, and meta
    records which palette actually got used, whether it's false color,
    and whether green was synthesized.
    """
    if bands_override:
        surveys = [s.strip() for s in bands_override.split(",")]
        if len(surveys) != 3:
            raise ValueError("--bands must list exactly 3 surveys in R,G,B order.")
        fetched = fetch_mod.fetch_multi(coord, surveys, size, pixels)
        channels = [(d, h, s) for (d, h), s in zip(fetched, surveys)]
        return channels, {"palette": "custom", "false_color": True, "green_synthetic": False}

    if palette == "infrared":
        fetched = fetch_mod.fetch_multi(coord, INFRARED_BANDS, size, pixels)
        channels = [(d, h, s) for (d, h), s in zip(fetched, INFRARED_BANDS)]
        return channels, {"palette": "infrared", "false_color": True, "green_synthetic": False}

    if palette == "uv":
        fetched = fetch_mod.fetch_multi(coord, UV_BANDS, size, pixels)
        (r_data, r_header), (b_data, b_header) = fetched
        g_data = color_mod.synthesize_green(b_data, r_data, DSS_GREEN_BLUE_WEIGHT)
        channels = [
            (r_data, r_header, UV_BANDS[0]),
            (g_data, r_header, "synthetic"),
            (b_data, b_header, UV_BANDS[1]),
        ]
        return channels, {"palette": "uv", "false_color": True, "green_synthetic": True}

    # "natural" (default): try SDSS true color, fall back to DSS + synthetic green.
    try:
        fetched = fetch_mod.fetch_multi(coord, SDSS_BANDS, size, pixels)
        channels = [(d, h, s) for (d, h), s in zip(fetched, SDSS_BANDS)]
        return channels, {
            "palette": "natural-sdss",
            "false_color": False,
            "green_synthetic": False,
        }
    except fetch_mod.FetchError:
        typer.echo("No SDSS coverage here — falling back to DSS2 Red/Blue.")
        fetched = fetch_mod.fetch_multi(coord, DSS_BANDS, size, pixels)
        (r_data, r_header), (b_data, b_header) = fetched
        g_data = color_mod.synthesize_green(b_data, r_data, DSS_GREEN_BLUE_WEIGHT)
        channels = [
            (r_data, r_header, DSS_BANDS[0]),
            (g_data, r_header, "synthetic"),
            (b_data, b_header, DSS_BANDS[1]),
        ]
        return channels, {
            "palette": "natural-dss",
            "false_color": False,
            "green_synthetic": True,
        }


def _render_color(
    target, resolved_name, coord, size, pixels, bands, palette, composite,
    stretch, interval, percentile, out,
) -> None:
    try:
        channels, meta = _fetch_color_bands(coord, size, pixels, palette, bands)
    except (fetch_mod.FetchError, ValueError) as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    band_names = [c[2] for c in channels]
    typer.echo(f"Fetched bands (R,G,B): {band_names}  palette: {meta['palette']}")

    cleaned = [(render.clean_data(d), h) for d, h, _s in channels]
    aligned = color_mod.align_bands(cleaned)
    if not color_mod.check_alignment(aligned):
        typer.echo(
            "Warning: band alignment check found a >3px offset; "
            "colors may fringe on stars.",
            err=True,
        )

    r, g, b = aligned

    if composite == "lupton":
        black_points = [color_mod.estimate_black_point(c) for c in (r, g, b)]
        lupton_stretch = color_mod.estimate_stretch(r, LUPTON_STRETCH_SIGMA_MULTIPLE)
        rgb_u8 = color_mod.composite_lupton(
            r, g, b, stretch=lupton_stretch, q=LUPTON_Q, minimum=black_points
        )
        composite_params = {
            "stretch": lupton_stretch,
            "Q": LUPTON_Q,
            "minimum": black_points,
        }
    else:
        rgb_u8 = color_mod.composite_manual(
            r,
            g,
            b,
            stretch=stretch,
            interval=interval,
            percentile=percentile if interval == "percentile" else None,
        )
        composite_params = {
            "stretch": stretch,
            "interval": interval,
            "percentile": percentile if interval == "percentile" else None,
        }

    png_bytes = render.to_png_bytes_rgb(rgb_u8)

    when = datetime.now(timezone.utc)
    png_path, json_path = gallery.build_color_paths(
        out, target, meta["palette"], composite, when
    )
    png_path.write_bytes(png_bytes)

    ref_header = channels[0][1]
    metadata = {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "size_arcmin": size,
        "pixels": pixels,
        "palette": meta["palette"],
        "false_color": meta["false_color"],
        "green_synthetic": meta["green_synthetic"],
        "bands": {"R": band_names[0], "G": band_names[1], "B": band_names[2]},
        "composite": composite,
        "composite_params": composite_params,
        "rendered_utc": gallery.utc_now_iso(),
        "reference_fits_header_subset": gallery.header_subset(ref_header),
    }
    gallery.write_sidecar(json_path, metadata)

    typer.echo(f"Saved {png_path}")
    typer.echo(f"Saved {json_path}")


def _render_mast(
    target, resolved_name, coord, mast_filter, mast_instrument,
    stretch, interval, percentile, out, frame=DEFAULT_FRAME,
) -> None:
    """Render Hubble imagery from MAST. Errors out rather than falling back to
    survey data — `--mast` is an explicit request for HST specifically."""
    from skyrender import mast as mast_mod

    try:
        channels, meta = mast_mod.build_channels(
            coord,
            radius_arcmin=MAST_RADIUS_ARCMIN,
            forced_filter=mast_filter,
            forced_instrument=mast_instrument,
            frame=frame,
            log=typer.echo,
        )
    except mast_mod.MastError as exc:
        typer.echo(f"Error: MAST - {exc}", err=True)
        raise typer.Exit(1)

    _save_mast(target, resolved_name, coord, channels, meta,
               stretch, interval, percentile, out)


def _asinh_valid(data, hi_pct: float):
    """asinh-normalize using stats from the valid pixels only.

    HST drizzle products carry a large NaN border; taking percentiles over a
    min-filled array puts vmin at the fill value and washes the frame out. Scale
    from the finite pixels, then fill the border at vmin so it renders black.
    """
    finite = data[np.isfinite(data)]
    vmin = float(np.median(finite))
    vmax = float(np.percentile(finite, hi_pct))
    if not vmax > vmin:
        vmax = float(finite.max())
    filled = np.where(np.isfinite(data), data, vmin)
    normalized = render.normalize(
        filled, stretch="asinh", interval="manual", vmin=vmin, vmax=vmax
    )
    return normalized, vmin, vmax


def _save_mast(
    target, resolved_name, coord, channels, meta,
    stretch, interval, percentile, out,
) -> None:
    """Composite already-aligned MAST channels and write PNG + provenance sidecar."""
    band_names = [c[2] for c in channels]
    cleaned = [render.clean_data(d) for d, _h, _lbl in channels]
    narrowband = str(meta.get("palette_mapping", "")).startswith("narrowband")

    if len(cleaned) == 3 and narrowband:
        # Emission-line palette. Scale each line independently rather than with
        # Lupton: Lupton exists to preserve TRUE relative brightness between
        # channels, which is meaningless here — these are isolated lines, not a
        # visual spectrum, and one line (usually Ha) outshines the others by so
        # much that a shared stretch renders the others invisible. Balancing per
        # channel is what produces the familiar Hubble-palette image.
        per_channel = []
        scaled = []
        for (data, _h, label) in channels:
            norm, vmin, vmax = _asinh_valid(data, MAST_NARROWBAND_HI_PCT)
            scaled.append(norm)
            per_channel.append({"filter": label, "vmin": vmin, "vmax": vmax})
        rgb_u8 = np.clip(np.stack(scaled, axis=-1) * 255.0, 0, 255).astype(np.uint8)
        png_bytes = render.to_png_bytes_rgb(rgb_u8)
        composite = "narrowband"
        composite_params = {
            "stretch": "asinh",
            "interval": "manual",
            "hi_percentile": MAST_NARROWBAND_HI_PCT,
            "per_channel": per_channel,
            "note": "independent per-channel scaling; false color by construction",
        }

    elif len(cleaned) == 3:
        r, g, b = cleaned
        black_points = [color_mod.estimate_black_point(c) for c in (r, g, b)]
        lupton_stretch = color_mod.estimate_stretch(r, MAST_LUPTON_STRETCH_SIGMA_MULTIPLE)
        rgb_u8 = color_mod.composite_lupton(
            r, g, b, stretch=lupton_stretch, q=MAST_LUPTON_Q, minimum=black_points
        )
        png_bytes = render.to_png_bytes_rgb(rgb_u8)
        composite = "lupton"
        composite_params = {
            "stretch": lupton_stretch,
            "Q": MAST_LUPTON_Q,
            "minimum": black_points,
        }
    else:
        # Single-band HST, scaled from valid pixels only (see _asinh_valid).
        #
        # vmax=p99 (not p99.9): in a globular cluster field a handful of bright
        # giants sit far out in the tail (M13 p99.9 ≈ 240 vs p99 ≈ 25), so a
        # p99.9 cap crushed the thousands of faint cluster stars to black. p99
        # lets those giants saturate (correct — they're the brightest stars) and
        # spends the range on the population that actually shows the cluster. It
        # also sharpens M8's nebula without blowing it. See TUNING_NOTES.md.
        normalized, vmin, vmax = _asinh_valid(
            channels[0][0], MAST_SINGLE_BAND_HI_PCT
        )
        png_bytes = render.to_png_bytes(normalized)
        composite = "grayscale"
        composite_params = {
            "stretch": "asinh", "interval": "manual", "vmin": vmin, "vmax": vmax,
            "note": f"vmin=median, vmax=p{MAST_SINGLE_BAND_HI_PCT} over valid pixels",
        }

    if narrowband:
        palette_label = "hstnarrow"
    else:
        palette_label = "hst" + ("false" if meta.get("false_color") else "")
    when = datetime.now(timezone.utc)
    png_path, json_path = gallery.build_color_paths(
        out, target, palette_label, composite, when
    )
    png_path.write_bytes(png_bytes)

    metadata = {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "bands_rgb": band_names,
        "composite": composite,
        "composite_params": composite_params,
        "rendered_utc": gallery.utc_now_iso(),
        "mast": meta,
    }
    gallery.write_sidecar(json_path, metadata)

    typer.echo(f"Saved {png_path}")
    typer.echo(f"Saved {json_path}")


def _combo_label(interval: str, percentile: Optional[float]) -> str:
    return interval if percentile is None else f"{interval}{percentile}"


@sweep_app.command()
def sweep(
    target: str = typer.Argument(
        ..., help='Object name or coordinates, same as the main command'
    ),
    survey: str = typer.Option("DSS2 Red", help="SkyView survey name"),
    size: float = typer.Option(30, help="Field of view in arcminutes"),
    pixels: int = typer.Option(1024, help="Output image size in pixels"),
    out: Path = typer.Option(Path("gallery"), help="Override output directory"),
) -> None:
    """Render one target across a grid of stretch/interval combinations."""
    try:
        coord, resolved_name = resolve(target)
    except ResolutionError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    typer.echo(
        f"Resolved '{target}' -> {resolved_name} "
        f"(RA={coord.ra.deg:.4f}, Dec={coord.dec.deg:.4f})"
    )

    try:
        data, header = fetch_mod.fetch(coord, survey, size, pixels)
    except fetch_mod.FetchError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    typer.echo(f"Fetched {data.shape[0]}x{data.shape[1]} image from '{survey}'.")

    cleaned = render.clean_data(data)
    data_min = float(np.nanmin(cleaned))
    data_max = float(np.nanmax(cleaned))

    when = datetime.now(timezone.utc)
    sweep_dir = gallery.build_sweep_dir(out, target, when)

    grid_records = []
    cells = []
    for stretch in SWEEP_STRETCHES:
        for interval, percentile in SWEEP_INTERVAL_COMBOS:
            label = _combo_label(interval, percentile)
            normalized = render.normalize(
                cleaned, stretch=stretch, interval=interval, percentile=percentile
            )
            png_bytes = render.to_png_bytes(normalized)

            png_path, json_path = gallery.build_sweep_render_paths(
                sweep_dir, target, survey, stretch, label
            )
            png_path.write_bytes(png_bytes)

            metadata = {
                "target_input": target,
                "resolved_name": resolved_name,
                "ra_deg": coord.ra.deg,
                "dec_deg": coord.dec.deg,
                "survey": survey,
                "size_arcmin": size,
                "pixels": pixels,
                "stretch": stretch,
                "interval": interval,
                "percentile": percentile,
                "inverted": False,
                "rendered_utc": gallery.utc_now_iso(),
                "data_min": data_min,
                "data_max": data_max,
                "fits_header_subset": gallery.header_subset(header),
            }
            gallery.write_sidecar(json_path, metadata)

            grid_records.append(
                {
                    "stretch": stretch,
                    "interval": interval,
                    "percentile": percentile,
                    "file": png_path.name,
                }
            )
            cells.append((f"{stretch}/{label}", png_bytes))
            typer.echo(f"  {stretch:8s} {label:16s} -> {png_path.name}")

    sweep_metadata = {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "survey": survey,
        "size_arcmin": size,
        "pixels": pixels,
        "run_utc": gallery.utc_now_iso(),
        "data_min": data_min,
        "data_max": data_max,
        "grid": grid_records,
    }
    gallery.write_sidecar(sweep_dir / "sweep.json", sweep_metadata)

    sheet_bytes = render.build_contact_sheet(cells, columns=len(SWEEP_INTERVAL_COMBOS))
    (sweep_dir / "contact_sheet.png").write_bytes(sheet_bytes)

    typer.echo(f"Saved {sweep_dir / 'sweep.json'}")
    typer.echo(f"Saved {sweep_dir / 'contact_sheet.png'}")


random_app = typer.Typer(add_completion=False)


@random_app.command()
def random_target(
    survey: str = typer.Option("DSS2 Red", help="SkyView survey (used when not --mast)"),
    size: float = typer.Option(30, help="Field of view in arcminutes (survey mode)"),
    pixels: int = typer.Option(1024, help="Output image size in pixels (survey mode)"),
    mast: bool = typer.Option(
        False, "--mast", help="Try Hubble/MAST first; fall back to survey if no coverage."
    ),
    out: Path = typer.Option(Path("gallery"), help="Override output directory"),
) -> None:
    """Render a random Messier object. With --mast, tries HST and falls back to
    survey data when MAST has no usable coverage (the one sanctioned fallback)."""
    import random as _random

    target = _random.choice(MESSIER)
    typer.echo(f"Random target: {target}")

    try:
        coord, resolved_name = resolve(target)
    except ResolutionError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)
    typer.echo(
        f"Resolved '{target}' -> {resolved_name} "
        f"(RA={coord.ra.deg:.4f}, Dec={coord.dec.deg:.4f})"
    )

    if mast:
        from skyrender import mast as mast_mod

        try:
            channels, meta = mast_mod.build_channels(
                coord, radius_arcmin=MAST_RADIUS_ARCMIN, log=typer.echo
            )
            _save_mast(target, resolved_name, coord, channels, meta,
                       DEFAULT_STRETCH, DEFAULT_INTERVAL, DEFAULT_PERCENTILE, out)
            return
        except mast_mod.MastError as exc:
            typer.echo(f"  No usable HST coverage ({exc}) - falling back to survey.")

    _render_survey_grayscale(target, resolved_name, coord, survey, size, pixels, out)


def _render_survey_grayscale(
    target, resolved_name, coord, survey, size, pixels, out
) -> None:
    """Minimal survey grayscale render with the tuned defaults (used by random)."""
    try:
        data, header = fetch_mod.fetch(coord, survey, size, pixels)
    except fetch_mod.FetchError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    cleaned = render.clean_data(data)
    normalized = render.normalize(
        cleaned, stretch=DEFAULT_STRETCH, interval=DEFAULT_INTERVAL,
        percentile=DEFAULT_PERCENTILE,
    )
    png_bytes = render.to_png_bytes(normalized)

    when = datetime.now(timezone.utc)
    png_path, json_path = gallery.build_paths(
        out, target, survey, DEFAULT_STRETCH, DEFAULT_INTERVAL, when
    )
    png_path.write_bytes(png_bytes)
    gallery.write_sidecar(json_path, {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "survey": survey,
        "size_arcmin": size,
        "pixels": pixels,
        "stretch": DEFAULT_STRETCH,
        "interval": DEFAULT_INTERVAL,
        "percentile": DEFAULT_PERCENTILE,
        "inverted": False,
        "rendered_utc": gallery.utc_now_iso(),
        "fits_header_subset": gallery.header_subset(header),
    })
    typer.echo(f"Saved {png_path}")
    typer.echo(f"Saved {json_path}")


def app() -> None:
    """Entry point: dispatches to a subcommand (sweep, random) or default render."""
    if len(sys.argv) > 1 and sys.argv[1] == "sweep":
        sys.argv.pop(1)
        sweep_app()
    elif len(sys.argv) > 1 and sys.argv[1] == "random":
        sys.argv.pop(1)
        random_app()
    else:
        render_app()


if __name__ == "__main__":
    app()
