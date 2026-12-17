"""Argument parsing and orchestration only."""

from __future__ import annotations

import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

import numpy as np
import typer
from astropy import units as u
from astropy.coordinates import SkyCoord

from skyrender import color as color_mod
from skyrender import fetch as fetch_mod
from skyrender import gallery
from skyrender import hips as hips_mod
from skyrender import poster as poster_mod
from skyrender import render
from skyrender import stats as stats_mod
from skyrender.resolve import ResolutionError, resolve

render_app = typer.Typer(add_completion=False)
sweep_app = typer.Typer(add_completion=False)

VALID_STRETCHES = {"linear", "sqrt", "log", "asinh", "sinh", "power"}
VALID_INTERVALS = {"minmax", "zscale", "percentile", "manual"}
VALID_PALETTES = {"natural", "infrared", "uv"}
VALID_COMPOSITES = {"lupton", "manual", "shared"}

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

# SkyView grid controls, passed through verbatim. Values from astroquery's
# SkyView docs; SkyView's own defaults are Tan + J2000, which is what None
# means here.
VALID_PROJECTIONS = {"Tan", "Car", "Ait", "Sin", "Zea", "Csc", "Arc"}
VALID_COORDINATES = {"J2000", "B1950", "Galactic", "E2000", "ICRS"}

# --all-sky. The whole sphere is 360x180 deg, which forces both overrides:
# Tan (SkyView's default gnomonic projection) diverges before it can cover
# even a hemisphere, and in equatorial coordinates the galactic plane cuts
# across the frame on a diagonal. Aitoff is equal-area and all-sky; galactic
# coordinates lay the plane flat along the middle.
ALL_SKY_FIELD_ARCMIN = (360 * 60.0, 180 * 60.0)
ALL_SKY_PROJECTION = "Ait"
ALL_SKY_COORDINATES = "Galactic"
ALL_SKY_TARGET_LABEL = "allsky"  # filename stem when TARGET is omitted
ALL_SKY_DEFAULT_NAME = "the galactic centre"

# All-sky composites default to "shared", not the locked "lupton". The all-sky
# optical surveys are finished, colour-balanced mosaics rather than raw counts,
# and Lupton's per-channel black points re-balance an image that was already
# balanced (Mellinger came out blue). See composite_shared and TUNING_NOTES.md.
ALL_SKY_COMPOSITE = "shared"

# Shared-composite interval, as percentiles over all three channels at once.
# Tuned on the Mellinger all-sky mosaic: its diffuse floor (airglow, zodiacal
# residual, unresolved stars) sits around p25, and clipping there darkens the
# sky without touching the plane. The top is the true maximum — Mellinger is
# already scaled to 0-255, so clipping highlights at p99 blew the whole plane
# to white. Linear for the same reason: the data is pre-stretched, and asinh
# or sqrt on top of that washed it out.
SHARED_PCT_LO = 25.0
SHARED_PCT_HI = 100.0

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

# JWST. Output long side in pixels unless --pixels says otherwise: the source
# mosaics are ~10k px or more, so the survey default of 1024 throws away too much.
JWST_DEFAULT_PIXELS = 2048
JWST_RADIUS_ARCMIN = 3.0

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
    hips: Optional[str] = typer.Option(
        None,
        "--hips",
        help="Fetch from CDS hips2fits instead of SkyView. One HiPS id "
        '("CDS/P/2MASS/K", or a colour one like "CDS/P/DSS2/color"), or three '
        "comma-separated ids in R,G,B order. Ids: "
        "https://aladin.cds.unistra.fr/hips/list",
    ),
    size: float = typer.Option(30, help="Field radius in arcminutes (30 = a 60' wide image)"),
    pixels: Optional[int] = typer.Option(
        None,
        help="Output image size in pixels (default 1024; with --jwst, the long side, default 2048)",
    ),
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
    jwst: bool = typer.Option(
        False, "--jwst", help="Fetch JWST infrared imagery from MAST instead of a survey."
    ),
    jwst_filter: Optional[str] = typer.Option(
        None, help="Force a single JWST filter (e.g. F444W). Implies --jwst, single-band."
    ),
    jwst_instrument: Optional[str] = typer.Option(
        None,
        help="NIRCam (near infrared: sharp, starry) or MIRI (mid infrared: dust). "
        "Implies --jwst.",
    ),
    frame: str = typer.Option(
        DEFAULT_FRAME,
        help="detector (native orientation, fills the frame) | sky (north-up). "
        "Affects --mast and --jwst; survey cutouts are already north-up and filled.",
    ),
    projection: Optional[str] = typer.Option(
        None,
        help="SkyView map projection: Tan (default, small fields), Ait, Car, "
        "Sin, Zea, Csc, Arc.",
    ),
    coordinates: Optional[str] = typer.Option(
        None,
        help="Coordinate frame for the fetch grid: J2000 (default), B1950, "
        "Galactic, E2000, ICRS.",
    ),
    all_sky: bool = typer.Option(
        False,
        "--all-sky",
        help="Whole-sky panorama: 360x180 degrees, Aitoff projection, galactic "
        "coordinates. TARGET is optional and only sets which longitude sits in "
        "the middle (default: the galactic centre). Needs a survey that is "
        "genuinely all-sky — e.g. --bands 'Mellinger Red,Mellinger Green,"
        "Mellinger Blue' for the visible Milky Way; a tiled survey like DSS2 "
        "will not mosaic the whole sphere.",
    ),
) -> None:
    if list_surveys:
        fetch_mod.print_surveys()
        raise typer.Exit(0)

    if mast_filter is not None or mast_instrument is not None:
        mast = True
    if jwst_filter is not None or jwst_instrument is not None:
        jwst = True

    if jwst:
        clashes = [
            flag for flag, used in [
                ("--mast", mast),
                ("--hips", hips is not None),
                ("--survey", survey != "DSS2 Red"),
                ("--color", color),
                ("--bands", bands is not None),
                ("--palette", palette != "natural"),
                ("--composite", composite is not None),
                ("--all-sky", all_sky),
                ("--projection", projection is not None),
                ("--coordinates", coordinates is not None),
                ("--stats", show_stats),
                ("--invert", invert),
            ] if used
        ]
        if clashes:
            typer.echo(
                f"Error: --jwst can't be combined with {', '.join(clashes)}.", err=True
            )
            raise typer.Exit(1)
        if pixels is not None and pixels < 100:
            typer.echo("Error: --pixels must be at least 100 with --jwst.", err=True)
            raise typer.Exit(1)
    jwst_pixels = pixels or JWST_DEFAULT_PIXELS
    pixels = 1024 if pixels is None else pixels

    if projection is not None and projection not in VALID_PROJECTIONS:
        typer.echo(
            f"Error: --projection must be one of {sorted(VALID_PROJECTIONS)}", err=True
        )
        raise typer.Exit(1)
    if coordinates is not None and coordinates not in VALID_COORDINATES:
        typer.echo(
            f"Error: --coordinates must be one of {sorted(VALID_COORDINATES)}", err=True
        )
        raise typer.Exit(1)
    if all_sky and mast:
        typer.echo(
            "Error: --all-sky sets up a whole-sky survey grid; --mast fetches "
            "individual HST pointings (~3 arcmin). They can't combine.",
            err=True,
        )
        raise typer.Exit(1)

    # TARGET only picks the centre longitude for --all-sky, so it's optional there.
    if target is None and not all_sky:
        typer.echo("Error: TARGET is required (or use --list-surveys).", err=True)
        raise typer.Exit(1)

    field_arcmin = None
    if all_sky:
        field_arcmin = ALL_SKY_FIELD_ARCMIN
        # Explicit flags still win — Car all-sky is a legitimate thing to want.
        projection = projection or ALL_SKY_PROJECTION
        coordinates = coordinates or ALL_SKY_COORDINATES

    if frame not in VALID_FRAMES:
        typer.echo(f"Error: --frame must be one of {sorted(VALID_FRAMES)}", err=True)
        raise typer.Exit(1)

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

    if jwst:
        try:
            coord, resolved_name = resolve(target)
        except ResolutionError as exc:
            typer.echo(f"Error: {exc}", err=True)
            raise typer.Exit(1)
        typer.echo(_position_line(target, resolved_name, coord))
        _render_jwst(
            target, resolved_name, coord, jwst_filter, jwst_instrument,
            jwst_pixels, frame, out,
        )
        raise typer.Exit(0)

    hips_ids: list[str] = []
    if hips is not None:
        hips_ids = [h.strip() for h in hips.split(",") if h.strip()]
        if len(hips_ids) not in (1, 3):
            typer.echo(
                "Error: --hips takes one HiPS id, or three in R,G,B order.", err=True
            )
            raise typer.Exit(1)
        clashes = [
            flag for flag, used in [
                ("--mast", mast),
                ("--survey", survey != "DSS2 Red"),
                ("--bands", bands is not None),
                ("--palette", palette != "natural"),
                ("--all-sky", all_sky),
                ("--projection", projection is not None),
                ("--coordinates", coordinates is not None),
            ] if used
        ]
        if clashes:
            typer.echo(
                f"Error: --hips can't be combined with {', '.join(clashes)}.", err=True
            )
            raise typer.Exit(1)
        if len(hips_ids) == 3:
            color = True
        elif color or composite is not None:
            typer.echo(
                "Error: a color composite from --hips needs three ids in R,G,B order. "
                "(A colour HiPS such as CDS/P/DSS2/color works on its own, without --color.)",
                err=True,
            )
            raise typer.Exit(1)

    if mast:
        if show_stats or invert:
            typer.echo(
                "Error: --stats and --invert aren't supported with --mast.", err=True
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
        effective_composite = composite or (
            ALL_SKY_COMPOSITE if all_sky else DEFAULT_COMPOSITE
        )
        if interval == "manual" and effective_composite != "manual" and not show_stats:
            typer.echo(
                "Error: in color, --interval manual (--vmin/--vmax) only works "
                "with --composite manual.",
                err=True,
            )
            raise typer.Exit(1)
        try:
            coord, fetch_coord, resolved_name = _resolve_for_grid(
                target, all_sky=all_sky, coordinates=coordinates
            )
        except ResolutionError as exc:
            typer.echo(f"Error: {exc}", err=True)
            raise typer.Exit(1)

        typer.echo(_position_line(target, resolved_name, coord))

        _render_color(
            target=target or ALL_SKY_TARGET_LABEL,
            resolved_name=resolved_name,
            coord=coord,
            fetch_coord=fetch_coord,
            size=size,
            pixels=pixels,
            bands=bands,
            palette=palette,
            composite=effective_composite,
            stretch=stretch,
            interval=interval,
            percentile=percentile,
            vmin=vmin,
            vmax=vmax,
            invert=invert,
            show_stats=show_stats,
            hips_ids=hips_ids,
            projection=projection,
            coordinates=coordinates,
            field_arcmin=field_arcmin,
            all_sky=all_sky,
            out=out,
        )
        raise typer.Exit(0)

    try:
        coord, fetch_coord, resolved_name = _resolve_for_grid(
            target, all_sky=all_sky, coordinates=coordinates
        )
    except ResolutionError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    typer.echo(_position_line(target, resolved_name, coord))

    if hips_ids:
        survey = hips_ids[0]
    try:
        if hips_ids:
            data, header = hips_mod.fetch_hips(coord, survey, size, pixels)
        else:
            data, header = fetch_mod.fetch(
                fetch_coord,
                survey,
                size,
                pixels,
                projection=projection,
                coordinates=coordinates,
                field_arcmin=field_arcmin,
            )
    except fetch_mod.FetchError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    typer.echo(f"Fetched {data.shape[0]}x{data.shape[1]} image from '{survey}'.")

    if data.ndim == 3:
        _save_hips_color_image(
            target, resolved_name, coord, survey, size, pixels, data, header,
            invert, show_stats, out,
        )
        raise typer.Exit(0)

    finite = data[np.isfinite(data)] if hips_ids else None
    if hips_ids:
        _warn_partial_coverage(np.isfinite(data))

    cleaned = render.clean_data(data)
    data_min = float(np.nanmin(cleaned))
    data_max = float(np.nanmax(cleaned))

    if show_stats:
        typer.echo(
            stats_mod.format_stats(
                stats_mod.compute_stats(cleaned if finite is None else finite)
            )
        )
        raise typer.Exit(0)

    if finite is not None and finite.size < data.size and interval != "manual":
        # Take the limits from covered pixels only; the fill would skew them.
        lo, hi = render.interval_limits(finite, interval, percentile)
        normalized = render.normalize(
            cleaned, stretch=stretch, interval="manual", vmin=lo, vmax=hi
        )
    else:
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
        out, target or ALL_SKY_TARGET_LABEL, survey, stretch, interval, when
    )
    png_path.write_bytes(png_bytes)

    metadata = {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "source": "hips2fits" if hips_ids else "skyview",
        "survey": survey,
        "size_arcmin": size,
        "pixels": pixels,
        **_grid_metadata(coord, projection, coordinates, field_arcmin, all_sky),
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


def _warn_partial_coverage(covered: np.ndarray) -> None:
    missing = 1 - float(covered.mean())
    if missing > 0.005:
        typer.echo(
            f"Warning: {missing:.0%} of the frame is outside this survey's coverage.",
            err=True,
        )


def _save_hips_color_image(
    target, resolved_name, coord, hips_id, size, pixels, rgb, header,
    invert, show_stats, out,
) -> None:
    """Save a HiPS that is already a colour image. Nothing to stretch or composite."""
    if show_stats:
        typer.echo(
            f"Error: '{hips_id}' is a finished colour image, so there are no "
            "science pixel values for --stats.",
            err=True,
        )
        raise typer.Exit(1)

    if invert:
        rgb = 255 - rgb
    png_path, json_path = gallery.build_color_paths(
        out, target, hips_id, "asis", datetime.now(timezone.utc)
    )
    png_path.write_bytes(render.to_png_bytes_rgb(rgb))
    gallery.write_sidecar(json_path, {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "source": "hips2fits",
        "survey": hips_id,
        "size_arcmin": size,
        "pixels": pixels,
        "composite": "none",
        "inverted": invert,
        "rendered_utc": gallery.utc_now_iso(),
        "fits_header_subset": gallery.header_subset(header),
    })
    typer.echo(f"Saved {png_path}")
    typer.echo(f"Saved {json_path}")


def _fetch_hips_bands(coord, hips_ids, size, pixels):
    """Three science HiPS -> the same (channels, meta) shape as _fetch_color_bands."""
    channels = []
    for hips_id in hips_ids:
        data, header = hips_mod.fetch_hips(coord, hips_id, size, pixels)
        if data.ndim != 2:
            raise ValueError(
                f"'{hips_id}' is already a colour image; use it on its own."
            )
        channels.append((data, header, hips_id))
    return channels, {"palette": "hips", "false_color": True, "green_synthetic": False}


def _galactic_position(coord: SkyCoord) -> SkyCoord:
    """Carry galactic (l, b) through astroquery's FK5-only position encoder.

    astroquery stringifies whatever SkyCoord it is handed as FK5
    (``skyview.core.parse_coordinates`` -> ``coord.fk5.to_string()``), but
    SkyView reads the Position it receives in whatever frame the
    ``coordinates`` parameter names. With coordinates="Galactic" those two
    disagree: the numbers would be sent as (RA, Dec) and read as (l, b). So
    hand over a placeholder whose FK5 numbers *are* the (l, b) we want.

    Its own RA/Dec are meaningless — this is a wire format, never the render's
    recorded position. Verified against a live fetch: the returned header comes
    back CTYPE1=GLON-AIT with CRVAL1/2 equal to the requested l/b.
    """
    gal = coord.galactic
    return SkyCoord(gal.l.deg * u.deg, gal.b.deg * u.deg)


def _resolve_for_grid(target, *, all_sky, coordinates):
    """Resolve TARGET and decide what position actually goes on the wire.

    Returns (coord, fetch_coord, resolved_name). ``coord`` is the true sky
    position, used for provenance and display; ``fetch_coord`` is the same
    object unless a galactic grid was asked for (see _galactic_position).

    Raises:
        ResolutionError: propagated from resolve() for an unknown name.
    """
    if target is None:
        # --all-sky with no target: put the galactic centre in the middle.
        coord = SkyCoord(0 * u.deg, 0 * u.deg, frame="galactic").icrs
        resolved_name = ALL_SKY_DEFAULT_NAME
    else:
        coord, resolved_name = resolve(target)

    fetch_coord = coord
    if coordinates is not None and coordinates.lower() == "galactic":
        fetch_coord = _galactic_position(coord)
    return coord, fetch_coord, resolved_name


def _position_line(target, resolved_name, coord) -> str:
    """The one-line 'where am I pointing' echo, including galactic l/b."""
    gal = coord.galactic
    where = (
        f"RA={coord.ra.deg:.4f}, Dec={coord.dec.deg:.4f}, "
        f"l={gal.l.deg:.4f}, b={gal.b.deg:.4f}"
    )
    if target is None:
        return f"Centred on {resolved_name} ({where})"
    return f"Resolved '{target}' -> {resolved_name} ({where})"


def _grid_metadata(coord, projection, coordinates, field_arcmin, all_sky) -> dict:
    """Sidecar fields describing the fetch grid.

    None for projection/coordinates means SkyView's defaults (Tan/J2000) — kept
    explicit in the sidecar so an old render and a new one are comparable.
    Galactic l/b is recorded alongside RA/Dec because for an all-sky frame the
    galactic pair is the one that says where the image is centred.
    """
    gal = coord.galactic
    return {
        "projection": projection,
        "coordinates": coordinates,
        "field_arcmin": list(field_arcmin) if field_arcmin else None,
        "all_sky": all_sky,
        "galactic_l_deg": gal.l.deg,
        "galactic_b_deg": gal.b.deg,
    }


def _fetch_color_bands(
    coord, size, pixels, palette, bands_override, *, grid_kwargs=None
):
    """Resolve a band plan and fetch it.

    Returns (channels, meta) where channels is a list of exactly three
    (data, header, survey_label) tuples in R, G, B order, and meta
    records which palette actually got used, whether it's false color,
    and whether green was synthesized.

    grid_kwargs carries the projection/coordinates/field_arcmin overrides to
    every fetch here, including the DSS fallback — a fallback that silently
    dropped back to a Tan grid would produce a differently-shaped image than
    the one that was asked for.
    """
    grid = grid_kwargs or {}

    if bands_override:
        surveys = [s.strip() for s in bands_override.split(",")]
        if len(surveys) != 3:
            raise ValueError("--bands must list exactly 3 surveys in R,G,B order.")
        fetched = fetch_mod.fetch_multi(coord, surveys, size, pixels, **grid)
        channels = [(d, h, s) for (d, h), s in zip(fetched, surveys)]
        return channels, {"palette": "custom", "false_color": True, "green_synthetic": False}

    if palette == "infrared":
        fetched = fetch_mod.fetch_multi(coord, INFRARED_BANDS, size, pixels, **grid)
        channels = [(d, h, s) for (d, h), s in zip(fetched, INFRARED_BANDS)]
        return channels, {"palette": "infrared", "false_color": True, "green_synthetic": False}

    if palette == "uv":
        fetched = fetch_mod.fetch_multi(coord, UV_BANDS, size, pixels, **grid)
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
        fetched = fetch_mod.fetch_multi(coord, SDSS_BANDS, size, pixels, **grid)
        channels = [(d, h, s) for (d, h), s in zip(fetched, SDSS_BANDS)]
        return channels, {
            "palette": "natural-sdss",
            "false_color": False,
            "green_synthetic": False,
        }
    except fetch_mod.FetchError as exc:
        fallback_reason = None
        if isinstance(exc, fetch_mod.ServiceError):
            fallback_reason = str(exc)
            typer.echo(
                f"Warning: couldn't get SDSS ({exc})\n"
                "Using DSS2 Red/Blue for now. This is not a coverage gap; "
                "run again later for the SDSS image.",
                err=True,
            )
        else:
            typer.echo("No SDSS coverage here — falling back to DSS2 Red/Blue.")
        fetched = fetch_mod.fetch_multi(coord, DSS_BANDS, size, pixels, **grid)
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
            "fallback_reason": fallback_reason,
        }


def _render_color(
    target, resolved_name, coord, size, pixels, bands, palette, composite,
    stretch, interval, percentile, out, fetch_coord=None,
    projection=None, coordinates=None, field_arcmin=None, all_sky=False,
    vmin=None, vmax=None, invert=False, show_stats=False, hips_ids=(),
) -> None:
    grid_kwargs = {
        "projection": projection,
        "coordinates": coordinates,
        "field_arcmin": field_arcmin,
    }
    try:
        if hips_ids:
            channels, meta = _fetch_hips_bands(coord, hips_ids, size, pixels)
        else:
            channels, meta = _fetch_color_bands(
                fetch_coord if fetch_coord is not None else coord,
                size,
                pixels,
                palette,
                bands,
                grid_kwargs=grid_kwargs,
            )
    except (fetch_mod.FetchError, ValueError) as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    band_names = [c[2] for c in channels]
    typer.echo(f"Fetched bands (R,G,B): {band_names}  palette: {meta['palette']}")

    if show_stats:
        for channel, (data, _h, name) in zip("RGB", channels):
            typer.echo(f"\n{channel}: {name}")
            values = data[np.isfinite(data)] if hips_ids else render.clean_data(data)
            typer.echo(stats_mod.format_stats(stats_mod.compute_stats(values)))
        return

    cleaned = [(render.clean_data(d), h) for d, h, _s in channels]
    aligned = color_mod.align_bands(cleaned)
    if not color_mod.check_alignment(aligned):
        typer.echo(
            "Warning: band alignment check found a >3px offset; "
            "colors may fringe on stars.",
            err=True,
        )

    r, g, b = aligned

    # hips2fits marks uncovered pixels NaN and puts every band on one grid, so
    # background stats can skip them exactly.
    covered = None
    if hips_ids:
        covered = np.logical_and.reduce([np.isfinite(d) for d, _h, _s in channels])
        _warn_partial_coverage(covered)
        if not covered.any():
            typer.echo("Error: no part of the frame is covered by all three surveys.", err=True)
            raise typer.Exit(1)
        if covered.all():
            covered = None

    # An all-sky projection leaves the frame corners outside the projection;
    # they arrive as zeros and would otherwise skew every statistic below.
    valid = color_mod.projection_valid_mask(channels[0][1])
    if valid is not None:
        typer.echo(
            f"Out-of-projection corners masked: {100 * (1 - valid.mean()):.1f}% "
            "of the frame excluded from the interval."
        )

    if composite == "shared":
        rgb_u8 = color_mod.composite_shared(
            r, g, b,
            stretch=stretch,
            percentile_lo=SHARED_PCT_LO,
            percentile_hi=SHARED_PCT_HI,
            valid=valid if covered is None else covered,
        )
        composite_params = {
            "stretch": stretch,
            "percentile_lo": SHARED_PCT_LO,
            "percentile_hi": SHARED_PCT_HI,
            "masked_fraction": None if valid is None else float(1 - valid.mean()),
        }
    elif composite == "lupton":
        samples = [c if covered is None else c[covered] for c in (r, g, b)]
        channel_scale = None
        if hips_ids:
            # Arbitrary HiPS don't share units (Pan-STARRS g is ~500x its r and
            # i, which rendered solid blue), so put each band in units of its
            # own background noise first.
            channel_scale = [
                color_mod.estimate_stretch(s, 1.0) or float(np.std(s)) or 1.0
                for s in samples
            ]
            r, g, b = (c / k for c, k in zip((r, g, b), channel_scale))
            samples = [s / k for s, k in zip(samples, channel_scale)]
        black_points = [color_mod.estimate_black_point(c) for c in samples]
        lupton_stretch = color_mod.estimate_stretch(
            samples[0], LUPTON_STRETCH_SIGMA_MULTIPLE
        )
        if hips_ids and not lupton_stretch > 0:
            # A nearly constant red band clips to zero spread; Lupton divides by this.
            lupton_stretch = LUPTON_STRETCH_SIGMA_MULTIPLE
        rgb_u8 = color_mod.composite_lupton(
            r, g, b, stretch=lupton_stretch, q=LUPTON_Q, minimum=black_points
        )
        composite_params = {
            "stretch": lupton_stretch,
            "Q": LUPTON_Q,
            "minimum": black_points,
        }
        if channel_scale is not None:
            composite_params["channel_scale"] = channel_scale
    elif covered is not None and interval != "manual":
        scaled, limits = [], []
        for c in (r, g, b):
            lo, hi = render.interval_limits(c[covered], interval, percentile)
            scaled.append(
                render.normalize(c, stretch=stretch, interval="manual", vmin=lo, vmax=hi)
            )
            limits.append([lo, hi])
        rgb_u8 = np.clip(np.stack(scaled, axis=-1) * 255.0, 0, 255).astype(np.uint8)
        composite_params = {
            "stretch": stretch,
            "interval": interval,
            "percentile": percentile if interval == "percentile" else None,
            "per_channel_limits": limits,
        }
    else:
        rgb_u8 = color_mod.composite_manual(
            r,
            g,
            b,
            stretch=stretch,
            interval=interval,
            percentile=percentile if interval == "percentile" else None,
            vmin=vmin if interval == "manual" else None,
            vmax=vmax if interval == "manual" else None,
        )
        composite_params = {
            "stretch": stretch,
            "interval": interval,
            "percentile": percentile if interval == "percentile" else None,
            "vmin": vmin if interval == "manual" else None,
            "vmax": vmax if interval == "manual" else None,
        }

    if invert:
        rgb_u8 = 255 - rgb_u8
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
        **_grid_metadata(coord, projection, coordinates, field_arcmin, all_sky),
        "source": "hips2fits" if hips_ids else "skyview",
        "palette": meta["palette"],
        "false_color": meta["false_color"],
        "green_synthetic": meta["green_synthetic"],
        "fallback_reason": meta.get("fallback_reason"),
        "bands": {"R": band_names[0], "G": band_names[1], "B": band_names[2]},
        "composite": composite,
        "composite_params": composite_params,
        "inverted": invert,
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


def _composite_mast(channels, meta):
    """Already-aligned MAST channels -> (image, composite name, params).

    image is uint8 HxWx3 for color and a [0, 1] float array for a single band.
    """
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
        image = np.clip(np.stack(scaled, axis=-1) * 255.0, 0, 255).astype(np.uint8)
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
        # Stats from the raw channels' finite pixels: `cleaned` has the drizzle
        # border filled with the minimum, which drags the background down.
        finite = [d[np.isfinite(d) & (d != 0.0)] for d, _h, _lbl in channels]
        black_points = [color_mod.estimate_black_point(f) for f in finite]
        lupton_stretch = color_mod.estimate_stretch(
            finite[0], MAST_LUPTON_STRETCH_SIGMA_MULTIPLE
        )
        image = color_mod.composite_lupton(
            r, g, b, stretch=lupton_stretch, q=MAST_LUPTON_Q, minimum=black_points
        )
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
        image, vmin, vmax = _asinh_valid(
            channels[0][0], MAST_SINGLE_BAND_HI_PCT
        )
        composite = "grayscale"
        composite_params = {
            "stretch": "asinh", "interval": "manual", "vmin": vmin, "vmax": vmax,
            "note": f"vmin=median, vmax=p{MAST_SINGLE_BAND_HI_PCT} over valid pixels",
        }

    return image, composite, composite_params


def _save_mast(
    target, resolved_name, coord, channels, meta,
    stretch, interval, percentile, out,
) -> None:
    """Composite already-aligned MAST channels and write PNG + provenance sidecar."""
    band_names = [c[2] for c in channels]
    image, composite, composite_params = _composite_mast(channels, meta)
    if image.ndim == 3:
        png_bytes = render.to_png_bytes_rgb(image)
    else:
        png_bytes = render.to_png_bytes(image)

    narrowband = str(meta.get("palette_mapping", "")).startswith("narrowband")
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


def _render_jwst(
    target, resolved_name, coord, jwst_filter, jwst_instrument, max_side, frame, out,
) -> None:
    """Render JWST imagery from MAST. Like --mast, never falls back to a survey."""
    from skyrender import jwst as jwst_mod

    try:
        channels, meta = jwst_mod.build_channels(
            coord,
            radius_arcmin=JWST_RADIUS_ARCMIN,
            forced_filter=jwst_filter,
            forced_instrument=jwst_instrument,
            max_side=max_side,
            frame=frame,
            log=typer.echo,
        )
    except jwst_mod.MastError as exc:
        typer.echo(f"Error: JWST - {exc}", err=True)
        raise typer.Exit(1)

    try:
        image, _valid, per_channel = jwst_mod.to_image(channels)
    except jwst_mod.MastError as exc:
        typer.echo(f"Error: JWST - {exc}", err=True)
        raise typer.Exit(1)

    if image.ndim == 3:
        png_bytes = render.to_png_bytes_rgb(image)
        composite = "infrared"
    else:
        png_bytes = render.to_png_bytes(image)
        composite = "grayscale"

    png_path, json_path = gallery.build_color_paths(
        out, target, "jwst", composite, datetime.now(timezone.utc)
    )
    png_path.write_bytes(png_bytes)
    gallery.write_sidecar(json_path, {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "bands_rgb": [c[2] for c in channels],
        "composite": composite,
        "composite_params": {
            "stretch": "asinh",
            "percentiles": [jwst_mod.LO_PCT, jwst_mod.HI_PCT],
            "per_channel": per_channel,
        },
        "rendered_utc": gallery.utc_now_iso(),
        "mast": meta,
    })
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
    size: float = typer.Option(30, help="Field radius in arcminutes (30 = a 60' wide image)"),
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
    size: float = typer.Option(30, help="Field radius in arcminutes (survey mode)"),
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


poster_app = typer.Typer(add_completion=False)


@poster_app.command()
def poster(
    target: str = typer.Argument(
        ..., help="Object name or coordinates, same as the main command"
    ),
    size: float = typer.Option(
        8, min=0.1, help="Field radius in arcminutes (8 = each panel is 16' across)"
    ),
    pixels: int = typer.Option(600, min=100, help="Size of each panel in pixels"),
    title: Optional[str] = typer.Option(None, help="Heading (default: the target)"),
    out: Path = typer.Option(Path("gallery"), help="Override output directory"),
) -> None:
    """Render one target from X-ray to radio as a six-panel poster."""
    try:
        coord, resolved_name = resolve(target)
    except ResolutionError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    typer.echo(_position_line(target, resolved_name, coord))
    typer.echo(f"Fetching {len(poster_mod.BANDS)} wavelengths...")

    panels = poster_mod.fetch_panels(coord, size, pixels)
    for panel in panels:
        detail = panel.source.hips_id if panel.source else panel.problem
        typer.echo(f"  {panel.band.name:14s} {detail}")

    if all(panel.image is None for panel in panels):
        typer.echo("Error: no wavelength could be loaded; nothing to render.", err=True)
        raise typer.Exit(1)

    subtitle = (
        f"RA {coord.ra.deg:.3f}   Dec {coord.dec.deg:+.3f}   "
        f"{2 * size:g} arcmin across   north up"
    )
    png_bytes = poster_mod.compose(panels, title or target, subtitle, pixels)

    png_path, json_path = gallery.build_color_paths(
        out, target, "poster", "multiwavelength", datetime.now(timezone.utc)
    )
    png_path.write_bytes(png_bytes)
    gallery.write_sidecar(json_path, {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": coord.ra.deg,
        "dec_deg": coord.dec.deg,
        "source": "hips2fits",
        "size_arcmin": size,
        "pixels": pixels,
        "panels": [
            {
                "band": panel.band.name,
                "survey": panel.source.hips_id if panel.source else None,
                "problem": panel.problem,
            }
            for panel in panels
        ],
        "rendered_utc": gallery.utc_now_iso(),
    })
    typer.echo(f"Saved {png_path}")
    typer.echo(f"Saved {json_path}")


tonight_app = typer.Typer(add_completion=False)

TONIGHT_HIPS = "CDS/P/DSS2/color"


@tonight_app.command()
def tonight(
    place: str = typer.Argument(
        ..., help='A city ("Denver", "Portland, ME", "Paris, France") or "lat,lon"'
    ),
    pictures: int = typer.Option(3, min=0, help="How many of the best objects to render"),
    show: int = typer.Option(6, min=1, help="How many objects to list"),
    day: Optional[str] = typer.Option(
        None, "--date", help="Plan another night instead, e.g. 2027-01-15"
    ),
    pixels: int = typer.Option(1200, min=100, help="Size of each picture in pixels"),
    out: Path = typer.Option(Path("gallery"), help="Override output directory"),
) -> None:
    """What you can see from your city after dark tonight, with pictures of the best."""
    from datetime import date as date_cls
    from datetime import timedelta
    from zoneinfo import ZoneInfo

    from skyrender import tonight as tonight_mod

    chosen = None
    if day is not None:
        try:
            chosen = date_cls.fromisoformat(day)
        except ValueError:
            typer.echo("Error: --date should look like 2027-01-15.", err=True)
            raise typer.Exit(1)

    try:
        where = tonight_mod.find_place(place)
    except tonight_mod.TonightError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    now = datetime.now(ZoneInfo(where.tz))
    night_of = chosen or tonight_mod.which_day(now)
    night = tonight_mod.plan_night(
        where, night_of, not_before=None if chosen else now
    )
    clouds = None
    if night.start is not None:
        clouds = tonight_mod.cloud_cover(where, night.start, night.end)

    typer.echo(tonight_mod.describe(where, night_of, night, clouds, show))

    best = night.objects[:pictures]
    if not best:
        return
    typer.echo(f"\nRendering the top {len(best)}...")
    for sighting in best:
        obj = sighting.obj
        coord = SkyCoord(obj.ra * u.deg, obj.dec * u.deg)
        try:
            data, header = hips_mod.fetch_hips(coord, TONIGHT_HIPS, obj.radius_arcmin, pixels)
        except fetch_mod.FetchError as exc:
            typer.echo(f"  {obj.name}: couldn't get a picture ({exc})", err=True)
            continue
        png_path, json_path = gallery.build_color_paths(
            out, obj.name, "tonight", "dss2", datetime.now(timezone.utc)
        )
        png_path.write_bytes(render.to_png_bytes_rgb(data))
        gallery.write_sidecar(json_path, {
            "target_input": obj.name,
            "resolved_name": obj.catalog_id,
            "ra_deg": obj.ra,
            "dec_deg": obj.dec,
            "source": "hips2fits",
            "survey": TONIGHT_HIPS,
            "size_arcmin": obj.radius_arcmin,
            "pixels": pixels,
            "night_of": night_of.isoformat(),
            "rendered_utc": gallery.utc_now_iso(),
            "fits_header_subset": gallery.header_subset(header),
        })
        typer.echo(f"  {obj.name} -> {png_path}")


zoom_app = typer.Typer(add_completion=False)


def _zoom_telescopes(coord, hubble: bool, webb: bool):
    """Fetch whichever of Hubble and JWST has the target. Missing ones are skipped."""
    from skyrender import jwst as jwst_mod
    from skyrender import mast as mast_mod
    from skyrender import zoom as zoom_mod

    scopes = []
    if hubble:
        typer.echo("Looking for Hubble images (the first time can take several minutes)...")
        try:
            channels, meta = mast_mod.build_channels(
                coord, radius_arcmin=MAST_RADIUS_ARCMIN, frame="sky", log=typer.echo
            )
        except mast_mod.MastError as exc:
            typer.echo(f"  No Hubble for this one ({exc})")
        else:
            image, _composite, _params = _composite_mast(channels, meta)
            if image.ndim == 2:
                gray = np.clip(image * 255, 0, 255).astype(np.uint8)
                image = np.dstack([gray] * 3)
            valid = np.logical_and.reduce(
                [np.isfinite(d) & (d != 0.0) for d, _h, _f in channels]
            )
            scopes.append(zoom_mod.Telescope(image, valid, channels[0][1], "Hubble"))
    if webb:
        typer.echo("Looking for James Webb images...")
        try:
            channels, _meta = jwst_mod.build_channels(
                coord, radius_arcmin=JWST_RADIUS_ARCMIN, frame="sky",
                max_side=zoom_mod.JWST_PIXELS, log=typer.echo,
            )
            image, valid, _per_channel = jwst_mod.to_image(channels)
        except jwst_mod.MastError as exc:
            typer.echo(f"  No James Webb for this one ({exc})")
        else:
            if image.ndim == 2:
                gray = np.clip(image * 255, 0, 255).astype(np.uint8)
                image = np.dstack([gray] * 3)
            scopes.append(
                zoom_mod.Telescope(image, valid, channels[0][1], "James Webb, infrared")
            )
    return scopes


@zoom_app.command()
def zoom(
    target: str = typer.Argument(
        ..., help='Object name or coordinates, e.g. "Pillars of Creation", M51'
    ),
    seconds: float = typer.Option(26, min=4, max=300, help="Length of the video"),
    fps: int = typer.Option(30, min=10, max=60, help="Frames per second"),
    height: int = typer.Option(1080, min=240, max=2160, help="Video height; width is 16:9"),
    hubble: bool = typer.Option(True, "--hubble/--no-hubble", help="Include Hubble if it has the target"),
    webb: bool = typer.Option(True, "--jwst/--no-jwst", help="Include JWST if it has the target"),
    out: Path = typer.Option(Path("gallery"), help="Override output directory"),
) -> None:
    """Make a video that zooms from the wide sky into a target, ending on Hubble and JWST."""
    from skyrender import zoom as zoom_mod

    query = zoom_mod.NICKNAMES.get(target.strip().lower(), target)
    try:
        coord, resolved_name = resolve(query)
    except ResolutionError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)
    typer.echo(_position_line(target, resolved_name, coord))

    telescopes = _zoom_telescopes(coord, hubble, webb)
    if telescopes:
        typer.echo("Lining up the images...")
        center, end_width, roll, scope_layers = zoom_mod.build_telescope_layers(
            telescopes, log=typer.echo,
            framing=zoom_mod.FRAMINGS.get(target.strip().lower()),
        )
    else:
        center, end_width, roll, scope_layers = coord, zoom_mod.SURVEY_ONLY_END_DEG, 0.0, []

    try:
        surveys = zoom_mod.fetch_survey_layers(center, end_width, log=typer.echo)
    except fetch_mod.FetchError as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(1)

    width = int(round(height * 16 / 9 / 2)) * 2
    size = (width, height - height % 2)
    mp4_path, json_path = gallery.build_color_paths(
        out, target, "zoom", "video", datetime.now(timezone.utc)
    )
    mp4_path = mp4_path.with_suffix(".mp4")
    typer.echo(f"Making the video ({seconds:g} seconds, {size[0]}x{size[1]})...")
    frames = zoom_mod.write_video(
        mp4_path, seconds, fps, size, surveys, scope_layers, end_width, roll, log=typer.echo
    )
    gallery.write_sidecar(json_path, {
        "target_input": target,
        "resolved_name": resolved_name,
        "ra_deg": center.icrs.ra.deg,
        "dec_deg": center.icrs.dec.deg,
        "telescopes": [layer.label for layer in scope_layers],
        "start_width_deg": zoom_mod.START_WIDTH_DEG,
        "end_width_deg": end_width,
        "seconds": seconds,
        "fps": fps,
        "size": list(size),
        "frames": frames,
        "rendered_utc": gallery.utc_now_iso(),
    })
    typer.echo(f"Saved {mp4_path}")
    typer.echo(f"Saved {json_path}")


def app() -> None:
    """Entry point: dispatches to a subcommand or the default render."""
    if len(sys.argv) > 1 and sys.argv[1] == "sweep":
        sys.argv.pop(1)
        sweep_app()
    elif len(sys.argv) > 1 and sys.argv[1] == "poster":
        sys.argv.pop(1)
        poster_app()
    elif len(sys.argv) > 1 and sys.argv[1] == "tonight":
        sys.argv.pop(1)
        tonight_app()
    elif len(sys.argv) > 1 and sys.argv[1] == "zoom":
        sys.argv.pop(1)
        zoom_app()
    elif len(sys.argv) > 1 and sys.argv[1] == "random":
        sys.argv.pop(1)
        random_app()
    else:
        render_app()


if __name__ == "__main__":
    app()
