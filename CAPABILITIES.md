# Capabilities

What `skyrender` can and can't do today. See `TUNING_NOTES.md` for the
reasoning behind defaults; this is the scannable reference.

## Surveys that work

Verified with real fetches (`--survey` for grayscale, or via a palette):

| Survey | Bands | Coverage |
|---|---|---|
| DSS2 | Red, Blue | All-sky, but not gap-free — see below |
| SDSS | i, r, g | Large but partial; skips much of the galactic plane |
| 2MASS | J, H, K (near-IR) | All-sky |
| GALEX | Near UV, Far UV | Partial — not all-sky like DSS/2MASS |
| ROSAT | RASS-Cnt Broad (X-ray) | All-sky, grayscale only, tested on Sgr A* |
| **HST** (via `--mast`) | ACS/WFC, ACS/HRC, WFC3/UVIS, WFC3/IR, WFPC2 — broadband B/V/I + narrowband lines | **Pointing-based, not all-sky.** Only where Hubble has actually observed; per-pointing, not a mosaic |

The first five come from SkyView (all-sky-ish cutout services). HST is different
in kind — a *catalog* of individual pointings, fetched from MAST; see the Hubble
section below. `--list-surveys` prints SkyView's full list; above is only what's
been exercised here.

## Color band combinations

| `--palette` | Bands (R,G,B) | Fallback |
|---|---|---|
| `natural` (default) | SDSS i/r/g | **Yes** — no SDSS → DSS2 Red/Blue + synthesized green (`0.5*Blue + 0.5*Red`) |
| `infrared` | 2MASS K/H/J | None needed — all-sky |
| `uv` | GALEX NUV/FUV, green synthesized | None coded |
| `--bands A,B,C` | Any 3 SkyView surveys, R,G,B | None — your responsibility |

Only `natural` has automatic fallback logic; a coverage gap on any other
palette is a hard error, not a silent retry.

Composite is `lupton` by default — one shared stretch, preserves true
relative brightness across channels. `--composite manual` (independent
per-channel stretch) is more vivid but demonstrated to invert the
dominant color on real data (M42 came out blue-white, not red) — use it
for a punchy look, not for photometric accuracy.

## Known limitations

- **SDSS avoids the galactic plane**, not guessable from Dec alone (M31,
  +41°, has none; M42, -5.4°, does) — always fetch-and-fall-back.
- **DSS2 has regional gaps and scan artifacts** — a real stitching seam
  is baked into the raw FITS for both M31 and M51, same frame position.
- **2MASS shows stars, not emission nebulae** — near-IR misses the
  Hα/[OIII] glow that's obvious in optical imagery, so an emission
  nebula (e.g. M8) composites as a bare starfield. Not fixable by tuning:
  it's bandpass physics. **Resolved via `--mast`** — M8 now renders in
  the Hubble narrowband palette ([NII]→R, Hα→G, [OIII]→B) from WFC3/UVIS.
- **GALEX coverage is partial**, unlike DSS/2MASS/ROSAT, with no
  fallback coded for a UV gap.
- A saturated SDSS star shows genuine colored diffraction spikes in
  every composite tried — confirmed as per-band CCD blooming via the
  alignment check, not a misalignment bug.

## Failure modes and fallbacks

- No coverage / empty image → `FetchError`, exits naming the survey and
  suggesting `--list-surveys`.
- `fetch_multi` is all-or-nothing per band set — one missing/empty band
  fails the whole fetch, no partial-band rendering.
- `natural` palette only: SDSS failure auto-retries as DSS2 Red/Blue +
  synthetic green (logged to stdout).
- Band misalignment (reference-peak tracked per channel, not
  brightest-pixel-per-band) → warning only, render still proceeds.
- `--interval manual` without both `--vmin`/`--vmax` → error, no fetch.

## Hubble (MAST) — `--mast`

`skyrender M51 --mast` fetches real Hubble imagery from MAST instead of a
survey. Pipeline: cone-search HST observations → pick the richest **single
program + pointing** near the target (instrument-ranked: ACS/WFC, WFC3 first)
→ download the drizzled (calib_level ≥2) science products → reproject to a
common grid, crop to the exposed field, sigma-clip-stack co-located exposures
→ composite.

- Filter selection is tiered: **broadband B/V/I** (true-ish color, Lupton) →
  **narrowband emission lines** (Hubble palette: SII→R, Hα→G, OIII→B; falls
  back to wavelength order, e.g. NII standing in for SII) → three broadband by
  wavelength spread → **single-band** grayscale. The sidecar records which tier
  ran (`palette_mapping`) and the line→channel map.
- Narrowband channels are scaled **independently**, not with Lupton: these are
  isolated emission lines, so there is no true relative brightness to preserve,
  and one line (usually Hα) would otherwise drown the others.
- **Color requires 3+ filters from ONE instrument at ONE pointing.** A target
  can have dozens of filters overall and still render grayscale, because they're
  spread across programs/pointings whose footprints don't overlap — mixing those
  gives a misaligned composite or an empty channel. Single-filter pointing ⇒
  single-band grayscale (M13 does this; the sidecar names the filter).
- **HST composite parameters are separate from the locked survey-color ones.**
  Broadband HST uses Lupton with `stretch = 8 × the R channel's sigma-clipped
  std` and `Q = 8`; survey color uses `67×` and `Q = 4`. HST pixel values (e⁻/s)
  are far smaller, so the survey multiple rendered HST fields near-black.
- **Single-band HST** uses asinh with `vmin = median`, `vmax = p99`, computed
  over **valid pixels only** — the drizzle NaN border (up to ~50% of the frame)
  otherwise poisons a percentile interval and washes the image white. `p99`
  rather than `p99.9`: a few bright giants far out in the tail were crushing
  M13's faint cluster population.
- **One deep footprint, not a mosaic.** An ACS field is ~3.4′ — smaller than
  these galaxies — so you get a sharp Hubble *field* (resolved stars, dust,
  nebulosity), not the full-galaxy poster. M31 especially: Hubble's field is
  tiny vs. Andromeda, so there is no single-frame poster — you get a dense
  bulge star field.
- `--mast-filter F814W` forces one filter; `--mast-instrument ACS` restricts
  the instrument. Explicit `--mast` **errors** if HST lacks coverage — it never
  silently falls back to survey data.
- **`--frame detector` (default) | `sky`.** Drizzled products are resampled
  north-up, so a detector that sat at a position angle lands as a tilted
  rectangle wasting ~half the frame on black corners. `detector` rotates back to
  the native orientation so the exposure fills the frame (M8: 50%→94%, M13:
  61%→93%). Use `sky` for north-up — the only framing whose pixel grid still
  matches the recorded WCS (the sidecar flags this as `wcs_valid_for_pixels`).
  Affects `--mast` only; survey cutouts are already north-up and filled.
- Excludes proprietary data, HAP skycell super-mosaics, and white-light
  "total"/"detection" products. ~0.3–0.6 GB/target to a temp dir. Sidecar
  records full provenance (footprint, instruments, programs, filters, obs IDs).

## `random`

`skyrender random [--mast]` renders a random Messier object. With `--mast` it
tries Hubble first and falls back to survey data if HST has no coverage — the
one place a MAST→survey fallback is allowed.

## Testing

`pip install -e ".[dev]"` then `pytest`. The default run is **unit-only and
network-free** — 174 tests in <10s, no SkyView/MAST calls, no API quota. Any
future live test must be marked `@pytest.mark.integration` (excluded by default;
run with `pytest -m integration`).

Line coverage (`pytest --cov=skyrender`), current:

| Module | Coverage | Note |
|---|---|---|
| `render.py` | 100% | normalize/stretch/interval, PNG encoding, contact sheet |
| `color.py` | 100% | alignment, black points, Lupton + manual compositing |
| `gallery.py` | 100% | slugify, path layout, sidecar round-trips |
| `stats.py` | 100% | |
| `resolve.py` | 86% | |
| `mast.py` | 46% | pure selection/geometry logic covered; download/load/reproject paths need the network |
| `fetch.py` | 46% | request wrappers; the SkyView calls need the network |
| `cli.py` | 41% | arg parsing + every error path + mode dispatch covered; the render orchestration bodies need the network |
| **Total** | **56%** | |

The uncovered lines are almost entirely the network I/O the unit suite
deliberately doesn't touch (see the coverage `Missing` column). The pure logic —
the parts that produced every visual bug this project has hit — is covered.

**Regression tests** (`tests/test_regressions.py`) pin the five bugs previously
found only by eye: mixed-instrument speckle, identical-channel "total" product,
empty-blue-channel from merged proposals, NaN-poisoned percentiles (M8 washout),
and over-aggressive vmax crushing the faint population (M13). Two were verified
to fail when their fix is reverted. These are the highest-value tests here — each
guards a bug that already cost real debugging time.

## Not implemented yet

- JWST imagery (MAST has it; Hubble is the current focus)
- Full-galaxy HST mosaicking (single footprint only, by design)
- Fink / ANTARES alert stream ingestion (phase 4)
- Web UI

## Examples known to work well

```bash
skyrender M51                                       # spiral arms, black sky, defaults only
skyrender M31 --size 120                             # dust lanes, M32 visible
skyrender M42 --stretch asinh --interval manual --vmin 10182 --vmax 20046
skyrender M51 --color                                # SDSS true color, lupton composite
skyrender "Sgr A*" --survey "RASS-Cnt Broad"         # ROSAT X-ray, galactic center
skyrender sweep M51                                  # 16-way contact sheet
skyrender M51 --mast                                 # Hubble ACS BVI color field (stars, dust)
skyrender M8 --mast                                  # Hubble palette: NII/Ha/OIII narrowband color
skyrender M13 --mast                                 # single-filter pointing -> grayscale globular
skyrender M8 --mast --mast-filter F547M              # force one filter (single band)
skyrender M31 --mast --mast-instrument ACS           # restrict to one instrument
skyrender M8 --mast --frame sky                      # north-up instead of detector framing
skyrender random --mast                              # random Messier, Hubble if available
```
