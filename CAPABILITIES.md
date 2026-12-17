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
| Mellinger | Red, Green, Blue | All-sky optical mosaic — a finished, colour-balanced image, not raw counts. The one to use for `--all-sky` |
| **HST** (via `--mast`) | ACS/WFC, ACS/HRC, WFC3/UVIS, WFC3/IR, WFPC2 — broadband B/V/I + narrowband lines | **Pointing-based, not all-sky.** Only where Hubble has actually observed; per-pointing, not a mosaic |

The first five come from SkyView (all-sky-ish cutout services). HST is different
in kind — a *catalog* of individual pointings, fetched from MAST; see the Hubble
section below. `--list-surveys` prints SkyView's full list; above is only what's
been exercised here.

### CDS hips2fits — `--hips`

A second cutout source, separate from SkyView. Takes one science HiPS id
(grayscale), one colour HiPS id (saved as is), or three science ids in R,G,B
order (Lupton, each band first scaled by its own background noise). Ids:
https://aladin.cds.unistra.fr/hips/list. Verified live on M51:

| `--hips` | Result |
|---|---|
| `CDS/P/2MASS/K` | Grayscale near-IR |
| `CDS/P/DSS2/color` | Ready-made colour |
| `CDS/P/PanSTARRS/DR1/color-i-r-g` | Ready-made colour |
| `CDS/P/SDSS9/i,CDS/P/SDSS9/r,CDS/P/SDSS9/g` | Three-band colour, very good |
| `CDS/P/2MASS/K,CDS/P/2MASS/H,CDS/P/2MASS/J` | Three-band infrared false color |

- **Don't composite Pan-STARRS DR1 `i,r,g` as three ids** — `g` is stored on a
  non-matching scale and the colour comes out wrong. Use `color-i-r-g`.
- Partial coverage renders with a warning; no coverage is a `FetchError`; a
  timeout or outage is a `ServiceError` and is never reported as a gap.
- Not combinable with `--mast`, `--survey`, `--bands`, `--palette`, `--all-sky`,
  `--projection`, `--coordinates`.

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

`--composite shared` is the third option: **one identical curve across all
three channels**, with the interval taken over all three together. It is the
only hue-preserving composite, because it never rescales one channel relative
to another — `manual` does that per channel, `lupton` does it via per-channel
black points. Use it when the source is already colour-balanced (an all-sky
mosaic like Mellinger) or when the field is so crowded that Lupton's
sigma-derived stretch misfires. Interval is p25 → true max, linear; see
`TUNING_NOTES.md` for why those and not the usual p99.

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
- **A wide SkyView mosaic can come back mostly empty, filled with zeros.**
  Measured on a 10° 2MASS request at the galactic centre: **48.1% of the frame
  is exactly 0**, with the gaps differing per band. Nothing detects this —
  `clean_data` only handles NaN, and `projection_valid_mask` correctly returns
  `None` because a Tan frame *is* fully on-sky; these are coverage gaps, not
  projection geometry. Check the zero fraction before trusting any statistic
  from a wide field. SkyView's `deedger` parameter (which the tool does not
  currently pass) addresses tile background mismatch but cannot fill gaps.
- A saturated SDSS star shows genuine colored diffraction spikes in
  every composite tried — confirmed as per-band CCD blooming via the
  alignment check, not a misalignment bug.

## Failure modes and fallbacks

- No coverage / empty image → `FetchError`, exits naming the survey and
  suggesting `--list-surveys`.
- `fetch_multi` is all-or-nothing per band set — one missing/empty band
  fails the whole fetch, no partial-band rendering.
- `natural` palette only: SDSS failure auto-retries as DSS2 Red/Blue +
  synthetic green. A coverage gap is logged as such; a timeout or outage
  warns that it is *not* a gap and is recorded in the sidecar as
  `fallback_reason`.
- SIMBAD down or busy → name lookup falls back to Sesame.
- Band misalignment (reference-peak tracked per channel, not
  brightest-pixel-per-band) → warning only, render still proceeds.
- `--interval manual` without both `--vmin`/`--vmax` → error, no fetch.
- `--color` with `--interval manual` but not `--composite manual` → error, no
  fetch. `--invert` and `--stats` work with `--color`; both are rejected with
  `--mast`.
- `--size` is a radius: `--size 30` is a 60′ field, on SkyView and `--hips`.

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

## JWST (MAST) — `--jwst`

`skyrender M74 --jwst` renders public level 3 NIRCam or MIRI mosaics. Code is in
`skyrender/jwst.py`.

- Filters: longest → R, nearest the log-middle → G, shortest → B, from the wide
  and medium bands at one pointing. Fewer than three → grayscale. Narrowband
  only via `--jwst-filter`.
- NIRCam by default when both cameras cover the target equally well;
  `--jwst-instrument miri` for the dust view.
- Files are up to ~5 GB each. The SCI plane is read with HTTP range requests
  from MAST's public S3 copy and block-averaged while streaming (roughly
  10–500 MB transferred per filter). No disk cache, so re-running re-reads.
- `--pixels` is the approximate long side (default 2048; binning is by whole
  factors, so the result is at or a bit under it). `--frame` works as for `--mast`.
- Verified by eye: Pillars of Creation (NIRCam, ~1 min), M74 (NIRCam, ~35 s),
  Stephan's Quintet (MIRI, ~35 s).
- Known: MIRI frames keep visible background gradients and tile edges. Saturated
  star cores are filled in white. One pointing only, no stitching across programs.
- Errors if there is no coverage; never falls back to a survey.

## Zoom video — `zoom`

`skyrender zoom "Pillars of Creation"` writes an H.264 MP4. Code is in
`skyrender/zoom.py`; encoding uses the ffmpeg binary bundled with `imageio-ffmpeg`.

- Every layer is a north-up TAN image centred on the same point, so a frame is
  just scale + roll. The closing shot is the largest 16:9 rectangle that fits
  inside the Hubble/JWST overlap, unless the target has a hand-picked one
  (`FRAMINGS` in `zoom.py`; the Pillars of Creation does).
- Over-bright survey frames are auto-exposed (DSS is burned out inside bright
  nebulae), and the survey dims behind a telescope image once it arrives.
- Hubble is nudged onto JWST by star cross-correlation before the crossfade.
- Each telescope uses the same automatic pointing/filter choice as `--mast` and
  `--jwst`, so a bad automatic pick there is a bad ending here. `--no-hubble` /
  `--no-jwst` drop one.
- A few names that aren't catalog names are built in (`NICKNAMES` in `zoom.py`).

## What's up tonight — `tonight`

`skyrender tonight "Denver, CO"`. Code is in `skyrender/tonight.py`.

- Darkness = sun below -12 degrees (falls back to -6 and says so).
- Objects come from a built-in list of ~40 showpieces, both hemispheres; no SIMBAD.
  Ranked by brightness, altitude, equipment needed and moonlight.
- City lookup and cloud forecast need Open-Meteo; `"lat,lon"` works without the lookup,
  and a missing forecast only drops the clouds line.
- Pictures are DSS2 color via hips2fits.

## All-sky panoramas — `--all-sky`

`skyrender --all-sky --bands "Mellinger Red,Mellinger Green,Mellinger Blue"`
renders the whole sphere: the Milky Way as a band across the sky, not a cutout
of one object. TARGET becomes optional and only chooses which longitude sits in
the middle (default: the galactic centre).

- Sets three things at once: **360x180 degrees**, **Aitoff projection**
  (`--projection Ait`) and **galactic coordinates** (`--coordinates
  Galactic`). Tan, SkyView's default, cannot cover the sky at all; equatorial
  coordinates put the plane on a diagonal. Explicit flags still override.
- **Needs a genuinely all-sky survey.** Mellinger RGB for the visible Milky
  Way; 2MASS, WISE, IRAS, Planck, `0408MHz` and ROSAT are also all-sky. A
  tiled optical survey like DSS2 will not mosaic the whole sphere.
- **Defaults to `--composite shared`**, not the locked `lupton` — see above and
  `TUNING_NOTES.md`. The all-sky optical mosaics are finished images, and
  Lupton re-balances them (Mellinger came out blue).
- **36% of the frame is not data.** An Aitoff frame inscribes the sphere in its
  bounding box, so the corners fall outside the projection — exactly `1 - 2/pi`.
  SkyView returns them as **zeros, not NaN**, so they are invisible to
  `clean_data` and poison every percentile. `color.projection_valid_mask`
  recovers the true footprint from the WCS and the composite reports how much
  it masked. This is the same trap as the MAST NaN border, one step nastier.
- `--projection` and `--coordinates` also work on their own, on any render —
  `--all-sky` is just the preset that sets both plus the geometry.

`--all-sky` cannot be combined with `--mast` (HST fetches individual ~3 arcmin
pointings; there is nothing all-sky about it) and errors if you try.

## `random`

`skyrender random [--mast]` renders a random Messier object. With `--mast` it
tries Hubble first and falls back to survey data if HST has no coverage — the
one place a MAST→survey fallback is allowed.

## Multiwavelength poster — `poster`

`skyrender poster M51` renders six panels (X-ray, UV, visible, near-IR, mid-IR,
radio) into one PNG with a JSON sidecar recording which survey fed each panel.
Sources and their fallback order live in `BANDS` in `skyrender/poster.py`.
Verified live on M51 (LOFAR radio) and Centaurus A (falls back to SUMSS radio).
Panels are stretched independently for display, so brightness is not comparable
between wavelengths. Survey tile seams show through where they exist (visible in
2MASS on Centaurus A).

## Testing

`pip install -e ".[dev]"` then `pytest`. 375 tests.

Almost all of it is unit-only and network-free, but **one test is not**:
`tests/test_fetch.py::test_fetch_m51_returns_valid_2d_array` makes live SIMBAD
and SkyView calls. It predates the `integration` marker and was never tagged, so
the claim elsewhere that the default run is network-free "by construction" is
not currently true — it is network-free by *convention* everywhere except that
one test. Marking it `@pytest.mark.integration` would close the gap.

Line coverage (`pytest --cov=skyrender`), current:

| Module | Coverage | Note |
|---|---|---|
| `render.py` | 100% | normalize/stretch/interval, PNG encoding, contact sheet |
| `color.py` | 100% | alignment, black points, Lupton + manual + shared compositing, projection mask |
| `gallery.py` | 100% | slugify, path layout, sidecar round-trips |
| `stats.py` | 100% | |
| `resolve.py` | 86% | |
| `fetch.py` | 54% | geometry kwargs fully covered; the SkyView calls need the network |
| `cli.py` | 48% | arg parsing + every error path + mode dispatch covered; the render orchestration bodies need the network |
| `mast.py` | 46% | pure selection/geometry logic covered; download/load/reproject paths need the network |
| **Total** | **59%** | |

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

# all-sky
skyrender --all-sky --bands "Mellinger Red,Mellinger Green,Mellinger Blue" --pixels 4096
skyrender --all-sky --bands "Mellinger Red,Mellinger Green,Mellinger Blue" --projection Car
skyrender "Sgr A*" --bands "Mellinger Red,Mellinger Green,Mellinger Blue" \
    --composite shared --size 600 --pixels 1536      # 20 deg galactic centre field
```
