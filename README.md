# skyrender

A CLI tool. You give it a target name or coordinates. It fetches real
astronomical survey imagery (via SkyView), renders it to a viewable PNG
— grayscale or color — and saves it to a gallery folder alongside the
exact parameters that produced it.

No web UI, no alert streams.

![M8, the Lagoon Nebula, in Hubble narrowband](docs/images/m8-hubble-narrowband.png)

*M8 — `skyrender M8 --mast`. HST WFC3/UVIS narrowband (NII/Hα/OIII) composited
in the Hubble palette, detector-framed. The magenta stars are a real artifact of
narrowband compositing, not a bug.*

| | |
|---|---|
| ![M13 globular cluster](docs/images/m13-hubble.png) | ![M51, the Whirlpool Galaxy](docs/images/m51-sdss.png) |
| *M13 — `skyrender M13 --mast`. ACS/WFC F435W; only one filter at that pointing, so it renders grayscale.* | *M51 — `skyrender M51 --color`. SDSS i/r/g true color, Lupton composite.* |

![The Milky Way, all-sky](docs/images/milkyway-allsky.png)

*The whole sky — `skyrender --all-sky --bands "Mellinger Red,Mellinger Green,Mellinger Blue" --pixels 4096`.
Aitoff projection in galactic coordinates, so the plane lies flat across the
middle. Galactic bulge at centre, the Great Rift dust lanes along the plane,
both Magellanic Clouds lower right, Andromeda a smudge at left.*

## Setup from scratch

Requires Python 3.11+.

```bash
python -m venv .venv

# Windows
.venv\Scripts\activate

# macOS / Linux
source .venv/bin/activate

pip install -e .
```

Verify the environment:

```bash
python -c "import astropy, astroquery; print(astropy.__version__, astroquery.__version__)"
```

## Usage

```bash
skyrender M51
skyrender "NGC 5194" --survey "DSS2 Red" --size 30
skyrender M31 --size 120 --stretch log --interval percentile --percentile 99.5
skyrender "13h29m52s +47d11m43s" --stretch asinh --interval zscale
skyrender M42 --invert --out ./my_renders
skyrender --list-surveys
```

`--size` is the field **radius** in arcminutes: `--size 30` is an image 60′
across. Names are resolved with SIMBAD, falling back to Sesame if SIMBAD is
unavailable.

Defaults are `--stretch linear --interval percentile --percentile 99.0`
— tuned against real renders of M31, M51, and M42 (see
`TUNING_NOTES.md`). They're a solid general starting point, not a
guarantee: different targets have very different pixel distributions,
and the right combination is still found by iteration.

Each render produces a PNG and a JSON sidecar of the same name in
`gallery/YYYY-MM-DD/`, recording the target, survey, stretch, interval,
and resolved coordinates that produced it — so a good render is always
reproducible.

## Diagnosing a bad render

**`--stats`** prints the fetched pixel distribution (percentiles,
sigma-clipped median/std, how much of the range a handful of bright
pixels are eating) without rendering:

```bash
skyrender M42 --stats
```

**Manual interval** is the escape hatch when `--interval percentile`
is still guessing wrong. Read the sky/base level and a reasonable upper
bound off `--stats`, then set them directly:

```bash
skyrender M42 --stats
# median: 10182   99th pct: 20046
skyrender M42 --stretch asinh --interval manual --vmin 10182 --vmax 20046
```

This consistently beats automatic `percentile`/`zscale` on stubborn
targets, because the entire [0,1] display range gets spent on the
target instead of partly wasted on background noise or outlier pixels.

**`sweep`** renders one target across a 4×4 grid of stretch × interval
combinations in a single fetch, plus a labeled `contact_sheet.png` so
you can compare them at a glance:

```bash
skyrender sweep M51
```

Writes into `gallery/YYYY-MM-DD/{target}_sweep_{HHMMSS}/`: one PNG +
sidecar per combination, a `sweep.json` recording the grid, and
`contact_sheet.png`.

## Color

```bash
skyrender M51 --color                                  # auto: SDSS true color, falls back to DSS
skyrender M31 --color --size 120
skyrender M51 --palette infrared                        # 2MASS false color (implies --color)
skyrender M51 --palette uv                               # GALEX false color
skyrender M51 --bands "2MASS-K,2MASS-H,2MASS-J"          # explicit R,G,B override (implies --color)
skyrender M51 --color --composite manual                 # more vivid, non-photometric alternative
skyrender M51 --color --composite shared                 # one curve for all channels; preserves hue
```

`--color` auto-selects bands: SDSS true color (`SDSSi/r/g`) where it has
coverage, falling back to DSS2 Red/Blue with a synthesized green channel
(there is no DSS green band) where it doesn't. Bands are fetched in one
SkyView call, reprojected onto a common WCS to prevent color fringing
from band-to-band pixel misalignment, then composited.

Default composite is `lupton` — one shared, intensity-based stretch
applied to all three channels, which is what guarantees the rendered
color actually tracks the target's true relative brightness per band.
`--composite manual` (independent per-channel stretch, reusing the tuned
grayscale `normalize()`) looks more vivid and was briefly the default,
but got reverted: it has no mechanism to preserve relative brightness
between channels and was caught producing an inverted dominant color on
a real target (see the color section of `TUNING_NOTES.md`). Use `manual`
for a punchier gallery look; use the `lupton` default when you actually
care what color the thing is.

`--composite shared` is the third option and the only hue-preserving one: it
applies a single identical curve to all three channels, with the interval taken
over all three together, so no channel is ever rescaled relative to another.
That matters when the source is *already* colour-balanced (an all-sky mosaic) or
when the field is crowded enough that Lupton's sigma-derived stretch misfires —
10 degrees of solid galactic-centre star field gives a sigma of 254, and the
tuned `67×` multiple turns that into a stretch of 17003 and a black frame.

Color sidecars record the full configuration: which survey fed which
channel, whether green was synthesized, the composite method and all its
parameters, and the reference WCS — there are more knobs here than
grayscale, so reproducibility matters more, not less.

With `--color`, `--invert` inverts the composite and `--stats` prints each
band's pixel distribution instead of rendering. `--interval manual`
(`--vmin`/`--vmax`) needs `--composite manual`; the other composites pick their
own limits. If the SDSS request itself fails (timeout, outage), the DSS fallback
still runs but warns that it isn't a coverage gap, and the sidecar records the
error as `fallback_reason`.

## More surveys (hips2fits)

```bash
skyrender M51 --hips CDS/P/2MASS/K --size 8                                      # science data -> grayscale
skyrender M51 --hips CDS/P/DSS2/color --size 8                                   # colour survey -> saved as is
skyrender M51 --hips CDS/P/PanSTARRS/DR1/color-i-r-g --size 8                    # Pan-STARRS colour
skyrender M51 --hips "CDS/P/SDSS9/i,CDS/P/SDSS9/r,CDS/P/SDSS9/g" --size 8        # three bands, R,G,B
skyrender M51 --hips "CDS/P/2MASS/K,CDS/P/2MASS/H,CDS/P/2MASS/J" --size 8        # infrared false color
```

`--hips` fetches from [CDS hips2fits](https://alasky.cds.unistra.fr/hips-image-services/hips2fits)
instead of SkyView, which opens up the hundreds of surveys
[listed by CDS](https://aladin.cds.unistra.fr/hips/list). One science id renders
as grayscale with the usual stretch/interval flags, one colour id is saved as
is, and three science ids (R,G,B) are composited with Lupton after each band is
scaled by its own background noise. It can't be combined with `--mast`,
`--survey`, `--bands`, `--palette`, `--all-sky`, `--projection` or
`--coordinates`.

A partly covered frame renders with a warning saying how much is missing. No
coverage at all is an error, reported separately from the service timing out or
being down.

Not every set of bands composites well: Pan-STARRS DR1 `i`, `r`, `g` as three
separate ids gives bad colour, because `g` is stored on a non-matching scale.
Use the ready-made `CDS/P/PanSTARRS/DR1/color-i-r-g` instead.

## All-sky

```bash
skyrender --all-sky --bands "Mellinger Red,Mellinger Green,Mellinger Blue" --pixels 4096
skyrender --all-sky --bands "Mellinger Red,Mellinger Green,Mellinger Blue" --projection Car
skyrender M31 --all-sky --bands "..."          # same panorama, centred on M31's longitude
```

The Milky Way is not a target you can cut out — we are inside it, and it covers
the whole sky. `--all-sky` renders the entire sphere instead: 360×180 degrees,
Aitoff projection, galactic coordinates. TARGET becomes optional and only picks
which longitude sits in the middle (default: the galactic centre).

Two things make this work, and both are new SkyView parameters the tool never
used to pass. **Aitoff** because SkyView's default gnomonic `Tan` projection
diverges before it can even cover a hemisphere; **galactic coordinates** because
in equatorial coordinates the plane runs diagonally across the frame instead of
flat across the middle. Both are also available on their own as `--projection`
and `--coordinates` for any render.

Use a survey that is genuinely all-sky — Mellinger RGB for the visible Milky
Way, or 2MASS / WISE / IRAS / Planck / ROSAT / `0408MHz`. A tiled optical survey
like DSS2 will not mosaic the whole sphere.

Two things caught by looking at the output, both written up in
`TUNING_NOTES.md`:

- **36% of an Aitoff frame is not data.** The projection inscribes the sphere in
  its bounding box, so the corners fall outside it — exactly `1 - 2/π`. SkyView
  returns those as **zeros, not NaN**, so nothing upstream can see them and they
  quietly poison every percentile. `--all-sky` masks them out of the statistics
  using the WCS itself, and says how much it masked.
- **Lupton is the wrong composite here**, so `--all-sky` defaults to
  `--composite shared` instead. Mellinger is a finished, colour-balanced mosaic
  rather than raw counts, and Lupton's per-channel black points re-balance an
  image that was already balanced — the first render came out blue. `shared`
  applies one identical curve to all three channels, which is the only way to
  leave an existing colour balance alone.

![Galactic centre, optical](docs/images/galactic-centre-optical.png)

*A 20° field on the galactic centre — `skyrender "Sgr A*" --bands "Mellinger
Red,Mellinger Green,Mellinger Blue" --composite shared --size 600`. The
Sagittarius star cloud, the Lagoon and Trifid nebulae in red, and the dust lanes
of the Great Rift.*

## Multiwavelength poster

```bash
skyrender poster M51
skyrender poster M51 --title "M51, the Whirlpool Galaxy"
skyrender poster "Centaurus A" --size 12
```

One target from X-ray to radio, as a six-panel poster: Chandra, GALEX, DSS2,
2MASS, WISE and LOFAR, all fetched in parallel through hips2fits. Where a survey
doesn't cover the target the panel tries a backup (ROSAT for X-ray; NVSS, then
SUMSS in the south, for radio), and if nothing does, that panel says so and the
rest still render. `--size` is a radius in arcminutes (default 8, a 16' field)
and `--pixels` is the size of each panel (default 600).

## Zoom video

```
skyrender zoom "Pillars of Creation"         # Milky Way -> surveys -> Hubble -> JWST, as an MP4
skyrender zoom M74 --seconds 40              # slower
skyrender zoom "18h18m51s -13d50m00s" --no-hubble
```

Starts 55 degrees wide and dives into the target. It uses the Mellinger Milky Way
survey, then the Digitized Sky Survey, then Hubble and James Webb if they have
observed the spot, and crossfades from Hubble to Webb at the end. Without either
telescope it stops on the survey. 1080p by default (`--height 720` is quicker).
The first run on a target can take half an hour or more, mostly Hubble downloads
(about 1.5 GB), which are cached.

## What's up tonight

```
skyrender tonight "Denver, CO"
skyrender tonight "Paris, France" --pictures 5
skyrender tonight "40.7,-74.0" --date 2027-01-15 --pictures 0
```

Prints when it gets dark, the moon, the cloud forecast, which planets are up and
the best deep-sky objects for that night (when to look, which direction, and
whether you need binoculars or a telescope), then renders pictures of the top few.
The city lookup and forecast come from [Open-Meteo](https://open-meteo.com); the
rest is computed locally.

## JWST (MAST)

```
skyrender "18h18m48s -13d50m24s" --jwst                      # Pillars of Creation, NIRCam color
skyrender M74 --jwst                                         # spiral galaxy, NIRCam color
skyrender "Stephan's Quintet" --jwst-instrument miri         # mid-infrared: dust instead of stars
skyrender "Stephan's Quintet" --jwst-filter F770W            # one filter, grayscale
skyrender M74 --jwst --pixels 4000                           # bigger output (default long side: 2048)
```

`--jwst` renders James Webb images from the same archive as Hubble. It picks one
camera, one program and one pointing near the target, takes the longest, middle
and shortest wavelength filters there as red, green and blue, and lines them up.
It's infrared, so the colors are assigned. JWST's files run to several GB each,
so only the science image is read, shrunk as it streams in, and nothing is saved
to disk besides the render; a color image usually takes about a minute. Like
`--mast`, it errors if JWST hasn't observed the target.

## Hubble (MAST)

```bash
skyrender M51 --mast                         # Hubble ACS BVI color field
skyrender M8 --mast                          # Hubble palette narrowband color (NII/Ha/OIII)
skyrender M13 --mast                         # grayscale: only one filter at that pointing
skyrender M51 --mast --mast-filter F814W     # force one filter
skyrender M31 --mast --mast-instrument ACS   # restrict the instrument
skyrender M8 --mast --frame sky              # north-up instead of detector framing
skyrender random --mast                      # random Messier, Hubble if covered
```

`--mast` fetches real Hubble imagery from the Mikulski Archive instead of a
survey. It finds the richest single HST program+pointing near the target,
downloads the drizzled science products, aligns and stacks them, and composites.
Filters are picked in tiers: broadband B/V/I true-ish color, else a narrowband
emission-line **Hubble palette** (SII→R, Hα→G, OIII→B — this is what makes the
gold-and-blue nebula look), else single-band grayscale. `skyrender M8 --mast`
takes the narrowband path.

This returns a deep Hubble **field** of part of the target (resolved stars,
dust, nebulosity), not a full-galaxy mosaic — a single ACS frame is ~3.4′, and
for M31 in particular Hubble's field is far smaller than the galaxy. `--mast`
errors rather than silently falling back to survey data; only `random --mast`
falls back. Sidecars record full observation provenance. See `CAPABILITIES.md`
for coverage and limits, `TUNING_NOTES.md` for the tuning.

`--frame` controls orientation. Drizzled HST products are resampled north-up, so
the detector's rectangle sits tilted inside the frame with big black corners.
The default `detector` rotates back to the native orientation so the exposure
fills the frame; `sky` keeps north-up and is the only framing whose pixels still
match the recorded WCS. `--stats` and `--invert` aren't supported with `--mast`
and are rejected.

**Expect large downloads.** Hubble science products are 100 MB+ each — a
three-filter color render pulls roughly 0.3–1.5 GB depending on the instrument
(WFC3/UVIS ~450 MB per filter; some WFPC2 products are only ~14 MB). They go to
a temp directory (`%TEMP%/skyrender_mast`), are cached between runs so
re-rendering the same target is fast, and are safe to delete at any time — only
the PNG and its JSON sidecar land in the gallery. Skycell super-mosaics and
anything over 600 MB are refused outright, so a single render can't run away.

## Status

Phase 1 (resolve, fetch, `normalize`, gallery, PNG writing) and its
tuning round (`--stats`, manual intervals, `sweep`, contact sheets) are
complete. Phase 2 (color) is complete: multi-band fetch, reprojection,
Lupton and manual compositing, automatic SDSS→DSS band selection, and
2MASS/GALEX false color. Phase 3 (Hubble/MAST) is complete: HST observation
search, single-program footprint selection, download/align/stack, color and
single-band rendering, and `random`. All-sky panoramas (`--all-sky`,
`--projection`, `--coordinates`, `--composite shared`) are complete. See
`TUNING_NOTES.md` for what actually drove every default in this project — none
of them were guessed.
