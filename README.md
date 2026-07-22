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

Color sidecars record the full configuration: which survey fed which
channel, whether green was synthesized, the composite method and all its
parameters, and the reference WCS — there are more knobs here than
grayscale, so reproducibility matters more, not less.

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
match the recorded WCS.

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
single-band rendering, and `random`. See `TUNING_NOTES.md` for what actually
drove every default in this project — none of them were guessed.
