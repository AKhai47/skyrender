# Sky Renderer — Phase 1 Spec

## Goal

A CLI tool. You give it a target name or coordinates. It fetches real
astronomical survey imagery, renders it to a viewable PNG, and saves it
to a gallery folder alongside the exact parameters that produced it.

**Success criterion:** `skyrender M51` produces a PNG in `gallery/` that
actually looks like the Whirlpool Galaxy, plus a JSON sidecar recording
how it was made.

Nothing else in this phase. No color compositing, no web UI, no alert
streams. Single-band grayscale is fine and expected.

## Why the gallery matters

The stretch/scaling parameters are the craft of this project, and they
are found by iteration, not by reading docs. Every render must save its
parameters so that when render #40 finally looks right, it is
reproducible. This is not optional polish — it is the core feedback
loop.

## Environment setup

**Do this first, without being asked.** Assume nothing exists — no venv,
no dependencies, no project structure, no git repo. Set all of it up.

1. **Check the Python version.** Need 3.11+. If the system Python is
   older, say so and stop — do not silently proceed on 3.9.

2. **Create a virtual environment** in the project root as `.venv`, and
   use it for everything that follows. Do not install into system
   Python.

3. **Create the project structure** — the module layout described below,
   with `__init__.py` files, plus `gallery/` (gitignored).

4. **Write `pyproject.toml`** with the dependencies listed under Stack,
   the package config, and a `skyrender` console script entry point so
   the CLI is invocable by name rather than `python -m`.

5. **Install** — `pip install -e .` so the package is editable and the
   entry point works.

6. **Initialize git.** `.gitignore` covering `.venv/`, `gallery/`,
   `__pycache__/`, `*.pyc`, `.DS_Store`, and any astroquery cache
   directories. Do not commit rendered images or FITS files.

7. **Write a `README.md`** — what it is, how to set it up from scratch,
   usage examples with a few different stretch/interval combinations.

8. **Verify the environment works** before writing pipeline code: a
   trivial import test of astropy and astroquery, run inside the venv.
   astroquery in particular has a habit of failing on first import in a
   fresh environment.

Report what was created and what commands were run. If any step fails,
stop and say so rather than working around it.

## Stack

- Python 3.11+
- `astropy` — FITS handling, WCS, visualization/stretch
- `astroquery` — SIMBAD name resolution, SkyView image fetching
- `numpy`
- `pillow` — PNG output
- `typer` — CLI

Use SkyView (`astroquery.skyview.SkyView`) as the image source. It is a
single interface to DSS, SDSS, 2MASS, GALEX, WISE and others, which
avoids writing a separate client per survey. Phase 3 adds MAST directly;
do not add it now.

## CLI surface

```
skyrender <target> [options]

  <target>              Object name ("M51", "NGC 5194", "Andromeda")
                        or coordinates ("13h29m52s +47d11m43s")

  --survey TEXT         SkyView survey name. Default: "DSS2 Red"
  --size FLOAT          Field of view in arcminutes. Default: 30
  --pixels INT          Output image size in pixels. Default: 1024
  --stretch TEXT        One of: linear, sqrt, log, asinh, sinh, power
                        Default: asinh
  --interval TEXT       One of: minmax, zscale, percentile, manual
                        Default: zscale
  --percentile FLOAT    Used when --interval=percentile. Default: 99.5
  --invert              Invert grayscale (dark stars on white)
  --out PATH            Override output directory. Default: ./gallery
  --list-surveys        Print available SkyView surveys and exit
```

## Pipeline

### 1. Resolve target

If the input parses as coordinates (try `astropy.coordinates.SkyCoord`
with common formats), use directly.

Otherwise resolve the name. `SkyView` accepts object names directly and
resolves them internally, but resolve explicitly via
`astroquery.simbad.Simbad` first anyway — you want the resolved RA/Dec
in the sidecar, and you want a clear error message when a name is bad
rather than an opaque failure deeper in the pipeline.

On resolution failure: exit with a message naming the target and
suggesting the name might be misspelled or not in SIMBAD. Do not
fall through to a default target.

### 2. Fetch imagery

```python
from astroquery.skyview import SkyView

images = SkyView.get_images(
    position=coord,
    survey=[survey],
    radius=size * u.arcmin,
    pixels=pixels,
)
```

Returns a list of HDUList objects. Take `images[0][0]` for the primary
HDU. Extract `.data` (2D numpy array) and `.header` (for WCS).

Handle these failure modes explicitly:
- Empty result list — the survey has no coverage at those coordinates.
  Error message should say so and suggest `--list-surveys`.
- Network timeout — SkyView is occasionally slow. Set a generous
  timeout and report clearly on failure.
- All-NaN or all-zero data array — coverage gap. Detect and report
  rather than writing a black PNG.

### 3. Clean the data

Survey FITS data routinely contains NaN and inf. Replace with the array
minimum before stretching, or the stretch will produce garbage.

```python
data = np.nan_to_num(data, nan=np.nanmin(data), posinf=..., neginf=...)
```

### 4. Stretch and normalize — LEAVE AS A STUB

**Do not implement this. The user is writing it themselves.**

This is the one part of the project the user wants to work through by
hand. Build everything around it, leave a stub with the signature and
docstring below, and stop there.

In `render.py`:

```python
import numpy as np


def normalize(
    data: np.ndarray,
    stretch: str,
    interval: str,
    percentile: float | None = None,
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

    Returns:
        2D float array in [0, 1], same shape as input.

    Raises:
        ValueError: on an unrecognized stretch or interval name.
    """
    raise NotImplementedError("Fill this in — see docstring.")
```

Everything upstream and downstream of this function must be complete and
working. `fetch.py` delivers a clean array to it; the PNG writer consumes
its [0, 1] output. The only thing missing from the pipeline is the body
of this one function.

Do not implement it "temporarily so the pipeline runs." Do not add a
fallback. The `NotImplementedError` is intentional — it is where the
user starts.

### 5. Write PNG

Convert the normalized [0,1] array to uint8, flip vertically if needed
(FITS origin is bottom-left, image formats are top-left — expect the
first render to be upside down), and write with Pillow.

Apply `--invert` here if set.

### 6. Write sidecar

Every PNG gets a JSON file of the same stem recording:

```json
{
  "target_input": "M51",
  "resolved_name": "M51",
  "ra_deg": 202.4696,
  "dec_deg": 47.1952,
  "survey": "DSS2 Red",
  "size_arcmin": 30,
  "pixels": 1024,
  "stretch": "asinh",
  "interval": "zscale",
  "percentile": null,
  "inverted": false,
  "rendered_utc": "2026-07-16T18:22:04Z",
  "data_min": 1234.0,
  "data_max": 58211.0,
  "fits_header_subset": { "...selected keys..." }
}
```

## Gallery layout

```
gallery/
  2026-07-16/
    m51_dss2red_asinh_zscale_143022.png
    m51_dss2red_asinh_zscale_143022.json
    m51_dss2red_log_zscale_143119.png
    m51_dss2red_log_zscale_143119.json
```

Date folder, then `{target}_{survey}_{stretch}_{interval}_{HHMMSS}`.
Slugify aggressively — lowercase, strip spaces and punctuation. The
timestamp prevents collisions when iterating on the same target, which
will happen constantly.

## Module layout

```
skyrender/
  __init__.py
  cli.py           # argument parsing, orchestration only
  resolve.py       # name/coordinate -> SkyCoord
  fetch.py         # SkyCoord -> (data array, header)
  render.py        # array -> normalized array -> PNG bytes
  gallery.py       # path construction, sidecar writing
```

Keep `render.py` free of any network or filesystem concerns. It takes an
array and parameters, returns an image. Phase 4 will call it with
coordinates that arrive from an alert stream rather than a CLI argument,
and that transition should require zero changes to this module.

## Explicitly out of scope

- RGB / multi-band compositing (phase 2)
- `reproject` and image alignment (phase 2)
- MAST / Hubble / JWST (phase 3)
- Random target selection (phase 3)
- Fink / ANTARES alert streams (phase 4)
- Any web interface

Do not build toward these. Do not add abstraction layers in
anticipation of them. The one design constraint that matters for the
future is the purity of `render.py`.

## Expected first-run problems

### Yours to handle

1. **SkyView is slow.** Some surveys take 20+ seconds. Set generous
   timeouts.
2. **A survey returns nothing.** Coverage gaps are normal. DSS is
   all-sky; SDSS is not.
3. **NaN/inf in the data.** Routine. Clean before handing to
   `normalize()`.
4. **Image is upside down.** FITS origin is bottom-left, PNG is
   top-left. Handle the flip in the writer.

### The user's to handle — do not pre-solve

These are consequences of `normalize()` and belong to the user. Do not
add guards, warnings, or auto-correction for them:

- Image comes out nearly black
- Bright core is a featureless white blob
- Image is uniformly grey mush
- Output is all zeros or all ones

If the scaffolding is correct, each of these traces back to the stretch
and interval choice — which is exactly the thing being learned.

## Verification

### What you verify

`normalize()` is a stub, so no render completes end to end. Everything
up to it must still be proven working — run these:

- `skyrender --list-surveys` — prints available surveys
- `skyrender NotARealObject` — clean error, no traceback
- `skyrender M51` — must reach `normalize()` and raise
  `NotImplementedError`. That is a pass. It proves resolve and fetch
  work. If it fails *before* that with any other error, that is a real
  failure — fix it.
- Add a test that calls `fetch` for M51 and asserts a 2D array of the
  expected shape comes back, with finite values and non-zero variance.
  This is the only way to prove the fetch path works without a render.

Report what each command did.

### What the user verifies, after filling in the stub

Do not attempt these. Listed so the scaffolding supports them:

- `skyrender M51` — spiral structure visible
- `skyrender M31 --size 120` — Andromeda's full extent (30 arcmin is
  far too tight)
- `skyrender M42 --stretch log` vs `--stretch asinh` — visibly
  different, sidecars record which is which
