# Phase 3 Spec — MAST / Hubble / JWST

## Goal

Extend the renderer to access the Mikulski Archive for Space Telescope
observations. Users can request M51, get Hubble imagery instead of survey
data. Deep, professionally-processed, multi-band composites.

**Success criterion:** `skyrender M51 --mast` produces a Hubble image of
the Whirlpool Galaxy that looks like the pictures people have seen, with
no fallback to survey data needed.

Own this end to end: build the fetch logic, handle the metadata, pick
good defaults, verify on test targets, document limitations.

## Depends on

Phase 1 complete, phase 2 complete with defaults locked in. Read
`CAPABILITIES.md` — you understand the existing band selection and
fallback logic. MAST is an additional source, not a replacement.

## The data and its messiness

MAST (astroquery.mast.Observations) is fundamentally different from
SkyView:

**SkyView is push-button:** give it a coordinate, size, survey name, get
a cutout.

**MAST is a catalog:** search returns a list of observations (Hubble
program 12345, filter F814W, observed 2015-03-22). Each observation is a
FITS file you have to download, and there may be dozens for one target.
The files are science-grade but raw — they need stacking and alignment.

**Decisions you have to make:**
- Which observations to use (all? only certain programs? only published?)
- Which filters (one? three for RGB?)
- How to combine multiple exposures (simple average? sigma-clipped?)
- Which pipeline level (raw, calibrated, or MAST-processed `drz` files?)

There are no "good defaults" here — Hubble observations are built for
specific science, and astronomers choose carefully. What you'll do instead
is **give the user options and pick sensible heuristics when they don't**.

## Architecture

### 1. MAST query and observation selection

```python
from astroquery.mast import Observations

# Search for observations of a target
obs_table = Observations.query_object(target, radius=0.1*u.deg)
# Returns: instrument, filter, obs_id, date, etc.
```

Filter the table intelligently:

- **Preferred instruments:** ACS, WFC3 first (modern, reliable), WFPC2
  second (older but lots of data), NICMOS (infrared)
- **Pipeline level:** prefer `_drz.fits` (MAST-processed, aligned,
  stacked) over raw `_flt.fits`
- **Published observations only** — skip raw program data from active
  programs

The user can override with `--mast-filter F814W` or
`--mast-instrument ACS` to force specifics, but the default should Just
Work.

### 2. Multi-filter selection

**For true color (RGB):** search for three filters that approximate B/V/R.
Heuristic: rank filters by wavelength, pick shortest/middle/longest among
available. This is Not Photometric, but it's defensible and automatic.

**For single-band:** if three filters don't exist, render one and say so
in the sidecar.

**For false color:** don't bother yet. Single-band first, then extend.

### 3. Download and alignment

MAST files are on `mast.stsci.edu`. Download to a temp directory, verify
checksums. Load the FITS headers and WCS.

**Alignment:** all observations of the same target from the same
instrument already share WCS (MAST processed them that way). For
different instruments, reproject onto the reference WCS (the brightest
observation, or the latest). Use the existing `reproject` path from phase
2.

**Stacking:** simple mean of aligned arrays; sigma-clip to reject cosmic
rays if multiple exposures.

### 4. The rendering path reuses phase 2

Once you have a stacked [0, 1] array, the stretch/composite logic is
identical to what phase 2 built. Feed it through `normalize()` and
`make_lupton_rgb()`. The defaults from phase 2 may or may not work — MAST
data has different dynamic range, deeper and cleaner. Be prepared to
retune slightly, but most of the machinery is done.

### 5. Sidecar documentation

Record everything:
- Search parameters (target, radius, date range)
- Observations selected (instrument, filter, obs_id, processing level)
- How filters were chosen (auto-heuristic vs. user override)
- Stacking method and N exposures
- Composite method and per-channel parameters
- Link to MAST observation pages

This is scientific provenance, not just metadata.

## Random target selection

Implement `skyrender random [--mast]`. Picks a random Messier object,
renders it. If `--mast`, tries MAST first; falls back to survey if MAST
has no coverage.

The catalog is small (110 objects), so this is a full-featured easter egg.

## Test targets

- **M51, M31** — galaxies, well-observed, should return *great* imagery
- **M8, M20** — nebulae, emission-line filters available, color test
- **M13, M15** — globular clusters, different instrument mix
- **M1** — crab nebula, supernova remnant, unusual morphology
- **Anything with no MAST coverage** — verifies fallback to survey data

Render each one, compare to published Hubble images. The "looks like a
poster" test is the success criterion here.

## Fallback logic

`--mast` is explicit. User asks for MAST, if it fails, error out (don't
silently fall back to DSS2). The exception: if `--mast` is not specified,
it's not tried — `skyrender M51` stays as-is, giving survey data.

Later (phase 4?) could add `--best` that auto-picks MAST if available,
survey otherwise. Not this phase.

## Out of scope

- Spectroscopy (MAST has IUE and others)
- Time-series stacking (multiple observations of the same object over
  years to track changes)
- Custom filter combinations beyond RGB
- JWST yet (it's there, just not the focus; Hubble first)

## Build order

### 1. Query and filter logic
`fetch.py` gains a `mast_search()` function. Query, filter by instrument
and pipeline level, pick observations. Verify on M51.

### 2. Download and WCS alignment
Same function: download the FITS files, check checksums, load headers.
Reproject if needed.

### 3. Multi-filter selection
Heuristic for picking three filters. Hard-code sensible preferences
(WFC3 > ACS > WFPC2), let the user override. Test on M31, M51, M8.

### 4. Stacking
Align and combine the exposures. Sigma-clip if multiple. Output a single
stacked array.

### 5. Render
Feed the array through the existing phase 2 pipeline. Defaults from phase
2 are a starting point; retune if needed.

### 6. CLI and defaults
`--mast` flag, `--mast-filter` override, `--mast-instrument` override.
`skyrender random --mast`. Document in CAPABILITIES.md.

### 7. Verification

| Command | Expected |
|---|---|
| `skyrender M51 --mast` | Hubble imagery, spiral arms in high detail |
| `skyrender M31 --mast` | Hubble mosaic of Andromeda, dust lanes sharp |
| `skyrender M8 --mast` | If coverage exists, emission lines visible. If not, survey fallback or error. |
| `skyrender NotATarget --mast` | Clean error, no crash |
| `skyrender random --mast` | Random Messier object rendered in Hubble if available |

## Known gotchas

- **MAST rate limits.** It's generous, but respect it. Don't hammer it in
  loops. Cache observation lists.
- **File sizes.** Hubble FITS files are 100MB+. Multi-observation stacks
  can be gigabytes. Don't buffer everything in memory; write to temp
  disk.
- **Proprietary data.** Some MAST observations have a proprietary period
  before public release. Don't crash; just exclude them and note it.
- **Processing level mismatches.** Some programs only have raw `_flt`,
  some only have processed `_drz`. Be graceful.
- **No WCS in some old data.** Rare, but check for it before reprojection.

## Verification checklist

Before declaring phase 3 done:

- `CAPABILITIES.md` updated with MAST surveys and limitations
- `README.md` has examples using `--mast`
- `.status` updated: phase 3 complete, what's locked in, what's next
- Test targets (M51, M31, M8, M13, M1) have been rendered and compared
  to published Hubble images
- Fallback logic (no MAST coverage → error, not silent fallback) tested
- `skyrender random --mast` works

## The payoff

`skyrender M51 --mast` becomes genuinely indistinguishable from "go to
Hubble's website and download the famous M51 image." Except it's your
code, running locally, and you understand every step.

Phase 4 (alerts) will feed real-time coordinates into this, and you'll
be rendering brand-new supernova imagery as it comes in.
