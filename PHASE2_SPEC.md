# Phase 2 Spec — Color

## Goal

Extend the renderer from single-band grayscale to multi-band color
composites.

**Success criterion:** `skyrender M51 --color` produces a color PNG of
the Whirlpool Galaxy that looks good, with no flag-tuning required by
the user.

Own this end to end: build it, run it, look at the output, tune it, pick
the defaults. Do not hand back choices to be made. When something looks
wrong, fix it and re-render.

## Depends on

Phase 1 complete, defaults tuned, `TUNING_NOTES.md` written. Read that
file first — the grayscale conclusions about black points and interval
choice carry over directly, and the same targets are the test set here.

## The two modes

### True(ish) color

Real bands mapped to their approximate visual channels.

- **SDSS** (`SDSSg`, `SDSSr`, `SDSSi`) — three real bands, best option
  where coverage exists. Not all-sky.
- **DSS** (`DSS2 Blue`, `DSS2 Red`) — all-sky fallback, but only two
  bands. There is no DSS green. Synthesize it as a weighted average of
  blue and red. Note in the sidecar that green is synthetic.

### False color

Bands with no visual equivalent, mapped for legibility and looks. This
is what most published nebula imagery actually is.

- **2MASS** (`2MASS-J`, `2MASS-H`, `2MASS-K`) — near-infrared, maps to
  RGB cleanly, produces striking results on galaxies
- **WISE** (`WISE 3.4`, `WISE 4.6`, `WISE 12`, `WISE 22`) — mid-IR
- **GALEX** (`GALEXNear`, `GALEXFar`) — ultraviolet, two bands only

Convention: longest wavelength → red, shortest → blue. Follow it.

## Pipeline changes

### 1. Multi-band fetch

`fetch.py` gains a multi-survey path. Given a target and a list of
surveys, return a list of (data, header) in the requested channel order.

Fetch all bands in one `SkyView.get_images` call — it accepts a survey
list — rather than one call per band.

Failure handling:
- A band with no coverage at those coordinates → report which band and
  which survey, and fall back to the next band set in the preference
  order (see "Band selection" below). Do not fail the whole render if a
  fallback exists.
- All bands missing → clean error naming the target.

### 2. Reprojection — required

**Separate bands come back on slightly different pixel grids even at
identical coordinates and size.** Stacking without alignment produces
color fringing on every star. This is the most likely visible defect in
phase 2; if stars have colored halos or edges, this is why.

Add `reproject` as a dependency. Pick the first band as the reference,
reproject the others onto its WCS with `reproject_interp`, and verify
alignment before compositing — a quick check that a bright star's
centroid lands within a pixel across bands is enough.

### 3. Compositing

Start with `astropy.visualization.make_lupton_rgb`. It implements the
Lupton asinh method, handles the cross-channel stretch properly, and is
what SDSS uses for published imagery. It is the fast path to something
that looks right.

Its parameters (`stretch`, `Q`, `minimum`) need tuning per band set —
that tuning is part of this task, not a user concern.

Also implement a manual path: stretch each channel with the existing
`normalize()`, then stack. Compare it against Lupton on the test targets
and keep whichever wins as the default. Expose the other via a flag.

The core question to resolve empirically: **stretch each channel
independently, or compute one interval across all three?** Independent
gives vivid color but the balance drifts per target. Unified keeps color
honest but loses faint detail. Try both, look at the results, decide,
and write down why.

### 4. Band selection

`--color` alone must work with no other flags. Given a target, choose a
band set automatically:

1. Try SDSS if coverage exists → true color
2. Fall back to DSS2 Blue/Red + synthetic green → true color
3. If the user asked for false color, use 2MASS

Add explicit overrides:

```
--color                 Enable color. Auto-selects bands.
--bands TEXT            Comma-separated survey list, in R,G,B order.
                        e.g. "2MASS-K,2MASS-H,2MASS-J"
--palette TEXT          Named preset: natural, infrared, uv
--composite TEXT        lupton | manual. Default: whichever wins.
```

Checking coverage before committing is worth it — a probe fetch at low
resolution, or a coverage lookup if one is available. A failed fetch
followed by a fallback is acceptable if that is simpler; just do not
make the user handle it.

### 5. Sidecar

Record everything: band list, survey per channel, whether green was
synthetic, composite method, per-channel stretch parameters, Lupton
parameters if used, reference WCS. A color render has many more knobs
than grayscale and reproducibility matters more, not less.

## Tune and choose defaults

The build is not done when it runs. It is done when it looks good with
no flags.

1. Run `--color` on M31, M51, M42, and one 2MASS false-color target.
2. Look at the output. Judge: is the color balance plausible? Are stars
   white-ish rather than fringed? Is the background neutral dark rather
   than tinted? Is the core showing structure?
3. Fix what is wrong. Colored star halos → reprojection. Overall color
   cast → per-channel black points. Garish or washed → Lupton `Q` and
   `stretch`.
4. Re-render. Iterate until all four look good.
5. Lock in the defaults that got you there.

Extend `TUNING_NOTES.md` with a color section: which composite method
won, what Lupton parameters worked, whether independent or unified
stretching was better, and what the failure modes looked like.

## Out of scope

No MAST/Hubble/JWST (phase 3). No random target selection (phase 3). No
alert streams (phase 4). No web UI.

## Expected problems

- **Colored fringes on stars** — reprojection missing or misaligned.
- **Strong overall color cast** — per-channel black points not matched.
  The sky background should be neutral.
- **One channel dominates** — band brightnesses differ intrinsically;
  they need per-channel scaling before compositing.
- **DSS green looks wrong** — it is synthetic. Tune the weighting.
- **SDSS returns nothing** — no coverage. The fallback should handle it.
- **Slow** — three bands, three fetches worth of data. Expected.

## Verification

- `skyrender M51 --color` — good color image, no other flags
- `skyrender M31 --color --size 120` — same, at scale
- `skyrender M42 --color` — same
- `skyrender M51 --palette infrared` — 2MASS false color, visibly
  different from natural
- `skyrender M51 --bands "2MASS-K,2MASS-H,2MASS-J"` — explicit override
  works
- A target with no SDSS coverage falls back to DSS without user
  intervention
- Sidecars record the full band and composite configuration
- `TUNING_NOTES.md` has a color section

Report what the images actually looked like at each step, what was wrong
initially, and what fixed it.
