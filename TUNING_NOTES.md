# Stretch tuning — conclusions

Reference for the next round. Written after building `--stats`, manual
intervals, `sweep`, and contact sheets, then actually using them against
M31, M51, and M42.

## The `--stats` numbers

| Target | median | sigma-clipped std | 99th pct | 99.9th pct | max |
|---|---|---|---|---|---|
| M51 | 4,448 | 232 | 9,102 | 19,030 | 27,723 |
| M31 | 5,018 | 335 | 15,030 | 24,919 | 31,904 |
| M42 | 10,182 | 4,718 | 20,046 | 20,526 | 22,698 |

M51 and M31 have the shape you'd expect for a compact object on mostly
empty sky: a tight, low background (std in the low hundreds) and a huge
jump between the 95th/99th/99.9th percentiles — that gap is the galaxy
core, a tiny fraction of pixels carrying most of the dynamic range.

M42 is a different shape entirely. The sigma-clipped median equals the
raw median and the std is 20x larger than the galaxies' — because at a
30' field of view the frame is *filled* with nebula, not empty sky with
one bright object in it. There is no clean "background" to isolate.

## What actually looked best (by eye, via sweep + contact sheet)

- **M51 (compact, tight background):** `linear` + `percentile` in the
  98–99 range. `asinh` failed here at every percentile tried (95, 97,
  99.9) — its faint-end boost pulls the tight, low-variance background
  up into visible grey, and the core still saturates, so you get the
  worst of both: grey sky *and* a blown core. `zscale` blows the core
  solid white outright — it's tuned to characterize background noise,
  and a galaxy core is not background noise.
- **M31 (compact, tight background, wider field):** same story. `linear`
  + `percentile` 98–99 gives a black sky, visible dust lanes, and a
  non-saturated disk gradient. `log` washes out badly regardless of
  interval — its default steepness near zero is even more aggressive
  than asinh's.
- **M42 (frame-filling nebula):** `linear` and `asinh` both do fine here
  with `zscale` or a loose percentile — the failure mode that hurts
  M51/M31 (boosting background noise) doesn't apply, because there's no
  low-variance background to boost. The core still saturates in every
  combination tried; that's real — the Trapezium region is genuinely
  that much brighter than the surrounding nebula, and no display stretch
  recovers detail that isn't there without a fundamentally different
  (HDR/multi-exposure) approach, which is out of scope.

**Common thread confirmed:** the phase-1 defaults (`asinh` + `zscale`)
were tuned for the assumption of a faint point source on empty sky.
Every one of these targets is either a compact-but-bright extended
source (M31, M51) or a frame-filling one (M42) — zscale characterizes
the wrong thing for both.

## New defaults

```
--stretch linear
--interval percentile
--percentile 99.0
```

Verified with **zero flags** on all three:
- `skyrender M51` — spiral arms and NGC 5195 visible, black sky
- `skyrender M31 --size 120` — dust lanes and M32 visible, black sky
- `skyrender M42` — filament structure resolved, black sky (core
  saturates, which is correct)

This is a compromise, not a perfect fit for every target — see the
manual-interval result below for a target-specific result that beats
it. But as a single global default it's a large improvement over
`asinh`/`zscale`, which failed outright on two of the three targets.

## Manual interval: the escape hatch

Per-target manual intervals, built from `--stats` output, beat the best
percentile result on the hardest case (M42):

```
skyrender M42 --stats
# median: 10182   99th pct: 20046
skyrender M42 --stretch asinh --interval manual --vmin 10182 --vmax 20046
```

This produced visibly sharper filament boundaries and a darker
background than any automatic `zscale`/`percentile` combination tried
in the sweep. The technique: set `vmin` at (or near) the sigma-clipped
median — the actual background/base level — and `vmax` near the 99th
percentile, so the *entire* display range is spent on the target
instead of partly wasted on outlier bright pixels or on background
noise variance.

**Recommendation:** reach for manual + `--stats` whenever a target
still looks wrong under the defaults. It requires one extra step
(read the stats, pick numbers) but consistently outperforms guessing
via `--percentile`.

## Survey artifact, not a bug

Both M31 and M51 renders show a black/white rectangular patch in the
same relative position near the top of the frame. This is a real defect
in the DSS2 Red plate mosaic at that field position (a scan/stitching
seam), not a rendering bug — it's present in the raw FITS data before
any stretch is applied.

## Color (Phase 2)

Built `fetch_multi` (one SkyView call for all bands), `reproject_interp`
alignment, a Lupton composite path, a manual (per-channel `normalize()`)
composite path, and automatic SDSS→DSS band selection. Tuned against
real renders of M51, M31, and M42.

### Reprojection: necessary in general, a no-op for same-instrument SDSS

Checked directly: fetching `SDSSi/r/g` for M51 in one `get_images` call
returns three headers with **identical** `CRVAL`/`CRPIX`/`CDELT` — SkyView
already resamples same-instrument multi-band cutouts onto one common
grid before returning them. A brightest-star position check confirmed
zero pixel offset across all three bands pre- *and* post-reprojection.

DSS Red/Blue is the opposite case — separate plates, separate exposures,
genuinely different native WCS solutions per band. The alignment check
fires there every time, and `reproject_interp` is doing real work. So:
keep the reprojection step (required for DSS, 2MASS, WISE, GALEX —
anything not from one simultaneous multi-band exposure), but don't
expect it to change anything for SDSS.

### The alignment check itself was a bug, and got fixed mid-session

First version compared each band's own global brightest pixel. That's
wrong: the single brightest pixel is usually a *different star* per
band (a red star peaks in `i`, a blue one in `g`), so the "offset"
between two independently-selected different objects is meaningless —
it fired large false-positive warnings even when bands were verified
pixel-perfect aligned. Fixed to take the reference band's peak and look
for the same feature in a small window in the other bands instead. This
is a legitimate quick check per the spec's own bar ("centroid lands
within a pixel"), and now only fires on real misalignment (DSS) or
occasionally on very low-S/N fields (harmless — it's advisory, not a
hard failure).

### Colored star fringing: real for one saturated star, not a bug

The single brightest star in the M51 SDSS field shows genuine colored
diffraction spikes (cyan core, red halo, greenish spike arms) in every
composite tried — Lupton and manual, every Q/stretch value tested. Given
the bands are proven pixel-perfect aligned at that exact star (checked:
zero offset in an 8px window), this isn't misalignment. It's saturation:
each SDSS band is an independent CCD exposure, and a fully saturated
star blooms/spikes differently per band (different exposure depth,
different bleed pattern). Fainter, unsaturated stars in the same frame
don't show this. Out of scope to fully fix (would need per-band cosmic
ray/bleed masking); worth knowing so it isn't mistaken for a pipeline
bug later.

### Lupton `minimum`: per-channel, not a shared scalar

Default was `minimum=0.0`. Wrong on two counts: `make_lupton_rgb`'s own
default (`None`) already does something smarter (each channel's own
min), and even that's noisy — one outlier pixel, not the background.
Fixed to pass a `[r, g, b]` list computed via `astropy.stats.
sigma_clipped_stats`' median per channel. Real fix, but a small one in
practice here (SDSS per-channel background levels were all within
0.002 of each other) — worth having for band sets with more divergent
per-channel black points (DSS Red vs. synthetic green vs. Blue differ
by thousands).

### Lupton `stretch` must scale with the data, `Q` doesn't

SDSS calibrated pixels run ~0.001–10 (nanomaggies). DSS raw counts run
in the thousands. A fixed `stretch` constant tuned for one is wildly
wrong for the other — the textbook Lupton example values (`stretch=5,
Q=8`) assume nanomaggie-scale SDSS data specifically. Fixed by deriving
`stretch` per render as `sigma_multiple * sigma_clipped_std(R channel)`
— dimensionally correct, since `stretch` shares units with the pixel
data and this multiple is dimensionless. `sigma_multiple=67` reproduced
the best hand-tuned M51 result (`stretch≈3`) and, applied to M31's DSS
data (std in the thousands), produced a correctly-scaled `stretch≈22400`
with no further tuning. `Q` stayed fixed at `4` (down from the textbook
`8` — lower Q reads closer to linear, which is consistent with phase 1's
finding that `linear` beats `asinh`/`log` for these targets).

### Composite method: manual (independent per-channel stretch) — reversed, Lupton is the default

First pass compared these on M51 SDSS data only, judged by eye:

- **Lupton** (tuned stretch/Q/minimum above): correct, inoffensive, but
  dim and desaturated.
- **Manual, independent** (`normalize()` per channel with `linear`/
  `percentile(99)`, stacked): dramatically more vivid, clearly resolved
  structure.
- **Manual, unified** (one shared interval across all three channels'
  combined data): background color cast, blown core. Loses to both.

Manual/independent was set as the default on that basis. **This was
wrong — vividness was the only thing checked, not color correctness,
and independent stretching has no mechanism to preserve true relative
brightness between channels.** Caught when a user flagged M42
rendering green instead of the expected red and asked for the per-band
data to be checked directly rather than taken on faith.

What checking actually found, in order:

1. Raw SDSS flux (calibrated nanomaggies, genuinely comparable across
   bands): `r`-band (contains Hα, the line that makes emission nebulae
   read red) is the brightest of the three — and standard SDSS/Lupton
   convention maps `r` to **G**, not R. So green here is not obviously
   wrong on its face.
2. Built a *properly* shared-scale composite (single vmin/vmax across
   all three channels, true relative brightness preserved) specifically
   to check whether independent stretching was artificially inflating
   green. Result: **more** green, not less. Rules out "scaling
   artifact" — green is what the true photometry says under this
   channel convention.
3. Tried DSS Red/Blue instead of SDSS (DSS's Red plate is Hα-sensitized,
   so this seemed like the fix). Raw DSS stats: Red genuinely has the
   highest p99 of the three channels. The *independent*-stretch
   composite came out **blue-white** — the opposite of what the raw
   numbers say.

That third result is the real finding, and it's worse than "vivid but
sometimes drifts" (how independent stretching was originally
characterized here): independently normalizing each channel by its own
percentile range throws away all information about which channel was
actually brighter, and the visible result can flip to a completely
different dominant hue than the true photometry. That's not a
target-specific quirk to caveat around — it's the method being
unreliable at the one job a "true color" composite has.

**Lupton is the default again.** It computes one shared intensity-based
stretch and scales every channel by the same factor per pixel, which
*guarantees* the output tracks true relative flux — that's the whole
reason the method exists, and it's the reason M42's Lupton render was
green under both SDSS and DSS while independent stretching gave
inconsistent answers per band set. Manual/independent stays available
via `--composite manual` for anyone who wants the more vivid, more
gallery-friendly look and doesn't need photometric fidelity — but it is
no longer the thing that runs with no flags.

M42's green is real, not a bug: broadband imaging (not narrowband
Hα-emphasized astrophotography) of the Orion Nebula is a documented
case of this — human visual observation of M42 is famously described as
greenish-grey (eyes are far more sensitive to [OIII]/Hβ than Hα in low
light), and only long integration times or Hα-weighted processing push
it toward the red most people expect from photos. SDSS's gri broadband
data landing green rather than red is consistent with that, not a sign
something is miscalibrated.

### Band selection: SDSS coverage is not reliably guessable from Dec

Assumed M42 (Dec -5.4°) would lack SDSS coverage the way a
canonically-southern target does. Checked directly: SkyView returns
real, non-uniform SDSS imagery there. M31 (Dec +41°, should be
comfortably in-footprint) does *not* have SDSS coverage and reliably
falls back to DSS — but the SDSS no-coverage response for that specific
field was very slow (multiple minutes) rather than a fast 404, unlike a
target genuinely far outside SDSS's footprint (Eta Carinae, Dec -60°,
which 404s in seconds). **Don't guess coverage from declination** — the
fetch-and-fall-back approach the spec suggested as "acceptable if
simpler" is the right call; a real coverage-lookup probe would avoid the
slow-response case but adds a dependency for a real but infrequent cost.

### DSS green weighting

Left at the initial guess, `0.5` (plain average of Red and Blue) — it
already produces correct-looking color (blue disk, warm core, visible
dust lane on M31) and there was no visible symptom (color cast, wrong
hue) that would motivate retuning it. Worth revisiting only if a future
target shows an implausible DSS-fallback color.

### New color defaults

```
--color                     (auto-selects: SDSS true color, falls back to DSS)
--composite lupton          (photometrically consistent; manual available but not default)
--palette natural           (natural | infrared | uv)
```

`--composite manual` reuses the grayscale defaults (`linear`/
`percentile(99.0)`) per channel — fine for a deliberately-vivid,
non-photometric look, not for "what color is this thing actually."

## MAST / Hubble (Phase 3)

Built the HST path: cone-search MAST, pick a footprint, download drizzled
products, align + stack, composite (reusing the phase-2 Lupton path). Every
decision below was forced by looking at a bad render, not guessed.

### Scope: single footprint, not a mosaic (stated up front, confirmed real)

A single ACS/WFC frame is ~3.4′; M51/M31 are far bigger. The famous "posters"
are multi-tile mosaics (M31's is the PHAT gigapixel mosaic — hundreds of GB, no
single-frame equivalent exists). Chose "best single footprint per target": a
sharp Hubble *field*, honestly not the whole-galaxy poster. M8 and M13 (nebula,
globular) fill one field well; M51/M31 give a resolved-star/dust field.

### Footprint selection: four bugs, each caught by eye

1. **Mixed instruments → speckle.** First M51 render pulled F814W/F555W from
   WFPC2 and F435W from ACS at "nearby" centers — reprojected together into a
   misaligned speckle mess. Fix: the RGB triple must come from ONE instrument.
2. **"Largest product" → 7 GB runaway.** Preferring the biggest file grabbed
   HAP *skycell* super-mosaics (whole tessellation cells, multi-GB). Killed it,
   cleaned up. Fix: exclude `skycell`, cap product size at 600 MB.
3. **White-light "total" as two channels.** Filter-masked obs still return an
   association `..._total_..._drz` (all filters combined); it got picked for
   both F814W and F555W → identical channels, yellow monochrome. Fix: match the
   filter token in the product name; reject `total`/`detection`.
4. **Empty blue channel.** Clustering by center merged two *programs* whose
   fields barely overlap; the F435W product reprojected to all-zero over the
   crop. Fix: require the triple from one **proposal_id** at one pointing (a
   program images a field through its filters at the same aperture → guaranteed
   overlap). Added a centrality bias so it lands on the galaxy, not an offset
   photometry field.

### Lupton params for HST: mult=8, Q=8

The survey-color multiple (67× sigma) left HST fields near-black — HST e-/s
pixel values are tiny. Tuned by eye on a real M51 ACS BVI field: `mult=8`
(stretch ≈ 8× the R-channel sigma-clipped std) with `Q=8` resolves the stellar
populations and dust lanes without blowing the bright clusters. Higher Q reads
more asinh, lifting faint disk stars. Kept separate from the survey-color
constants so HST tuning never disturbs the locked phase-2 defaults.

### Single-band: NaN border poisoned the stretch

Drizzled products are rotated diamonds — up to ~50% of the frame is NaN. The
survey `clean_data` fills NaN with the array *min* (a negative HST sky value);
`PercentileInterval` then computed vmin at that fill and washed M8 to solid
white (normalized median 0.89). Fix for the single-band path: compute vmin
(sky median) and vmax over the **valid pixels only**, asinh stretch, fill the
border at vmin so it renders black. (The color path was unaffected —
make_lupton_rgb's per-channel sigma-clipped black point tolerates the fill.)

### Single-band vmax: p99, not p99.9

First cut used vmax = p99.9. Fine for M8's nebula but wrong for M13's globular
field: a handful of bright red giants sit far out in the tail (M13 p99.9 ≈ 240
vs p99 ≈ 25 e-/s), so a p99.9 cap crushed the thousands of faint cluster stars
to near-black — the cluster barely read. Dropped to **vmax = p99**: the giants
saturate (correct — they *are* the brightest stars, and Hubble globular images
show them blown with diffraction spikes), and the display range goes to the
population that actually shows the cluster's central concentration. Checked it
doesn't regress the nebula: M8 at p99 is if anything *sharper* (dust lanes,
Hourglass) without blowing out. Verified M13 against MAST's own ACS/WFC preview
of the cluster (program 10775) — same globular morphology, and our render is
actually higher-contrast/more legible than STScI's raw linear preview.

### Framing: detector orientation by default

Drizzle resamples onto a north-up grid, so a detector that sat at a position
angle on the sky lands as a *tilted* rectangle with large empty corners — M8
was wasting half the frame, M13 39% of it. The WCS can't tell you the tilt
(the WCS grid *is* north-up); it's a property of the exposed footprint. So
`_detector_angle` recovers it from the geometry of the valid mask: search the
rotation that maximises how much of the bounding box is filled, coarse (1°)
then refined (0.25°), on a downsampled mask for speed. Optimising fill directly
also means the angle comes back in `ndimage.rotate`'s own convention, so there's
no sign ambiguity at the call site — a real trap when undoing a rotation.

One angle is measured from the reference channel and applied to all channels,
so color channels stay registered. Results: M8 rotated −43.00° (fill 50%→94%),
M13 +18.75° (61%→93%).

`--frame detector` is the default because these are pictures. `--frame sky`
keeps north-up and is the honest choice when orientation matters — it's the only
mode whose pixel grid still matches the recorded WCS, which the sidecar records
as `wcs_valid_for_pixels`.

### Closing the phase-2 M8 question

Phase 2 left M8 unresolved: it has no SDSS coverage, and the 2MASS infrared
palette rendered it as a bare starfield with no nebula at all. The `.scratch/`
experiments from that session (DSS real-blue, IR-as-third-channel, a manual
stretch sweep at 1000/3000/8000/15000) never concluded.

They never could have. **That was bandpass physics, not a tuning failure** —
M8 shines in Hα/[OIII]/[SII] emission lines, and 2MASS's J/H/K bandpasses sit
in the near-infrared where those lines simply aren't. No stretch, black point,
or channel weighting recovers signal that isn't in the data. The right response
was a different instrument, not another parameter.

Phase 3 settled it twice over: HST's F547M gave a real grayscale nebula field
(dust, ionization fronts, the Hourglass), and then the narrowband tier below
gave **actual color** — WFC3/UVIS [NII]/Hα/[OIII] in the Hubble palette. The
lesson worth keeping: when a target looks wrong in every combination tried,
check whether the instrument can see it at all before tuning further.

### Narrowband: the Hubble palette (how M8 got color)

M8 is an emission nebula. A broadband-only search found exactly one usable
filter at its best pointing (F547M) — hence the original grayscale render. But
searching *all* filters showed several M8 pointings with three or more
narrowband lines, e.g. WFC3/UVIS prop 15449 with F502N [OIII] + F656N Hα +
F658N [NII] (27,600 s), and WFPC2/PC prop 6227 with the full SII/Hα/OIII set.

So filter selection became tiered: broadband B/V/I → **narrowband palette** →
broadband-by-spread → single band. Narrowband deliberately outranks
broadband-by-spread; an emission nebula's line images make a far better picture
than three arbitrarily-spread continuum bands.

Mapping follows the Hubble palette (SII→R, Hα→G, OIII→B), generalised to
wavelength order when SII is absent, so M8's WFC3 set maps [NII]→R, Hα→G,
[OIII]→B. The chosen footprint was WFC3/UVIS over WFPC2/PC: same 3-channel
score, but far better instrument quality and a 162″ field instead of the PC
chip's 36″ (the WFPC2 pointing does have true SII if a tighter, deeper crop is
ever wanted).

**Narrowband is composited with independent per-channel scaling, not Lupton.**
That looks like a contradiction of the phase-2 conclusion, but it isn't: Lupton
exists to preserve *true relative brightness* between channels, and for isolated
emission lines there is no true relative brightness to preserve — the image is
false color by construction. Worse, Hα typically outshines [OIII] by so much
that a shared stretch renders the other lines invisible. Balancing each line
independently is exactly what produces the gold-and-blue look. Same NaN-safe
valid-pixel scaling as the single-band path, at p99.5.

Result: gold/amber Hα+[NII] structure, blue/cyan [OIII] regions, dark dust
pillars, the bright Hourglass at lower-left. Stars come out magenta — a real
narrowband-palette artifact (stellar continuum lands in all three lines, and
the Hα channel is scaled down hardest because the nebula dominates its p99.5),
visible in published SHO images too.

### Verified renders (viewed, not assumed)

- **M51** — ACS/WFC F435W/F555W/F814W color: resolved stars, dust lanes, an OB
  association. A real Hubble disk field (not the spiral poster).
- **M8** — WFC3/UVIS F547M single-band: Lagoon Nebula dust and ionization
  fronts, the bright Hourglass region.
- **M13** — ACS/WFC F435W single-band: globular core, thousands of resolved
  stars concentrating toward center. Clearly reads as a globular after the
  vmax=p99 tuning (see above); compared favorably to MAST's ACS preview.
- **M31** — ACS/HRC color: dense red bulge star field with a central cluster.
  Not the Andromeda poster — that field does not exist in one HST frame.
- Errors: unresolvable target and no-coverage coordinate both fail cleanly;
  explicit `--mast` does NOT fall back. `random --mast` (picked M48) fell back
  to survey when the footprint had no drizzled product.

## All-sky panoramas (Phase 3.5)

Added `--all-sky` to render the whole sphere — the Milky Way as a band across
the sky rather than a cutout of one object. Four findings, all forced by
looking at the output.

### The whole sphere needs two SkyView parameters we never passed

`fetch` only ever sent `position`, `survey`, `radius`, `pixels`. Two more are
mandatory for an all-sky frame:

- **`projection='Ait'`.** SkyView defaults to `Tan` (gnomonic), which diverges
  before it can even cover a hemisphere — there is no all-sky Tan image.
  Aitoff is equal-area and closes.
- **`coordinates='Galactic'`.** In equatorial coordinates the galactic plane
  runs diagonally across the frame. In galactic coordinates it lies flat along
  the middle, which is what makes the picture read as the Milky Way.

Also needed non-square geometry: the sphere is 360x180, and astroquery's
`radius` argument can only request a square. `_geometry_kwargs` grows a second
mode using `width`/`height`, scaling the pixel count to keep pixels square.
`size_arcmin` keeps its old meaning (a *radius*, doubled by astroquery) —
`field_arcmin` is a deliberately different name because it is a *full* extent.

### astroquery sends the position in the wrong frame, on purpose

`skyview.core.parse_coordinates` does `coord.fk5.to_string()` — it converts any
SkyCoord to FK5 and stringifies it. But SkyView reads the Position it receives
in whatever frame `coordinates` names. With `coordinates='Galactic'` the two
disagree: astroquery sends RA/Dec, SkyView reads it as l/b.

There is no way to fix this from outside astroquery, so `_galactic_position`
leans into it and hands over a placeholder SkyCoord whose FK5 numbers *are* the
(l, b) wanted. Verified against a live fetch: the returned header is
`CTYPE1=GLON-AIT` with `CRVAL1/2` equal to the requested l/b. The placeholder's
own RA/Dec are meaningless and are never recorded as the render's position —
the sidecar carries the true coordinates plus explicit `galactic_l_deg`/
`galactic_b_deg`.

### 36% of an Aitoff frame is not data, and it arrives as zeros

An all-sky projection inscribes the sphere in its bounding box, so the frame
corners fall outside the projection entirely — exactly `1 - 2/pi` of the frame,
36.34%. SkyView fills them with **0**, not NaN, so `clean_data` cannot see them
and every statistic silently includes them.

Measured on the Mellinger mosaic, unmasked vs. masked:

| Channel | median (frame) | median (valid) | sigma (frame) | sigma (valid) |
|---|---|---|---|---|
| R | 30.59 | 48.60 | 32.93 | 25.31 |
| G | 33.00 | 55.06 | 37.29 | 29.97 |
| B | 30.98 | 60.04 | 41.85 | 36.76 |

So the fake zeros drag the black point down *and* inflate the noise estimate.
This is the same class of bug as the MAST drizzle NaN border above, and worse,
because a NaN announces itself and a zero does not. `projection_valid_mask`
recovers the real footprint from the WCS: wcslib returns NaN world coordinates
for pixels outside the projection, so the mask is exact rather than a threshold
guess. Checked against the data: **0 pixels disagree** in either direction.
It returns `None` for an ordinary Tan cutout so nothing else pays for it.

### Lupton is the wrong composite for a finished mosaic

First all-sky render came out nearly black, then blue. Cause: the locked survey
defaults assume raw counts. Two separate mismatches:

1. `estimate_stretch` derives Lupton's `stretch` from the sigma-clipped std,
   on the assumption that sigma measures *background noise*. On an all-sky
   frame sigma measures *structure* — the sky is wall-to-wall signal. 67x a
   sigma of 33 gives stretch ≈ 2200 on data whose full range is 0-255, which
   compresses everything to black.
2. Mellinger is a published, colour-balanced 8-bit RGB mosaic, not raw counts.
   Lupton's per-channel black points re-balance an image that was already
   balanced; B has the widest spread, so it saturated first and the sky went
   blue.

Hence a third composite, `shared`: **one identical curve across all three
channels**, interval taken over all three together. `manual` normalises each
channel against its own interval (shifts hue — the M42 inversion above);
`lupton` subtracts per-channel black points (also shifts hue). Only a shared
curve leaves an existing colour balance alone. `--all-sky` defaults to it.

Interval, tuned by contact sheet on Mellinger:

- **`p25` low.** The diffuse floor (airglow, zodiacal residual, unresolved
  stars) sits around p25 of valid pixels; clipping there darkens the sky
  without touching the plane. p0 left the frame hazy and grey.
- **`p100` (true max) high.** The data is already scaled to 0-255, so clipping
  highlights at the usual p99 (= 149) blew the entire plane to white.
- **`linear`.** asinh, sqrt and log all washed out — they are lifting shadows
  in data that was already stretched once by whoever built the mosaic.

The same reasoning applies to the crowded galactic centre in 2MASS: 10 degrees
of solid star field gives sigma = 254, so `67x` produced stretch = 17003 and a
black frame. Same fix, `--composite shared`.

### Verified renders

- **All-sky Mellinger RGB** (`--all-sky`, 4096x2048): bulge centred, Great Rift
  dust lanes, both Magellanic Clouds, Eta Carinae and Orion in pink, M31 as a
  smudge. The intended picture.
- **Sgr A\* Mellinger RGB** (20 deg, `--composite shared`): Sagittarius star
  cloud, Lagoon and Trifid in red, dust lanes. Good.

### The 2MASS galactic-centre field: abandoned, and not for the reason it looked like

Wanted a near-IR companion to the optical close-up — 10 degrees of 2MASS K/H/J
on Sgr A\*, which should show the bulge through the dust. First render came out
black, which looked like the `estimate_stretch` problem above: 10 degrees of
crowded star field gives sigma = 254, and the locked `67x` multiple turns that
into stretch = 17003. That diagnosis was right as far as it went, and
`--composite shared` fixes it.

Fixing it revealed the actual problem. Cached the data and measured it:

- **48.1% of the frame is exactly 0.** SkyView's 2MASS mosaic does not fill a
  request that wide. The zero runs differ per channel, so it is per-band tile
  coverage rather than one shared footprint.
- Row medians run 321.9 to 529.0 (1.6x) with **no** row-to-row jump above 50
  counts — so the visible banding is tile-level background offset, and moderate.
  The stripes look worse than they are because the aggressive stretch amplified
  them and because J (median 28) sits an order of magnitude below K and H
  (median 333) from extinction toward the centre.

So the frame is half empty, and no composite fixes that. Abandoned in favour of
the optical Mellinger close-up, which is the better picture anyway. If anyone
retries: SkyView has a `deedger` parameter (astroquery exposes it; the tool has
never passed it) aimed exactly at tile background mismatch — but it cannot
invent the missing half. A smaller field, or WISE, is the better route.

**Third instance of the same trap.** Zeros that are not data have now bitten
this project three separate ways: the MAST drizzle NaN border (which at least
announced itself as NaN), the Aitoff out-of-projection corners, and now SkyView
coverage gaps. `projection_valid_mask` deliberately does not catch the third —
the frame is Tan, so it is genuinely all on-sky, and the gaps are missing
coverage rather than projection geometry. Check the zero fraction before
trusting any statistic computed from a wide field.
