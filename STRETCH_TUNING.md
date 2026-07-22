# Stretch tuning — session notes

## Status

Phase 1 is complete and working. `resolve`, `fetch`, `normalize`,
gallery, and PNG writing all function — real data comes back, WCS is
right, targets resolve, images render.

The remaining work is tuning, not fixing. Nothing below is a bug report.
Own all of it end to end: build the tooling, run it, look at the output,
and pick better defaults.

## What three test renders showed

| Render | Result |
|---|---|
| M31, asinh + percentile(99.5) | Best of the three. Dust lanes visible, good contrast. Core blown to pure white. |
| M31, asinh + zscale | Grey mush. Background noise stretched to mid-grey, everything above saturates. |
| M51, log + percentile(99.5) | Flat grey. Spiral arms *are* resolved but sit at low contrast against a grey sky. |

Common thread: **the black point is too low.** Sky background lands at
mid-grey instead of near-black, so most of the display range is spent on
noise rather than on the target.

Zscale specifically is a poor fit for these targets — it is tuned for
faint point sources on empty sky, not an extended galaxy filling the
frame. The current default of `zscale` is probably wrong and should be
reconsidered once the sweep data exists.

## What to build

### 1. A `--stats` flag

Prints the pixel distribution and exits without rendering.

```
skyrender M51 --stats
```

Should print, for the fetched array:

- shape, dtype
- min, max
- percentiles at 1, 16, 50, 84, 95, 99, 99.9, 100
- median and a sigma estimate (use `astropy.stats.sigma_clipped_stats`
  or `mad_std` — plain `np.std` is dominated by stars and is useless
  here)
- count and fraction of pixels above the 99th percentile

Format it readably. The number that matters is the gap between the
median and the 99.9th percentile — that is the range being wasted on a
handful of bright pixels.

### 2. Manual interval support

`--interval manual` is in the CLI surface but needs vmin/vmax to be
settable:

```
--vmin FLOAT    Lower bound for --interval=manual
--vmax FLOAT    Upper bound for --interval=manual
```

Pass through to `normalize()`. Error clearly if `--interval manual` is
given without both. Record both in the sidecar.

This is the option that gives real control — percentile and zscale are
both guessing at what can be set directly once `--stats` shows the
distribution.

### 3. A sweep command

Renders one target across a grid of stretch/interval combinations in one
invocation.

```
skyrender sweep M51 [--survey ...] [--size ...] [--pixels ...]
```

Grid: stretches `linear, sqrt, log, asinh` × intervals `zscale,
percentile(99.5), percentile(99.0), percentile(98.0)`. Sixteen renders.

Write them into one dated subfolder named for the target and run time,
using the existing filename convention. One sidecar per render, plus a
`sweep.json` at the folder root recording the grid and shared
parameters.

Keep it sequential and reuse the fetched array — fetch once, normalize
sixteen times. Do not hit SkyView sixteen times.

### 4. A contact sheet

After a sweep, tile the renders into a single labeled PNG.

- 4×4 grid matching the sweep
- Each cell labeled with its stretch + interval
- Downsample cells to keep the sheet a reasonable size
- Write as `contact_sheet.png` in the sweep folder

Pillow is already a dependency; that is enough for this.

### 5. Tune the defaults — the actual point

Once the above works, use it:

1. Run `--stats` on M31, M51, and M42. Note how the distributions
   differ.
2. Run `sweep` on each of the three.
3. **Open the contact sheets and look at them.** Judge by eye: is the
   sky background near-black rather than grey? Is the core showing
   structure rather than a white blob? Are faint outer regions visible?
4. Pick new defaults for `--stretch` and `--interval` (and
   `--percentile` if that is the winner) based on what actually looked
   best across all three targets.
5. Change the defaults in the CLI.
6. Re-render M31, M51, and M42 with no flags and confirm the defaults
   now produce good images straight out of the box.

Then try manual intervals on the worst case. Use the `--stats` output to
set `vmin` near the sky median and `vmax` near the 99th percentile, and
see whether it beats the best percentile result. If it does, that is
worth knowing — and worth noting in the README as the technique to reach
for on stubborn targets.

Write up the conclusions in `TUNING_NOTES.md`: which combination won for
which kind of target, what the stats looked like, and why the old
defaults were wrong. That file is the reference for the next round.

## Out of scope

Still no RGB, no reproject, no MAST, no alert streams. This session is
diagnostics, comparison tooling, and defaults.

## Verification

- `skyrender M51 --stats` prints a readable distribution, no render
- `skyrender M31 --interval manual --vmin X --vmax Y` renders, sidecar
  records both
- `skyrender M31 --interval manual` without vmin/vmax fails cleanly
- `skyrender sweep M51` produces 16 PNGs + 16 sidecars + `sweep.json` +
  `contact_sheet.png`, from one fetch
- Contact sheets exist for M31, M51, and M42, and have been inspected
- Defaults are changed, and bare `skyrender M31` / `M51` / `M42` all
  produce good images
- `TUNING_NOTES.md` exists and explains the choices

Report what the contact sheets actually looked like and what drove the
final call.
