# Testing Gap — Fix Spec

## Problem

19/19 tests passing is misleading. Real coverage: 113 lines of tests
against 1,890 lines of source, almost entirely in test_mast.py testing
filter/product selection logic. render.py, color.py, gallery.py, and
cli.py (706 LOC, the largest file) have no tests. The only quality gate
right now is a human looking at a PNG.

## Goal

Fixture-based unit tests for the pure-logic modules, run via pytest, no
network calls. Fast enough to run on every change without thinking about
it.

**Not the goal:** integration tests that hit SkyView/MAST live. Those
are slow, flaky, and burn API quota. If any exist already, keep them
separate and marked (`@pytest.mark.integration`) so the default `pytest`
run skips them.

## Approach: synthetic fixtures, not real fetches

Build small synthetic numpy arrays that mimic real data shape without
downloading anything:

```python
import numpy as np

def synthetic_band(shape=(64, 64), background=1200, peak=45000, seed=0):
    """A fake FITS-like array: gaussian source on a noisy background,
    plus a NaN border to mimic a real drizzled product."""
    rng = np.random.default_rng(seed)
    data = rng.normal(background, 50, shape)
    yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
    cy, cx = shape[0] // 2, shape[1] // 2
    r2 = (yy - cy)**2 + (xx - cx)**2
    data += peak * np.exp(-r2 / (2 * (shape[0]/8)**2))
    data[:5, :5] = np.nan  # simulate a real coverage gap
    return data
```

One fixture module, reused across test files. A few variants: an
all-NaN band (empty coverage), a flat band (no signal), a saturated
band (values above p99.9 everywhere), a normal band as above.

## What to test, per module

### `render.py` (normalize / stretch)

- Each stretch (`linear`, `sqrt`, `log`, `asinh`) on the same synthetic
  array produces output in `[0, 1]`, no NaN/inf leaking through
- Each interval (`minmax`, `zscale`, `percentile`, `manual`) produces a
  narrower or equal range than `minmax` on the same data
- `manual` interval without vmin/vmax raises the documented error
- Unknown stretch/interval name raises `ValueError`
- An all-NaN input doesn't crash — either raises a clear error or
  handles it explicitly (whichever the code currently does; the test
  should pin down the actual contract)
- A flat (zero-variance) input doesn't produce NaN or divide-by-zero in
  the output

### `color.py` (compositing)

- Lupton composite on three synthetic bands returns a valid RGB array,
  correct shape, values in expected range
- Narrowband/independent-scaling path on three bands returns valid RGB,
  and — this is the important one — verify one channel dominating
  doesn't wash out the others to pure white/black (regression test for
  the M42 green-wash and M8 washout bugs already found and fixed)
- Synthetic green synthesis (`0.5*Blue + 0.5*Red`) produces the expected
  values on known inputs
- Mismatched channel shapes raise a clear error rather than crashing
  obscurely
- NaN border (simulating a real drizzle product) doesn't propagate NaN
  into the composited image once masked

### `gallery.py`

- Filename slugification: known inputs → known outputs (spaces,
  punctuation, mixed case)
- Sidecar JSON round-trips: write parameters, read them back, values
  match exactly (float precision issues are the likely bug source)
- Collision handling: two renders of the same target in the same
  second — is there a real collision risk, and if so is it handled?
- Path construction matches the documented gallery layout

### `cli.py`

This is the largest untested file and the hardest to unit test directly
since it's mostly orchestration. Two approaches, use both:

1. **Argument parsing tests** — for each flag, verify it's parsed into
   the right internal call with the right defaults. Use typer's/click's
   test runner (`CliRunner` or equivalent) rather than subprocess calls.
   No network, no real render — mock the render/fetch functions and
   assert they were called with the right arguments.
2. **Error path tests** — bad target name, `--interval manual` without
   vmin/vmax, unknown `--stretch` value, etc. Assert clean error
   messages and correct exit codes, not crashes.

Do not attempt to test full end-to-end CLI runs against real APIs in
this pass. That's integration-test territory — mark it explicitly if it
already exists, and leave it out of the default suite.

## Regression tests for bugs already found

Several real bugs were caught by visual inspection this project already
paid for once. Convert them to fixtures so they can't silently
reappear:

- Mixed-instrument speckle (phase 3) — reproject two synthetic
  differently-scaled arrays, verify alignment check catches it
- 2-channel-identical bug (a "total" product used as both R and G) —
  synthetic case, verify the filter-matching logic rejects it
- Empty-blue-channel bug (non-overlapping footprints merged) — verify
  footprint-overlap check catches it
- NaN-poisoned percentile (M8 washout) — synthetic array with 50% NaN,
  verify vmin/vmax compute over valid pixels only
- M13 vmax too aggressive — synthetic array with a few extreme outliers
  plus a broad faint population, verify p99 default doesn't crush the
  faint population the way p99.9 did

These are the highest-value tests in this whole spec: each one pins
down a bug that already cost real debugging time once.

## Structure

```
tests/
  conftest.py          # shared fixtures: synthetic_band(), etc.
  test_render.py        # normalize/stretch
  test_color.py          # compositing
  test_gallery.py        # filenames, sidecars
  test_cli.py            # argument parsing, error paths
  test_regressions.py    # the five bugs above, one test each
  test_mast.py           # existing, keep as-is
```

## Verification

- `pytest` runs in well under 30 seconds, no network access required
- Coverage tool (`pytest-cov`) shows meaningful line coverage on
  render.py, color.py, gallery.py — not 100%, but the core logic paths
  covered, not just the happy path
- Every regression test fails if you revert the corresponding fix
  (verify this manually for at least 2 of the 5 — comment out the fix,
  confirm the test catches it, put the fix back)
- `cli.py` argument parsing covered for every documented flag

## Explicitly out of scope

- Real network integration tests (separate, marked, not default)
- 100% coverage — diminishing returns past the core logic
- Testing SkyView/MAST wire formats — that's astroquery's job, not
  yours
- Performance/load testing

## After this lands

Update `.status` and `CAPABILITIES.md`: note real test coverage, not
just "N/N passing." This makes the next session's confidence claims
honest rather than optimistic.
