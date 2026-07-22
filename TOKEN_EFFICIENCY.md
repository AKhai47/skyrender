# Token Efficiency for Multi-Session Tuning

All future Claude Code sessions follow these practices. This saves context
and avoids re-fetching, re-reading specs, or re-rendering the same
target twice.

## On resume: read .status first

**Before opening specs or reading gallery folders**, check for `.status`
in the project root. If it exists, read it. It's a one-file journal of
what's been done and what's next.

`.status` format:

```
phase: 2
date: YYYY-MM-DD HH:MM
defaults_locked: true
natural_palette: lupton, Q=12, minimum=0.5, stretch=asinh
infrared_palette: 2MASS K/H/J, lupton, Q=8
uv_palette: not yet tuned
tested_targets: M51, M31, M42
known_issues: M42 SDSS saturation in core; manual vmin/vmax workaround in README
fallbacks: natural→DSS2 confirmed working (M8); UV fallback not coded
next_task: phase 3, or tune UV palette if coverage improves
```

If `.status` exists and says "defaults_locked: true", phase 2 tuning is
done. Skip to phase 3.

If it says "defaults_locked: false", read what's in progress and continue
from there.

## Sidecar as state

Before rendering a target, check the gallery for existing sidecars. If
`m51_naturalsdss_lupton_*.json` exists, read it. Compare the parameters
to what you're about to try:

- Same parameters → skip the render, reuse the PNG
- Different parameters → fetch once, render twice, compare the PNGs
- Target not yet rendered → fetch and render

This avoids re-fetching the same data multiple times in a session.

## Write .status at the end of every session

When pausing or finishing, write a `.status` update documenting:

- What was locked in (palette settings, Q, minimum, stretch values)
- Which targets were tested and approved
- Known issues and workarounds
- What remains to be done
- Date and phase number

Example after phase 2 tuning completes:

```
phase: 2_complete
date: 2026-07-18 14:32
defaults_locked: true
natural_palette: lupton, Q=12, minimum=0.5, stretch=asinh (M51/M31/M82 pass)
infrared_palette: 2MASS K/H/J, lupton, Q=8 (M82 superwind visible)
uv_palette: GALEX fallback not coded, skipped
known_issues:
  - M42 SDSS core saturates; manual --vmin/--vmax workaround documented
  - 2MASS nebula bias: shows stars not emission lines; expected physics
  - DSS2 has scan artifacts (real seams in M31/M51 frames)
next_phase: 3 (MAST/Hubble/JWST)
```

`.status` becomes the handoff note to the next session.

## Resume prompt template

Don't:
```
Read PHASE2_SPEC.md and continue tuning. Here are the issues...
```

Do:
```
> Read .status. Continue from there: [specific task, e.g., "try Q=10 on M31"]
```

Claude Code will:
1. Check for `.status`
2. Read sidecars to avoid duplicate renders
3. Fetch only new targets or new parameters
4. Work without re-reading 80-line specs

## Applies to all phases

Phase 1 doesn't need this — it's a single-session build. Phase 2, 3, 4
are iterative and multi-session. `.status` + sidecar checks + short
resume prompts keep all of them cheap.

## Example workflow

**Session 1 (phase 2, natural palette):**
```
skyrender sweep M51    # 16 renders, 16 sidecars, contact sheet
skyrender M31 --color  # fetch SDSS, render with default Q=8
# Inspect contact sheet. Q=8 too dark. Try Q=12.
skyrender M31 --color --palette natural [flags setting Q=12]
# Better. Lock it in.
# [write .status: natural_palette Q=12 locked, still need to test infrared]
```

**Session 2 (phase 2, infrared palette, resume):**
```
> Read .status. Test infrared on M82 and M31, then M42.
# Claude Code:
# 1. Reads .status → sees natural_palette locked, infrared needs testing
# 2. Checks gallery for M82/M31/M42 sidecars → finds M31 natural-color render
# 3. Fetches 2MASS for M82/M31/M42, renders, saves sidecars
# 4. Updates .status: infrared tested, both palettes locked
```

No re-reading specs, no re-fetching M31 SDSS, no double work.
