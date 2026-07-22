# skyrender

Before anything else this session, check for `.status` in the project root
and read it if present — it's the handoff note from the last session. See
`TOKEN_EFFICIENCY.md` for the full protocol (also: check gallery sidecars
before re-rendering a target, to avoid duplicate SkyView fetches).

## Reference files

Don't read all of these by default — jump to the one that answers the
question at hand.

| File | What it's for |
|---|---|
| `CAPABILITIES.md` | Current state, scannable: which surveys/bands work, known limitations, failure modes and fallbacks, example commands. Start here for "can it do X" or "why did X fail." |
| `PHASE2_SPEC.md` | The original color-feature build spec: goal, success criterion, the true-color/false-color band design. What was *planned*, not what was concluded — for understanding intent behind the color architecture. |
| `PHASE3_SPEC.md` | The MAST/Hubble build spec — **status: complete**. Goal, the "MAST is a catalog, not a cutout service" framing, observation-selection and stacking design, verification checklist. Intent behind `--mast`; what actually shipped (and where it deviated) is in `TUNING_NOTES.md`. |
| `STRETCH_TUNING.md` | The Phase 1 tuning *session brief*: what to build (`--stats`, manual intervals, `sweep`, contact sheets) and why, written before that work started. History, not current defaults. |
| `TUNING_NOTES.md` | The tuning *conclusions*, grayscale and color: what was tried, what won, why, with real numbers from real targets. The reference for "why is the default X and not Y." |
