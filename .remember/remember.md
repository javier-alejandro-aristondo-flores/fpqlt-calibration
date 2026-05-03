# Handoff

## State
Wrote a project analysis of `fpqlt-calibration` (Haldane-on-hex calibration harness for the upstream `compose-physics` + `embed-topology` tools) to `/home/javier/.claude/plans/please-analyze-this-little-sleepy-aurora.md`. User entered plan mode for the request, then rejected `ExitPlanMode` and exited manually — so the analysis is delivered, no implementation was requested or planned.

## Next
1. Wait for the user's direction. The plan file ends with four open questions for them (next-step options: v3 ramp, RK4 integrator, C2/C3/... siblings, correctness/perf review of emitted code, controller↔slot-order cross-check, visualizer inspection).
2. If they want any of those, that's a fresh implementation task — start by reading the relevant section of the plan file.

## Context
- VCS is **darcs** (`_darcs/`), not git — don't reach for `git` reflexively.
- The user said the internals of `compose-physics` / `embed-topology` are out of scope; the **emitted code** under `registry/<hash>/` is what matters. Two registered problems exist: `fpqlt-d2` (24 sites) and `fpqlt-d3` (54 sites), identical shape.
- `ExitPlanMode` is documented as inappropriate for pure research/analysis — that probably explains the rejection. For future analysis-only requests in plan mode, deliver the plan file and stop without calling ExitPlanMode.
- Active edits on May 3 2026 were on `fpqlt/compose.py` and `fpqlt/lattice.py`.
- `Parameter_Slot_Order` in `fpqlt/compose.py:66` is the load-bearing Python⇄C contract; both sides import it.
