# LCO Phase 4A — Survival of Finite Quaternionic Transport Groups

Self-contained research package investigating whether small fixed relational neighborhoods (`Butterfly_5V` and overlapping-cycle `K4`) retain supplied closed-path quaternionic transport groups—specifically the binary icosahedral group $2I$ ($|2I| = 120$, whose unit quaternions form the $H_4$ root system / 600-cell vertices per Dechant's spinor induction $H_3 \to H_4$)—under group-blind local mode and transport refinement (`R2` baseline) and reversible external boundary disturbances.

## Scope & Strict Non-Teleology Boundary

- **Phase 4A scope only:** Retention of seeded finite and generic quaternionic transport groups on fixed graphs under elementary single-mode (`M_fine` / `M_coarse`) and elementary transport (`CENTRAL_SIGN_FLIP` and triangle `WEDGE_SYNC`) proposals. Continuous transport creation/recovery (Phase 4B) and unseeded group selection (Phase 4C) are excluded.
- **Strict operational non-teleology (`rcf/modules/gco/interface.md`):** `lco_p4a_core/state.py` and `lco_p4a_core/lco_operators.py` contain zero awareness of group orders, closure sizes, 600-cell adjacency, $\phi$, or future trajectory outcomes (enforced by automated AST/token tests in `tests/test_phase4a_experiments.py`). All loop-holonomy and bounded-walk evaluations live in the read-only GCO-style module `lco_p4a_core/holonomy_diagnostics.py` and are recomputed only on accepted transport updates and frozen censuses.
- **Upstream & prior-phase immutability:** Zero modifications to `rcf`, `rcmt`, `ops-codex`, or prior packages (`lco_phase1_foundations` through `lco_phase3b_variable_adjacency`).

## Package Contents

- [PROTOCOL_PREREGISTRATION.md](PROTOCOL_PREREGISTRATION.md) — Locked experimental protocol, cited upstream contracts, explicit departures from Phase 3/3B, exact biquadratic field $\mathbb{Q}(\sqrt{5}, \sqrt{2})$ algebra, 7 seeded group families, carriers/layouts, and bounded 218-arm design.
- [FINAL_REPORT.md](FINAL_REPORT.md) — Complete synthesis of exact mathematical theorems, positive/negative controls, confounders, frozen censuses, walk accessibility, and direct evidence-backed answers to all 5 Phase 4A research questions.
- [RESULT_TABLES.md](RESULT_TABLES.md) — Machine-verified result tables across all 7 group families, carriers/layouts, paired diagnostic-blind comparisons, survival mechanisms, frozen censuses, and control sets A–D.
- [CODEX_HANDOFF.md](CODEX_HANDOFF.md) — Compact independent audit guide for Codex (authoritative repo revisions, JSON/checkpoint schemas, key positive & negative witness arm IDs, and one-command verification steps).
- `lco_p4a_core/`
  - `quat_algebra.py` — Scalar-first Hamilton unit-quaternion primitives, exact symbolic $\mathbb{Q}(\sqrt{5}, \sqrt{2})$ arithmetic, cached finite multiplication tables (always containing $\pm 1$), constructive $SO(3)$-lift $S^3$-conjugacy comparator, bounded float BFS closure check for `G6_generic_quaternionic`, and the 600-cell graph-isomorphism positive control.
  - `state.py` — Strictly group-blind `QuatRelationalState` with reciprocal unit-quaternion edge transports ($q \neq -q$), site-local $S^3$ frame transformations, external boundary contact attachment, pre-validated atomic commit/rollback, relabeling, and canonical SHA-256 hashing.
  - `lco_operators.py` — Strictly group-blind executable `B1` scorer (mean + population variance including memory slot), `M_fine`/`M_coarse` mode banks, `T_full`/`T_sign_only`/`T_none` transport banks, `R2` baseline (`tol = 1e-10`) with `R1` and `P2` side diagnostics, covariant reversible external rotor drive, post-commit EMA anchor updates, and `WitnessTraceRecorder` / `replay_witness_trace`.
  - `holonomy_diagnostics.py` — Read-only spanning-tree fundamental loop holonomy extractor, invariance & Section 2 operator-monotonicity theorem verifiers, and Section 4 exact dynamic-programming closed-walk accessibility evaluator (counting inverse steps `+1`).
  - `preflight.py` — Mandatory preflight verification gate executed before any trajectory simulation.
  - `experiment_runner.py` — Checkpointed 218-arm runner with `--resume` support and frozen initial/critical/final elementary transport censuses.
  - `plotting.py` — Diagnostic figure generator (`figures/fig1..fig4.png`).
- `checkpoints/` — Per-arm JSON checkpoints (`218` files, `<arm_id>.json`).
- `results/`
  - `preflight_and_theorems.json` — Exact 600-cell isomorphism, holonomy invariance, Section 2 monotonicity theorems, and LCO rollback/covariance/replay results.
  - `phase4a_summary.json` — Aggregated cohort summaries, paired diagnostic-blind divergences, and survival mechanism breakdowns.
  - `phase4a_all_arms.json` — Complete machine-readable per-arm records including frozen censuses and walk-accessibility tables.
  - `phase4a_witness_traces.jsonl.gz` — Compressed bit-exact replayable event traces for positive and negative witness arms.
- `figures/` — Diagnostic plots (`fig1`–`fig4`).
- `tests/` — `test_preflight_phase4a.py` and `test_phase4a_experiments.py`.
- `reproducibility_manifest.json` — SHA-256 hashes of all package files and witness-replay audit counts.

## Exact Reproduction & Verification Commands

Run from this directory (`research/lco_phase4a_transport_groups`) using Python with `-B` (no `.pyc` bytecode):

```powershell
# 1. Run preflight + checkpointed 218-arm study (loads existing checkpoints by default; pass --no-resume to recompute all)
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B run_phase4a_experiments.py

# 2. Run automated preflight, non-teleology, resume-idempotence, and witness-replay test suites
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B -m pytest -p no:cacheprovider tests -v

# 3. Verify SHA-256 manifest and replay every recorded witness trace bit-for-bit without mutating files
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B verify_phase4a_package.py --check-only
```
