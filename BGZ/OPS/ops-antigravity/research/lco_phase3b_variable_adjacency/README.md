# LCO Phase 3B — Bounded Variable-Adjacency Experiment

**Research Question:** *Can local formation, retention, and elimination produce organizational differences that survive a matched rotational disturbance?*

This standalone sibling package implements and executes the preregistered bounded variable-adjacency investigation on finite simple graphs ($N = 12$ unlabeled vertices in $\mathbb{R}^3$ plus non-flat multipath preflight carriers), preserving all upstream `rcf`, `rcmt`, and LCO Phase 1–3 (`lco_phase1_foundations`, `lco_phase2_causal_propagation`, `lco_phase3_event_participation`) packages untouched.

---

## Package Layout

- `PROTOCOL_PREREGISTRATION.md` — Exact finite proposal banks (`B_default`, `B_coarse`, `B_two_write`), schedules, tie rules, open-wedge mediator composition, bilateral birth/elimination gates, independent capacity regimes, lost-edge denominators, and exact combinatorial polyhedral incidence criteria locked prior to trajectory execution.
- `FINAL_REPORT.md` — Main research synthesis explicitly separating **rules put into the experiment** from **emergent trajectory outcomes**, including failures/dissolution boundaries and policy/order/capacity/threshold sensitivities.
- `RESULT_TABLES.md` — Complete preflight, Stage-I formation funnel, 4-branch Stage-II rotational retention, degree-matched rewiring, and post-run survivor taxonomy tables across all `96` baseline runs (`384` Stage-II trajectories; zero dropped runs).
- `SENSITIVITY_AND_CONTROLS.md` — Detailed tables for `R1` vs `R2` divergent continuations, `BirthR2Gate`, `B_coarse` resting quantization locking, connected two-write `D1` irreducibility, slot-capacity/anchor/$\gamma$ sweeps, threshold/persistence/rebirth/order brackets, and attrition/dissolution stress controls.
- `lco_p3b_core/`
  - `state.py` — `VariableAdjacencyState`, `EdgeRecord`, `MemoryRecord`, `compose_wedge_transport`, integer slot-capacity enforcement, persistent `eliminated_pairs` ledger, bijective `relabel()`, atomic rollback-safe commit methods, and three-valued constructive $O(d)$ frame-equivalence checker (`check_representational_equivalence`).
  - `operators.py` — `R2` participant-veto refinement evaluator (recording per-participant deltas, `R1` sum, and `P2` affected-region sum on every proposal), finite proposal banks, sequential `A -> B` / `B -> A` + EMA `D1` decomposition checker, open-wedge encounter/birth gate, consecutive-examination elimination gate, and lossless `.jsonl.gz` event ledger recorder/replayer.
  - `postrun_taxonomy.py` — Strictly post-hoc candidate-region registration, explicit lost-edge denominators (`loss_penalized_registered_mismatch`), gauge- and collective-rotation-invariant tree-pulled-back Gram RMS, resting locking diagnostics, and exact isomorphism-based survivor classification (never imported by `state.py` or `operators.py`).
  - `preflight.py`, `experiments_main.py`, `experiments_controls.py`, `plotting.py`.
- `fixtures/phase3b_fixtures_and_banks.json` — Preregistered proposal bank specs, non-flat multipath wedge carrier, and representative seeded initial states.
- `results/`
  - `preflight_verification.json`
  - `main_ensemble_summary.json` & `main_ensemble_all_runs.json`
  - `controls_and_sensitivity.json`
  - `phase3b_replayable_ledger.jsonl.gz` (`16` complete episodes / `16,143` atomic events replayed bit-for-bit to exact SHA-256 state digests).
- `figures/` — `fig1_preflight_and_encounter_funnel.png` through `fig5_postrun_survivor_taxonomy_and_dissolution.png`.
- `tests/` — `test_preflight_phase3b.py` and `test_phase3b_experiments.py`.
- `run_phase3b_experiments.py` & `verify_phase3b_package.py` & `reproducibility_manifest.json`.

---

## Reproducing & Auditing the Package

```powershell
# 1. Run preflight + regression test suite (verifies non-teleology, denominators, and ledger replay)
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B -m pytest -p no:cacheprovider tests -v

# 2. Verify SHA-256 manifest and deterministic replay of all 16 .jsonl.gz episodes (read-only)
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B verify_phase3b_package.py --check-only

# 3. Full regeneration of fixtures, trajectories, ledgers, sensitivity brackets, and figures
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B run_phase3b_experiments.py
```
