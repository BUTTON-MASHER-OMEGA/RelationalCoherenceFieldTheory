# LCO Phase 3 — Event Participation, Dynamic Accommodation, and Structural Persistence Foundations

Geometry-agnostic fixed-graph research package investigating **local evaluation authority, comparative acceptance semantics (`P1–P6` and `R1–R6`), atomic vs. sequential event composition, proposal-grammar competition, multi-period repeated relational disturbances, density/connectivity/$\gamma$ response regimes, and frame-covariant persistence diagnostics**.

---

## Package Structure

- `lco_p3_core/` — Isolated Phase 3 implementation:
  - `state.py` — `RelationalState`, `RelationalConstraint` (with strict `cid == key` validation), `MemoryRecord`, and three-valued ordered-QR frame-equivalence certification (`certified_equivalent`, `certified_inequivalent`, `unresolved_numerical`).
  - `evaluator.py` — `NeighborhoodEvaluator` and `ProposedEventEvaluator` exposing complete per-vertex local score vectors (`VertexScoreDeltaRecord`) and explicit participation/read/write footprints.
  - `policies.py` — Audited reference policies (`P1–P6`, `P3_total_with_memory`) and Phase 3 participation/veto research policies (`R1–R6`, `R2s`).
  - `preflight.py` — Reproduction of the Phase 2 Codex audit's `40` near-dependent controls, `15` multi-dim controls, 5D triple-word obstruction, constraint-ID probe, and corrected `32V/31E` `BW3` baseline.
  - `experiments_abc.py` — Experiment A (event anatomy), Experiment B (`SW1–SW5` policy separations), and Experiment C (`CW1a–CW4` atomic vs. sequential composition).
  - `experiments_de.py` — Experiment D (`270`-run grammar $\times$ policy $\times$ schedule $\times$ memory factorial, `84` generalized threshold cells, `64`-sequence continuation domain) and Experiment E (`7` matched topologies including `[3]^8` and `[4]^8` iso-degree pairs under repeated disturbances with separate intervention vs. LCO ledgers).
  - `experiments_fgh.py` — Experiment F (density/connectivity/$\gamma$/pin response maps & commit/skip memory controls), Experiment G (independent-snapshot gauge-invariant persistence diagnostics & recovery archetypes `A–D`), and Experiment H ($0^\circ \to 180^\circ \to 0^\circ$ rotational accommodation & coarse-locking controls).
  - `analytical_and_controls.py` — Exact formula verifiers (`Laws M1–M5`) and all `20` executable negative controls (`NC01–NC20`).
  - `plotting.py` — Renderer for `figures/fig1..fig6.png`.
- `fixtures/phase3_minimal_witnesses_and_topologies.json` — Machine-readable topologies and witness summaries.
- `results/` — JSON summaries (`preflight_summary.json`, `experiment_abc_summary.json`, `experiment_de_summary.json`, `experiment_fgh_summary.json`, `analytical_and_negative_controls.json`) and `phase3_event_and_disturbance_traces.jsonl.gz`.
- `figures/` — Six multi-panel figures (`fig1..fig6.png`).
- `tests/` — Automated `pytest` suites (`test_preflight_phase3.py`, `test_phase3_experiments.py`).
- `15` Markdown reports listed in `FINAL_REPORT.md` §3.

---

## Exact PowerShell Reproduction Commands

From inside this package directory (`lco_phase3_event_participation`), run without creating bytecode or cache artifacts:

```powershell
$py = "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe"

# 1. Run full preflight, Experiments A–H, analytical checks, 20 negative controls, and 6 figures (~88s)
& $py -B .\run_phase3_experiments.py

# 2. Run all automated preflight and Phase 3 pytest regressions (~1s)
& $py -B -m pytest -p no:cacheprovider .\tests -v

# 3. Verify all 15 reports, 6 figures, scope cleanliness, and SHA-256 reproducibility manifest
& $py -B .\verify_phase3_package.py --check-only
```
