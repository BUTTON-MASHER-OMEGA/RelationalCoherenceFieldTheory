# LCO Phase 2 — Causal Propagation and Secondary Mismatch Generation

Standalone, geometry-agnostic experimental and analytical research package investigating **counterfactual seed causality, secondary mismatch generation outside a seed event's affected-relation set, multi-hop causal continuation, receiving-neighborhood resistance/reorientation, regional shell accounting, and negative controls** on fixed finite graphs.

---

## Directory Layout

- `lco_p2_core/` — Repaired Phase 2 core library & experiment modules:
  - `state.py` — `RelationalState`, `RelationalConstraint`, `MemoryRecord`, `full_state_recurrence_key`, and constructive simultaneous-$O(d)$-conjugacy `check_representational_equivalence`.
  - `evaluator.py` — `NeighborhoodEvaluator`, `ProposedEventEvaluator` (with full pre-commit input/memory validation and separate relational vs. memory totals), and `evaluate_refinement_sequence`.
  - `profiles.py` — Exact audited admissibility profiles `P1_initiating_B1` through `P6_initiating_pure`, `P3_total_with_memory`, and `AtomicEventCommitter`.
  - `preflight_reproduction.py` — Reproduction of the Codex 3-parallel-edge holonomy counterexample, adversarial validation probes, `W1–W5`, and matched `W3` continuation.
  - `counterfactual_harness.py` — Matched `Branch C` / `Branch S` fork runner, seed-footprint distance BFS, covariant `OpportunityInstruction` instantiator, concrete-write replay check, and non-collapsed 6-class counterfactual classifier.
  - `experiments_ab.py` — Experiment A (`W3` matched counterfactual fork) & Experiment B (`BW0_K3`, `BW0_P4`, `BW1`, `BW3`, and exhaustive 4-cardinal small-graph search).
  - `experiments_cd.py` — Experiment C (continuation classes & intermediate skip forks) & Experiment D + Section 12 (sparse/dense $\times$ loose/tight receiving neighborhoods & Procrustes collective orientation diagnostics).
  - `experiments_efg.py` — Experiment E (`7` profiles $\times$ `3` memory regimes + `MW_mem`), Experiment F (nested regional & disjoint edge-shell accounting), Experiment G (schedule orderings, $10$ random seeds, continuation trees, recurrence vs. scalar-coincidence audit), and Section 13 (`9` negative controls).
  - `plotting.py` — Matplotlib generator for `figures/fig1..fig5.png`.
- `fixtures/minimal_positive_and_negative_witnesses.json` — Self-contained minimal positive and negative witness fixtures.
- `results/` — JSON summaries (`preflight_summary.json`, `experiment_ab_summary.json`, `experiment_cd_summary.json`, `experiment_efg_summary.json`, `negative_controls_summary.json`) and gzipped event traces (`matched_branch_traces.jsonl.gz`).
- `figures/` — Five multi-panel diagnostic visualizations (`fig1..fig5.png`).
- `tests/` — Automated `pytest` regression suites (`test_preflight_regressions.py`, `test_phase2_experiments.py`).
- Markdown reports:
  - `FINAL_REPORT.md`
  - `UPSTREAM_CONTRACT_INVENTORY.md`
  - `IMPLEMENTATION_CORRECTIONS.md`
  - `CAUSAL_WITNESSES.md`
  - `NEGATIVE_RESULTS.md`
  - `ASSUMPTIONS_AND_OPEN_QUESTIONS.md`

---

## Exact PowerShell Reproduction Commands

Run from PowerShell without creating `.pyc` or `.pytest_cache` files:

```powershell
# 1. Regenerate all JSON summaries, witness fixtures, gzipped traces, and figures (~16s)
C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -B "C:\Users\blaur\OneDrive\Desktop\theory\projects\OPS\ops-antigrav\research\lco_phase2_causal_propagation\run_phase2_experiments.py"

# 2. Run all 12 automated preflight and Phase 2 pytest regressions (~15s)
C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -B -m pytest -p no:cacheprovider "C:\Users\blaur\OneDrive\Desktop\theory\projects\OPS\ops-antigrav\research\lco_phase2_causal_propagation\tests" -v

# 3. Verify scope-boundary cleanliness, deterministic fixture replay, and SHA-256 manifest
C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -B "C:\Users\blaur\OneDrive\Desktop\theory\projects\OPS\ops-antigrav\research\lco_phase2_causal_propagation\verify_phase2_package.py"
```
