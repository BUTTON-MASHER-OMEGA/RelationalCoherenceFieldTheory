# LCO Phase 4A — Compact Codex Independent Audit Handoff

## 1. Repository Revisions & Preserved Boundaries
- **`rcf`:** `c419353214ee83d83376747064912544aee257b9` (untouched; read-only positive-control references `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py` and `rcf/src/existing_python/600cell_adjacency.txt`).
- **`rcmt`:** `842669de01485ab018bbc910939cdb988ae3f6df` (untouched; `rcmt/global/invariants/holonomy.md`).
- **`ops-antigravity`:** `b4330aee70edbe4af8e9be5c0a9ba255bfe0fe34` (Phases 1–3B untouched; Phase 4A isolated in `research/lco_phase4a_transport_groups/`).
- **`ops-codex`:** `cf98d342f54f765a027d4d7cf617be669ceeaaeb` (untouched).

## 2. Non-Teleology Separation to Audit First
1. **`lco_p4a_core/state.py` & `lco_p4a_core/lco_operators.py`:** Operational runtime state, local `B1` (`mean + pop_variance` with memory slot) scoring, `M_fine`/`M_coarse` mode proposals, `CENTRAL_SIGN_FLIP` + `WEDGE_SYNC` transport proposals, `R2` (`tol = 1e-10`) / `R1` / `P2` / `diagnostic_blind_transport` predicates, covariant external rotor drive $D_x(\theta) = g_x \exp(\theta\mathbf{j}) g_x^{-1}$, and witness trace replay. **Zero imports of `holonomy_diagnostics.py` or `networkx`; zero group tables, closure orders, 600-cell references, or $\phi$ constants** (verified by `tests/test_phase4a_experiments.py::test_strict_operational_non_teleology_in_state_and_operators`).
2. **`lco_p4a_core/quat_algebra.py` & `lco_p4a_core/holonomy_diagnostics.py`:** Exact symbolic biquadratic field $\mathbb{Q}(\sqrt{5}, \sqrt{2})$ (`BiquadScalar`, `ExactQuat`), cached finite multiplication tables (always containing $\pm 1$), constructive $SO(3)$-lift $S^3$-conjugacy comparator, bounded float BFS (`depth=10, cap=512, tol=1e-8`) with explicit multiplicative closure test for `G6_generic_quaternionic`, spanning-tree fundamental loop holonomy extractor, and exact dynamic-programming closed-walk accessibility (`inverse_steps_counted = True`).

## 3. Data & Checkpoint Schemas
- `checkpoints/<arm_id>.json` (`218` files): `{"result": <arm_record>, "witness": <optional_witness_payload>}`. Supporting `--resume` in `run_phase4a_experiments.py` loads existing checkpoints idempotently (`0` re-executions).
- `results/preflight_and_theorems.json`: Exact 600-cell isomorphism, root/tree/orientation/relabeling/local-$S^3$-frame holonomy invariance, open-edge non-invariance control, exhaustive 1-step `WEDGE_SYNC` censuses (`Butterfly_5V`: `6/6` break; `K4_4V` $g_3=AB$: `12/12` retain; `K4_alt_BA` $g_3=BA$: `6/12` retain, `6/12` break), 300-chain $\widetilde{\mathcal{H}}$ monotonicity (`0` violations, `0` recoveries in `345` strict losses), and 6-sweep driven EMA local $S^3$ gauge covariance (`1.33e-15` score drift, `3.11e-16` state drift).
- `results/phase4a_summary.json` & `results/phase4a_all_arms.json`: Complete per-arm specs, `initial` / `critical` / `final` frozen elementary transport censuses, `transport_change_log`, `walk_accessibility_initial` / `final`, and `paired_r2_vs_diagnostic_blind_comparisons`.
- `results/phase4a_witness_traces.jsonl.gz` (`26` traces, `1,952` events): Replayable bit-for-bit via `lco_p4a_core.lco_operators.replay_witness_trace` against canonical SHA-256 hashes.

## 4. High-Value Positive & Negative Witnesses to Inspect
- **Minimal `Butterfly_5V` $2I$ collapse witness:** `prim_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven` (in `checkpoints/` and `phase4a_witness_traces.jsonl.gz`) — tree-gauge chord strain concentration causes `R2` to accept `wedge_sync_e_DE_via_C` (`120 -> 10`) and `wedge_sync_e_AB_via_C` (`10 -> 1`) in Sweep 1.
- **3-step $K_4$ redundancy exhaustion witness:** `prim_K4_4V_G5_binary_icosahedral_2I_s101_driven` — `initial` frozen census has **`0 / 18` breaking candidates** (`12` noncentral preserving candidates, `5` `R2`-admissible); Step 1 accepts `wedge_sync_e_23_via_v0` (`120 -> 120`, flattening face `(v0,v2,v3)`), after which `critical` census exposes `6` breaking candidates (`3` `R2`-admissible) and Steps 4 & 8 collapse `120 -> 10 -> 1`.
- **Same-subgroup layout contrast on $K_4$:** Compare `prim_K4_4V_G5_binary_icosahedral_2I_s101_driven` ($g_3 = AB$, `min_L = 12`, `0` initial 1-step breakers) vs. `ctrl_layout_K4_alt_BA_G5_binary_icosahedral_2I_s101_driven` ($g_3 = BA$, `min_L = 15`, `6` initial 1-step breakers, `3` initial no-ops on flat base).
- **Equipartition protection vs. $(0, \theta/2, \theta/2)$ variance-split marginal collapse:** Compare `ctrl_prerelax_Butterfly_5V_G3_binary_tetrahedral_2T_s101_driven` (`order 24` retained across all 12 driven sweeps, `72/72` breaking syncs rejected by `R2`) and `ctrl_prerelax_Butterfly_5V_G4_binary_octahedral_2O_s101_driven` (`order 48` retained, `72/72` rejected) against `ctrl_prerelax_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven` (`C–D–E–C` equipartitioned at $12^\circ$ rejects `71/71` breaking syncs and holds $C_{10}$ order `10` through the $80^\circ$ drive, while `C–A–B–C` pinned at $(0^\circ, 18.005^\circ, 17.995^\circ)$ collapses at $\Delta C_{\mathrm{B1}} = -4.5 \times 10^{-6}$).
- **Drive-induced collapse witness:** `ctrl_prerelax_K4_alt_BA_G1_cyclic_C5_s101_undriven` (retains `C5` order `5`, `24/24` breaking syncs rejected) vs. `ctrl_prerelax_K4_alt_BA_G1_cyclic_C5_s101_driven` ($80^\circ$ drive tips `R2` into collapse `5 -> 1`).
- **Frozen-census `R1` vs `R2` disagreement witness:** `ctrl_blind_transport_K4_4V_G1_cyclic_C5_s101_driven` (`critical` census, `wedge_sync_e_13_via_v2`: $\Delta\ell = -0.5867$, $\Delta_{v_1} = -0.0925$, $\Delta_{v_3} = +0.0614$; `R1` sum $-0.0310$ accepts, `R2` vetoes $\Delta_{v_3} > 0$).

## 5. One-Command Audit Verification
```powershell
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B verify_phase4a_package.py --check-only
& "C:\Users\blaur\anaconda3\envs\glyphnet\python.exe" -B -m pytest -p no:cacheprovider tests -v
```
