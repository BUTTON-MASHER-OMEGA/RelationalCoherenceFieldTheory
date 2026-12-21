# Negative Results & Confounder Controls — LCO Phase 3

All `20` executable confounder controls in `lco_p3_core/analytical_and_controls.py` pass (`20/20`, `results/analytical_and_negative_controls.json`).

---

## 1. Principal Negative Scientific Findings

1. **Existing Upstream Contracts Do Not Uniquely Determine Multi-Vertex Binding Scope:** Neither `rcf/modules/lco/*`, `rcf/core/calculus/event_axiom.md`, nor `rcmt/local/constraints/lco.md` specifies whether passive affected neighbors or individual partner vetoes bind acceptance (`ADMISSIBILITY_SEMANTICS.md`).
2. **Multi-Hop `BW3` Amplification Is Non-Robust to Competing Local Accommodation & Complete-Affected Scope:** Across `64` three-step sequences on 1-stage `BW3`, $48/64$ (`R1`) lack seed-enabled outward generation and $63/64$ fail net amplification; under `P2_complete_B1` (`G1`) and `R5`, $0$ downstream `BW3` stages fire (`PROPOSAL_GRAMMAR_AND_COMPETITION.md`).
3. **Initial Anchors at $\gamma = 0.5$ Do Not Suppress `BW3`:** $\Delta C_{\mathrm{stage}}(\gamma) \le -1/16$ across all $\gamma \in [0, 1]$ (`MATHEMATICAL_RESULTS.md`).
4. **Local Clustering Does Not Guarantee Organizational Stiffness:** In the exact iso-degree `[3]^8` pair (`12` edges), highly clustered `clustered_two_K4_bridge_12e` ($C=0.50, \lambda_2=0.764$) deforms $2.8\times$ more under monotone localized drive than triangle-free `cubic_ladder_12e` ($C=0.00, \lambda_2=2.000$).
5. **External Anchoring Pins Increase Internal Shear on Sparse Carriers:** Adding $0 \to 2 \to 4$ fixed east pins on `ring_C8_8e` increases peak internal Gram deformation from $0.2305 \to 0.3190 \to 0.3606$, proving external pinning is not equivalent to internal structural stiffness.
6. **Low Final Internal Mismatch Does Not Imply Persistence of Initial Organization:** Loose $K_8$ (`Archetype D`) achieves low final mismatch ($\bar{\ell}_{\mathrm{int}} = 0.0092$) while irreversibly altering its initial relational configuration (`GramRMS = 0.3956`).
7. **Coarse Proposal-Bank Stationarity Is Not Structural Inability to Accommodate:** On aligned $K_8$, neighbor-only $\alpha \in \{0.5, 1.0\}$ produces `0` accepted events across $15^\circ, 40^\circ, 80^\circ$ boundary shifts (`NC16`), whereas fine/resultant banks produce smooth collective reorientation.
8. **Finite Repeated-Disturbance Accommodation Is Not Structural Survival:** Because adjacency is fixed throughout Phase 3, bounded Gram deformation establishes persistence of *relational organization on a fixed carrier*, not edge-survival under variable adjacency.

---

## 2. Twenty Executable Confounder Controls (`20/20 Passed`)

| Control ID | Confounder / Hazard Tested | Verified Outcome |
| :--- | :--- | :--- |
| `NC01_ulp_noise_rejected` | ULP float rounding (`1e-15`) around neutral swap | Rejected by `1e-10` strict guard |
| `NC02_single_counted_vs_double_counted_stars` | Double-counting edges via $\sum_v L_v = 2L$ | Exact $2.0\times$ ratio isolated |
| `NC03_concrete_write_replay_bw3` | Proposal-bank drift between `C` and `S` | Concrete target verified directly |
| `NC04_rejected_proposal_zero_ema_drift` | Hidden EMA anchor mutation on rejected steps | Bit-identical anchor verified |
| `NC05_pure_gauge_rejected_all_14_policies` | Pure local $O(d)$ frame change accepted as event | Rejected across all `14` policies |
| `NC06_preexisting_outer_event_accepted_in_both` | Preexisting outer refinement mislabeled causal | Accepted in both `C` and `S` |
| `NC07_disconnected_component_identical_score` | Spurious cross-component score coupling | Exact `0.0` score difference |
| `NC08_near_dependent_certified_equivalent` | False certified inequivalence at $\epsilon=1.01\times 10^{-8}$ | `certified_equivalent` verified |
| `NC09_constraint_id_mismatch_blocked` | Spoofed `RelationalConstraint.cid != key` | Rejected pre-eval & pre-commit |
| `NC10_metadata_omission_caught_by_natural_scope` | Caller omits transport endpoint (`P_3` midpoint-only) | Caught by `R1` & `require_natural_participation` |
| `NC11_artificial_footprint_subsidy_caught_by_veto` | Enlarging `declared_participants` to subsidize harm | Blocked by `R2` and `R4` vetoes |
| `NC12_atomic_vs_sequential_distinguished` | Treating atomic $(A+B)$ and sequential $A \to B$ as equal | Separated via `CW1a` & `CW3` |
| `NC13_intervention_mismatch_separated_from_lco` | Counting external driver $R$ as LCO-generated $R$ | Tracked in separate ledgers |
| `NC14_coordinate_procrustes_artifact_vs_relational_invariance` | Final-root $O(3)$ rotation shifting naive Procrustes ratio | Transported Gram & residual invariant $<10^{-14}$ |
| `NC15_no_forced_collective_rotation_operator` | Hidden rigid-body block rotation in receiving runs | Only 1-vertex proposals used |
| `NC16_coarse_proposal_bank_locking_exposed` | Mistaking coarse-bank blocking (`0` commits) for stiffness | Unlocked (`>10` commits) by fine/resultant bank |
| `NC17_fixed_adjacency_alone_does_not_score_persistent` | Fixed graph trivially scoring "persistent" | Randomizing modes gives $\bar{\ell}_{\mathrm{int}} > 0.5, \text{GramRMS} > 0.4$ |
| `NC18_state_carryover_distinguished_from_hidden_reset` | Resetting receiver state between disturbance periods | Continuous carry-over hysteresis verified |
| `NC19_density_and_concentration_orthogonal` | Conflating edge density with mode concentration | Sparse aligned ($1.0$) vs dense disordered ($0.0$) |
| `NC20_memory_enabled_events_caught_by_skip_branch` | Pre-existing memory tension mislabeled disturbance-caused | Caught via nonzero `commits_undisturbed_skip_S` |
