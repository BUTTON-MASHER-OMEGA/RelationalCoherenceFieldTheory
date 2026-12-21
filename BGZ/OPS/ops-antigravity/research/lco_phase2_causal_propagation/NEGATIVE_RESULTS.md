# Negative Results & Confounder Controls — LCO Phase 2

Negative results and impossibility bounds are reported here as first-class findings alongside the nine executable confounder controls in `lco_p2_core/experiments_efg.py` (`results/negative_controls_summary.json`).

---

## 1. Mathematical & Exhaustive Search Negative Results

1. **Zero Memory-Free Secondary Witnesses on $\le 2$-Edge Simple Graphs (`K_2`, `P_3`):**
   - *Exact mathematical result:* On $P_3$ without memory, any seed leaving an unaffected relation satisfies $\Delta C_{\mathrm{B1}} \ge \frac{7}{18}\Delta L > 0$ whenever $\Delta L > 0$ (verified analytically and across $50$ random continuous $\mathbb{R}^3$ trials in `test_experiment_b_sharp_witnesses_and_p3_impossibility`).
2. **Zero Two-Step Secondary Witnesses up to `5` Vertices in the Pure $90^\circ$ 4-Cardinal Bank:**
   - *Exact computational result within finite discrete domain:* Exhaustive enumeration of all symmetry-reduced states across `path3` ($64$ reduced / $256$ full states), `triangle_K3` ($256$ / $1,024$), `path4` ($512$ / $2,048$), `star4` ($512$ / $2,048$), `paw4` ($1,024$ / $4,096$), and `star4_plus_tail` ($4,096$ / $16,384$)—totaling **$25,600$ full discrete states**—found $96$ (`paw4`) and $384$ (`star4_plus_tail`) admissible $\Delta L_1 > 0$ seeds with unaffected edges, **yet `0` two-step secondary witnesses** when proposals are restricted to $90^\circ$ cardinal jumps (`[1,0] -> [0,1]` at a degree-2 midpoint is an exact $\Delta C_{\mathrm{B1}} = 0$ neutral swap). Secondary generation on 3–5 vertex graphs requires either continuous/midpoint angular interpolation (`45 deg` in `BW0_P4`, `BW1`) or higher-degree threshold cells (`BW3`, $14$ vertices, where pure $90^\circ$ cardinal moves DO succeed).
3. **ZeroImmediate Step-1 Outside-Seed Secondary Generation on Unsettled `W3`:**
   - *Reproducible computational negative result:* On the exact frozen post-seed state of `W3` (`e_uv: -I_4 -> +I_4`), `0` of $144$ covariant neighbor-mix proposals and `0` concrete-write replays produce Step-1 outside-seed mismatch generation because all $22$ fan neighbors start strictly orthogonal ($90^\circ$) to both $u$ and $v$. Outside-seed secondary generation on `W3` emerges only after intermediate fan settlement breaks orthogonality (Step 13).
4. **Universal Seed Rejection under Pure-Relational Descent (`P3_total_relational`) and Memory-Free Mean (`P5_initiating_mean`):**
   - *Exact mathematical / computational negative result:* Without historical memory, `P3_total_relational` ($\Delta L < 0$) and `P5_initiating_mean` ($\sum_{v \in V_{\mathrm{init}}} \Delta \bar{\ell}_v < 0$) reject **all** primary mismatch-generating single-mode seeds (`BW0_K3`, `BW0_P4`, `BW1`, `BW3`, `W3`, `MW_mem` without memory). Under `P4_P1_and_B_positive`, benefit-free primary seeds (`W3`, `W5`, `MW_mem`) are strictly rejected ($B = 0$). Under complete-affected `P2_complete_B1`, `BW3`'s domino cascade is rejected ($\Delta C_{\mathrm{B1,aff}} = +0.78125 > 0$) because downstream degree-1/degree-7 receivers penalize the outward jump.
5. **Fixed Memory ($\gamma = 0.5$) Suppresses Multi-Hop Net-Amplifying Domino Cascades (`BW3`):**
   - *Conditional negative result:* Attaching fixed initial memory ($\gamma = 0.5$, $h_v = m_v(0)$) completely halts `BW3_domino_4stage` after `0` secondary hops (`seed_accepted = False` under `P1`, $\Delta C_{\mathrm{B1}} = +0.0156 > 0$) and reduces `BW1_4hop_chain` secondary depth from $4$ hops (`none`) to $2$ hops (`fixed_gamma05`).
6. **Discrete-Step Hard Blocking vs. Continuous Small-Angle Micro-Tilt (`C0a`):**
   - *Exact mathematical & computational distinction:* Embedding receiver $u_1$ in an aligned $K_8$ clique ($7$ internal $+e_0$ links) produces **`0` secondary events (`immediate_absorption`)** under discrete proposals $\alpha \in \{0.5, 1.0\}$. However, under arbitrarily small steps $\alpha \to 0^+$, because $\frac{d}{d\epsilon}(1 - \cos\epsilon)|_{\epsilon=0} = 0$, aligned constraints exert zero first-order restoring force at $\epsilon = 0$ and instead yield quadratic stiffness $\theta_{\mathrm{eq}} \sim O(1/K)$ rather than an exact zero-angle deadzone.
7. **Absence of Exact Full-State Cyclic Recurrence in All Tested Fixed-Graph Schedules:**
   - *Empirical negative result within tested domain:* Across all deterministic and $10$-seed randomized schedules in Experiments A–G, `full_state_recurrence_key(scheduler_phase=0)` detected **`0` exact cyclic state recurrences**. Furthermore, `C1_BW1_attenuating_chain` demonstrates a **scalar-coincidence false-recurrence trap**: initial and asymptotic states both have exact scalar mismatch $L = 2.000000000000$, while `full_state_key_equal == False` and `check_representational_equivalence == False` (`[0, 0, 2]` antipodal star vs `[0, 1, 1]` two-orthogonal-leaf star). Finite multi-hop chains on fixed finite graphs are **not** self-sustaining solitons or persistent oscillators.

---

## 2. Section 13 Executable Confounder Controls (`9/9 Passed`)

| Control ID | Confounder Tested | Verification Outcome |
| :--- | :--- | :--- |
| `NC1_float_ulp_noise_rejected` | Floating-point ULP rounding (`1e-15`) around neutral $[1,0] \to [0,1]$ swap | Rejected (`DEFAULT_STRICT_TOL = 1e-10`) |
| `NC2_disjoint_shell_no_double_counting` | Overlapping star double counting ($\sum_v L_v = 2.0 L$) vs disjoint shells $\sum_d L(S_d) = L$ | Exact error $0.0 < 10^{-14}$ |
| `NC3_concrete_write_replay_all_witnesses_pass` | Proposal-bank drift between `Branch C` and `Branch S` | `BW0_K3`, `BW0_P4`, `BW1`, `BW3` all pass under identical concrete writes |
| `NC4_matched_scheduler_lockstep_verified` | Scheduler order/length divergence between `Branch C` and `Branch S` | Identical `op_id` stream verified |
| `NC5_rejected_proposal_zero_ema_side_effect` | Hidden EMA anchor drift on rejected proposals | Anchor bit-identical on rejection |
| `NC6_pure_gauge_transformation_rejected_all_profiles` | Local $O(d)$ frame gauge rotation masquerading as propagation | $B, R \le 10^{-14}$, `is_local_frame_gauge_equivalence=True`, rejected under `P1..P6` |
| `NC7_preexisting_outer_refinement_filtered_by_branch_S` | Preexisting admissible outer-cluster refinement generating mismatch | Fired identically in `C` and `S` $\implies$ classified `both_admissible_same_outcome` (`False` for witness) |
| `NC8_disconnected_component_zero_causal_coupling` | Independent mismatch generation in disconnected component ($d_V = -1$) | Zero counterfactual divergence between `C` and `S` |
| `NC9_wide_coordinated_seed_footprint_zero_false_hop` | Multi-vertex coordinated seed masquerading as multi-hop propagation | Entire write footprint assigned $d_V = 0, d_E = 0$ |
