# LCO Phase 2 — Final Research Report
## Causal Propagation and Secondary Mismatch Generation on Fixed Finite Graphs

---

## 1. Executive Answer to the Primary Research Question

**Primary Question:** *Can a locally admissible mismatch-generating event enable a subsequent neighboring event that generates additional mismatch on previously unaffected relations?*

**Answer:** **Yes — conditionally on the admissibility profile, proposal-step resolution, graph complexity ($|E| \ge 3$ without memory), and receiving-neighborhood resistance.**

Using the preflight-repaired LCO core library (`lco_p2_core/`), matched counterfactual branches (`Branch C` commit vs. `Branch S` skip), concrete-write replay controls, and intermediate skip-fork interventions on fixed finite graphs, Phase 2 establishes both **redistributive** ($\Delta L_2 < 0$) and **net-amplifying** ($\Delta L_2 > 0$, multi-hop domino) secondary mismatch generation, while proving sharp lower bounds and negative regimes where secondary generation cannot occur.

---

## 2. Classified Headline Results

Every headline finding below is labeled using the required six-tier evidentiary classification:

| # | Headline Finding | Classification | Supporting Evidence |
| :--- | :--- | :--- | :--- |
| **H1** | On any simple graph with $|E| \le 2$ ($K_2$ or $P_3$) and zero historical memory, no atomic single-mode or single-transport event with $\Delta L_{\mathrm{seed}} > 0$ and an unaffected relation is admissible under `P1–P6` ($\Delta C_{\mathrm{B1}} \ge \frac{7}{18}\Delta L > 0$ on $P_3$). | *Exact mathematical result* | Closed-form proof in `CAUSAL_WITNESSES.md` §1 + $50$ random continuous $\mathbb{R}^3$ checks in `test_phase2_experiments.py`. |
| **H2** | Secondary mismatch generation outside $E_{\mathrm{aff}}(\text{seed})$ is achievable right at the sharp $|E| = 3$ boundary on both the 3-vertex triangle `BW0_K3` ($\Delta L_1 = +0.32$, $\Delta \ell_{12} = +0.1692$) and the 4-vertex tree `BW0_P4` ($\Delta L_1 = +0.80$, $\Delta \ell_{13} = +0.2929$, all $U_e = +I_2$), as well as from a cardinal initial state on 5-vertex `BW1` ($\Delta L_1 = +1.00$). All three pass concrete-write counterfactual replay. | *Reproducible computational witness* | `experiments_ab.py`, `fixtures/minimal_positive_and_negative_witnesses.json`, `results/experiment_ab_summary.json`. |
| **H3** | Purely covariant (`NEIGHBOR_MIX` $\alpha = 1.0$) **net-amplifying** secondary and multi-hop mismatch generation exists: in `BW3` (`14V, 13E` 1-stage; `38V, 37E` 4-stage `C2`), the seed ($\Delta L_0 = +1.0$) enables stages $k = 1, 2, 3, 4$, each rejected in `Branch S` ($+0.078125$) and accepted in `Branch C` ($-0.171875$ under `P1, P4, P6`), generating $\Delta L_k = +1.0 > 0$ ($B_k=3, R_k=4$) on $4$ previously unaffected relations per hop ($L: 17 \to 22$) before finite-stage termination. | *Reproducible computational witness* | `experiments_ab.py`, `experiments_cd.py`, `fig2_exp_c_causal_chains_and_skip_forks.png`. |
| **H4** | Intermediate counterfactual skip forks (`skip_stage_k` on `C2` and `skip_accepted_event_k` on `C1`) halt downstream secondary generation at exact hop $k - 1$, certifying step-by-step causal dependence rather than independent background activity. | *Reproducible computational witness* | `results/experiment_cd_summary.json`, `test_experiment_c_continuation_and_skip_forks`. |
| **H5** | On Phase 1 witness `W3`, the frozen post-seed state (`st_c0`) exhibits `0` immediate Step-1 outside-seed generation events ($2$ `newly_admissible_pure_resolution`, $142$ `both_admissible_different_outcome`) due to exact $90^\circ$ fan orthogonality; however, along the matched multi-step continuation, intermediate fan settlement breaks orthogonality and opens a genuine newly admissible outside-seed secondary generation event at Step 13 ($R_{\mathrm{out}} = 1.0136$, $\Delta L = +0.6778 > 0$). | *Reproducible computational witness* | `experiments_ab.py`, `fig1_exp_ab_counterfactual_and_witnesses.png`. |
| **H6** | Restricted purely $90^\circ$ 4-cardinal single-mode/transport moves produce **`0` two-step secondary witnesses** across all $25,600$ full states on `path3`, `triangle_K3`, `path4`, `star4`, `paw4`, and `star4_plus_tail` ($\le 5$ vertices), because a degree-2 midpoint sees $[1, 0] \mapsto [0, 1]$ as a neutral $\Delta C_{\mathrm{B1}} = 0$ swap. | *Negative result* | Exhaustive discrete enumeration in `experiments_ab.py` (`results/experiment_ab_summary.json`). |
| **H7** | Dispersion vs. historical memory: without memory, dispersion (`P1, P2, P4, P6`) is strictly necessary for single-mode/transport primary mismatch generation (`P3_total_relational` and `P5_initiating_mean` reject all memory-free $\Delta L_1 > 0$ seeds). With bounded pre-existing memory ($\gamma_{v_0} = 0.8 \le 1$, witness `MW_mem`), anchor tension compensation enables **both primary and secondary relational mismatch generation under dispersion-free `P5_initiating_mean`**. Conversely, static initial memory ($\gamma = 0.5, h_v = m_v(0)$) damps `BW1` chain depth ($4 \to 2$ hops) and completely suppresses `BW3` net-amplifying cascades ($4 \to 0$ hops). | *Conditional result* | `experiments_efg.py`, `fig4_exp_ef_profiles_memory_and_regional_shells.png`. |
| **H8** | Under $\ell_e = 1 - m_v^\mathsf{T} U_{vu} m_u$, $K$ aligned receiving relations ($\ell_e = 0$) block discrete finite steps ($\alpha \in \{0.5, 1.0\}$ on $K_8$: `0` secondary events, `immediate_absorption`), but have zero first-order restoring derivative $\frac{d}{d\epsilon}(1 - \cos\epsilon)|_{\epsilon=0} = 0$, yielding smooth quadratic stiffness $\theta_{\mathrm{eq}} \sim O(1/K)$ for small $\alpha \to 0^+$. Across `D1–D4`, dense $K_8$ rotates ~35%–40% less than sparse $C_8$ (`12.8°` vs `21.3°` at $c=1$; `34.9°` vs `53.0°` at $c=4$), while tightly coherent $K_8$ responds `92.5%–96.3%` as a rigid Procrustes collective rotation vs. `20.0%–26.7%` in loose $K_8$. | *Empirical trend within the tested domain* (backed by exact $O(1/K)$ local expansion) | `experiments_cd.py` (`D1..D4` + `CTRL`), `fig3_exp_d_receiving_structure_and_reorientation.png`. |
| **H9** | Mutually disjoint constraint-shell accounting ($\sum_d L(S_d) \equiv L_{\mathrm{global}}$ to $< 10^{-14}$) proves that **net global mismatch descent** ($\Delta L_{\mathrm{global}} = -0.5926 < 0$ in `F1`) can coexist with **strictly positive outward secondary mismatch generation** ($\Delta L_{S_{\ge 1}} = +0.1145 > 0$). | *Reproducible computational witness* | `experiments_efg.py` (`Experiment F`), `fig4_exp_ef_profiles_memory_and_regional_shells.png`. |
| **H10** | Schedule ordering alters transient propagation speed ($1$ pass on `BW3` reaches hop $4$ forward vs. hop $1$ reverse), yet all $10$ random schedule seeds converge to the identical 4-hop terminal state ($L = 22.0$) within $5$ passes. Zero exact full-state cyclic recurrences occurred across all Phase 2 schedules (`0` cycles; scalar coincidence $L_{\mathrm{init}} = L_{\mathrm{fin}} = 2.0$ on `C1` is refuted by `full_state_recurrence_key` and `check_representational_equivalence`). | *Empirical trend within the tested domain* & *Negative result* on cyclic persistence | `experiments_efg.py` (`Experiment G`), `fig5_exp_g_scheduling_trees_and_recurrence.png`. |
| **H11** | Whether multi-hop secondary mismatch generation can sustain open-ended propagation or persistent topological excitations when coupled to endogenous asynchronous scheduling, non-abelian holonomy updates, or dynamic relation capacity remains untested here. | *Unresolved hypothesis* | Deferred beyond fixed-graph Phase 2 scope (`ASSUMPTIONS_AND_OPEN_QUESTIONS.md`). |

---

## 3. Phenomenon Taxonomy Verified Across Phase 2

1. **Mismatch resolution ($B > 0, R = 0$):** `W1` ($B = 6, R = 0$); `W3` Step-1 `alpha=1.0` snap (`C0c`).
2. **Mismatch redistribution ($B > 0, R > 0, \Delta L \le 0$):** `W4` ($B = 6, R = 4, \Delta L = -2$); step 2 of `BW0_K3`, `BW0_P4`, `BW1`.
3. **Primary mismatch generation ($\Delta L_1 > 0$):** Benefit-free $B_1 = 0, R_1 > 0$ (`W3`, `W5`, `MW_mem`) vs. net generation with partial benefit $R_1 > B_1 > 0$ (`W2`, `BW0_K3`, `BW0_P4`, `BW1`, `BW3`).
4. **Secondary mismatch generation (accepted in `C`, rejected in `S`, $\Delta \ell_{e'} > 0$ for $e' \notin E_{\mathrm{aff}}(\text{seed})$):**
   - *Redistributive secondary generation ($\Delta L_2 \le 0$):* `BW0_K3`, `BW0_P4`, `BW1`, `MW_mem`.
   - *Net-amplifying secondary generation ($\Delta L_2 > 0$):* `BW3` ($B_2 = 3, R_2 = 4, \Delta L_2 = +1.0$), `W3` Step 13 ($\Delta L = +0.6778$).
5. **Continued causal propagation:** Attenuating 4-hop diffusive wave (`C1_BW1_attenuating_chain`, where $1.972$ units of previously generated mismatch are subsequently resolved during downstream accommodation) vs. non-attenuating 4-stage threshold domino (`C2_BW3_domino_4stage`).
6. **Termination through local accommodation or resistance:** Hard discrete-step blocking by dense $K_8$ (`C0a_immediate_resistance`), static memory suppression (`BW3` at $\gamma=0.5$), and finite-graph exhaustion (`C1`, `C2`).

---

## 4. Artifact Map

- Preflight & upstream docs: `UPSTREAM_CONTRACT_INVENTORY.md`, `IMPLEMENTATION_CORRECTIONS.md`
- Detailed positive & negative analyses: `CAUSAL_WITNESSES.md`, `NEGATIVE_RESULTS.md`, `ASSUMPTIONS_AND_OPEN_QUESTIONS.md`
- Core Python library & pipeline: `lco_p2_core/`, `run_phase2_experiments.py`, `verify_phase2_package.py`
- Fixtures, JSON summaries, traces, & figures: `fixtures/`, `results/`, `figures/`
- Regression suite (`12` tests): `tests/test_preflight_regressions.py`, `tests/test_phase2_experiments.py`
