# Assumptions, Limitations, and Open Questions — LCO Phase 3

## 1. Explicit Operational Assumptions

1. **Fixed Finite Adjacency:** All carriers have fixed vertex and constraint sets throughout every run. No edge creation, pruning, or dynamic capacity rule is active.
2. **Representational Primitives:** Modes are unit vectors $m_v \in S^{d-1}$ ($d \in \{2, 3, 4, 5, 6, 8\}$), transports are reciprocal orthogonal matrices $U_{vu} = U_{uv}^\mathsf{T} \in O(d)$, mismatch is $\ell_e = 1 - m_v^\mathsf{T} U_{vu} m_u$, and memory is $\ell_{\mathrm{mem}}(v) = \gamma_v(1 - h_v \cdot m_v)$ with external $\gamma_v \in [0, 1]$.
3. **Strict Separation of External Interventions & Observational Diagnostics:** External boundary disturbances in Experiments E–H are explicit experimental interventions accounted separately from LCO events. Persistence diagnostics in Experiment G are strictly observational and never enter LCO evaluation or scheduling.
4. **Explicit Spanning-Tree Conventions on Non-Flat Subgraphs:** On flat internal transports, spanning-tree-transported Gram matrices are path-independent; when nontrivial internal holonomy is present, `compute_persistence_diagnostics_bundle` explicitly evaluates multiple spanning trees and reports `holonomy_spanning_tree_gram_spread` alongside gauge-invariant cycle traces.

---

## 2. Limitations of Current Fixed-Graph Evidence

- Finite-horizon disturbance runs ($8\text{–}16$ periods) establish comparative organizational response regimes, **not** asymptotic infinite-time stability or stochastic ergodic stationarity.
- Directional LCO memory $(h_v, \gamma_v)$ is a compact summary vector (`rcf/modules/lco/lco-memory.md`), **not** full retained RCD elimination history (`rcf/core/rcd/rcd.md`).
- No production LCO policy is selected here; `P1–P6` and `R1–R6` remain comparative research realizations.

---

## 3. Architectural Prerequisites Before Variable Adjacency & Structural Survival

Before variable-adjacency ("graph survival" / recruitment / pruning) experiments can be well-posed without arbitrary ad hoc tuning, upstream architecture must explicitly specify:

1. **Binding Participant & Veto Semantics:** Whether multi-endpoint events (especially relation creation/deletion and transport updates, which inherently touch two endpoints!) require **bilateral non-worsening veto (`R2`/`R4`)**, **natural-endpoint sum (`R1`)**, or **2-hop affected-neighborhood evaluation (`P2`/`R5`)**.
2. **Active Event Decomposition & Resolution Grammar:** What finite or continuous family of single-mode, transport, and joint mode-transport updates defines the active resolution scale for `event_axiom.md` minimality (preventing both coarse-bank locking and cross-subsidized multi-write bundling).
3. **Bilateral Encounter & Eligibility Rules for Adjacency Change:** How candidate new relations are locally proposed without global distance queries, how initial transport $U_{vu} \in O(d)$ is assigned covarantly on creation, and what local mismatch/persistence criteria govern relation elimination.
4. **Constraint-Capacity & Retained History Laws:** How finite per-vertex constraint budgets or coarse-grained unresolved-constraint $\gamma$ summaries interact with resolved edges without violating `lco-memory.md` / `temporal-interface` anti-backflow boundaries.
