# Phase 3B Preregistered Experimental Protocol
## Bounded Variable-Adjacency Formation, Retention, and Rotational Disturbance

**Timestamp locked prior to trajectory execution:** `2026-12-02`  
**Scope:** Bounded variable-adjacency research on initially simple finite graphs ($N = 12$ vertices in $\mathbb{R}^3$ plus non-flat multipath preflight carriers in $\mathbb{R}^3$). Preserves all upstream `rcf` (`57af06b5` / `c4193532`), `rcmt` (`666ed97a` / `842669de`), and Phase 1–3 packages untouched.

---

## 1. Preregistered Operational Decisions

### 1.1 Binding Participants & Refinement Acceptance (`Decision 1`)
- **Default Refinement Policy (`R2_natural_written_veto_B1`):** Strict tolerance $\tau = 10^{-10}$.
  - Participants $V_{\mathrm{nat}}$ are derived **strictly from proposed writes**:
    - Single-mode write on $v$: $V_{\mathrm{nat}} = \{v\}$, accepted iff $\Delta C_{\mathrm{B1}}(v) < -\tau$.
    - Single-transport write on $e = (u, v)$: $V_{\mathrm{nat}} = \{u, v\}$, accepted iff $\max_{w \in \{u,v\}} \Delta C_{\mathrm{B1}}(w) \le +\tau$ and $\min_{w \in \{u,v\}} \Delta C_{\mathrm{B1}}(w) < -\tau$.
    - Connected two-write proposal: $V_{\mathrm{nat}} = V_{\mathrm{write}} \cup \operatorname{endpoints}(E_{\mathrm{write}})$, accepted under the same Pareto non-worsening + strict improvement predicate.
- **Shadow Observables Recorded on Every Refinement Evaluation:** Per-participant $\Delta C_{\mathrm{B1}}$ vector, `R1_natural_written_sum_B1` ($\sum_{V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}}$), and `P2_complete_B1` ($\sum_{V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}}$).
- **Matched `R1` Policy Arm:** Executed from identical clones with identical random streams on cases where `R1` and `R2` diverge.

### 1.2 Finite Proposal Banks, Schedule, Tie Rules, & D1 Atomicity (`Decision 2`)
- **Topology Separation:** Every topology change (`BIRTH_WEDGE`, `EXAMINE_ELIMINATE`) is an independent atomic event, never bundled with mode or transport writes.
- **Default Refinement Bank (`B_default`):**
  1. `NEIGHBOR_MIX`: $\alpha \in \{0.15, 0.35, 0.65, 1.0\}$ along each live incident edge in schedule order.
  2. `RESULTANT_MIX`: $\alpha \in \{0.50, 1.0\}$ toward the vertex's live transported resultant.
  3. `SINGLE_TRANSPORT_SIGN_OR_WEDGE`: on each live internal edge $e = (u, v)$, central sign flip $U_{vu} \mapsto -U_{vu}$, plus (when $(u, v)$ closes a live triangle $(u, w, v)$) wedge-consistent transport $U_{vw} U_{wu}$.
- **Coarse Locking Control Bank (`B_coarse`):** `NEIGHBOR_MIX` with $\alpha \in \{0.50, 1.0\}$ only (no finer steps, no resultant, no transport updates).
- **Connected Two-Write Arm (`B_two_write`):** Appends connected adjacent pairs:
  1. `ADJACENT_TWO_MODE`: $(u, v)$ connected by live edge $e_{uv}$, proposing simultaneous alignment to their shared transported midpoint / external resultant.
  2. `MODE_AND_INCIDENT_TRANSPORT`: $(u \mapsto -m_u,\; U_{vu} \mapsto -U_{vu})$ or resultant-coupled flip on $e_{uv}$.
  - **Constituent Decomposition Check:** Before counting any accepted two-write move as `D1_irreducible`, clone the pre-move state twice and test **both** constituent orders ($A \to B$ and $B \to A$), re-evaluating the second constituent after committing the first (including any adaptive EMA anchor update!). Only moves where neither $A \to B$ nor $B \to A$ completes both steps (and reach an equivalent endpoint) count as `D1_irreducible`.
- **Schedule & Tie Rules:** Each macro-cycle executes in fixed phase order: (1) explicit edge-examination opportunities over the current live-edge list in creation-slot order, (2) seeded open-wedge birth opportunities ($M_{\mathrm{enc}} = 16$ local vertex-wedge draws per cycle), and (3) seeded permutation of vertex/edge refinement opportunities where at each vertex candidates are tested sequentially in the declared bank order above (first strictly admissible move commits; no global argmin across vertices, and **zero sorting by vertex labels** so bijective relabeling with mapped schedules is bit-exact).

### 1.3 Open-Wedge Encounters, Birth, & Persistent Elimination (`Decision 3`)
- **Simple-Graph Invariant:** Self-loops and parallel internal edges are prohibited.
- **Local Open-Wedge Sampling & Transport Composition:**
  - An encounter draw samples a focal vertex $u$ and an ordered pair of distinct live incident edges $(e_1 = (u, v), e_2 = (v, w))$ via a local two-step walk $u \to v \to w$ ($w \neq u$).
  - If $\{u, w\}$ already has a live edge, it is not an open wedge.
  - Otherwise, collect all live mediators $M(u, w) = N_{\mathrm{live}}(u) \cap N_{\mathrm{live}}(w)$ ordered by incident creation-slot index at $u$, and sample one mediator $v^* \in M(u, w)$ uniformly using the encounter RNG stream.
  - Initialize prospective transport by path composition:
    $$U_{w \leftarrow u}^{\mathrm{init}} = U_{w \leftarrow v^*}(e_2)\, U_{v^* \leftarrow u}(e_1) \in O(d),$$
    recording `(u, v^*, w, e1_cid, e2_cid)` in the birth provenance ledger.
- **Bilateral Birth Gate (Baseline):**
  1. $\{u, w\} \notin \mathcal{L}_{\mathrm{elim}}$ (when `forbid_rebirth = True`),
  2. $\operatorname{deg}_{\mathrm{live}}(u) < \kappa(u)$ and $\operatorname{deg}_{\mathrm{live}}(w) < \kappa(w)$,
  3. Prospective transported mismatch $\ell_{\mathrm{prosp}}(u, w) = 1 - m_w^\mathsf{T} U_{w \leftarrow u}^{\mathrm{init}} m_u < \theta_{\mathrm{birth}}$.
  - **Baseline Threshold:** $\theta_{\mathrm{birth}} = 0.25$. **Sensitivity Bracket:** $\theta_{\mathrm{birth}} \in \{0.15, 0.25, 0.40\}$.
  - *(Comparison policy arm `birth_requires_R2_descent=True` also checks whether adding the edge satisfies R2 score non-worsening at $u$ and $w$.)*
- **Consecutive-Examination Elimination Gate (Baseline):**
  - Only explicit examination opportunities inspect live internal edges; **unevaluated edges accrue zero examinations**.
  - On examination of edge $e = (u, v)$: if $\ell_e > \theta_{\mathrm{elim}}$, increment `e.consec_exceed += 1`; else reset `e.consec_exceed = 0`.
  - When `e.consec_exceed >= K_persist`, both endpoints verify the record, remove $e$ atomically, release one slot at $u$ and $v$, and record $\{u, v\}$ in $\mathcal{L}_{\mathrm{elim}}$.
  - **Baseline Parameters:** $\theta_{\mathrm{elim}} = 0.75$, $K_{\mathrm{persist}} = 2$. **Sensitivity Bracket:** $\theta_{\mathrm{elim}} \in \{0.55, 0.75, 1.00\}$, $K_{\mathrm{persist}} \in \{1, 2, 3\}$.

### 1.4 Slot Capacity & Independent Assignment (`Decision 4`)
- Each vertex $v$ holds integer slot capacity $\kappa(v) \ge \operatorname{deg}_0(v)$ assigned **independently** of mode vectors and $\gamma$.
- Every live internal edge counts $+1$ at each endpoint.
- Capacity levels tested: `tight_cap` ($\kappa = 4$ sparse / $5$ dense), `moderate_cap` ($\kappa = 6$ sparse / $7$ dense — baseline), `ample_cap` ($\kappa = 8$ sparse / $10$ dense), and `heterogeneous_independent` ($\kappa(v) \in \{4, 5, 6, 7\}$ sampled from dedicated capacity seed `9000 + seed`).

---

## 2. Preregistered Ensemble, Parameter Grid, & Fixed Budgets

- **Vertex Count & Mode Space:** $N = 12$ unlabeled internal vertices (`0..11`) in $\mathbb{R}^3$ (`mode_dim = 3`).
- **Generic Seeded Initial Topologies (`3` independent seeds `101, 102, 103` per density class + degree-matched edge-swap rewired twins):**
  - `sparse_start`: $|E_0| = 14$ edges (connected simple graph: spanning tree + $3$ random chords; mean degree $2.33$).
  - `dense_start`: $|E_0| = 24$ edges (connected simple graph; mean degree $4.00$).
  - `rewired_twin`: exact degree-sequence-preserving double-edge swap rewiring of each initial graph.
- **Initial Mode Preparations:**
  - `tight_modes`: $\theta_0 = 8^\circ$ cone + small random $O(3)$ perturbation ($\bar{\ell}_0 \approx 0.015$).
  - `loose_modes`: $\theta_0 = 55^\circ$ cone + random hemisphere scatter ($\bar{\ell}_0 \approx 0.42$, creating genuine competing local domains where some wedges align and some initial edges exceed $\theta_{\mathrm{elim}}$!).
- **Memory Regimes:** `none` ($\gamma = 0$), `fixed_aligned` ($\gamma = 0.4, \eta = 0$), `fixed_independent_random` ($\gamma = 0.4, \eta = 0$, random anchors independent of initial modes), and `adaptive_ema` ($\gamma = 0.4, \eta = 0.25$).
- **Stage I — Endogenous Formation Budget:** $T_{\mathrm{form}} = 10$ macro-cycles ($16$ wedge encounter draws + $1$ live-edge examination pass + $1$ full refinement pass per cycle). Every run has a paired **Fixed-Adjacency Twin** (`Twin_InitFixed`) sharing the exact initial state and refinement stream with birth/elimination disabled.
- **Candidate Region Registration (at $t = T_{\mathrm{form}}$):** Register all connected components of size $\ge 3$, recording $V_{\mathrm{reg}}, E_{\mathrm{reg}}$, degree sequence, 2-core size, triangle count, and algebraic connectivity $\lambda_2$.
- **Stage II — Rotational Disturbance, Reversal, & Recovery Budget:** $T_{\mathrm{ret}} = 12$ periods:
  - Periods $1\dots 4$: External boundary turn $+25^\circ$/step ($25^\circ, 50^\circ, 75^\circ, 100^\circ$) applied through $3$ explicit external contact relations attached to the lowest-index vertices of the largest registered component (`contacts` held outside internal birth/elimination).
  - Periods $5\dots 8$: Reverse turn $-25^\circ$/step ($75^\circ, 50^\circ, 25^\circ, 0^\circ$).
  - Periods $9\dots 12$: Recovery hold at $0^\circ$.
  - **Four Cloned Stage-II Branches per Run:** `Live_Driven`, `Live_Undriven`, `Frozen_PostForm_Driven` (adjacency locked at $E_{\mathrm{reg}}$), and `Twin_InitFixed_Driven` (adjacency locked at $E_0$).

---

## 3. Preregistered Denominator Rules & Exact Polytope Incidence Criteria

1. **Explicit Denominators for Lost Edges:**
   - `registered_edge_retention = |E(t) ∩ E_reg| / max(1, |E_reg|)` (lost edges remain in the denominator $|E_{\mathrm{reg}}|$).
   - `live_mean_mismatch = sum_{e in E(t)} ell_e / |E(t)|` (`None` if $|E(t)| = 0$).
   - `loss_penalized_registered_mismatch = (sum_{e in E(t) ∩ E_reg} ell_e + theta_elim * |E_reg \ E(t)|) / max(1, |E_reg|)` (charges $\theta_{\mathrm{elim}}$ for every lost registered edge so dissolution cannot masquerade as coherence improvement!).
   - A candidate region with $|V_{\mathrm{LCC}}(t)| < 3$ or $|E(t)| == 0$ is classified `dissolved` and retained in all tables.
2. **Exact Combinatorial Incidence Criteria for Named Polyhedral Skeletons ($N \le 12$):**
   A surviving connected component $(V_c, E_c)$ may be assigned a polyhedral skeleton label **only** if it satisfies exact graph isomorphism / combinatorial incidence:
   - `tetrahedral_K4`: $|V_c|=4, |E_c|=6$, degree `[3]^4`, $4$ triangles.
   - `octahedral_K222`: $|V_c|=6, |E_c|=12$, degree `[4]^6`, $8$ triangles, $K_{2,2,2}$ tripartite incidence.
   - `cubical_Q3`: $|V_c|=8, |E_c|=12$, degree `[3]^8`, bipartite, $0$ triangles, $6$ chordless $4$-cycles.
   - `cuboctahedral`: $|V_c|=12, |E_c|=24$, degree `[4]^{12}`, $8$ edge-disjoint triangles and $6$ chordless $4$-cycles ($2$ triangles + $2$ squares at every vertex).
   - `icosahedral`: $|V_c|=12, |E_c|=30$, degree `[5]^{12}`, $20$ triangles, planar $5$-connected incidence.
   - All other connected survivors are reported without embellishment by their exact structural class (`tree_or_forest`, `unicyclic_or_sparse_1core`, `ordinary_irregular_2core`, `clustered_modular_2core`, `dense_irregular_core`, or `dissolved`). **Zero golden-ratio ($\varphi$), target cell count, or resemblance bonuses exist anywhere in the codebase.**
