# Explicit Operational Assumptions and Research Boundaries — LCO Phase 1

## 1. Enforced Research Boundaries (Sections 4 & 19)

The standalone library `lco_foundations` is strictly geometry-agnostic and substrate-independent:
- **Zero geometric/downstream imports or constants:** Contains no references to the 600-cell, 120-cell, $X_{15}$, $X_{40}$, 24-cells, Hopf fibrations, coboundary matrices ($D_0, D_1, D_2$), belt loops, SMG, particle labels, physical gauge groups, Lorentzian/metric projections, physical time/mass/energy, or curvature-preservation gates.
- **Zero protective biases:** Contains no twist protection, no preferred transport sign ($+1$ vs. $-1$), no geometry-dependent edge weights, no global optimizer/chooser, no GCO-directed event selection, no attractor bonuses, and no tuned $\gamma(\bar{\ell})$ survival law.
- **Stop conditions respected:** All experiments operate on minimal analytical and connected relational graphs (`1` to `49` vertices) sufficient to characterize the operator analytically and experimentally.

---

## 2. Explicit Operational Realization Choices

Where upstream RCF/RCMT contracts leave operational details open (see `UPSTREAM_CONTRACT_INVENTORY.md` §2, Category 5), Phase 1 makes the following explicit, modular, and testable choices:

### 2.1 Relational State (`lco_foundations/state.py`)
1. **Arbitrary Finite Graph Topology:**
   - Vertices $V$ are an arbitrary finite ordered set of hashable IDs (integers or strings) with arbitrary degrees $k_v \in \mathbb{Z}_{\ge 0}$ (no regularity requirement; isolated $k_v = 0$ vertices are supported cleanly).
   - Undirected relational constraints $E$ are indexed by unique constraint IDs $e$, each connecting two distinct endpoints $(u_e, v_e)$ ($u_e \ne v_e$; parallel constraints between the same pair are also supported via distinct constraint IDs if needed, though standard fixtures use simple graphs).
2. **Representational Unit-Norm Mode Space:**
   - Modes $m_v \in S^{d-1} \subset \mathbb{R}^d$ for any declared integer dimension $d \ge 2$ (default $d = 4$ for direct Phase B1 compatibility, while tested across $d \in \{2, 3, 4, 8\}$ to verify dimension independence).
   - Vector components represent **arbitrary local computational frame coordinates**, never spatial positions.
3. **Reciprocal Orthogonal Relational Transport:**
   - Each constraint $e = (u, v)$ carries an orthogonal linear map $U_{vu} \in O(d)$ transporting $u$'s computational frame into $v$'s computational frame, with exact reciprocity $U_{uv} = U_{vu}^T = U_{vu}^{-1}$.
   - **Central-sign specialization (Phase B1 compatible):** Binary bit $a_e \in \{0, 1\}$ encodes $U_{vu} = (-1)^{a_e} I_d$.
   - **General $O(d)$ frame-covariant transport:** General $U_{vu} \in O(d)$ is natively supported so that arbitrary site-local frame changes $Q_v \in O(d)$ act via:
     $$m'_v = Q_v m_v, \qquad H'_v = Q_v H_v, \qquad U'_{vu} = Q_v U_{vu} Q_u^T,$$
     preserving every inner product $\langle m'_v, U'_{vu} m'_u\rangle = \langle m_v, U_{vu} m_u\rangle$ and $\langle H'_v, m'_v\rangle = \langle H_v, m_v\rangle$ to machine precision.
4. **Explicit Optional Memory Records:**
   - Each vertex $v$ may optionally carry an explicit `MemoryRecord(anchor=H_v, gamma=gamma_v)` with $\|H_v\|_2 = 1$ and $\gamma_v \ge 0$.
   - Upstream LCO mode enforces $\gamma_v \in [0, 1]$ (`strict_upstream_gamma_bounds=True` by default on upstream evaluators); explicit coarse-graining surrogates (Fixture F) explicitly opt into `allow_effective_gamma_above_one=True` when testing extensive $\gamma_{\mathrm{eff}}^{\mathrm{tot}} = \|r_{\mathrm{omit}}\|$.

### 2.2 Relational Mismatch Primitive (`lco_foundations/mismatch.py`)
- Default controlled realization (Section 5.2):
  $$\ell_e = \ell_{vu} = 1 - \langle m_v, U_{vu} m_u\rangle = 1 - \langle m_u, U_{uv} m_v\rangle = \ell_{uv} \in [0, 2].$$
- Implemented behind an abstract `MismatchPrimitive` interface so alternative inner-product functions can be substituted without modifying neighborhood or event evaluators.

### 2.3 Non-Collapsed Neighborhood Evaluation (`lco_foundations/neighborhood.py`)
- For any vertex $v$ with $k_v$ incident constraints:
  - **Extensive quantities:** `constraint_count` $k_v$, `total_relational_mismatch` $L_v = \sum_{e \ni v} \ell_e$, transported resultant $r_v = \sum_{u \sim v} U_{vu} m_u$, resultant norm $\|r_v\|_2$, verifying $L_v = k_v - \langle m_v, r_v\rangle$.
  - **Intensive pure-relational quantities ($k_v \ge 1$):** $\bar{\ell}_{v,\mathrm{rel}} = L_v / k_v$, $\operatorname{Disp}_{v,\mathrm{rel}} = \frac{1}{k_v}\sum_{e \ni v}(\ell_e - \bar{\ell}_{v,\mathrm{rel}})^2$, $C_{v,\mathrm{rel}} = \bar{\ell}_{v,\mathrm{rel}} + \operatorname{Disp}_{v,\mathrm{rel}}$, and directional concentration $\|r_v\|_2 / k_v \in [0, 1]$. For $k_v = 0$, $L_v = 0.0$, $\|r_v\|_2 = 0.0$, and intensive relational averages are `0.0` with flag `has_resolved_relations = False`.
  - **Explicit memory & upstream $(k_v + 1)$-term quantities:** When an explicit `MemoryRecord` is present (or when upstream Phase B1 / `lco-core.md` evaluation is requested), $\ell_{\mathrm{mem},v} = \gamma_v(1 - \langle H_v, m_v\rangle)$, $\bar{\ell}_{v,\mathrm{comb}} = \frac{L_v + \ell_{\mathrm{mem},v}}{k_v + 1}$, $\operatorname{Disp}_{v,\mathrm{comb}}$ over the $k_v + 1$ terms, $C_{v,\mathrm{B1}} = \bar{\ell}_{v,\mathrm{comb}} + \operatorname{Disp}_{v,\mathrm{comb}}$, and extensive total $L_{v,\mathrm{tot}} = L_v + \ell_{\mathrm{mem},v}$.

### 2.4 Frozen Proposed-Event Accounting (`lco_foundations/proposal_evaluator.py`)
- Given frozen state $S$ and a `ProposedEvent` specifying target mode edits $\{m'_v : v \in V_{\mathrm{write}}\}$, target transport edits $\{U'_e : e \in E_{\mathrm{write}}\}$, optional anchor edits, and declared initiating region $(V_{\mathrm{init}}, E_{\mathrm{init}})$:
  1. **Affected relational constraint set ($E_{\mathrm{aff}}$):** All constraints $e \in E$ such that $e \in E_{\mathrm{write}}$ or $e$ is incident to at least one vertex in $V_{\mathrm{write}}$. Each constraint $e \in E_{\mathrm{aff}}$ is counted **exactly once** in $B, R, \Delta L$:
     $$\Delta \ell_e = \ell_e^{\mathrm{after}} - \ell_e^{\mathrm{before}}, \quad B = \sum_{e \in E_{\mathrm{aff}}} \max(0, -\Delta \ell_e), \quad R = \sum_{e \in E_{\mathrm{aff}}} \max(0, \Delta \ell_e), \quad \Delta L = R - B.$$
  2. **Complete affected neighborhood-score set ($V_{\mathrm{aff}}$):**
     $$V_{\mathrm{aff}} = V_{\mathrm{write}} \cup \bigcup_{e \in E_{\mathrm{aff}}} \operatorname{endpoints}(e).$$
     *(Why: modifying $m_v$ modifies $\ell_{\{v,u\}}$ for every $u \in N(v)$, which alters both $\bar{\ell}_u$ and $\operatorname{Disp}_u$ at every 1-hop neighbor $u \in N(v)$.)*
  3. **Minimal read set ($V_{\mathrm{read}}, E_{\mathrm{read}}$):**
     - To compute all $\Delta \ell_e$ ($e \in E_{\mathrm{aff}}$) alone: vertices incident to $E_{\mathrm{aff}}$ and constraints $E_{\mathrm{aff}}$.
     - To compute all affected vertex neighborhood scores $\{C_w : w \in V_{\mathrm{aff}}\}$ (including $\operatorname{Disp}_w$ at 1-hop neighbors): all constraints $E_{\mathrm{read}}$ incident to any $w \in V_{\mathrm{aff}}$, and all vertices $V_{\mathrm{read}}$ incident to $E_{\mathrm{read}}$ (up to 2 hops from $V_{\mathrm{write}}$!). Both read sets (`constraint_read_set` and `score_read_set`) are reported explicitly.
  4. **Separate shared-constraint accounting:** Alongside single-counted $\Delta L = \sum_{e \in E_{\mathrm{aff}}} \Delta \ell_e$, the evaluator reports `initiating_vertex_relational_sum_delta` ($\sum_{w \in V_{\mathrm{init}}} \Delta L_w$) and `affected_vertex_relational_sum_delta` ($\sum_{w \in V_{\mathrm{aff}}} \Delta L_w = 2 \Delta L$), proving and tracking the exact factor-of-2 double counting of shared edges across endpoint neighborhoods.

---

## 3. Analysis of Missing Definitions for Coherence-Dependent Relational Capacity (Section 13)

Upstream RCF (`rcd.md`) and RCMT (`adjacency_refinements.md`) do **not** currently supply an executable law connecting local mean mismatch $\bar{\ell}_v$ to maximum relationship capacity or dynamic edge recruitment. In compliance with Sections 13 and 19, **no autonomous edge recruitment or deletion is implemented in Phase 1**.

Our variable-degree and connected fixtures identify five distinct operational definitions that would have to be specified explicitly before dynamic relational recruitment could be modeled without smuggling global or geometric assumptions:

1. **Candidate Encounter / Adjacency Horizon Pool:** Without ambient spatial coordinates, which currently non-adjacent pairs $(u, v) \notin E$ are locally eligible to form a new constraint? (E.g., 2-hop open wedges $u \sim w \sim v$ via shared neighbor $w$, vs. an explicit latent/ghost relation pool per `relational-primacy.md` §Downstream Dependence.)
2. **Initial Transport Assignment on Recruited Constraints:** When a new relation $e = (u, v)$ is recruited, $m_u$ and $m_v$ live in independent local frames. How is $U_{vu}$ initialized without breaking local frame covariance? (In a 2-hop wedge $u \sim w \sim v$, composed path transport $U_{vw} U_{wu}$ is locally gauge-covariant; without a mediating path, $U_{vu}$ is gauge-undefined!)
3. **Local Capacity Gate vs. Cost of Creation:** Because adding any constraint with $\ell_e > 0$ strictly *increases* extensive total mismatch $L_{\mathrm{tot}}$ ($\Delta L = +\ell_e \ge 0$), pure extensive mismatch descent ($\Delta L < 0$) would **never** recruit a non-perfect relation and would trivially favor **deleting** every imperfect relation ($\Delta L = -\ell_e \le 0$)! Therefore, recruitment/deletion cannot be governed by raw $\Delta L < 0$ alone; it requires either a bounded capacity functional $K_{\mathrm{adm}}(\bar{\ell}_v, \operatorname{Disp}_v)$ or a distinct RCF eliminative retention threshold $\ell_e \le \tau_{\mathrm{adm}}$.
4. **Bilateral Admissibility Symmetry:** Since an undirected relation $e = \{u, v\}$ burdens *both* $u$ and $v$, recruitment must specify whether admissibility requires mutual capacity availability at both endpoints ($\min(\text{slack}_u, \text{slack}_v) > 0$) to preserve non-privileged symmetry (`S∞.RCF.Invariants.v1.1.md` §7).
5. **Non-Markovian Elimination Semantics (`rcd.md` §2, §5):** `rcd.md` §2 states *"Once eliminated, a relation does not reappear without explicit constraint relaxation."* Dynamic edge churn would violate RCD non-Markovian elimination unless recruitment draws strictly from an uneliminated latent pool or explicitly logs constraint-relaxation events.
