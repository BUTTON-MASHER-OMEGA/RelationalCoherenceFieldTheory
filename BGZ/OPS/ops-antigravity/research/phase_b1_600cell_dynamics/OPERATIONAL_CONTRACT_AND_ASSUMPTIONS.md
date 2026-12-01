# Phase B1 — Operational Contract and Experimental-Assumption Record

## Document Purpose & Pre-Registration Status

This record locks in all imported upstream RCF/RCMT contracts, repository revisions, missing-specification identifications, and minimal experimental realizations **prior to executing Stage B1.1 matched dynamics**. Per Section 3 and Section 14 of the Phase B1 assignment, no operational rule, score term, proposal grammar, memory parameter, seed, or run budget is tuned after observing experimental outcomes.

---

## 1. Upstream Repository Revisions and Inspected Contract Sources

### 1.1 Repository Revisions (Read-Only)
- **Active Workspace (`C:\Users\blaur\OneDrive\Desktop\theory`):**
  - `rcf` HEAD: `c419353214ee83d83376747064912544aee257b9`
  - `rcmt` HEAD: `842669de01485ab018bbc910939cdb988ae3f6df`
- **Sibling Audit Checkout (`C:\Users\blaur\projects\theory`):**
  - `rcf` HEAD: `57af06b5ac7c73b66839f70ebba3293399a1c880`
  - `rcmt` HEAD: `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225`
- **Verified Static Geometry Inputs (identical SHA-256 across both checkouts):**
  - `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py`: `d343456dfd4c542d6b6a2a0693a77ee5af896caca3a4ebe3d13d23fa9f3e0780`
  - `rcf/src/existing_python/600cell_adjacency.txt`: `da389364a7bf1c087e58d0cef9b45bc2180eb53ae80101434de3cde2094af1ac`
  - `rcf/src/existing_python/120cell_adjacency.txt`: `699318ee54bfb8ebecce242fab927ff5c196a0ef0de950e3d73cf745d3f42293`
  - Phase A verified artifacts: `phase_a_600cell_ensemble/data/*.npz` and `phase-a-audit-2026-11-28/matrices.npz`.

### 1.2 Upstream Contracts Inspected
1. **LCO:** `rcf/modules/lco/lco-core.md`, `lco-primitives.md`, `lco-mode-space.md`, `lco-mismatch.md`, `lco-memory.md`, `lco-dispersion.md`, `lco-operator.md`, `lco-update-policy.md`, `rcf/src/python/rcf_core/operators/lco.py`, `rcmt/local/constraints/lco.md`.
2. **Relational Events & Atomic Updates:** `rcf/core/calculus/event_axiom.md`, `rcf/modules/time/event-index.md`, `rcf/modules/geometry/discrete/update-algebra.md`, `rcf/src/python/rcf_core/calculus/events.py`.
3. **Local Admissibility & Descent:** `rcf/core/rcd/constraints/non-markovian-admissibility.md`, `rcf/core-adjacent/framework/lyapunov_descent_gate.md`, `rcf/src/python/rcf_core/constraints/admissibility.py`, `rcf/src/python/rcf_core/constraints/lyapunov.py`.
4. **Relational Memory:** `rcf/core/rcd/constraints/memory-and-history.md`, `rcf/modules/lco/lco-memory.md`, `rcf/modules/temporal-interface/temporal-weights-adapter.md`.
5. **GCO:** `rcf/modules/gco/gco-core.md` (explicitly descriptive aggregation layer; Section 4: *"GCO does not introduce a new coherence law, override LCO decisions, define new admissibility rules, or act as a scheduler or controller"*), `rcf/src/python/rcf_core/operators/gco.py`.
6. **Transport & Directional Modes:** `rcf/modules/geometry/discrete/mismatch-function.md`, `rcmt/local/constraints/direction_semantics.md`, `rcmt/local/constraints/mode_space.md`, `rcmt/local/invariants.md`, `rcmt/global/constraints.md`.

---

## 2. Boundary Between Upstream Requirements and Experimental Realizations

### 2.1 Established Upstream Requirements
- **Unit-norm mode space (`lco-mode-space.md`):** Directional modes $m_v$, local relation vectors $r_i$, and memory anchors $H_v$ satisfy $\|v\|_2 = 1$, compared exclusively via inner products $r \cdot m$.
- **Mismatch & dispersion primitives (`lco-mismatch.md`, `lco-dispersion.md`, `lco-memory.md`):**
  $$\ell_i = 1 - r_i \cdot m, \qquad \ell_{\text{mem}} = \gamma (1 - H \cdot m), \qquad \gamma \in [0, 1]$$
  $$\bar{\ell} = \text{mean}\!\big(\{\ell_i\}_{i=1}^N \cup \{\ell_{\text{mem}}\}\big), \qquad \text{Disp} = \text{mean}\!\big((\ell_k - \bar{\ell})^2\big).$$
- **Strict locality & policy separation (`lco-core.md`, `lco-update-policy.md`):** LCO evaluates a local neighborhood without global statistics, geometry coordinates, curvature penalties, or global event selection; GCO never overrides local event acceptance (`gco-core.md` §4).
- **Event minimality (`event_axiom.md`):** Events are indivisible transition records at the declared resolution and are indexed sequentially by accepted event index $n \in \mathbb{N}_{\ge 1}$ (`event-index.md`), which is an ordering relation rather than physical time.
- **Note on `rcmt/global/constraints.md`:** While `rcmt/global/constraints.md` §4 states that *RCMT global invariant implementations* are admissible only if resistant to purely local cleanup, Phase B1 explicitly tests **whether** the upstream local coherence machinery preserves or alters an organized binary transport configuration **without** imposing triangle flatness, curvature preservation, belt preservation, or topological protection. Accordingly, no global-invariant protection rule is backflowed into the Phase B1 local operators.

### 2.2 Missing Upstream Operational Definitions & Minimal Experimental Realizations
Upstream RCF/RCMT contracts intentionally leave concrete candidate generation, multi-variable scoring, memory anchor evolution, and site scheduling open to the adopting execution profile:
1. **Mode vector dimension:** Upstream `lco-mode-space.md` is dimension-agnostic; consistent with `update-algebra.md` ($SO(4)$ / $Spin(4)$ representation context), we realize unit directional modes in $\mathbb{R}^4$ ($m_v, H_v \in S^3$).
2. **Concrete LCO scoring function $f$:** `lco-operator.md` §4 provides $C_v = \bar{\ell}_v + \text{Disp}_v$ as an admissible canonical example rather than a unique formula. We adopt $C_v = \bar{\ell}_v + \text{Disp}_v$ uniformly at every vertex ($N = 12$ neighbors + $1$ memory term $= 13$ terms).
3. **Transport-integrated relation vector:** Upstream `lco-primitives.md` takes $\{r_i\}$ as given unit vectors. In Phase B1's restricted central-sign sector $U_e = (-1)^{a_e} I_4$ ($a_e \in \{0, 1\}$), we realize the relation vector presented to vertex $v$ across primal edge $e = \{u, v\}$ as $r_{v \leftarrow u} = (-1)^{a_e} m_u \in S^3$.
4. **Local candidate proposal grammar & edge scoring:** Upstream `lco-update-policy.md` assumes a candidate set $\{m_j\}$ is supplied and does not define transport proposals. Because Phase B1 imposes no triangle-flatness gate, the minimal elementary transport atom on $K_{600}$ is a **single primal edge** $e = (u, v) \in E(K_{600})$. Since $a_e$ enters exclusively the two endpoint LCO scores $C_u$ and $C_v$, single-edge transport and joint edge-plus-endpoint proposals are evaluated strictly by the two-endpoint local sum $C_{uv} = C_u + C_v$.
5. **Initial directional modes:** Neither upstream RCF nor Phase A fixes initial vertex modes. To avoid pre-aligning modes with the trivial transport $a_e = 0$ (or degenerately trapping modes on a 1D line), initial modes $m_v(0) \in S^3$ are drawn i.i.d. uniformly on $S^3$ from a fixed seed (`seed_modes = 2026112901`) identically for `B1-C` and `B1-W`. This distribution is strictly invariant under all $2^{120}$ local vertex frame-sign gauge transformations and all $O(4)$ rotations.
6. **Memory anchor update rule:** Upstream `lco-memory.md` treats $H_v$ as an input and $\gamma \in [0, 1]$ as an external parameter without specifying whether $H_v$ is static or sliding. Per Section 7, we run separate matched pairs under **Fixed-Reference Memory** ($H_v(t) = m_v(0)$ constant, $\gamma = 0.25$) and **Adaptive Relational Memory** ($H_v \leftarrow \text{normalize}((1-\eta)H_v + \eta m'_v)$ with $\eta = 0.25, \gamma = 0.25$ atomically upon accepted changes to $m_v$). Transport bits $a_e$ carry no memory or inertia in either policy.
7. **Exogenous scheduler:** Upstream RCF specifies no global site scheduler. Each scheduler sweep visits all $1{,}560$ elementary site-and-type opportunities ($120$ `MODE_VERTEX` + $720$ `TRANSPORT_EDGE` + $720$ `JOINT_EDGE`) in a reproducible exogenous pseudo-random permutation (`seed_schedule = 2026112902`) identical between `B1-C` and `B1-W`, for a pre-registered budget of `12` sweeps ($18{,}720$ proposals per run).

---

## 3. Complete Specification of Executable Local Event Types

### Event Type 1 — `MODE_VERTEX` (Directional-Mode Refinement)
1. **Initiating relational neighborhood:** Single primal vertex $v \in \{0, \dots, 119\}$ and its 1-hop open star $\{(v, u) : u \in N(v)\}$.
2. **Readable state:** $m_v$, $H_v$, $\{m_u : u \in N(v)\}$, $\{a_{\{v,u\}} : u \in N(v)\}$, and external $\gamma = 0.25$.
3. **Candidate changes proposed:** Compute resultant $w_v = \sum_{u \in N(v)} (-1)^{a_{\{v,u\}}} m_u + \gamma H_v$. When $\|w_v\|_2 > 10^{-12}$, let $\hat{w}_v = w_v / \|w_v\|_2$ and evaluate deterministic step candidates $m_v^{(\alpha)} = \text{normalize}((1-\alpha)m_v + \alpha \hat{w}_v)$ for $\alpha \in \{0.5, 1.0\}$, selecting the admissible candidate with lower $C_v$ (tie-breaking to $\alpha = 1.0$).
4. **Writable state:** $m_v$ (and $H_v$ when `memory_policy == "adaptive"`).
5. **Atomic commit boundary:** Vertex $v$ state $(m_v, H_v)$.
6. **Admissibility conditions:** $\|w_v\|_2 > 10^{-12}$ and $\|(1-\alpha)m_v + \alpha \hat{w}_v\|_2 > 10^{-12}$, yielding $\|m_v^{\text{cand}}\|_2 = 1$.
7. **Local scoring function:** $C_v(m) = \bar{\ell}_v(m) + \text{Disp}_v(m)$ over the $13$ local mismatch terms.
8. **Acceptance rule:** Accept iff admissible and $C_v(m_v^{\text{cand}}) < C_v(m_v) - 10^{-9}$; else reject (`zero_resultant` or `insufficient_local_descent`).
9. **Memory update rule:** On accept: unchanged for `fixed`; $H_v \leftarrow \text{normalize}(0.75 H_v + 0.25 m_v^{\text{cand}})$ atomically for `adaptive`. On reject: zero state change.

### Event Type 2 — `TRANSPORT_EDGE` (Transport-Only Single-Edge Refinement)
1. **Initiating relational neighborhood:** Single primal edge $e = (u, v) \in E(K_{600})$ ($u < v$) and the 1-hop open stars of $u$ and $v$.
2. **Readable state:** $a_e$, $m_u, m_v, H_u, H_v$, $\{m_x, a_{\{u,x\}} : x \in N(u)\}$, $\{m_y, a_{\{v,y\}} : y \in N(v)\}$, and $\gamma = 0.25$.
3. **Candidate changes proposed:** Flip $a_e^{\text{cand}} = 1 - a_e \in \{0, 1\}$ with all directional modes and memory anchors held fixed.
4. **Writable state:** $a_e$ only.
5. **Atomic commit boundary:** Single edge $(a_e)$.
6. **Admissibility conditions:** $a_e^{\text{cand}} \in \{0, 1\}$.
7. **Local scoring function:** Two-endpoint LCO sum $C_{uv}(a'_e) = C_u(a'_e) + C_v(a'_e)$.
8. **Acceptance rule:** Accept iff $C_{uv}(a_e^{\text{cand}}) < C_{uv}(a_e) - 10^{-9}$; else reject (`insufficient_local_descent`).
9. **Memory update rule:** Unchanged under both `fixed` and `adaptive` policies (since neither $m_u$ nor $m_v$ changes).

### Event Type 3 — `JOINT_EDGE` (Joint Directional-Mode and Single-Edge Transport Refinement)
1. **Initiating relational neighborhood:** Single primal edge $e = (u, v) \in E(K_{600})$ ($u < v$) and the 1-hop open stars of $u$ and $v$.
2. **Readable state:** Identical to `TRANSPORT_EDGE`.
3. **Candidate changes proposed:** Propose $a_e^{\text{cand}} = 1 - a_e$ simultaneously with resultant endpoint modes $(m_u^{\text{flip}}(\alpha), m_v^{\text{flip}}(\alpha))$ ($\alpha \in \{0.5, 1.0\}$) computed from $a_e^{\text{cand}}$ and pre-proposal neighbor modes, choosing the $\alpha \in \{0.5, 1.0\}$ with lower $C_{uv}(a_e^{\text{cand}}, m'_u, m'_v)$. Also evaluate the matched transport-preserving endpoint mode candidates $(a_e, m_u^{\text{keep}}(\alpha), m_v^{\text{keep}}(\alpha))$ ($\alpha \in \{0.5, 1.0\}$) on the same local inputs.
4. **Writable state:** $a_e, m_u, m_v$ (and $H_u, H_v$ when `memory_policy == "adaptive"`).
5. **Atomic commit boundary:** $(a_e, m_u, m_v, H_u, H_v)$.
6. **Admissibility conditions:** Non-degenerate resultant norms ($> 10^{-12}$) for both endpoints, unit-norm candidate modes, $a_e^{\text{cand}} \in \{0, 1\}$.
7. **Local scoring function:** $C_{uv}(a', m'_u, m'_v) = C_u(a', m'_u, m'_v) + C_v(a', m'_u, m'_v)$.
8. **Acceptance rule:** Accept iff admissible **and** $C_{uv}^{\text{flip}} < C_{uv}^{\text{current}} - 10^{-9}$ **and** $C_{uv}^{\text{flip}} < C_{uv}^{\text{best\_keep}} - 10^{-9}$; else reject (`zero_resultant`, `joint_worse_than_current`, or `dominated_by_mode_only_keep`).
9. **Memory update rule:** On accept: unchanged for `fixed`; $H_u \leftarrow \text{normalize}(0.75 H_u + 0.25 m'_u)$ and $H_v \leftarrow \text{normalize}(0.75 H_v + 0.25 m'_v)$ atomically for `adaptive`. On reject: zero state change.

---

## 4. Isolation and Covariance Guarantees

- **Strict Diagnostic Blindness:** Proposal generation, admissibility, and acceptance read only the declared local fields of `ParentState` (`modes`, `anchors`, `transports`, `gamma`). They have zero access to `D1`, `D2`, `L_belt`, `X40` carriers, dual pentagons, fivefold bases, stabilizer groups, or the `B1-C` / `B1-W` label.
- **Exact Discrete Frame-Sign Covariance:** Under any local vertex sign gauge transformation $s \in \{0, 1\}^{120}$ acting simultaneously on $(m_v, H_v, a_e) \mapsto ((-1)^{s_v} m_v, (-1)^{s_v} H_v, a_e \oplus s_u \oplus s_v)$, the exogenous scheduler, all candidate vectors (covariant), and all evaluated local scores $C_v$ and $C_{uv}$ (invariant) commute identically with $s$ at every proposal step.
