# Upstream RCF and RCMT Contract Inventory — LCO Implementation Research (Phase 1)

## 1. Repository Revisions and Audited Source Paths

No upstream files in `rcf/` or `rcmt/` were modified during this investigation. Both checkouts present in the research environment were inspected and verified:

| Checkout Role | Repository Path | Git `HEAD` Commit SHA | Working Tree Status |
| :--- | :--- | :--- | :--- |
| Authoritative post-cleanup checkout | `C:/Users/blaur/projects/theory/rcf` | `57af06b5ac7c73b66839f70ebba3293399a1c880` | Source files clean (only legacy `.pyc` timestamps) |
| Authoritative post-cleanup checkout | `C:/Users/blaur/projects/theory/rcmt` | `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225` | Clean (`git status --porcelain` empty) |
| Active workspace pre-cleanup copy | `C:/Users/blaur/OneDrive/Desktop/theory/rcf` | `c419353214ee83d83376747064912544aee257b9` | Clean (`git status --porcelain` empty) |
| Active workspace pre-cleanup copy | `C:/Users/blaur/OneDrive/Desktop/theory/rcmt` | `842669de01485ab018bbc910939cdb988ae3f6df` | Clean (`git status --porcelain` empty) |

*(Note: Commit `57af06b` in `rcf` and commits `7a17282`, `b7eecd0`, `666ed97` in `rcmt` represent the owner-approved D1–D11 cleanup pass, which added explicit `Document Contract` authority/anti-backflow headers and clarified that LCO is a candidate-relative evaluator without a universal neighborhood-descent guarantee.)*

### Inspected Authoritative Modules by Topic

1. **Relational Primacy:**
   - `rcf/core/S∞.RCF.Invariants.v1.1.md` (§1–§10, especially Invariant 3: *Relational Primacy*, Invariant 5: *Constraint Over Dynamics*, Invariant 6: *Minimal Free Parameters*, Invariant 7: *Non-Privileged Observers*, Invariant 9: *$\varepsilon$-Allowance*)
   - `rcf/core/relational-constraints/relational-primacy.md` (`RC-RP-01`)
   - `rcf/core/rcd/rcd.md` (`S∞.RCD.Formalism.v2.1`, §1–§3)
   - `rcmt/local/invariants.md` (§1 *Adjacency-First Invariant*, §15 *Structural Identity Constraint*)
2. **Relational Events and Atomicity:**
   - `rcf/core/calculus/event_axiom.md` (§1–§5: indivisible transition atoms at active resolution)
   - `rcf/core-adjacent/framework/event_filtration_D1.md` (§3–§7: D1 minimality, locality, invariant preservation, refinement compatibility)
   - `rcf/modules/time/time-core.md` (§1–§2, §6: emergent discrete ordering, no global clock)
   - `rcf/modules/time/event-index.md` ($n \in \mathbb{N}_{\ge 1}$ discrete successor ordering)
   - `rcf/src/python/rcf_core/calculus/events.py` (`AbstractRefinementEvent`)
3. **LCO Core, Mode Space, Mismatch, Dispersion, and Memory:**
   - `rcf/modules/lco/interface.md`
   - `rcf/modules/lco/README.md`
   - `rcf/modules/lco/lco-core.md`
   - `rcf/modules/lco/lco-invariants.md`
   - `rcf/modules/lco/lco-primitives.md`
   - `rcf/modules/lco/lco-mode-space.md`
   - `rcf/modules/lco/lco-mismatch.md`
   - `rcf/modules/lco/lco-dispersion.md`
   - `rcf/modules/lco/lco-memory.md`
   - `rcf/modules/lco/lco-operator.md`
   - `rcf/src/python/rcf_core/operators/lco.py` (`AbstractLocalCoherenceOperator`)
   - `rcmt/local/constraints/lco.md` (*RCMT LCO Consumption Contract*)
   - `rcmt/local/constraints/direction_semantics.md` and `rcmt/local/constraints/mode_space.md`
   - `rcmt/physics_interface/pipeline/coherence_contract.md` (`CC-1.0`) and `mismatch_taxonomy_contract.md` (`MTC-1.0`)
4. **Relational Memory, Inertia, Dominance, and History:**
   - `rcf/core/rcd/constraints/memory-and-history.md`
   - `rcf/core/relational-constraints/non-markovian-admissibility.md`
   - `rcf/core/relational-constraints/relational-inertia.md`
   - `rcf/core/relational-constraints/dominance-and-alignment.md`
   - `rcf/core/relational-constraints/constraint-accumulation.md` and `constraint-saturation.md`
5. **Gamma and Constraint Density:**
   - `rcf/modules/temporal-interface/interface.md`
   - `rcf/modules/temporal-interface/README.md`
   - `rcf/modules/temporal-interface/local-constraint-density.md`
   - `rcf/modules/temporal-interface/temporal-weights-adapter.md`
   - `rcf/modules/geometry/discrete/mismatch-function.md`, `density-regimes.md`, and `rcf/modules/geometry/adjacent/gamma-plateau-behavior.md` (owner-clarified historical exploratory evidence)
   - `rcf/src/python/rcf_core/operators/temporal.py`
6. **Local Admissibility, Update Policies, Resolution/Coarse-Graining, and GCO Boundaries:**
   - `rcf/modules/lco/lco-update-policy.md`
   - `rcf/core-adjacent/framework/lyapunov_descent_gate.md`
   - `rcf/src/python/rcf_core/constraints/admissibility.py`
   - `rcf/core/relational-constraints/scale-separation.md`
   - `rcf/modules/kinematics/refinement-compatibility.md`
   - `rcmt/physics_interface/local/invariants.md`, `adjacency_refinements.md`, `containment_refinements.md`
   - `rcf/modules/gco/interface.md`, `README.md`, `gco-core.md`

---

## 2. Six-Category Contract Classification

### Category 1 — Mandatory Architectural Invariants

1. **Relational Primacy & Relabeling Interchangeability (`S∞.RCF.Invariants.v1.1.md` §3, §7; `relational-primacy.md`):**
   - No element possesses intrinsic meaning, identity, or absolute coordinates outside its relations. Evaluators must be invariant under arbitrary non-interpretive vertex/edge relabeling and local representational frame choices.
2. **Eliminative Constraint Over Dynamics (`S∞.RCF.Invariants.v1.1.md` §1, §2, §5; `rcd.md` §0–§2):**
   - Upstream RCF defines admissibility and survivability under constraint, not physical equations of motion, forces, or physical energy.
3. **Minimal Free Parameters & Anti-Backflow (`S∞.RCF.Invariants.v1.1.md` §6, §10; `rcp-1.2.md`):**
   - Tunable constants must be minimized; downstream modules (`RCMT`, `SMG`, geometry projections) may consume upstream contracts read-only but may never modify, retune, or back-propagate physical interpretations into upstream RCF rules.
4. **Indivisible Resolution-Relative Events & Non-Temporal Event Index (`event_axiom.md` §1–§4; `event-index.md` §1–§5):**
   - An event is an indivisible admissible transition at the declared active resolution. The event index $n \in \mathbb{N}_{\ge 1}$ is a discrete, acyclic ordering label, not physical duration or a global clock.
5. **LCO Core Behavioral Invariants (`lco/interface.md`, `lco-invariants.md` §1–§8):**
   - **Unit-norm representational mode space:** $\|m\| = 1$, $\|r_i\| = 1$, $\|H\| = 1$; vector coordinates are purely representational devices for inner-product directional comparison (`lco-mode-space.md`).
   - **Strict locality:** Evaluation depends solely on the bounded local relational neighborhood, local memory anchor $H$, candidate mode $m$, and external $\gamma$. No global statistics, global normalization, or non-local state are permitted.
   - **Geometry-neutrality:** LCO is strictly blind to polytopes (600-cell, 120-cell, 24-cell), carriers ($X_{15}, X_{40}$), lattices, curvature loops, $\varphi$, and $\varepsilon$.
   - **Determinism, finite well-definedness, and zero state mutation during evaluation:** LCO scores supplied candidates deterministically without mutating neighborhood state (`lco/interface.md` §Outputs/Prohibitions).
   - **Candidate-relative evaluation & policy separation (`lco-invariants.md` §6, `lco-update-policy.md`):** LCO computes scores; it does not select updates, schedule proposals, or guarantee neighborhood mismatch descent, convergence, or basin stabilization.
   - **External $\gamma$ firewall (`lco-invariants.md` §8, `temporal-interface/README.md` §3):** Within the authoritative RCF module contract, LCO treats $\gamma \in [0, 1]$ as an externally supplied sealed parameter from the Temporal Interface and may not internally optimize, retune, or apply nonlinear functions to $\gamma$.
6. **GCO Read-Only Descriptive Boundary (`gco/interface.md`, `gco-core.md` §4):**
   - GCO is strictly a downstream, read-only multiscale summary of recursive LCO outcomes. GCO may never score local candidates, override LCO evaluations, select updates, retune $\gamma$/$\varepsilon$, or act as a global controller/scheduler.

---

### Category 2 — Established Mathematical Definitions

Within `rcf/modules/lco/` (`lco-core.md` §2–§3, `lco-mismatch.md` §2–§4, `lco-dispersion.md` §2, `lco-memory.md` §2), the following algebraic primitives are explicitly defined for a single candidate mode $m$ ($\|m\|=1$) given local unit relation vectors $\{r_i\}_{i=1}^N$ ($\|r_i\|=1$), unit memory anchor $H$ ($\|H\|=1$), and external $\gamma \in [0, 1]$:

1. **Individual relation mismatch:**
   $$\ell_i = 1 - r_i \cdot m \in [0, 2].$$
2. **Explicit memory mismatch:**
   $$\ell_{\mathrm{mem}} = \gamma(1 - H \cdot m) \in [0, 2\gamma].$$
3. **Combined mismatch multiset (upstream $(N+1)$-term convention):**
   $$\mathcal{M}_{\mathrm{comb}} = \{\ell_1, \dots, \ell_N, \ell_{\mathrm{mem}}\}.$$
4. **Aggregate mismatch (arithmetic mean over $\mathcal{M}_{\mathrm{comb}}$):**
   $$\bar{\ell}_{\mathrm{comb}} = \frac{1}{N + 1}\left(\sum_{i=1}^N \ell_i + \ell_{\mathrm{mem}}\right).$$
5. **Mismatch dispersion (uniform population variance over $\mathcal{M}_{\mathrm{comb}}$):**
   $$\operatorname{Disp}_{\mathrm{comb}} = \frac{1}{N + 1}\sum_{k \in \{1,\dots,N,\mathrm{mem}\}} (\ell_k - \bar{\ell}_{\mathrm{comb}})^2.$$
6. **Refinement commutation criterion (`kinematics/refinement-compatibility.md` §3):**
   - A descriptor $K$ is refinement-compatible across scales iff $K(\operatorname{Refine}(R)) \sim \operatorname{Refine}(K(R))$ up to representational equivalence, without changing admissibility.

---

### Category 3 — Illustrative or Optional Realizations

1. **Additive scalar score `C = \bar{\ell} + \operatorname{Disp}` (`lco-core.md` §4, `lco-operator.md` §4):**
   - Explicitly marked as *"A simple example consistent with this structure... This is not required, but illustrates the canonical structure."* Any local, deterministic, relation-uniform algebraic function $f(\{\ell_i\}, \ell_{\mathrm{mem}}, \bar{\ell}, \operatorname{Disp})$ is admissible.
2. **Example update policies (`lco-update-policy.md` §6):**
   - Candidate-relative minimum, thresholded non-increase ($C_j \le C_{\mathrm{current}}$), strict-descent inequality, and finite-set Boltzmann sampling $\propto \exp(-\beta C_j)$ are listed as optional policy patterns.
3. **Optional filtration and monotonicity gates (`event_filtration_D1.md`, `lyapunov_descent_gate.md`):**
   - Tier-4 optional core-adjacent profiles providing D1 transition granularity checks and non-increase/strict-descent scalar filtering ($L(X') \le L(X)$ or $L(X') < L(X)$).
4. **Optional forward-difference and linear-unitary time representations (`time-core.md` §3–§5):**
   - Tier-8 optional profiles not implied by the Event Axiom or Time Core.
5. **Historical discrete-geometry $\gamma$-sweep tables (`mismatch-function.md`, `density-regimes.md`, `gamma-plateau-behavior.md`):**
   - Explicitly annotated in the 2026-10-24 owner clarification as historical exploratory records ($\gamma \in [0, 5]$) distinct from local constraint density $\kappa$ and bounded LCO memory weight $\gamma \in [0, 1]$, imposing no binding numerical formula on LCO.
6. **Provisional relational-constraint interpretations (`relational-inertia.md`, `dominance-and-alignment.md`, `constraint-accumulation.md`, `constraint-saturation.md`, `scale-separation.md`):**
   - Explicitly typed as `Interpretation` (`status: provisional`), describing qualitative expectations (resistance scaling with accumulated constraint, alignment toward higher-inertia structures, local saturation cascades) without specifying executable mathematical formulas.

---

### Category 4 — Experimental Choices Made by Previous OPS Implementations (Especially Phase B1)

1. **4D directional mode carrier & binary central-sign transport (`phase_b1_engine.py`):**
   - Chose $m_v, H_v \in S^3 \subset \mathbb{R}^4$ and restricted edge transport to reciprocal central signs $U_{vu} = (-1)^{a_e} I_4$ ($a_e \in \{0, 1\}$), defining $r_{v \leftarrow u} = (-1)^{a_e} m_u$.
2. **Adoption of `C_v = \bar{\ell}_{\mathrm{comb}} + \operatorname{Disp}_{\mathrm{comb}}` on a fixed 12-regular graph ($K_{600}$):**
   - Evaluated every vertex over $12 + 1 = 13$ terms with fixed $\gamma = 0.25$.
3. **Initiating-only evaluation scope for `MODE_VERTEX` vs. two-endpoint sum for edge events:**
   - `MODE_VERTEX` evaluated **only** the initiating vertex score $C_v$, ignoring $\Delta C_u$ at all $12$ neighbors $u \in N(v)$ even though changing $m_v$ modifies $\ell_{uv}$, $\bar{\ell}_u$, and $\operatorname{Disp}_u$ at every $u \in N(v)$.
   - `TRANSPORT_EDGE` evaluated $C_u + C_v$ (which equals the complete affected vertex-score region when only $a_{uv}$ flips).
   - `JOINT_EDGE` evaluated $C_u + C_v$ while modifying $(a_{uv}, m_u, m_v)$, thereby omitting $\Delta C_w$ on up to $22$ external 1-hop neighbors $w \in (N(u) \cup N(v)) \setminus \{u, v\}$ and requiring strict improvement over mode-only keep on $(u, v)$.
4. **Resultant-interpolation candidate generator & ad-hoc anchor rules:**
   - Generated mode candidates along $w_v = \sum_{u \sim v} (-1)^{a_{vu}} m_u + \gamma H_v$ at fixed step fractions $\alpha \in \{0.5, 1.0\}$ with strict descent threshold $\epsilon = 10^{-9}$, comparing static anchors (`fixed`, $\eta = 0$) against exponential moving-average anchor drift (`adaptive`, $\eta = 0.25$) on accepted mode edits, with zero transport memory.

---

### Category 5 — Unresolved Operational Definitions in Authoritative Contracts

1. **Shared-constraint vs. multi-neighborhood accounting:**
   - Upstream `lco-core.md` evaluates one vertex $v$ against static vectors $\{r_i\}$. When $\{r_i\}$ arise from reciprocal edges $e = \{u, v\}$ with $\ell_{vu} = \ell_{uv} = 1 - \langle m_v, U_{vu} m_u\rangle$, upstream contracts do not specify whether acceptance should evaluate the initiating vertex $C_v$, the complete affected vertex-score set $\sum_{w \in V_{\mathrm{aff}}} C_w$ (which counts shared edges in *both* endpoint neighborhoods), or single-counted resolved edge mismatch $\sum_{e \in E_{\mathrm{aff}}} \ell_e$.
2. **Transport and multi-site update evaluation:**
   - Upstream LCO defines candidate evaluation only for a single mode $m$; it gives no canonical rule for scoring transport updates $U_{vu} \mapsto U'_{vu}$, coordinated multi-vertex updates, or joint mode-and-transport updates.
3. **Constraint-count normalization vs. extensive burden:**
   - Defining $\bar{\ell}$ and $\operatorname{Disp}$ via arithmetic `mean` normalizes scores to $O(1)$ independent of degree $k$, leaving unspecified how constraint count $k$ enters reconfiguration resistance. Moreover, appending $\ell_{\mathrm{mem}}$ as a single $(k+1)$-th slot in `lco-core.md` introduces an unexamined $k/(k+1)$ dilution factor even at $\gamma = 0$ (producing nonzero artificial dispersion $\frac{k}{(k+1)^2}\ell^2$ on a perfectly aligned neighborhood when $\gamma = 0$!).
4. **Memory anchor provenance, initialization, and evolution:**
   - `lco-memory.md` treats unit-norm $H$ as a given input ("directional summary of prior local coherence") without defining how $H$ is initialized, updated across events, transformed under coarse-graining, or handled when historical/omitted directions sum to zero ($r = 0 \implies H$ undefined on the unit sphere).
5. **Constraint density $\kappa_n$ formula and $\Gamma[\kappa_n]$ map:**
   - `local-constraint-density.md` defines $\kappa_n \in [0, \kappa_{\max}]$ conceptually as a monotone function of admissible next-state set narrowing $|\mathcal{A}_n|$, without an executable mathematical formula for continuous $S^{d-1}$ mode spaces or a concrete map $\Gamma[\kappa_n]$.
6. **Coherence-dependent relational capacity & recruitment (Section 13):**
   - Neither RCF nor RCMT supplies an executable rule relating local mean mismatch $\bar{\ell}$ to maximum admissible degree/capacity $K_{\max}$ or governing dynamic creation/deletion of edges.
7. **Zero-degree ($k = 0$) neighborhood behavior:**
   - Behavior of pure relational mean/dispersion when a node has $k = 0$ incident relations (and/or no memory anchor) is unstated in `lco-core.md`.

---

### Category 6 — Explicit Tensions Between Upstream Documentation and Phase 1 Conceptual Hypotheses

Per Section 3, existing upstream contracts are **not** silently reinterpreted. We record five explicit tensions between authoritative contracts and Section 2's working hypotheses, preserving both cleanly in our experimental architecture:

| Tension ID | Authoritative Upstream Contract Statement | Phase 1 Conceptual Direction / Working Hypothesis | How Distinction Is Preserved in Phase 1 Implementation |
| :--- | :--- | :--- | :--- |
| **T1: Mandatory $(H, \gamma)$ Inputs vs. Anchor-Free Finest Grain** | `lco-core.md` §2 & `lco-invariants.md` §8 require unit anchor $H$ and external $\gamma \in [0,1]$ as standard LCO inputs. | At the finest resolved grain, individual relational constraints may express resistance without any explicit anchor $H$ or $\gamma$ term. | Both modes are implemented explicitly and separately: `upstream_lco` (preserving $(H, \gamma)$ and $(k+1)$-term aggregation) vs. `pure_relational` (`include_memory=False`, $k$-term pure relational statistics). Notice that `include_memory=False` is **not** algebraically identical to `upstream_lco` at $\gamma=0$ because `upstream_lco` retains $\ell_{\mathrm{mem}}=0$ in its $(k+1)$ denominator. |
| **T2: Temporal Interface Sealed-$\gamma$ Firewall vs. Coarse-Grained $\gamma_{\mathrm{eff}}$ Derivation** | `temporal-interface/README.md` §3 & `temporal-weights-adapter.md` forbid deriving or computing $\gamma$ from mismatch, constraint density, or operator behavior ($\gamma$ is sealed and only range-bounded by $\kappa_n$). | $\gamma$-drag may be an effective coarse-grained representation of resistance arising from omitted/unresolved relational constraints. | Coarse-grained $\gamma_{\mathrm{eff}}$ calibration is implemented strictly in an **external coarse-graining analysis layer** (Fixture F), never inside LCO's evaluator, which continues to treat any supplied $\gamma$ as an external parameter. Any future architectural adoption would require an explicit resolution-bridge contract. |
| **T3: Intensive Mean Scoring vs. Extensive Constraint-Count Inertia** | `lco-core.md` §3 & `lco-dispersion.md` §2 normalize mismatch and dispersion by `mean(...)`, removing extensive scaling with $k$. | `relational-inertia.md`, `dominance-and-alignment.md`, and Section 2 hypothesize that resistance increases with the number of established constraints $k$. | `NeighborhoodEvaluator` and `ProposedEventEvaluator` return **non-collapsed** extensive totals ($L_v, B, R, \Delta L$, count $k$) alongside intensive means ($\bar{\ell}, \operatorname{Disp}, C_v$) so policy experiments test their exact operational divergence rather than assuming either is canonical. |
| **T4: Bounded $\gamma \in [0,1]$ vs. Extensive Omitted Drag $\|r_{\mathrm{omit}}\|$** | `lco-core.md` §2 & `lco-memory.md` §2 restrict $\gamma \in [0, 1]$ as a single memory relation weight. | Reproducing the total resistance of $k_{\mathrm{omit}}$ omitted coherent relations via $\gamma_{\mathrm{eff}}(1 - \langle H, m\rangle)$ requires $\gamma_{\mathrm{eff}}^{\mathrm{tot}} = \|r_{\mathrm{omit}}\|$, which exceeds $1$ whenever $\|r_{\mathrm{omit}}\| > 1$. | We strictly distinguish **average drag per omitted constraint** $\bar{\gamma}_{\mathrm{eff}} = \|r_{\mathrm{omit}}\| / k_{\mathrm{omit}} \in [0, 1]$ (compatible with `[0,1]` when paired with omitted multiplicity $k_{\mathrm{omit}}$) from **total extensive drag** $\gamma_{\mathrm{eff}}^{\mathrm{tot}} = \|r_{\mathrm{omit}}\| \in [0, k_{\mathrm{omit}}]$, validating upstream $\gamma \in [0,1]$ on the upstream path while allowing unrestricted $\gamma_{\mathrm{eff}} \ge 0$ in explicit coarse-graining surrogates. |
| **T5: Eliminative Non-Markovian RCD vs. Markovian Structural Memory & Capacity Recruitment** | `rcd.md` §2, §5 & `non-markovian-admissibility.md` define history as irreversible elimination ("admissibility cannot be evaluated from instantaneous state alone"). | Section 2/10 D1 asks how much apparent memory arises purely from current resolved constraints (Markovian state), and Section 2/13 hypothesizes lower mismatch permitting higher relational density (recruitment). | Fixture D cleanly separates Markovian structural resistance (D1), explicit retained historical anchors (D2), and hidden unresolved constraints (D3). Per Section 13 & 19, no autonomous edge recruitment/deletion is implemented; missing recruitment definitions are documented analytically. |
