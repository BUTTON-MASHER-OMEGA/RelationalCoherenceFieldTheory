# Upstream Contract Inventory & Provenance — LCO Phase 3

## 1. Inspected Repository Revisions

All authoritative upstream repositories and preceding research/audit packages were discovered dynamically and inspected read-only without modification:

| Repository / Package | Discovered Path | Git HEAD SHA / Verification |
| :--- | :--- | :--- |
| RCF (projects checkout) | `C:\Users\blaur\projects\theory\rcf` | `57af06b5ac7c73b66839f70ebba3293399a1c880` |
| RCMT (projects checkout) | `C:\Users\blaur\projects\theory\rcmt` | `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225` |
| RCF (workspace checkout) | `C:\Users\blaur\OneDrive\Desktop\theory\rcf` | `c419353214ee83d83376747064912544aee257b9` |
| RCMT (workspace checkout) | `C:\Users\blaur\OneDrive\Desktop\theory\rcmt` | `842669de01485ab018bbc910939cdb988ae3f6df` |
| OPS Antigravity | `C:\Users\blaur\projects\theory\projects\ops-antigravity` | `b4330aee70edbe4af8e9be5c0a9ba255bfe0fe34` |
| OPS Codex | `C:\Users\blaur\projects\theory\projects\ops-codex` | `cf98d342f54f765a027d4d7cf617be669ceeaaeb` |
| Phase 1 Foundations | `ops-antigravity/research/lco_phase1_foundations` | Preserved untouched |
| Phase 1 Codex Audit | `ops-codex/research/lco-phase1-independent-audit` | Preserved untouched |
| Carbon Phase 2 | `ops-antigravity/research/lco_phase2_causal_propagation` | Preserved untouched |
| Phase 2 Codex Audit | `ops-codex/research/lco-phase2-independent-audit` | Authoritative baseline for corrected Phase 2 results |

*(Note: Phase 2's inventory previously referenced non-existent `rcf/docs/...` and `rcmt/docs/...` paths and had a truncated RCMT string; every contract path cited below was directly read and verified in the live `rcf` and `rcmt` checkouts.)*

---

## 2. Verified Authoritative Upstream Contracts

| Actual File Path | Authority & Binding Scope | What It Resolves vs. Leaves Open for Phase 3 |
| :--- | :--- | :--- |
| `rcf/core/S∞.RCF.Invariants.v1.1.md` | Tier-1 invariant authority | Mandates relational primacy, non-ontological bookkeeping, and anti-backflow. |
| `rcf/core/rcd/rcd.md` | Formal eliminative constraints | Distinguishes full retained elimination history from directional LCO summary anchors. |
| `rcf/core/calculus/event_axiom.md` (`L26–50`) | Tier-3 calculus convention | Defines an event as an indivisible admissible transition at declared active resolution (*"If a transition can be decomposed into admissible sub-transitions, it is not an event"*). Does **not** specify which endpoint vertex scores bind acceptance. |
| `rcf/core-adjacent/framework/event_filtration_D1.md` (`L39–92`) | Tier-4 optional D1 filtration | Requires (1) Minimality relative to the declared decomposition grammar, (2) Bounded neighborhood locality, (3) Invariant preservation, and (4) Refinement compatibility before downstream stability gates. Does **not** mandate unanimous all-affected vertex descent. |
| `rcf/modules/lco/interface.md` (`L14–24`) | Tier-5 local execution boundary | Consumes local state, candidate update, bounded neighborhood, and sealed temporal-interface parameters; prohibits global selection, modifying $\gamma/\epsilon$, scheduling, or undeclared state retention. |
| `rcf/modules/lco/lco-core.md`, `lco-operator.md` (`L109–138`), `lco-invariants.md` (`L42–55, 94–98`) | Tier-5 LCO scoring contracts | Defines $\ell_i = 1 - m^\mathsf{T} r_i$, uniform relational treatment, locality, and frame covariance. Mean-plus-variance (`B1`) is an **illustrative example** scorer, not the sole mandated functional. |
| `rcf/modules/lco/lco-memory.md` (`L40–105`) | Tier-5 memory term contract | Defines $\ell_{\mathrm{mem}} = \gamma(1 - H \cdot m)$ with externally supplied $\gamma \in [0, 1]$ included alongside $\{\ell_i\}_{i=1}^N$; forbids nonlinear $\gamma$ transformations or operator-driven $\gamma$ retuning. |
| `rcf/modules/lco/lco-update-policy.md` (`L18–112`) | Tier-5 update policy contract | Separates LCO score computation from update acceptance/selection; permits strict descent, thresholded acceptance, stochastic descent, or local admissibility filtering; forbids global normalization or direct $\gamma$-dependent branching outside LCO scores. |
| `rcf/modules/temporal-interface/interface.md`, `local-constraint-density.md` | Sealed parameter interface | Defines admissible-set constraint density separately from graph degree and relational mismatch. |
| `rcf/modules/time/event-index.md` | Event ordering convention | Ordering indices are non-metric bookkeeping, not physical time duration. |
| `rcmt/local/constraints/lco.md` (`L29–96, 152–175`) | Downstream RCMT consumption | Consumes upstream LCO outputs as strictly local, adjacency-compatible admissibility evaluations under boundary constraints without introducing global evolution laws. |
| `rcmt/physics_interface/local/constraints/adjacency_refinements.md` | Adjacency boundary (out of scope) | Governs bounded adjacency changes; **not** activated in Phase 3 (fixed finite graphs only). |

---

## 3. Summary of Resolved vs. Open Contract Authority

- **Resolved by Existing Contracts:** Strict bounded locality, separation of LCO evaluation from update policy/scheduling/mutation, absence of a global chooser or universal global mismatch descent requirement, $O(d)$ frame covariance, reciprocal transport consistency, external bounded $\gamma \in [0, 1]$ entering linearly via $\ell_{\mathrm{mem}}$, and resolution-relative indivisibility (`event_axiom.md`).
- **Left Open (Investigated Experimentally in Phase 3):**
  1. For multi-endpoint or neighborhood-affecting writes, **which local evaluators hold binding acceptance authority** (`natural_participants` vs. `declared_participants` vs. `complete_affected`), and
  2. **How multiple participating local scores combine** (aggregate sum vs. Pareto non-worsening veto vs. strict unanimity), together with the **active proposal/decomposition grammar** relative to which minimality holds.
