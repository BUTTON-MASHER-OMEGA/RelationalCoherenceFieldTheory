# LCO Phase 3 — Final Research Report
## Event Participation, Dynamic Accommodation, and Structural Persistence Foundations

---

## 1. Executive Summary

Building on the independently audited Phase 2 baseline (`ops-codex/research/lco-phase2-independent-audit`) and repairing both preflight integrity defects in `lco_p3_core/` (`40/40` near-dependent frame-equivalence controls certified below $10^{-13}$ with `0` false certified inequivalences; strict `RelationalConstraint.cid == key` validation), Phase 3 investigates **local evaluation authority, event composition, proposal-grammar competition, repeated external disturbances, density/connectivity/$\gamma$ response regimes, and frame-covariant persistence diagnostics** on fixed finite graphs.

No production LCO policy, preferred polytope, or geometric survivor is selected.

---

## 2. Direct Answers to the Eight Required Conclusions (Section 15)

### 1. Which local evaluation authority questions are resolved by existing contracts?
- **Resolved (*Exact contract audit — `UPSTREAM_CONTRACT_INVENTORY.md`*):** Existing RCF and RCMT contracts (`rcf/modules/lco/interface.md`, `lco-invariants.md`, `lco-operator.md`, `lco-update-policy.md`, `lco-memory.md`, `rcf/core/calculus/event_axiom.md`, `rcmt/local/constraints/lco.md`) resolve **strict bounded locality**, **separation of LCO scoring from acceptance/scheduling/mutation**, **prohibition of a global chooser or mandatory global mismatch descent**, **$O(d)$ frame covariance**, **external bounded $\gamma \in [0, 1]$ entering linearly via $\ell_{\mathrm{mem}}$**, and **indivisibility relative to a declared active resolution**.

### 2. Which require additional architectural decisions?
- **Unresolved & Requiring Explicit Upstream Decision (`EVENT_PARTICIPATION.md`, `ADMISSIBILITY_SEMANTICS.md`):**
  1. **Participant Scope:** Whether acceptance binds strictly on write-derived **natural participants** $V_{\mathrm{nat}} = V_{\mathrm{write}} \cup V_{\mathrm{mem\_write}} \cup \operatorname{endpoints}(E_{\mathrm{write}})$ (1-hop read set; `R1/R2`), caller **declared participants** $V_{\mathrm{part}}$ (`R3/R4`, manipulable unless $V_{\mathrm{nat}} \subseteq V_{\mathrm{part}}$ is enforced, as proved by `SW5`), or **complete affected vertices** $V_{\mathrm{aff}}$ (2-hop read set; `P2/R5`, which flips `BW3` stage 1 from `-0.140625` accept to `+0.171875` reject in `SW2`).
  2. **Combination Rule:** Whether multi-participant evaluations combine by **aggregate sum** (`R1`, where one endpoint's gain can mask its partner's loss even on a single-edge transport write in `SW1`) or **independent participant veto** (`R2` non-worsening vs. `R2s` strict unanimity, separated in `SW3`).
  3. **Active Decomposition Grammar:** What set of elementary transitions defines D1 minimality (`event_filtration_D1.md`).

### 3. How does event composition affect admissibility?
- **Atomic Joint Events Are Fundamentally Non-Equivalent to Sequential Constituents (`ATOMIC_EVENT_COMPOSITION.md`):**
  - *Synergistic barrier crossing (`CW1a`, `CW1b` — Exact mathematical & computational result):* Connected two-mode and mode-plus-transport events can be unanimously admissible ($\Delta L = -4\cos\delta < 0$) when every single constituent strictly worsens mismatch ($\Delta L_1 = +2(1-\cos\delta) > 0$).
  - *Order-dependent & veto-divergent chains (`CW2`):* Sequential $A \to B$ (`BW1`) is admissible under participant veto `R2` because step $B$ improves relative to the post-$A$ state, whereas packaging $(A+B)$ as a single atomic jump from $t=0$ is **rejected** by `R2` (and fails D1 minimality).
  - *Mutual interference (`CW3`) & disjoint subsidy (`CW4`):* Admissible constituents can cancel when applied together (`CW3`), while sum policies allow admissible writes to subsidize disconnected harmful writes (`CW4`) unless connected-support and participant-veto or D1-minimality rules are enforced.

### 4. How much observed behavior depends on proposal grammar rather than acceptance semantics?
- **Both Matter Strongly and Interact Non-Additively (`PROPOSAL_GRAMMAR_AND_COMPETITION.md`):**
  - Holding `R1` fixed on `BW3`, switching from restricted guide-copy `G1` ($L_C = 22.0$, `+4` seed-dependent shells) to neighbor/resultant grammars `G2/G3` drops final mismatch to $8.99\text{–}10.25$ and eliminates seed-dependent shell excess (`0`), and across `64` three-step sequences only $1/64$ ends net-amplified.
  - Conversely, holding `G1` fixed and switching `R1 -> P2_complete_B1` halts `BW3` at `0` stages—**yet** switching grammar to `G5` (`TWO_MODE` `(focal, q_0) -> guide`) under `P2` re-enables threshold transitions ($9/84$ cells enabled, $1$ net-generating).
  - On dense coherent $K_8$ (`NC16`, Exp H), coarse neighbor steps ($\alpha \in \{0.5, 1.0\}$) cause complete **proposal-bank locking (`0` commits)** because step sizes exceed the $\theta_{\max} \approx 6/K$ admissibility window (`Law M5`), whereas fine/resultant grammars produce ratusan of smooth accommodating updates.

### 5. Which generic neighborhoods maintain internal organization under repeated disturbances?
- **Uniformly Well-Connected Coherent Subgraphs Without Sparse Cut Bottlenecks (`DYNAMIC_ACCOMMODATION.md`, `ROTATIONAL_ACCOMMODATION.md`):**
  - Tightly coherent cliques (`complete_K8_28e`), expanders (`bipartite_K44_16e`), chorded rings (`chorded_ring_16e`), and uniform cubic prisms (`cubic_ladder_12e`) maintain low internal mismatch ($\bar{\ell}_{\mathrm{int}} \le 0.012$) and bounded pairwise Gram deformation (`0.011–0.017` under 16 monotone periods; `0.018–0.090` across $0^\circ \to 180^\circ \to 0^\circ$ sweeps) while accommodating large boundary reorientations solely via single-vertex updates.
  - Sparse rings (`ring_C8_8e`, Gram RMS $0.148\text{–}0.222$) and **cluster-bottlenecked graphs** (`clustered_two_K4_bridge_12e`) undergo substantial internal shear when driven asymmetrically, though bottlenecked clusters can **recover** ($74.4\%$ Gram recovery in `Archetype C`) once boundary drive stabilizes.

### 6. How do density, connectivity, and historical memory influence that behavior?
- **Distinct Mechanistic Roles (`DENSITY_GAMMA_RESPONSE.md`, `MATHEMATICAL_RESULTS.md`):**
  - **Algebraic connectivity ($\lambda_2$) vs. local clustering:** In the exact iso-degree `[3]^8` pair (`12` edges), clustered `clustered_two_K4_bridge_12e` ($C=0.5, \lambda_2=0.764$) deforms $2.1\text{–}2.8\times$ more under 1-cluster drive than triangle-free `cubic_ladder_12e` ($C=0.0, \lambda_2=2.0$), while distributing contacts across both clusters cuts its deformation by $3.5\times$.
  - **Internal density vs. external pins:** Internal density reduces internal deformation ($0.231 \to 0.013$) while slowing per-sweep turn rate ($\theta_*^{\mathrm{B1}} \sim 3/K$ for fixed neighbors); external pins hold pinned nodes back and **increase** internal shear on compliant carriers ($0.231 \to 0.361$ on `C_8`).
  - **Historical memory ($\gamma$, orientation, fixed vs. EMA):** Fixed initial anchors ($\eta=0$) act as elastic reference pins that suppress reorientation and accumulate boundary stress (`0.875` at $180^\circ$) with minimal return hysteresis (`0.010`); adaptive EMA anchors ($\eta=0.25$) permit low-stress collective tracking (`0.525`) with path-dependent return hysteresis (`0.093`); pre-existing transverse anchors drive seed-independent commits that must be isolated via commit/skip controls (`NC20`).

### 7. Which persistence diagnostics are genuinely relational?
- **Spanning-Tree-Transported Pairwise Gram Matrices, Transported $O(d)$ Shape Residuals, Edge Mismatch Distributions, Cycle Holonomy Traces, and Boundary Alignment Cosines (`PERSISTENCE_DIAGNOSTICS.md`):**
  - All survive **independent** arbitrary site-local $O(d)$ gauge transformations in each snapshot to $< 3\times 10^{-16}$, require explicit multi-tree spread reporting when cycle holonomy is non-flat (`0.683` vs. `0.0`), and cleanly separate **Type 1** (low internal mismatch), **Type 2** (static retention), **Type 3** (dynamic collective accommodation), and **Type 4** (post-disruption recovery). Unqualified raw coordinate Procrustes turn angles and rigid fractions are not convention-free relational observables (`NC14`).

### 8. What remains necessary before introducing variable adjacency and structural survival experiments?
- Explicit architectural contracts for: (1) **bilateral/participant veto vs. sum authority** on relation-level events, (2) **active resolution & connected-support D1 event grammar**, (3) **local encounter & covariant transport-initialization rules** for edge birth/elimination, and (4) **finite constraint-capacity / retained elimination-history rules** (`ASSUMPTIONS_AND_OPEN_QUESTIONS.md`).

---

## 3. Complete Deliverable Map

- Core reports: `IMPLEMENTATION_CORRECTIONS.md`, `UPSTREAM_CONTRACT_INVENTORY.md`, `EVENT_PARTICIPATION.md`, `ADMISSIBILITY_SEMANTICS.md`, `ATOMIC_EVENT_COMPOSITION.md`, `PROPOSAL_GRAMMAR_AND_COMPETITION.md`, `DYNAMIC_ACCOMMODATION.md`, `DENSITY_GAMMA_RESPONSE.md`, `PERSISTENCE_DIAGNOSTICS.md`, `ROTATIONAL_ACCOMMODATION.md`, `MATHEMATICAL_RESULTS.md`, `NEGATIVE_RESULTS.md`, `ASSUMPTIONS_AND_OPEN_QUESTIONS.md`
- Implementation & tests: `lco_p3_core/`, `run_phase3_experiments.py`, `verify_phase3_package.py`, `tests/`
- Data & plots: `fixtures/`, `results/`, `figures/fig1..fig6.png`, `reproducibility_manifest.json`
