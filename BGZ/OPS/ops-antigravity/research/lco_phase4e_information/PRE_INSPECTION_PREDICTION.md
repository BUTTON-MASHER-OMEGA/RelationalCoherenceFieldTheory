# Phase 4E — Pre-Inspection Prediction, Falsifiers, and Counterexplanations

**Status:** Checkpoint written strictly *before* inspecting `projects/ops-codex/research/lco-phase4d-compression/` or any Phase 4B/4C packages.  
**Upstream contracts read:** `rcf/modules/lco/*`, `rcf/modules/temporal-interface/local-constraint-density.md`, `rcmt/local/invariants.md`, `rcmt/local/constraints/{lco,projection,decoherence,identity,measurement}.md`, `rcmt/physics_interface/pipeline/{projection_interpretation_rule,mismatch_taxonomy_contract,propagation_contract,basin_contract}.md`, `rcmt/smg_v2.1/policies/limitations_and_boundaries.md`.

---

## 1. Contract Baseline (What Authoritative LCO & RCMT Actually Imply)

1. **Authoritative LCO is stateless, local, and non-reversible by default:** `rcf/modules/lco/lco-core.md` defines a deterministic evaluation map $\mathcal{L}: (\{r_i\}, H, m, \gamma) \mapsto C$ over unit-norm vectors using only inner products ($\ell_i = 1 - r_i \cdot m$, $\ell_{\text{mem}} = \gamma(1 - H \cdot m)$, $\bar{\ell}$, $\text{Disp}$). It owns **no** rigid-module ontology, core/exterior partition, descent guarantee, or reversible dynamics.
2. **Mode-space narrowing and loss of structural identity:** `local-constraint-density.md` defines constraint density $\kappa_n$ via narrowing of the admissible next-state set $\mathcal{A}_n$. Under `rcmt/local/constraints/identity.md` (§3), `decoherence.md` (§3–4), and `projection.md` (§2, non-invertibility), structural identity is pattern persistence that is **lost** when constraints or mismatch thresholds force distinct configurations outside their admissible region or merge them into a shared pointer-basis/basin. Neither RCF nor RCMT posits microstate invertibility or unitarity.
3. **Adjacency-local transfer only:** Under RCMT Invariant 14 (`Local Information Flow Invariant`), any influence of an initial core configuration on exterior observables must propagate across explicit core–exterior adjacency edges.

---

## 2. Pre-Inspection Predictions

1. **Schedule hysteresis will strongly dominate initial-state memory:** A compression-and-release schedule narrows admissible updates (or stiffens constraints / $\gamma$-drag) and drives many-to-one basin contraction. Post-release core and exterior summaries will strongly reflect *that compression occurred* (hysteresis relative to an uncompressed baseline), even when two distinct initial core states $B \in \{0,1\}$ collapse toward the same compressed core attractor.
2. **Channel hierarchy (`boundary_early` > `core_final` $\gtrsim$ `exterior_final`):**
   - **Boundary history (early exposure):** Greatest sensitivity to $B \in \{0,1\}$, because before peak compression collapses or homogenizes the 5-module core, $B=0$ and $B=1$ present distinct directional mismatches across core–exterior boundary edges.
   - **Final core geometry:** If compression is genuinely contractive (squeezing the 5-module core into a tight admissible cone/basin), paired differences in final core geometry after release will be strongly attenuated or erased relative to an uncompressed control; any survival indicates incomplete basin merging (partial elasticity via memory anchors $H$) rather than compression-assisted recovery.
   - **Exterior-only post-release observables:** Will show **paired trajectory divergence** ($\Delta_{\text{env}} = Y(1,\text{env}) - Y(0,\text{env}) \neq 0$) when coupled—because deterministic or seeded local updates propagate early boundary perturbations into frustrated exterior neighborhoods—**but cross-environment single-shot decoding of $B$ on a fresh unseen background will be weak or near chance ($50\%$)** unless the initial encoding inadvertently leaks a scalar energy/mismatch asymmetry ("hot vs. cold core").
3. **Early exposure vs. late recovery:** Any decodable exterior signal observed after release will trace primarily to **pre-peak direct boundary exposure** locked into exterior memory anchors $H$, rather than relational information newly exported *during* peak compression or decompression.

---

## 3. Distinguishing Schedule Memory from Recoverable Initial-State Information

| Phenomenon | Operational Signature | What It Proves |
| :--- | :--- | :--- |
| **Memory of compression schedule (hysteresis)** | $Y(B, S_{\text{compressed}}) \neq Y(B, S_{\text{uncompressed}})$ or $Y(B, S_1) \neq Y(B, S_2)$ while $Y(0, S) \approx Y(1, S)$ | The system retains macro-history of the external constraint drive, **not** the initial relational bit $B$. |
| **Paired initial-state sensitivity (perturbation divergence)** | On matched environment $e$ with identical schedule, order, and RNG policy, $\|Y(1,e) - Y(0,e)\| > 0$ (and $=0$ in disconnected twin), **but** direction of $Y(1,e) - Y(0,e)$ flips unpredictably across environments $e=1\dots 12$. | Causal sensitivity to initial core state across adjacency, **without** a background-independent recoverable bit (perturbation scrambling). |
| **Recoverable initial relational bit on a new background** | An $O(d)$- and permutation-invariant readout / classifier fixed *without* seeing held-out environment $e^*$ predicts $B \in \{0,1\}$ from $Y(B, e^*)$ alone significantly above $0.5$, while failing ($=0.5$, zero difference) on the disconnected twin. | Genuine survival of a decodable 1-bit relational invariant across heterogeneous environments under the same compression schedule. |

---

## 4. Explicit Falsifiers

1. **Leakage Falsifier (Disconnected Twin):** If any non-zero paired difference $Y(1,e) - Y(0,e) \neq 0$ appears in the **exterior** when core–exterior coupling edges are removed, the experimental harness has RNG, schedule, ordering, label, or array-layout leakage, invalidating any exterior claim.
2. **Recovery Falsifier (Held-Out Background Test):** If paired differences $\|Y(1,e) - Y(0,e)\|$ are nonzero across $e=1\dots 12$, yet leave-one-environment-out (or fixed-witness) decoding of $B$ on single runs $Y(B, e^*)$ is indistinguishable from chance ($p \ge 0.05$ under exact binomial/permutation null around $0.5$), then "recoverable bit on a new background" is **falsified** (only background-dependent trajectory perturbation occurred).
3. **Late-Recovery Falsifier (Early-Exposure Isolation):** If post-release exterior observables decode $B$, **but** (a) early boundary history already decoded $B$ prior to peak compression and (b) a delayed-coupling control (or comparison of pre-peak vs. post-peak mutual/decoding gain) shows zero additional information exported during/after peak compression, then "late recovery from compressed core" is **falsified** in favor of **early direct exposure + exterior retention**.
4. **Falsifier of Our Contraction Prediction:** Our baseline prediction (that strong compression erases cross-environment exterior decodability once scalar mismatch asymmetry is balanced) is **falsified** if a strictly energy/mismatch-balanced, rotation- and relabel-invariant initial core bit $B \in \{0,1\}$ yields zero disconnected-twin difference, loses core discriminability at peak compression, yet remains reliably decodable ($\ge 75\%$ held-out accuracy, permutation $p < 0.05$) from exterior-only relational invariants *after* release across unseen backgrounds.

---

## 5. Strongest Counterexplanations (Self-Audit Prior to Design)

1. **Scalar Mismatch / "Thermal Amplitude" Confound (Strongest Design Trap):**
   In a dot-product-only model, $O(d)$ invariance means mirror reflections have identical Gram matrices (so pure chirality is invisible unless an orientation tensor is illegally introduced). Consequently, two rotation- and permutation-invariant 5-node configurations $B=0$ and $B=1$ must differ in their **unlabeled Gram spectrum**. If $B=0$ has higher mean internal pairwise alignment (lower internal mismatch / narrower cone) than $B=1$, then $B=1$ acts as a "hotter" or "wider-cone" boundary source on *every* background! An exterior observer could then decode $B$ on unseen environments simply by thresholding total boundary agitation—mistaking a **1D scalar energy/spread imbalance** for recovery of structured relational geometry.  
   *Mitigation required in Phase 4E design:* Audit and match the first-order scalar invariants of $B=0$ and $B=1$ (unit norms, core centroid norm / total pairwise dot-product sum $\sum_{i<j} u_i \cdot u_j$, and initial internal LCO mismatch), encoding the binary bit in **higher-order unlabeled relational topology/spectrum** (e.g., two non-isomorphic 5-point unit-sphere Gram configurations with identical $\sum_{i<j} u_i \cdot u_j$ and identical initial internal mean mismatch!).
2. **Pre-Compression Boundary Imprinting ("Freeze-and-Wait"):**
   If core and exterior interact before compression peaks, $B$ immediately biases adjacent exterior memory anchors $H$. Subsequent survival of that bias in stiff exterior modules is just **exterior static memory of $t=0$ contact**, not survival of core information *through* compression.  
   *Mitigation required:* Separate early boundary readouts (pre-peak) from post-peak boundary/exterior readouts, and include an diagnostic check comparing early vs. late signal emergence.
