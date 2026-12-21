# Geometry-Independent Persistence Diagnostics — Experiment G

## 1. Frame-Covariant & Gauge-Invariant Observational Suite

Because adjacency is fixed in Phase 3, persistence must measure **relational organization**, never graph survival, absolute coordinates, or similarity to any preferred polytope. All diagnostics in `compute_persistence_diagnostics_bundle` (`lco_p3_core/experiments_fgh.py`) are strictly observational (never fed back into LCO acceptance):

1. **Internal Mismatch Distribution ($\bar{\ell}_{\mathrm{int}}, \ell_{\mathrm{int},p90}, \ell_{\mathrm{int},\max}$):** Invariant under arbitrary site-local $O(d)$ frames in every snapshot.
2. **Spanning-Tree-Transported Pairwise Gram Matrix & Shape Residual:**
   - Given an explicit spanning tree $T$ of $G_{\mathrm{int}}$ rooted at $r_0$, pull modes into the root frame via $\tilde{m}_v(t) = T_{r_0 \leftarrow v}(t)\, m_v(t)$ and compute:
     $$G_{uv}(t) = \tilde{m}_u(t)^\mathsf{T} \tilde{m}_v(t), \qquad \operatorname{GramRMS}(t) = \sqrt{\frac{1}{N^2}\sum_{u,v} \big(G_{uv}(t) - G_{uv}(0)\big)^2},$$
     $$\operatorname{ShapeRes}(t) = \min_{Q \in O(d)} \frac{1}{\sqrt{N}} \big\|\tilde{M}(t) - \tilde{M}(0) Q^\mathsf{T}\big\|_F.$$
   - **Independent-Snapshot Gauge Invariance Verified (`results/experiment_fgh_summary.json`):** Applying *independent* random $O(3)$ site-frame transformations (including reflections) separately to $t=0$ and $t$ leaves `GramRMS` invariant to $2.27\times 10^{-16}$, `ShapeRes` to $5.55\times 10^{-17}$, $\bar{\ell}_{\mathrm{int}}$ to $3.73\times 10^{-17}$, and $\bar{\ell}_{\mathrm{bnd}}$ to $2.22\times 10^{-16}$ (whereas naive coordinate Procrustes fractions shift artificially; see `NC14`).
3. **Non-Flat Holonomy Spanning-Tree Spread & Cycle Invariants:**
   - Comparing two reversed spanning trees $T_1, T_2$ gives `holonomy_spanning_tree_gram_spread == 0.0` on flat transports and `0.6830` when a $90^\circ$ transport loop is inserted (`nonflat_cycle_trace_drift == 2.0`), explicitly flagging path dependence whenever nontrivial holonomy is present.
4. **Boundary Alignment ($\bar{\ell}_{\mathrm{bnd}}$) & Initial-Reference Shift ($\ell_{\mathrm{ref}}$):** Measure external accommodation vs. static pinning without assuming a rigid-body turn angle.

---

## 2. Constructive Separation of the Four Persistence Classes (`Archetypes A–D`)

Illustrated in `figures/fig5_persistence_diagnostics_and_recovery.png`:

| Archetype | Final $\bar{\ell}_{\mathrm{int}}$ | Peak Gram RMS | Final Gram RMS | Recovery Ratio | Final $\bar{\ell}_{\mathrm{bnd}}$ | Reorientation $\ell_{\mathrm{ref}}$ | Persistence Profile |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **A: Pinned Static** ($K_8, \gamma=1$) | $0.0201$ | $0.0221$ | $0.0221$ | $1.000$ | **$1.2379$** | $0.2369$ | **Type 1 + Type 2 only** (fails external accommodation Type 3) |
| **B: Collective Dynamic** ($K_8, \gamma=0, c=4$) | **$0.0085$** | **$0.0132$** | **$0.0130$** | $0.984$ | $0.5312$ | **$0.8638$** | **Type 1 + Type 3** (preserves internal organization while reorienting) |
| **C: Split & Recovery** (`2K4-Br`, pulse) | **$0.0001$** | **$0.0515$** | **$0.0132$** | **$0.256$** | $0.0002$ | $0.0002$ | **Type 4** ($74.4\%$ recovery of internal shape after transient split) |
| **D: Irreversible Reorg.** (Loose $K_8$) | **$0.0092$** | **$0.4023$** | **$0.3956$** | $0.983$ | $0.6286$ | $0.7598$ | **Type 1 only** (achieves low mismatch by destroying initial configuration) |

- **Threshold Sensitivity (`tau_gram in {0.02, 0.05, 0.10, 0.20}`):** Archetype B passes shape retention at $\tau \ge 0.02$ (`0.0130`), Archetypes A and C pass at $\tau \ge 0.05$ (`0.0221`, `0.0132`), and Archetype D fails across all tested thresholds (`0.3956`), demonstrating why all four continuous observables must be retained rather than collapsed into a single binary survival label.
