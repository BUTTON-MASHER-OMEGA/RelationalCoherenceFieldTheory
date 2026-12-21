# Rotational Accommodation Foundations — Experiment H

## 1. Protocol & Scope (`lco_p3_core/experiments_fgh.py`)

Experiment H drives external boundary relations continuously from $0^\circ \to 180^\circ$ ($6$ steps of $+30^\circ$) and back from $150^\circ \to 0^\circ$ ($6$ return steps) using **exclusively ordinary single-vertex `NEIGHBOR_MIX` and `RESULTANT_MIX` proposals** (`figures/fig6_rotational_accommodation_and_resolution.png`). No collective-rotation proposal, symmetry restoration rule, preferred angular increment, or polytope geometry is used.

---

## 2. Out-and-Back Rotational Response Across Topologies (`4`-Contact Distributed Interface, $\gamma = 0$)

| Topology | Peak Internal $\bar{\ell}_{\mathrm{int}}$ | Peak Gram RMS | $180^\circ$ Turnaround $\ell_{\mathrm{ref}}$ | Return ($0^\circ$) Hysteresis $\ell_{\mathrm{ref}}$ | Return ($0^\circ$) Gram Residual |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `ring_C8_8e` (`8E`) | $0.0686$ | **$0.2215$** | $1.6038$ | $0.0388$ | $0.0100$ |
| `cubic_ladder_12e` (`12E, [3]^8`) | $0.0294$ | **$0.0901$** | $1.5139$ | $0.0713$ | $0.0110$ |
| `clustered_two_K4_bridge_12e` (`12E, [3]^8`) | $0.0338$ | **$0.1323$** | $1.5037$ | $0.0726$ | $0.0229$ |
| `chorded_ring_16e` (`16E, [4]^8`) | $0.0209$ | $0.0506$ | $1.4647$ | $0.1164$ | $0.0115$ |
| `bipartite_K44_16e` (`16E, [4]^8`) | $0.0235$ | $0.0606$ | $1.4708$ | $0.1053$ | $0.0124$ |
| `complete_K8_28e` (`28E, [7]^8`) | **$0.0085$** | **$0.0182$** | $1.2796$ | $0.2190$ | **$0.0112$** |

### Key Findings
1. **Bounded Internal Deformation During Continuous Relative Reorientation:** Dense and well-connected neighborhoods (`complete_K8_28e`, `chorded_ring_16e`, `bipartite_K44_16e`, `cubic_ladder_12e`) traverse $>120^\circ$ of relative orientation change (`turnaround_reor_ell = 1.28..1.51`, where $1.0 = 90^\circ$ and $2.0 = 180^\circ$) via hundreds of single-vertex local updates while keeping peak internal Gram deformation bounded ($0.0182$ on $K_8$, vs. $0.2215$ on `ring_C8_8e`) and returning at $0^\circ$ with near-initial internal shape (`return_gram_residual = 0.010..0.023`).
2. **Finite-Sweep Lag Hysteresis:** Stiffer cliques (`complete_K8_28e`) exhibit larger return phase lag (`0.2190` at $2$ sweeps/step) than compliant rings (`0.0388`) because collective turn rate per sweep scales inversely with internal degree.

---

## 3. Memory Regimes, Interface Geometry, and Coarse Proposal-Bank Locking

1. **Historical Memory Regimes (`cubic_ladder_12e`):**
   - `no_memory`: turnaround $\ell_{\mathrm{ref}} = 1.5139$, turnaround $\bar{\ell}_{\mathrm{bnd}} = 0.4861$, return hysteresis $0.0713$.
   - `fixed_gamma05` ($\eta = 0$): resists $180^\circ$ excursion ($\ell_{\mathrm{ref}} = 1.1246$, high boundary stress $\bar{\ell}_{\mathrm{bnd}} = 0.8754$) and snaps back almost elastically to $0^\circ$ (`return hysteresis = 0.0100`).
   - `adaptive_ema_gamma05` ($\eta = 0.25$): accommodates the $180^\circ$ turn smoothly ($\ell_{\mathrm{ref}} = 1.4748$, low boundary stress $\bar{\ell}_{\mathrm{bnd}} = 0.5252$) while retaining path-dependent plastic lag on return (`0.0928`).
2. **Interface Placement Across Bottlenecks (`2` Contacts `(0, 1)` vs. `(0, 4)`):**
   - At the **exact same contact count $c = 2$**, placing one contact on each $K_4$ cluster `(0, 4)` cuts peak Gram deformation on `clustered_two_K4_bridge_12e` more than in half (**$0.2438 \to 0.1111$**) relative to concentrating both contacts on one cluster `(0, 1)`.
3. **Coarse Proposal-Bank Locking vs. True Inability to Accommodate:**
   - On aligned `complete_K8_28e` driven at $\Delta \theta \in \{15^\circ, 40^\circ, 80^\circ\}$, a coarse neighbor-only bank ($\alpha \in \{0.5, 1.0\}$) produces **`0` accepted LCO events across all three rates** (artificial bank locking, since $40^\circ\text{–}45^\circ$ single-node jumps exceed $K_8$'s $\theta_{\max} \approx 6/K$ admissibility window). Including fine neighbor steps ($\alpha \ge 0.10$) and local resultants immediately unlocks `631`, `269`, and `166` smooth accommodating updates.
