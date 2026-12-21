# Density, Connectivity, and Historical-Memory Response Maps — Experiment F

## 1. Orthogonal Separation of Structural & Memory Quantities

Experiment F (`lco_p3_core/experiments_fgh.py`, `results/experiment_fgh_summary.json`, `figures/fig4_density_connectivity_gamma_maps.png`) varies seven distinct quantities independently on `8`-vertex carriers in $\mathbb{R}^3$:
1. **Edge density** ($2|E| / (N(N-1)) \in \{0.286, 0.429, 0.571, 1.000\}$),
2. **Local degree sequence** (`[2]^8`, `[3]^8`, `[4]^8`, `[7]^8`),
3. **Triangle clustering** ($C \in \{0.0, 0.5, 1.0\}$ at fixed degree sequence),
4. **Structural bottleneck stiffness** (Laplacian Fiedler value $\lambda_2 \in [0.586, 8.0]$),
5. **Initial directional concentration** ($\|\bar{m}\| \in [0, 1]$, shown orthogonal to density in `NC19`),
6. **Historical-memory strength & orientation** ($\gamma \in \{0.0, 0.25, 0.50, 0.75, 1.0\}$, initial vs. $90^\circ$ transverse anchors, fixed $\eta=0$ vs. adaptive EMA $\eta=0.25$),
7. **External anchoring** ($0, 2, 4$ fixed $+e_0$ boundary pins).

---

## 2. Empirical Response Regimes

### 2.1 Fixed vs. Adaptive Historical Memory ($\gamma \in [0, 1]$)
- **Fixed Initial Anchors ($\eta = 0$):** Increasing $\gamma$ from $0 \to 1$ monotonically suppresses collective reorientation (`reorientation_from_initial_boundary_ref_ell` drops across all topologies) and **transfers stress onto the external boundary** (`boundary_mean_mismatch` rises sharply as the external driver moves away from the pinned anchors).
- **Adaptive EMA Anchors ($\eta = 0.25$):** Anchors co-evolve behind accepted single-vertex updates, reducing final boundary stress dramatically relative to fixed anchors while introducing path-dependent phase lag.
- **Transverse Anchor Orientation & Commit/Skip Controls:** With $90^\circ$ transverse anchors (`anchor_mode = 'transverse_90deg'`), the **undisturbed skip branch (`commits_S`)** exhibits `58` ($\gamma=0.25$) and `18` ($\gamma=0.75$) accepted LCO commits on `cubic_ladder_12e` with **zero external disturbance**. Retaining the skip control is essential to avoid misclassifying pre-existing memory relaxation as disturbance-induced accommodation.

### 2.2 Iso-Degree Connectivity $\times$ Boundary Interface Interaction
| Topology (`[3]^8`, `12E` vs `[4]^8`, `16E`) | 2 Contacts `(0, 1)` Peak Gram RMS | 4 Distributed Contacts `(0, 2, 4, 6)` Peak Gram RMS |
| :--- | :---: | :---: |
| `cubic_ladder_12e` ($\lambda_2 = 2.000, C = 0.0$) | **$0.0476$** | $0.0433$ |
| `clustered_two_K4_bridge_12e` ($\lambda_2 = 0.764, C = 0.5$) | **$0.1013$** ($2.13\times$ higher) | **$0.0292$** ($3.47\times$ reduction!) |
| `chorded_ring_16e` ($\lambda_2 = 2.586, C = 0.5$) | $0.0411$ | $0.0180$ |
| `bipartite_K44_16e` ($\lambda_2 = 4.000, C = 0.0$) | **$0.0169$** | $0.0175$ |

- Under concentrated 1-cluster drive `(0, 1)`, the sparse 2-edge bridge in `clustered_two_K4_bridge_12e` shears ($0.1013$). Distributed 4-contact drive `(0, 2, 4, 6)` drives both $K_4$ clusters synchronously, collapsing inter-cluster shear by $3.47\times$ to $0.0292$.

### 2.3 External Anchoring Pins Are Not Equivalent to Internal Density
| Topology | `0` Pins Peak Gram / Reor $\ell_{\mathrm{ref}}$ | `2` East Pins Peak Gram / Reor $\ell_{\mathrm{ref}}$ | `4` East Pins Peak Gram / Reor $\ell_{\mathrm{ref}}$ |
| :--- | :---: | :---: | :---: |
| `ring_C8_8e` | $0.2305$ / $1.0177$ | **$0.3190$** / $0.9754$ | **$0.3606$** / $0.8909$ |
| `complete_K8_28e` | **$0.0133$** / $0.3861$ | **$0.0133$** / $0.3372$ | **$0.0132$** / $0.2339$ |

- Adding external pins to a sparse ring **increases** internal deformation ($0.2305 \to 0.3606$) by tearing driven vertices away from pinned vertices, whereas internal clique connectivity (`complete_K8_28e`) keeps internal deformation at $0.0132\text{–}0.0133$ regardless of pin count while smoothly scaling collective reorientation.
