# Dynamic Accommodation Under Repeated Disturbances — Experiment E

## 1. Seven Matched 8-Vertex Topologies (Including Iso-Degree Pairs)

All Experiment E runs (`lco_p3_core/experiments_de.py`, `results/experiment_de_summary.json`) operate on `8` internal receiving vertices (`r_0..r_7` in $\mathbb{R}^3$), driven through explicit boundary relations (`e_bnd_0, e_bnd_1` on `r_0, r_1`) with a passive outward probe (`e_probe_r4_out` on `r_4`) across $16$ disturbance periods **without state resets** and **without collective rotation operators**:

| Topology | Edges | Sorted Degrees | Mean Clustering | Fiedler $\lambda_2$ | Structural Role |
| :--- | :---: | :--- | :---: | :---: | :--- |
| `ring_C8_8e` | $8$ | `[2,2,2,2,2,2,2,2]` | $0.000$ | $0.586$ | Sparse regular cycle |
| `irregular_core_leaves_8e` | $8$ | `[3,3,3,2,2,1,1,1]` | $0.125$ | $0.300$ | Same edge count ($8$), core + pendant leaves |
| `cubic_ladder_12e` | $12$ | `[3,3,3,3,3,3,3,3]` | $0.000$ | $2.000$ | **Iso-degree `[3]^8` pair A:** uniform bipartite prism |
| `clustered_two_K4_bridge_12e` | $12$ | `[3,3,3,3,3,3,3,3]` | $0.500$ | $0.764$ | **Iso-degree `[3]^8` pair B:** two $K_4$-like clusters + 2-edge bridge |
| `chorded_ring_16e` | $16$ | `[4,4,4,4,4,4,4,4]` | $0.500$ | $2.586$ | **Iso-degree `[4]^8` pair A:** clustered circulant $C_8(1,2)$ |
| `bipartite_K44_16e` | $16$ | `[4,4,4,4,4,4,4,4]` | $0.000$ | $4.000$ | **Iso-degree `[4]^8` pair B:** triangle-free expander $K_{4,4}$ |
| `complete_K8_28e` | $28$ | `[7,7,7,7,7,7,7,7]` | $1.000$ | $8.000$ | Maximally connected clique |

---

## 2. Separate Intervention vs. LCO Accounting (`16` Monotone $15^\circ$ Periods, Tight Init)

External boundary steps are recorded strictly as **interventions**, separate from accepted LCO refinements (`figures/fig3_repeated_disturbance_and_accommodation.png`):

| Topology | Peak $\bar{\ell}_{\mathrm{int}}$ | Final $\bar{\ell}_{\mathrm{int}}$ | Final Gram Deform RMS | Driver Cosine | Intervention $R$ | LCO Boundary $B$ | LCO Internal $R$ | Outward Probe $R$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ring_C8_8e` | $0.0337$ | $0.0337$ | **$0.1476$** | $0.5515$ | $3.872$ | $3.658$ | $5.886$ | $>0$ |
| `irregular_core_leaves_8e` | $0.0054$ | $0.0054$ | $0.0126$ | $0.8216$ | $4.148$ | $4.084$ | $3.706$ | $>0$ |
| `cubic_ladder_12e` (`[3]^8`) | $0.0102$ | $0.0102$ | **$0.0150$** | $0.6658$ | $4.787$ | $4.539$ | $6.100$ | $>0$ |
| `clustered_two_K4_bridge_12e` (`[3]^8`) | $0.0124$ | $0.0124$ | **$0.0419$** | $0.6755$ | $4.668$ | $4.432$ | $6.010$ | $>0$ |
| `chorded_ring_16e` (`[4]^8`) | $0.0116$ | $0.0116$ | $0.0174$ | $0.5797$ | $5.280$ | $4.971$ | $8.975$ | $>0$ |
| `bipartite_K44_16e` (`[4]^8`) | $0.0076$ | $0.0076$ | **$0.0107$** | $0.6702$ | $5.235$ | $5.012$ | $10.625$ | $>0$ |
| `complete_K8_28e` | $0.0066$ | $0.0033$ | **$0.0109$** | $0.2790$ | $6.539$ | $5.805$ | $11.819$ | $>0$ |

---

## 3. Principal Behavioral Regimes Observed

1. **Algebraic Connectivity ($\lambda_2$), Not Local Clustering Alone, Controls Internal Shear:**
   - Comparing the exact iso-degree `[3]^8` pair (`12` edges each), `clustered_two_K4_bridge_12e` has high local clustering ($0.500$) but a 2-edge sparse cut ($\lambda_2 = 0.764$), causing **`2.8x` higher internal Gram deformation** ($0.0419$ vs. $0.0150$) than triangle-free `cubic_ladder_12e` ($\lambda_2 = 2.000$) because the boundary-driven cluster turns ahead of the undriven cluster.
   - Likewise, in the `[4]^8` pair (`16` edges each), triangle-free `bipartite_K44_16e` ($\lambda_2 = 4.000$) deforms less ($0.0107$) than clustered `chorded_ring_16e` ($\lambda_2 = 2.586$, $0.0174$).
2. **Stiffness vs. Tracking Speed Tradeoff:** Higher edge density (`complete_K8_28e`) minimizes internal deformation ($\bar{\ell}_{\mathrm{int}} = 0.0033$, Gram RMS $0.0109$) at the cost of slower per-sweep boundary tracking (`driver cosine = 0.2790` at $2$ sweeps/period; increasing `sweeps_per_period` from $1 \to 3$ accelerates collective tracking without sacrificing internal coherence).
3. **Outward Secondary Generation During Collective Accommodation:** As internal vertices accommodate external boundary shifts, `r_4` pulls the passive outward relation `e_probe_r4_out`, generating LCO mismatch beyond the internal subgraph (`cumulative_lco_outward_probe_R > 0`) before `probe_out` subsequently aligns.
4. **Initial State Dependence:** `loose` initial states ($\theta_0 = 35^\circ$) simultaneously collapse their initial internal spread while accommodating boundary motion; `frustrated` initial states ($U_{e_0} = -I_3$) retain a nonzero irreducible topological mismatch floor throughout all protocols.
