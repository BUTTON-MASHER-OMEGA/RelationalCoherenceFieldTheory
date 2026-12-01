# LCO Implementation Research — Phase 1 Report
## Resolved Relational Resistance, Emergent Memory, and Effective Gamma Drag

- **Status:** Exploratory operator-foundations characterization; no upstream RCF or RCMT contract modifications or promotions
- **Workspace Package:** [`lco_phase1_foundations/`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations)
- **Contract Inventory:** [`UPSTREAM_CONTRACT_INVENTORY.md`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/UPSTREAM_CONTRACT_INVENTORY.md)
- **Operational Assumptions & Boundaries:** [`OPERATIONAL_ASSUMPTIONS_AND_BOUNDARIES.md`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/OPERATIONAL_ASSUMPTIONS_AND_BOUNDARIES.md)
- **Master Execution Pipeline:** [`run_phase1_lco_research.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/run_phase1_lco_research.py)
- **Independent Replay Verifier:** [`verify_phase1_reproducibility.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/verify_phase1_reproducibility.py)

---

## 1. Executive Summary and Central Research Answer

Phase 1 isolates the Local Coherence Operator (LCO) from all polytope geometries (`600-cell`, `120-cell`, `24-cell`, `X15`, `X40`) and downstream physics layers (`SMG`, gauge groups, spacetime projection) in order to answer Section 20's central research question:

> **Can the resolved relational constraints themselves produce the resistance to reconfiguration that we have been representing through memory and Gamma Drag? If so, how much of that resistance can be preserved when those constraints are no longer individually resolved?**

### Headline Findings

1. **Resolved constraints genuinely generate local reconfiguration resistance ($R$ and $\Delta L = R - B$) proportional to constraint count $k$ and directional concentration $\|r_v\|/k$, *provided* evaluation retains extensive accounting.**  
   In an aligned neighborhood of $k$ fixed relations, a central rotation $\theta$ incurs resolved resistance $\Delta L = k(1 - \cos\theta)$. However, upstream `lco-core.md` and Phase B1 normalize both mismatch and dispersion by arithmetic `mean` over $k + 1$ slots, compressing $\Delta C_{\mathrm{B1}}(\gamma=0) = \frac{k}{k+1}(1-\cos\theta) + \frac{k}{(k+1)^2}(1-\cos\theta)^2 \to 1 - \cos\theta$ as $k \to \infty$ (and even asymptotically $\to 2(1-\cos\theta)$ across the *entire* affected region when neighbors also have degree $k$). Thus **neighborhood averaging erases extensive constraint-count inertia**.
2. **Structural memory emerges without historical anchors for *local* perturbations in cross-linked neighborhoods ($k \ge 2$), but *cannot* anchor collective rigid rotations or floating subgraphs.**  
   In a coherent clique $K_{k+1}$ ($k \ge 2$) with zero explicit memory ($\gamma = 0$), perturbing one vertex $v_0$ by $60^\circ$ creates a strict restoration preference ($\Delta L_{\mathrm{restore}} = -0.5k < 0$, $R = 0$) while blocking neighbor contagion ($\Delta L_{\mathrm{contagion}} = +0.5(k - 2) > 0$ for $k \ge 3$). Conversely, rotating the entire component rigidly incurs **zero** structural resistance ($\Delta L = 0$), and degree-1 tree leaves conform effortlessly ($R = 0$) when their hub moves. Explicit historical anchors $H_v$ add **frame-orientation pinning** that pure relational structure lacks.
3. **High local resistance does *not* automatically make a neighborhood a dominant attractor.**  
   While dense cross-linked cliques ($K_8$) strongly dominate smaller cliques ($K_2, K_4$) across non-antipodal interfaces (`5.31°` vs `84.68°` mean shift in $K_8$ vs $K_2$), three explicit counterexamples falsify any naïve "resistant $\implies$ dominant attractor" law:
   - **Topology reversal (`E6`):** A 10-node star hub $S_{10}$ ($9$ internal constraints at the interface; frozen 1-step perturbation cost $\Delta L = +8.0$) coupled to a 5-node clique $K_5$ ($4$ internal constraints at the interface; frozen cost $\Delta L = +3.0$) actually shifts **more** than $K_5$ under multi-step total-mismatch descent (`47.94°` vs `40.82°`), because $S_{10}$'s uncrosslinked leaves conform with $R=0$ and supply zero persistent restoring force.
   - **Interface bottleneck (`E8`):** A 12-clique ($66$ internal edges) coupled by $1$ edge to a target node loses to a 3-triangle ($3$ internal edges) coupled by $3$ edges (`71.57°` vs `18.43°`), proving inducement is governed by **interface coupling multiplicity**, not secluded internal bulk.
   - **Antipodal standoff (`E7`):** At $\phi = 180^\circ$, $K_{10}$ coupled to $K_4$ ($c=1$) induces `0.0°` motion in either cluster under deterministic resultant updates.
4. **Coarse-grained $\gamma_{\mathrm{eff}}(1 - \langle H_{\mathrm{eff}}, m\rangle)$ *exactly* reproduces net $\Delta L_{\mathrm{omit}}$ of *fixed* omitted constraints when $H_{\mathrm{eff}} = r_{\mathrm{omit}}/\|r_{\mathrm{omit}}\|$ and $\gamma_{\mathrm{eff}}^{\mathrm{tot}} = \|r_{\mathrm{omit}}\|$, but fails in four distinct regimes.**  
   On 40 held-out 4D test perturbations, the resultant-anchor surrogate achieves machine-zero error (`< 3.6e-14`) on net $\Delta L_{\mathrm{omit}}$ across all fixed omitted configurations, with average drag per omitted constraint $\bar{\gamma}_{\mathrm{eff}} = \|r_{\mathrm{omit}}\|/k_{\mathrm{omit}} \in [0, 1]$ and total extensive drag $\gamma_{\mathrm{eff}}^{\mathrm{tot}} = \|r_{\mathrm{omit}}\| \in [0, k_{\mathrm{omit}}]$ (which exceeds upstream `lco-core.md`'s $\gamma \in [0, 1]$ bound whenever $\|r_{\mathrm{omit}}\| > 1$). However, scalar $\gamma_{\mathrm{eff}}$ fails to capture: (i) collateral resistance $R_{\mathrm{omit}}$ and dispersion $\operatorname{Disp}$ (which require the rank-2 second-moment tensor $M_{\mathrm{omit}} = \sum_{u \in E_{\mathrm{omit}}} r_u r_u^T$), (ii) nonlinear softening $2(1 - \cos(\theta/2)) \ne c(1 - \cos\theta)$ when omitted branches co-relax (`5.78` error at $\theta = 180^\circ$), (iii) directional stiffness anisotropy when omitted branches have unequal tethering despite an axial resultant (`0.0798` gap at $60^\circ$), and (iv) floating unbridged hidden clusters whose equilibrium resistance collapses to `0` once relaxed (`D3`).
5. **Phase B1's $\bar{\ell} + \operatorname{Disp}$ initiating score exhibits constructive sign inversions against resolved total mismatch—including accepting single-edge transport flips that strictly worsen edge mismatch.**  
   Because $\operatorname{Disp}$ rewards variance equalization, `C_v = \bar{\ell}_v + \operatorname{Disp}_v$ can strictly decrease ($\Delta C < 0$) when a proposal **increases** total resolved mismatch ($\Delta L = +2.0$ in Witness `W2`; $\Delta L = +0.20, B = 0, R = 0.20$ on a single-edge transport flip in Witness `W3`!), and per-vertex averaging overweights degree-1 leaves relative to hubs, causing initiating-region and affected-region policies to disagree (`W4`).

---

## 2. Five-Part Separation of Conclusions (Section 18)

### 2.1 Exact Mathematical Results

All identities below hold analytically for any finite graph, mode dimension $d \ge 2$, and reciprocal orthogonal transports $U_{uv} = U_{vu}^T \in O(d)$:

1. **Reciprocal Constraint Symmetry & Local $O(d)$ Gauge Invariance:**  
   For $\ell_{vu} = 1 - \langle m_v, U_{vu} m_u\rangle$, orthogonality $U_{uv} = U_{vu}^T$ implies $\ell_{vu} = \ell_{uv} \in [0, 2]$. Under any site-local frame transformation $\{Q_v \in O(d)\}_{v \in V}$ acting via $m'_v = Q_v m_v$, $H'_v = Q_v H_v$, $U'_{vu} = Q_v U_{vu} Q_u^T$, every constraint mismatch $\ell_e$, memory mismatch $\ell_{\mathrm{mem},v}$, dispersion, and score is **identically invariant** ($\Delta \ell_e = 0$, $B = R = \Delta L = 0$).
2. **Resultant Identity & Quadratic Second-Moment Identity (Fixtures A & B):**  
   With fixed neighbor modes and transports around vertex $v$ of degree $k_v$, let $r_v = \sum_{u \sim v} U_{vu} m_u$ and $M_v = \sum_{u \sim v} (U_{vu} m_u)(U_{vu} m_u)^T$. Then for all $m'_v \in S^{d-1}$:
   $$L_v(m'_v) = \sum_{e \ni v} \ell_e(m'_v) = k_v - \langle m'_v, r_v\rangle, \qquad \sum_{e \ni v} \ell_e(m'_v)^2 = k_v - 2\langle m'_v, r_v\rangle + (m'_v)^T M_v m'_v.$$
   Consequently, $r_v$ is a **complete sufficient statistic for net $\Delta L_v(m_v \to m'_v) = -\langle m'_v - m_v, r_v\rangle$**, whereas pure relational dispersion $\operatorname{Disp}_{v,\mathrm{rel}}(m'_v) = \frac{1}{k_v}(m'_v)^T M_v m'_v - \frac{1}{k_v^2}\langle m'_v, r_v\rangle^2$ requires the second-moment tensor $M_v$, and $(B, R)$ require the individual vectors $\{U_{vu} m_u\}$.
3. **Upstream $(k+1)$-Slot Dilution & Dummy-Dispersion Formula:**  
   In `lco-core.md` (§3–§4), appending $\ell_{\mathrm{mem}} = \gamma(1 - \langle H_v, m_v\rangle)$ as the $(k+1)$-th element on an aligned star ($r_i = H_v = m_0$) rotated by $\theta$ yields:
   $$\Delta \bar{\ell}_{\mathrm{comb}} = \frac{k + \gamma}{k + 1}(1 - \cos\theta), \qquad \Delta \operatorname{Disp}_{\mathrm{comb}} = \frac{k(1 - \gamma)^2}{(k + 1)^2}(1 - \cos\theta)^2.$$
   Even at $\gamma = 0$ where all $k$ relational mismatches are identical ($\operatorname{Disp}_{\mathrm{rel}} = 0$), $\operatorname{Disp}_{\mathrm{comb}}(\gamma=0) = \frac{k}{(k+1)^2}(1-\cos\theta)^2 > 0$ is nonzero and *decreases* with $k$ for $k \ge 1$.
4. **Shared-Constraint Factor-of-Two Identity:**  
   For any proposal with affected constraint set $E_{\mathrm{aff}}$ and complete affected neighborhood-score vertex set $V_{\mathrm{aff}}$, every $e \in E_{\mathrm{aff}}$ has both endpoints in $V_{\mathrm{aff}}$, so:
   $$\sum_{w \in V_{\mathrm{aff}}} \Delta L_w = 2 \sum_{e \in E_{\mathrm{aff}}} \Delta \ell_e = 2\,\Delta L = 2(R - B).$$
5. **Pinned Harmonic Chain Scaling (Fixture C):**  
   On a flat path of $L_{\mathrm{edges}}$ constraints with endpoints pinned at angular separation $\theta$, minimum relaxed total mismatch is achieved by uniform angular interpolation $\Delta \theta = \theta / L_{\mathrm{edges}}$:
   $$L_{\min}(L_{\mathrm{edges}}, \theta) = L_{\mathrm{edges}}\!\left(1 - \cos\frac{\theta}{L_{\mathrm{edges}}}\right) = \frac{\theta^2}{2 L_{\mathrm{edges}}} + O(L_{\mathrm{edges}}^{-3}) \xrightarrow{L_{\mathrm{edges}} \to \infty} 0.$$
6. **Exact Fixed-Omitted Coarse-Graining Theorem (Fixture F):**  
   Partitioning $E_v = E_{\mathrm{ret}} \sqcup E_{\mathrm{omit}}$ with fixed omitted neighbors, $\Delta L_{\mathrm{omit}}(m_v \to m'_v) = \Delta \ell_{\mathrm{mem}}(m_v \to m'_v)$ holds **identically for all $m'_v \in S^{d-1}$** iff $\gamma_{\mathrm{eff}}^{\mathrm{tot}} = \|r_{\mathrm{omit}}\|$ and (whenever $\|r_{\mathrm{omit}}\| > 0$) $H_{\mathrm{eff}} = r_{\mathrm{omit}} / \|r_{\mathrm{omit}}\|$.

---

### 2.2 Verified Implementation Behavior

Verified across **59 automated `pytest` tests** ([`test_lco_foundations_controls.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/tests/test_lco_foundations_controls.py) and [`test_fixtures_and_policies.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/tests/test_fixtures_and_policies.py)) and [`verify_phase1_reproducibility.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/verify_phase1_reproducibility.py):

- **Zero geometric/downstream coupling:** Static AST/token scan confirms zero references to 600-cell, 120-cell, $X_{15}$, $X_{40}$, 24-cell, Hopf, belt matrices, or SMG in `lco_foundations/`.
- **Machine-precision identity verification:** Max error across all $(k, \theta)$ in Fixture A is `8.53e-14` on $\Delta L = k(1-\cos\theta)$ and `4.44e-16` on $\Delta \bar{L} = 1-\cos\theta$; max error on $L_v = k_v - \langle m_v, r_v\rangle$ in Fixture B is `7.11e-15`; max error on pinned harmonic chain minima (`L = 1..16`) in Fixture C is `4.44e-16`.
- **Full $O(d)$ local & global frame covariance:** Verified for both proper ($\det Q = +1$) and improper ($\det Q = -1$) global transformations and arbitrary site-dependent local transformations $\{Q_v \in O(d)\}$ across simultaneous mode, anchor, and transport updates (`< 1e-12`), plus spanning-forest Gram + cycle-holonomy detection distinguishing genuine local gauge equivalences (`is_local_frame_gauge_equivalence = True`) from cycle-holonomy flips (`False`).
- **Strict non-mutation, atomic commit, rejection rollback, and bit-exact determinism:** Verified via read-only NumPy buffer flags and pre/post canonical SHA-256 digests across admissible, inadmissible (`zero`, `NaN`), and rejected proposals, across dimensions $d \in \{2, 3, 4, 8\}$ and degrees $k \in \{0, 1, \dots, 48\}$.

---

### 2.3 Experimental Observations Across Fixtures A–F and Policy Experiments

#### Fixture A — Constraint Count (`k in {1, 2, 4, 6, 12, 24, 48}`, [`fig1_fixture_a_constraint_scaling.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/figures/fig1_fixture_a_constraint_scaling.png))

At $\theta = 90^\circ$ ($1 - \cos\theta = 1.0$):

| Degree $k$ | Resolved $\Delta L$ | Pure Mean $\Delta\bar{L}$ | Pure $\Delta\operatorname{Disp}_{\mathrm{rel}}$ | Initiating B1 ($\gamma=0$) | Dummy B1 $\operatorname{Disp}$ ($\gamma=0$) | Initiating B1 ($\gamma=0.25$) | Affected B1 (Deg-1 Leaves) | Affected B1 ($k$-Reg Leaves) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1` | `1.0000` | `1.0000` | `0.0000` | `0.7500` | `0.2500` | `0.7656` | `1.5000` | `1.5000` |
| `4` | `4.0000` | `1.0000` | `0.0000` | `0.9600` | `0.1600` | `0.9400` | `3.9600` | `2.4000` |
| `12` | `12.0000` | `1.0000` | `0.0000` | `0.9941` | `0.0710` | `0.9822` | `9.9941` | `2.7692` |
| `24` | `24.0000` | `1.0000` | `0.0000` | `0.9984` | `0.0384` | `0.9916` | `18.9984` | `2.8800` |
| `48` | `48.0000` | `1.0000` | `0.0000` | `0.9996` | `0.0200` | `0.9959` | `36.9996` | `2.9388` |

*(Note: In the $k$-regular leaf embedding at $\theta = 90^\circ$, each of the $k$ degree-$k$ leaves acquires 1 outlier mismatch of `1.0` among $k+1$ terms, shifting its mean by $\frac{1}{k+1}$ and its dispersion by $\frac{k}{(k+1)^2}$, so $k$ leaves add $\frac{k}{k+1} + \frac{k^2}{(k+1)^2} \to 2.0$, plus center $\to 1.0$, asymptoting to **`3.0`**—still $O(1)$ and completely saturating as $k \to \infty$!)*

#### Fixture B — Coherence at Fixed Degree (`k = 12`, [`fig2_fixture_b_coherence_organization.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/figures/fig2_fixture_b_coherence_organization.png))

- **Matched Resultant Pair 1 (`\|r_v\| = 6.0`, initial $\bar{\ell}_0 = 0.50$):** `B3_wide_cone_60deg` vs. `B4_opposing_9_vs_3` produce the **exact same** net $\Delta L = +6.0000$ under a $90^\circ$ central rotation, yet `B3` has $(B, R, \Delta\operatorname{Disp}_{\mathrm{rel}}) = (0.8660, 6.8660, +0.3750)$ and cannot be improved by binary sign flips (`min L = 6.0`), whereas `B4` has $(B, R, \Delta\operatorname{Disp}_{\mathrm{rel}}) = (3.0000, 9.0000, -0.7500)$ and cures to **`L = 0.0`** under 3 transport sign flips.
- **Matched Resultant Pair 2 (`\|r_v\| = 0.0`, initial $\bar{\ell}_0 = 1.00$):** Both `B5_bipolar_6_vs_6` and `B6_octahedral_frustrated` have **zero** net mismatch resistance ($\Delta L = 0.0$) in *every* 4D rotation direction, yet rotating $90^\circ$ into $+e_1$ yields $(B, R, \Delta\operatorname{Disp}_{\mathrm{rel}}) = (6.0, 6.0, -1.0000)$ in `B5` (Phase B1 $\Delta C = -0.9231$), vs. $(4.0, 4.0, 0.0000)$ in-plane and $(2.0, 2.0, -0.3333)$ out-of-plane ($+e_3$) in `B6`.

#### Fixtures C & D — Connected Scope & Memory Separation ([`fig3_fixture_cd_connected_and_memory.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/figures/fig3_fixture_cd_connected_and_memory.png))

- **Matched 3-regular clustering test (`|V|=6, |E|=9, k=3` everywhere):** Scope-1 focal $90^\circ$ rotation gives $\Delta L = 3.0000$ on both `Prism` ($K_3 \square K_2$) and `K_{3,3}`. Allowing 1-hop neighbors to co-refine (Scope 2) drops $\Delta L$ to **`1.9355`** on clustered `Prism` vs. **`2.2918`** on triangle-free `K_{3,3}` (because $B_1(v_0)$ in `Prism` contains an internal triangle edge and only $4$ cut edges to $V \setminus B_1(v_0)$, whereas $B_1(a_0)$ in $K_{3,3}$ has $6$ external cut edges). Allowing all unpinned vertices to co-refine (Scope 3a) drops $\Delta L \to \mathbf{0.0000}$ on every tree, flat cycle, and clique, isolating Scope-1/Scope-2 barriers as pure **event-grammar restrictions** unless external pins (`Scope 3b`) or frustration (`C3_frustrated` floor $L = 1.5000$; `C6_frustrated` floor $L = 0.8038$) are present.
- **D3 Floating vs. Bridged Hidden Substructure:** On coarse chain `c_left - focal - c_right` ($\Delta L_{\mathrm{coarse}} = 2.0$) with $m = 12$ hidden nodes at `focal`, frozen single-site resistance jumps to `14.0`, **collapses back to `2.0`** upon relaxation if the hidden $K_{12}$ only touches `focal` (cut-vertex co-rotation), and **persists at `9.0294`** (`4.3431` at $m=4$) when the hidden $K_m$ also bridges to `c_left`/`c_right`.

#### Fixtures E & F — Asymmetric Alignment & Effective Gamma ([`fig4_fixture_ef_alignment_and_gamma.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/figures/fig4_fixture_ef_alignment_and_gamma.png))

- **Fixture E:** Under symmetric interleaved refinement (`ResolvedTotalMismatchPolicy`), $K_8$ vs $K_2$ shifts `5.31°` vs `84.68°` (`15.9x` ratio; `3.03°` vs `86.97°` under reversed sequential first-mover order, and `0.0` difference under matched-order relabeling); $K_8$ vs $K_4$ ($c=2$) shifts `18.66°` vs `71.30°`; clique $K_8$ vs leaf-coupled star $S_8$ shifts `17.16°` vs `62.65°`; while counterexamples `E6` (`S10` hub shifts `47.94°` > `K5` `40.82°`), `E7` (`0.0° / 0.0°` antipodal standoff), and `E8` (`18.43°` to 3-edge $K_3$ vs `71.57°` to 1-edge $K_{12}$) delineate the exact boundaries of attractor dominance.
- **Fixture F:** Across $k_{\mathrm{full}} = 24$ partitioned into $k_{\mathrm{ret}} \in \{0, 2, 4, 6, 12, 18, 22, 24\}$, out-of-sample calibrated $\gamma_{\mathrm{eff}}^{\mathrm{tot}}$ equals $k_{\mathrm{omit}}$ to `< 1e-13` (`max |err| <= 3.55e-14`), whereas accidental inclusion of retained constraints over-predicts $\Delta L$ by up to `+23.35` (double counting). On `tilted_dispersed_12` ($\|r_{\mathrm{omit}}\| = 9.1781$, $\bar{\gamma}_{\mathrm{eff}} = 0.7648$), naïve $H = m_v(0)$ fails (`RMSE = 6.0902`), declared $H_{\mathrm{eff}} = \hat{r}_{\mathrm{omit}}$ achieves `7.11e-15` max error on $\Delta L_{\mathrm{omit}}$ but `RMSE = 0.4471` on $R_{\mathrm{omit}}$ (`2.7160` on `bipolar_zero_resultant_12`), while the second-moment tensor $M_{\mathrm{omit}}$ recovers $\sum \ell_u^2$ to `7.11e-15`.

#### Sections 14 & 15 — Phase B1 Comparison & Policy Divergence ([`fig5_phase_b1_vs_policies.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/lco_phase1_foundations/figures/fig5_phase_b1_vs_policies.png))

- **Section 14 Constructive Witnesses (`W1–W5`):** All 5 policies agree unanimously on pure restoration (`W1`), and diverge systematically on `W2` (mode dispersion collapse accepted by B1 despite $\Delta L = +2.0$), `W3` (single-edge transport flip accepted by B1 with $\Delta C = -0.00876$ despite $B = 0, R = +0.20, \Delta L = +0.20$), `W4` (degree asymmetry: B1 initiating accepts `-0.1984` and $\Delta L = -2.0$, while Complete Affected Region rejects `+1.7603`), and `W5` (memory-relation variance compromise).
- **Section 15 Matched Policy Trajectories (`468` scheduled opportunities on 16-node irregular network):**
  - On `M1` ($\gamma = 0$), relative to `phase_b1_initiating_region` (`90` accepted, final $L_T = 0.1253$, `1` negative transport), `bounded_collateral_resistance` diverges first at `step 5` (`MODE_VERTEX` on `C0`, rejecting $R = 0.1316 > 0$ despite $B = 0.4204$, trapping the system at high mismatch $L_T = 5.5230$), `complete_affected_region` and `resolved_total_mismatch_pure_rel` diverge at `step 55` (`JOINT_EDGE` on `e29_C0_L0`, where B1's `keep` comparison on `(C0, L0)` differs from full-neighborhood / extensive scoring), and `pure_mean_plus_dispersion_affected` diverges at `step 179` (`MODE_VERTEX` on `C0`, where $\Delta C_{\mathrm{init}} = -2.29\times 10^{-4} < 0$ but $\Delta C_{\mathrm{aff}} = +1.75\times 10^{-4} > 0$).
  - On `M2` (fixed memory $\gamma = 0.25$), `complete_affected_region` and `pure_mean_plus_dispersion_affected` diverge at `step 12` (`JOINT_EDGE` on `e17_R2_R3`, reaching lower final mismatch $L_T = 0.2932$ and $0.2253$ with `1` negative transport vs. B1 initiating's $L_T = 0.4205$ with `4` negative transports), and `resolved_total_mismatch_with_mem` diverges at `step 18` (`JOINT_EDGE` on `e16_R1_R2`, reaching $L_T = 0.3107$).

---

### 2.4 Architectural Implications

1. **Intensive vs. Extensive LCO Split Must Be Explicit:** Upstream `lco-core.md`'s mean-normalized score $C_v = \bar{\ell} + \operatorname{Disp}$ measures *intensive neighborhood quality*, not *extensive reconfiguration burden*. Any downstream RCF/RCMT mechanism relying on constraint-count inertia (`relational-inertia.md`, `dominance-and-alignment.md`) cannot emerge from `mean`-normalized initiating-vertex scores alone unless multiplicity weights or single-counted resolved deltas $\Delta L$ are retained.
2. **Removing the $(k+1)$ Dummy Memory Slot When Memory Is Inactive:** Treating $\ell_{\mathrm{mem}} = 0$ as an active $(k+1)$-th sample in `mean` and `Disp` introduces an unintended degree-dependent distortion ($\operatorname{Disp}_{\mathrm{comb}} = \frac{k}{(k+1)^2}\ell^2$ at $\gamma = 0$). Separating pure $k$-term relational statistics from explicit memory weighting eliminates this artifact cleanly.
3. **Variance-Equalization Side Effect of Additive `Disp`:** Adding unweighted $\operatorname{Disp}$ directly to $\bar{\ell}$ (`1:1` ratio) allows large drops in variance to override increases in mismatch ($\Delta L > 0$, even on single-edge transport flips with $B = 0, R > 0$). If dispersion is intended as a tie-breaker or secondary stabilizer rather than an incentive to degrade coherent relations to match frustrated ones, its coupling or dominance condition requires explicit constraint.
4. **Two Distinct Roles of $\gamma$:** Coarse-graining reveals that upstream's bounded $\gamma \in [0, 1]$ corresponds naturally to the **intensive directional coherence per omitted constraint** $\bar{\gamma}_{\mathrm{eff}} = \|r_{\mathrm{omit}}\|/k_{\mathrm{omit}} \in [0, 1]$, whereas reproducing extensive omitted drag requires multiplying by the **omitted constraint multiplicity** $k_{\mathrm{omit}}$ ($\gamma_{\mathrm{eff}}^{\mathrm{tot}} = k_{\mathrm{omit}} \bar{\gamma}_{\mathrm{eff}} = \|r_{\mathrm{omit}}\|$) and anchoring $H_{\mathrm{eff}}$ to the bridged unresolved resultant rather than an arbitrary past mode.

---

### 2.5 Unresolved Questions & Explicit Answers to the Ten Mandatory Questions (Section 18)

1. **Does resolved relational resistance increase with constraint count?**  
   **Yes in extensive resolved mismatch ($\Delta L = k(1-\cos\theta)$), and No in mean-normalized LCO scores ($\Delta\bar{L} = 1-\cos\theta$; $\Delta C_{\mathrm{B1}} \to 1-\cos\theta$ initiating and $\to 2(1-\cos\theta)$ on $k$-regular affected regions).** Moreover, even extensive scaling holds only relative to anchored or mutually cross-linked constraints; free unanchored neighbors co-rotate with $\Delta L = 0$.
2. **Under what conditions does existing coherence increase resistance?**  
   When the transported neighbor resultant $\|r_v\|$ is large **and** the proposed change moves $m_v$ away from $\hat{r}_v$ ($\Delta L = -\langle m'_v - m_v, r_v\rangle > 0$), **and** neighbors cannot freely co-rotate to absorb the change. Lower initial mean mismatch does *not* guarantee greater collateral resistance $R$ in every direction (`B4` has higher $R = 9.0$ at $90^\circ$ than `B3`'s $R = 6.87$ despite identical $\bar{\ell}_0 = 0.50$).
3. **How much resistance depends on boundary conditions or restricted event grammar?**  
   **Substantially:** on every finite tree, flat cycle, and clique with free boundaries, expanding atomic event scope from 1 vertex to the connected component reduces equilibrium resistance from $k(1-\cos\theta)$ to **zero** (`0.0`). Nonzero multi-site equilibrium resistance arises strictly from (a) external boundary pins (decaying as $\sim \theta^2 / (2 L_{\mathrm{edges}})$ along chains), (b) internal cycle frustration ($\prod (-1)^{a_e} = -1$), or (c) restricted local event radius ($r < \operatorname{diam}(G)$).
4. **Can structural memory emerge without historical anchors?**  
   **Partially—for local perturbations only.** Whenever $k \ge 3$ neighbors share mutual cross-links (cliques/clusters), resolved constraints strictly restore single-vertex perturbations ($R=0, \Delta L < 0$) and penalize neighbor contagion ($\Delta L > 0$). However, structural memory is invariant under global $O(d)$ rotations ($\Delta L = 0$) and fails on degree-1 tree leaves ($R = 0$).
5. **What information does explicit historical memory add?**  
   Explicit anchors $H_v$ retain **frame-orientation provenance across histories** even when current modes and transports are bit-for-bit identical (`Fixture D2`), breaking global rotational indifference and resisting collective drift of isolated components.
6. **Can asymmetric relational resistance produce preferential alignment?**  
   **Yes when internal cross-linking and interface coupling support it** (e.g., $K_8$ vs $K_2$ shifts `5.31°` vs `84.68°`), **but resistance alone is neither necessary nor sufficient for attractor dominance**, failing under tree-leaf compliance (`E6`), single-edge interface bottlenecks (`E8`), and antipodal $\phi = 180^\circ$ standoffs (`E7`).
7. **What information is lost through neighborhood averaging?**  
   Arithmetic averaging (`mean`) discards **constraint count $k$**, distorts multi-vertex affected sums by weighting degree-1 leaves $(k+1)^{-1} = 1/2$ far more heavily than high-degree hubs (`W4`), dilutes explicit memory as $\gamma/(k+1)$, and (under `lco-core.md`'s $(k+1)$-slot rule) injects artificial dispersion $\frac{k}{(k+1)^2}\ell^2$ at $\gamma = 0$.Meanwhile, collapsing neighbors to $r_v$ preserves $\Delta L$ but discards dispersion ($M_v$), collateral split $(B, R)$, and transport-flip curability.
8. **Can a coarse gamma reproduce the resistance of omitted constraints?**  
   **Yes, exactly ($\max|\text{err}| < 3.6\times 10^{-14}$), for net mismatch $\Delta L_{\mathrm{omit}}$ against *fixed* (or rigidly bridged) omitted constraints**, provided $H_{\mathrm{eff}} = r_{\mathrm{omit}}/\|r_{\mathrm{omit}}\|$, $\gamma_{\mathrm{eff}}^{\mathrm{tot}} = \|r_{\mathrm{omit}}\|$ (unbounded above $1$), and retained coarse constraints are strictly excluded from calibration to prevent double counting.
9. **When is scalar gamma insufficient?**  
   Scalar $\gamma_{\mathrm{eff}}(1 - \langle H_{\mathrm{eff}}, m\rangle)$ fails in four verified cases: (1) predicting collateral resistance $R_{\mathrm{omit}}$ or quadratic dispersion $\operatorname{Disp}$ on dispersed/zero-resultant omitted sets (requires rank-2 tensor $M_{\mathrm{omit}}$); (2) large-angle perturbations of compliant omitted chains ($4\sin^2(\theta/4) \ne 2c\sin^2(\theta/2)$, `5.78` error at $180^\circ$); (3) anisotropically tethered omitted branches (`0.0798` directional gap despite axial $r_{\mathrm{omit}}$); and (4) floating unbridged hidden clusters whose relaxed drag vanishes (`D3`).
10. **Which aspects of LCO remain operationally undefined?**  
    (a) Canonical choice between initiating-site, complete-affected-region, and single-counted extensive $\Delta L$ evaluation; (b) role and relative weight of $\operatorname{Disp}$ when $\Delta\operatorname{Disp} < 0$ conflicts with $\Delta L > 0$; (c) architectural bridge reconciling `temporal-interface`'s sealed $\gamma \in [0, 1]$ firewall with coarse-grained multiplicity $k_{\mathrm{omit}}$; (d) anchor update dynamics vs. explicit multi-scale resolution; and (e) all five operational components required for coherence-dependent relational capacity/recruitment (`OPERATIONAL_ASSUMPTIONS_AND_BOUNDARIES.md` §3).

---

## 3. Recommended Next Implementation Questions (Phase 2 Candidates)

Before returning to full 600-cell or topological carrier simulations, Phase 1 isolates four crisp, bounded questions for Phase 2:

1. **Dispersion Guardrail vs. Additive `Disp`:** Should LCO acceptance treat pure mismatch descent ($\Delta L < 0$ or $\Delta \bar{\ell} < 0$) as a **necessary primary gate** with $\operatorname{Disp}$ acting only as a secondary regularizer/tie-breaker, thereby eliminating the paradoxical acceptance of mismatch-worsening moves (`W2`, `W3`) while retaining outlier stabilization?
2. **Multiplicity-Explicit Coarse Memory $(\bar{\gamma}_{\mathrm{eff}}, k_{\mathrm{omit}}, H_{\mathrm{eff}})$:** Should `lco-memory.md`'s single-slot $\gamma \in [0,1]$ be paired in coarse-grained evaluations with an explicit **unresolved constraint count $k_{\mathrm{omit}} \in \mathbb{Z}_{\ge 0}$** so that intensive $\bar{\gamma}_{\mathrm{eff}} \in [0,1]$ obeys upstream bounds while extensive burden $k_{\mathrm{omit}}\bar{\gamma}_{\mathrm{eff}}(1 - \langle H_{\mathrm{eff}}, m\rangle)$ scales consistently across resolutions without $(k_{\mathrm{ret}}+1)$ denominator distortion?
3. **Second-Moment Tensor Surrogate $M_{\mathrm{omit}}$:** Where coarse evaluations must preserve dispersion and anisotropic resistance across balanced/opposing unresolved modes ($r_{\mathrm{omit}} \approx 0$), should coarse memory store a symmetric positive-semidefinite $d \times d$ second-moment summary $\Sigma_{\mathrm{omit}}$ alongside $r_{\mathrm{omit}}$?
4. **Minimal Wedge-Local Capacity & Elimination Prototype:** Using the five missing definitions identified in `OPERATIONAL_ASSUMPTIONS_AND_BOUNDARIES.md` §3 (2-hop path-transport initialization $U_{vw}U_{wu}$, bilateral capacity slack, and non-Markovian elimination thresholds), can coherence-dependent density differences emerge on minimal 6–16 node non-geometric graphs without global optimizers?
