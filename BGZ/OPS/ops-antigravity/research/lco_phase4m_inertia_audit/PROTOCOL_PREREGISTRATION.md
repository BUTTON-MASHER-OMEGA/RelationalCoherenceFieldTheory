# Phase 4M — Pre-Registered Experimental Protocol

**Status:** Sealed after Implementation Audit (Investigation A) and prior to executing Investigations B–F on fresh held-out seeds.  
**Working directory:** `C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4m_inertia_audit\`  
**Compute policy:** Single CPU thread (`MKL=1`, `OpenMP=1`), 16-module neighborhoods (`2 x 8` degree-4 rings, 2 bridges at ports `0, 4`), 8 contact sweeps + 24 isolated recovery sweeps, reversed roles averaged per seed, exact disconnected twins with identical update orders and `steps[:] = 0.1` branch resets.

---

## 1. Fresh Seed Partitions (Zero Overlap with Codex `1600..1623` / `1700..1715`)

- **Investigation B (Preparation vs. Ordinary Relaxation):** 12 fresh paired seeds `2100..2111` (reusing isolated trajectory prefixes across preparation durations $T \in \{0, 1, 4, 8, 16, 32, 64, 128\}$).
- **Investigation C (History Dependence at Matched Present-State Coherence):** 12 fresh paired seeds `2200..2211` across 6 distinct preparation histories reaching comparable pre-contact residual gradient / internal score.
- **Investigations D, E & F (Dominance, Candidate Inertia Predictors & Internal Accommodation):**
  - Training/discovery set: 12 fresh seeds `2300..2311` (equal-prep `32 vs 32`, mixed-prep `4 vs 32`, and `16 vs 128` for equal-settled late regime).
  - Strictly held-out evaluation set: 12 fresh seeds `2400..2411` for out-of-sample evaluation of all candidate relational inertia predictors against simple baselines (`grad_L_rms`, `K_port`, preparation duration $T$, connectivity).

---

## 2. Specific Hypotheses, Controls, and Decision Rules

### Investigation B — Preparation Duration vs. Ordinary Relaxation (`exp_b_relaxation.py`)
- **Sweep grid:** $T \in \{0, 1, 4, 8, 16, 32, 64, 128\}$ paired against a fixed reference $T_{\text{ref}} = 32$ (both roles swapped and averaged per seed) under **both** Phase 4L Armijo (`reset 0.1`) and unnormalized gradient flow (`lr = 2.0`, 8 sweeps).
- **Pre-contact observables recorded at each $T$:** `score_sum`, `mismatch_mean`, `dispersion_mean`, `grad_L_rms`, `grad_L_ports`, `K_port`, `hess_min_eig_nz`, `hess_eff_port_rel_stiff`, `edge_angle_mean`, and mean accepted isolated step size on the last sweep.
- **Relaxation-matched control:** Directly compare **`32 vs 64`** and **`32 vs 128`** (where both sides are already near left-sector stationarity, `grad_L_rms < 1e-3`, `K_port ≈ 0.305`) AND test partial correlation / linear regression of `log(drift8)` on preparation duration $T$ after controlling for `log(grad_L_rms)` and `K_port`.
- **Decision rule:** If `drift8(T)` saturates as soon as `grad_L_rms` plateaus (and `32 vs 128` shows no consistent advantage beyond residual `grad_L_rms` differences, or vanishes once `grad_L_rms` is matched), then apparent preparation resistance is **ordinary relaxation mediated by the Armijo `||g_L||` cross-subsidy**, not elapsed-time accumulation.

### Investigation C — History Dependence (`exp_c_history.py`)
Construct 6 preparation histories on each of 12 fresh seeds (`2200..2211`), each followed by identical 8-sweep contact (reversed roles vs. a common 32-sweep isolated partner, plus direct pairwise comparison of histories matched in `grad_L_rms` and `score_sum`):
1. `iso_32`: 32 sweeps ordinary isolated relaxation (baseline).
2. `iso_128`: 128 sweeps deep isolated relaxation.
3. `gradual_comp`: 16-sweep gradual contact-degree ramp (`deg 4 -> 6 -> 4` via temporary internal chord edges) + 16 sweeps isolated settling at `deg 4`.
4. `abrupt_comp`: 8-sweep abrupt `deg 6` pulse + 24 sweeps isolated settling at `deg 4`.
5. `perturb_recover`: 16 isolated sweeps + 3 repeated random `0.15`-radian left-sector perturbations each followed by 12 isolated recovery sweeps (total 52 sweeps).
6. `prior_partner`: 16 isolated sweeps + 8-sweep encounter with an incompatible random third 8-module partner + 24 sweeps isolated recovery.
- **Markov determinism check:** Because `roll_armijo` with reset `steps[:] = 0.1` is strictly Markovian in the orientation state `p`, any difference between histories MUST be carried by differences in `p` (current configuration / residual relaxation), unless an explicit extra state variable is retained. We test whether history labels add significant variance ($p < 0.05$, nested F-test / permutation test) in predicting `drift8` after controlling for measured pre-contact observables (`grad_L_rms`, `score_sum`, `K_port`, `hess_min_eig_nz`, `r_warp`).

### Investigation D — Dominance & Resistance (`exp_d_dominance_accommodation.py`)
On 12 fresh seeds (`2300..2311`) under `0 vs 32`, `4 vs 32`, and `32 vs 32` (both Armijo and unnormalized flow, reversed roles):
- Measure separately: **self-displacement** (`drift8`, `drift32`), **partner displacement**, **directional alignment toward partner's initial reference** (`nearer_self_ref`: whether the partner moves closer to our initial $r_{\text{side}}$ than we move to theirs, and signed fractional shift toward self reference!), **internal distortion** (`warp8`, `warp_port_nonport`, `warp_nonport_only`, `geom8`), **recovery time** (sweeps after separation until `warp < 1e-4`), **boundary mismatch** (mean cross-bridge overlap during contact), and **accumulated adjustment** (`motion`).
- **Decision rule:** Resistance predicts directional dominance only if the less-displaced side also pulls its partner closer to its own initial reference in $\ge 10/12$ seeds ($p < 0.05$ exact sign test) across matched and reversed roles.

### Investigation E — Candidate Relational Inertia Predictors (`exp_e_predictors.py`)
Evaluate on strictly held-out environments (`2400..2411`, 12 fresh seeds; plus cross-validated across `2300..2311` $\to$ `2400..2411`) in **both** mixed-stage (`4 vs 32`, `8 vs 32`) and equal-stage (`32 vs 32`) comparisons:
- **Baselines:** `grad_L_rms` (residual internal left gradient), `K_port` (Phase 4L local curvature), `prep_duration` $T$, `score_sum`.
- **New relational candidates (zero fitted memory weights):**
  1. `hess_min_eig_nz`: smallest non-zero right-sector Hessian eigenvalue (softest collective internal deformation mode after removing rigid zero modes).
  2. `hess_eff_port_rel_stiff`: Schur-complement effective port stiffness after allowing all 6 non-port modules to accommodate.
  3. `hess_accommodation_ratio`: ratio of effective relaxed port stiffness to bare local port stiffness.
  4. `relaxed_probe_susceptibility`: actual right-sector displacement of the **6 non-port modules** after a standardized `0.08`-radian right turn of ports `0, 4` followed by 8 isolated relaxation sweeps (measures real nonlinear propagation & accommodation under the actual update rule!).
  5. `port_to_nonport_step_ratio`: predicted ratio of port vs. non-port residual gradient magnitude (`grad_L_ports / (grad_L_nonports + 1e-6)`).
- **Metric:** Pairwise winner accuracy (`hits / 12` seeds, exact binomial 95% CI) and Spearman rank correlation $\rho$ with `drift8` on held-out seeds `2400..2411`.

### Investigation F — Internal Accommodation (`exp_d_dominance_accommodation.py`)
Decompose sweep-by-sweep (`t = 1..8` of contact, plus recovery `t = 9..32`):
- Collective orientation drift (`drift_mean`) vs. port drift (`port_drift`) vs. non-port drift (`nonport_drift`).
- Internal right-stabilizer disagreement split into `warp_port_nonport` vs. `warp_nonport_only`.
- Accepted step sizes `a_port(t)` vs. `a_nonport(t)` and left/right gradient norms `||g_L(t)||` vs. `||g_R(t)||`.
- Directly test whether higher `warp8` on the prepared side is **local port-to-nonport shear caused by Armijo non-port pinning** vs. genuine distributed internal accommodation.
