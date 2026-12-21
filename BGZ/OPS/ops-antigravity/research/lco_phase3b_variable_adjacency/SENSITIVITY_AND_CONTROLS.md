# Phase 3B Policy, Bank, Capacity, and Threshold Sensitivity Controls (`SENSITIVITY_AND_CONTROLS.md`)

All values below come directly from `results/controls_and_sensitivity.json`.

---

## 1. Decision 1 & Decision 2 — Policy Continuations, Coarse Locking, & Two-Write `D1` Decomposition (`12` Matched Conditions)

| Experimental Arm | Post-Form $|E|$ | Stage-I Births / Elims | `R1` vs `R2` Divergences | Two-Write Accepts | True `D1`-Irreducible Accepts | Coherence–Degree $r$ | `Live_Driven` Retention (`P12`) | `Live_Driven` Pen. Mismatch (`P12`) | `Live_Driven` Gram RMS (`P12`) | `Twin_InitFixed` Mismatch (`P12`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`R2_B_default` (Baseline)** | 32.75 | 15.00 / 1.25 | 0 | 0 | 0 | `+0.3947` | `1.0000` | `0.002874` | `0.029055` | `0.008415` |
| **`R1_continuation` (`B_default`)** | 32.75 | 15.00 / 1.25 | 0 | 0 | 0 | `+0.3947` | `1.0000` | `0.002874` | `0.029055` | `0.008415` |
| **`R2_plus_BirthR2Gate`** | 29.08 | 11.33 / 1.25 | 0 | 0 | 0 | `+0.3603` | `1.0000` | `0.002388` | `0.031193` | `0.008415` |
| **`B_coarse_locking_control`** | 34.25 | 15.25 / 0.00 | 0 | 0 | 0 | `+0.0646` | `1.0000` | `0.002156` | `0.003887` | `0.003596` |
| **`B_two_write_d1_arm` (`R2`)** | 34.17 | 15.17 / 0.00 | **2,393** | **2,682** | **`503` (`18.8%`)** | `+0.2458` | `1.0000` | `0.000580` | `0.001838` | `0.001426` |
| **`R1_two_write_continuation`** | 34.00 | 15.00 / 0.00 | **1,649** | **4,572** | **`1,962` (`42.9%`)** | `+0.1521` | `1.0000` | `0.000404` | `0.001485` | `0.001054` |

### Key Diagnostic Takeaways
1. **Why `R1` and `R2` Coincide on Single-Mode Moves yet Diverge Massively on Two-Vertex Writes:**
   - For any single-mode write on vertex $v$, $V_{\mathrm{nat}} = \{v\}$ is a singleton, so $\sum_{V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}} < -\tau$ (`R1`) and Pareto veto (`R2`) coincide identically.
   - Once two-participant writes (`B_two_write`) are active (`|V_nat| = 2`), `R1` and `R2` diverge **`2,393` times** across the `12` matched `R2` runs (`12 / 12` trajectories diverge). Under `R1`, one vertex's gain subsidizes its partner's local worsening, inflating two-write accepts by **`+70.5%`** (`4,572` vs `2,682`) and doubling internal Gram distortion under `adaptive_ema` (`0.002206` vs `0.001074` on `sparse_tight`, and `0.005434` vs `0.002259` on `sparse_loose`).
2. **Sequential Constituent Decomposition (`A -> B` and `B -> A` with EMA Anchor Updates):**
   - Out of `2,682` connected two-write moves accepted under `R2`, **`2,179` (`81.25%`) are reducible**—either $A \to B$ or $B \to A$ completes both constituent steps (including post-step-1 EMA anchor updates) to a certified frame-equivalent state. Only **`503` (`18.75%`)** are genuinely `D1_irreducible` barriers relative to the constituent bank.
3. **Resting Coarse-Proposal-Bank Quantization Locking (`resting_coarse_locking_verification`):**
   - Relaxing the `12` initial conditions under `B_coarse` (`NEIGHBOR_MIX` $\alpha \in \{0.50, 1.0\}$ only) until `0` coarse moves remain strictly admissible arrests **`7 / 12` (`58.3%`)** runs in quantized local traps where **`10` to `42` strictly admissible moves in `B_default`** remain immediately open.

---

## 2. Decision 4 — Independent Slot Capacity, Anchor Orientation, & $\gamma$ Sweep (`sparse_start`, `loose_modes`)

### 2A. Slot-Capacity Budget Regimes (`n = 8` Runs per Regime; Assigned Independently of Modes & $\gamma$)

| Capacity Regime | Slot Budget $\kappa(v)$ | Post-Form $|E|$ | Stage-I Births / Elims | Wedge Exhausted Frac. | Conditional Coherence–Degree $r$ | `Live_Driven` Pen. Mismatch (`P12`) | `Live_Driven` Gram RMS (`P12`) | `Twin_InitFixed` Mismatch (`P12`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`tight_cap`** | `4` | `17.00` | `5.50 / 2.50` | `0.75` | **`+0.0020`** | `0.011719` | `0.076973` | `0.012733` |
| **`moderate_cap` (Default)** | `6` | `28.00` | `16.50 / 2.50` | `0.00` | **`+0.4050`** | `0.005638` | `0.057404` | `0.012278` |
| **`ample_cap`** | `8` | `37.75` | `26.25 / 2.50` | `0.00` | **`+0.5173`** | `0.004475` | `0.058859` | `0.012278` |
| **`heterogeneous_independent`** | `Uniform{4..7}` | `25.50` | `14.00 / 2.50` | `0.00` | **`+0.0582`** | `0.010122` | `0.075318` | `0.012278` |

**Conditional Nature of Coherence–Degree Association:** Because slot capacities $\kappa(v)$ are assigned independently of mode alignment, positive correlation between vertex degree and local coherence appears **only** when spare capacity allows coherent wedges to accumulate (`r = +0.4050` at $\kappa=6$, `+0.5173` at $\kappa=8$); capping slots tightly (`r = +0.0020`) or assigning random vertex caps (`heterogeneous_independent`, `r = +0.0582`) suppresses the association almost completely.

### 2B. Anchor Orientation & Memory Weight $\gamma \in \{0.0, 0.4, 0.8\}$ (`moderate_cap`)

| Memory / Anchor Regime | $\gamma = 0.0$ `Live_Driven` / `Twin_Fixed` $\ell_{\mathrm{pen}}$ | $\gamma = 0.4$ `Live_Driven` / `Twin_Fixed` $\ell_{\mathrm{pen}}$ | $\gamma = 0.8$ `Live_Driven` / `Twin_Fixed` $\ell_{\mathrm{pen}}$ | $\gamma = 0.8$ `Live_Driven` Gram RMS |
| :--- | :---: | :---: | :---: | :---: |
| **`fixed_aligned`** ($\eta = 0$) | `0.003389 / 0.007699` | `0.008358 / 0.013334` | `0.015432 / 0.026786` | `0.051925` |
| **`fixed_independent_random`** ($\eta = 0$) | `0.003389 / 0.007699` | `0.007230 / 0.022069` | **`0.027057 / 0.068520`** | `0.069664` |
| **`adaptive_ema`** ($\eta = 0.25$) | `0.003389 / 0.007699` | **`0.003576 / 0.006008`** | **`0.003728 / 0.007376`** | `0.059371` |

---

## 3. Decision 3 — Threshold, Persistence, Rebirth, Opportunity-Order, & Attrition Stress Sensitivity (`n = 4` Matched Runs per Bracket)

| Bracket Condition | Post-Form $|E|$ | Stage-I Births / Elims | Exhausted Frac. | Reg. Edge Retention (`P12`) | Loss-Penalized Mismatch (`P12`) | Unpenalized Live Mismatch (`P12`) | `Frozen_PostForm` Mismatch (`P12`) | `Twin_InitFixed` Mismatch (`P12`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `theta_birth=0.15` | 31.75 | 15.75 / 3.00 | 0.25 | `1.0000` | `0.004891` | `0.005331` | `0.004990` | `0.011527` |
| **`theta_birth=0.25_baseline`** | **32.00** | **16.00 / 3.00** | **0.00** | **`1.0000`** | **`0.003559`** | **`0.004186`** | **`0.005218`** | **`0.011527`** |
| `theta_birth=0.40` | 33.75 | 17.75 / 3.00 | 0.00 | `1.0000` | `0.006056` | `0.006292` | `0.006060` | `0.011527` |
| `theta_elim=0.55` | 30.25 | 18.00 / 6.75 | 0.25 | `1.0000` | `0.007190` | `0.008111` | `0.007455` | `0.011527` |
| `theta_elim=1.00` | 35.50 | 16.50 / 0.00 | 0.25 | `1.0000` | `0.003511` | `0.003682` | `0.003767` | `0.011527` |
| `k_persist=1` | 25.25 | 13.75 / 7.50 | 0.50 | `1.0000` | `0.002238` | `0.002891` | `0.002105` | `0.012243` |
| `k_persist=3` | 35.00 | 16.75 / 0.75 | 0.25 | `1.0000` | `0.003239` | `0.003334` | `0.002956` | `0.011527` |
| `forbid_rebirth=False_allow` | 33.50 | 17.50 / 3.00 | 0.00 | `1.0000` | `0.003187` | `0.004177` | `0.004597` | `0.011527` |
| `schedule_order=reversed` | 34.75 | 19.50 / 3.75 | 0.25 | `1.0000` | `0.004474` | `0.004684` | `0.005072` | `0.010867` |
| **`attrition_dissolution_stress`** | **17.50** | **8.50 / 10.00** | **1.00** | **`0.9603`** | **`0.041601`** | **`0.035844`** | `0.036109` | `0.074155` |

In `attrition_dissolution_stress` ($\theta_{\mathrm{birth}}=0.05, \theta_{\mathrm{elim}}=0.18, K_{\mathrm{persist}}=1$, independent random fixed anchors $\gamma=0.90$, `tight_cap`), eliminations outpace births (`10.0` vs `8.5`), `100%` of runs exhaust open-wedge candidates, rotational driving severs registered edges (`retention = 0.9603`), and the explicit lost-edge denominator prevents survivor bias (`loss_penalized = 0.041601` vs unpenalized `live_mean = 0.035844`).
