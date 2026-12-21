# Phase 4M — Negative Results and Falsifications

This document records every hypothesis that failed adversarial testing in Phase 4M.

---

## 1. Falsification of Emergent Preparation Inertia Under Unnormalized Gradient Flow
- **Hypothesis tested:** 32 sweeps of isolated preparation creates genuine relational resistance to collective right-sector reorientation (`0 vs 32` and `4 vs 32`).
- **Negative result:** Replacing Codex's coupled 6D normalized-gradient Armijo stepper (`direction = g / ||g||`, `steps *= 1.6`) with unnormalized gradient descent (`delta = -lr * g`, no step-size adaptation) on the **exact same prepared configurations** completely eliminated the resistance effect across all tested learning rates and horizons (`lr = 0.4, 0.8, 2.0, 4.0`, 8 sweeps and 64 sweeps):
  - `lr = 0.8`, 64 sweeps (`drift ~ 0.08–0.09`): `0 vs 32` ratio = **`0.992x`** (`0/8` wins), `4 vs 32` ratio = **`0.998x`** (`2/8` wins).
  - Investigation B (`seeds 2100..2111`, `lr = 2.0`): across all 8 preparation durations `0, 1, 4, 8, 16, 32, 64, 128`, unnormalized `drift8` stayed flat (`0.021–0.028`, wins `3/12`–`7/12`, Spearman $\rho = -0.066$ with `grad_L_rms`).

## 2. Falsification of Monotonic Preparation Resistance Under Codex's Own Armijo Stepper (`T = 64` & `T = 128`)
- **Hypothesis tested:** More isolated preparation sweeps yield equal or greater resistance to reconfiguration.
- **Negative result:** Under Codex's exact Armijo stepper, resistance **reverses catastrophically** past 32 sweeps:
  - `T = 64` (`grad_L_rms = 0.0`): median `drift8 = 0.1334` vs `T = 32`'s `0.0541` (`T = 64` loses **`12/12`** seeds to `T = 32`!).
  - `T = 128` (`grad_L_rms = 0.0`): median `drift8 = 0.1524` vs `T = 32`'s `0.0548` (`T = 128` loses **`11/12`** seeds in Investigation B and **`12/12`** in Investigation C!).
  - **Causal proof:** Adding a microscopic `1e-5` rad left-only perturbation to `T = 128` (`Δscore_sum < 2.5e-10`, zero right-stabilizer change) immediately restored resistance (`drift8: 0.1524 -> 0.0601`, `9/12` vs `T = 32`; `warp8: 0.0308 -> 0.0501`). The Phase 4L effect is a U-shaped artifact of `if norm < 1e-13:` skipping Sweep-1 Armijo step-crushing at `T >= 64` while `T = 32` (`||g_L|| ~ 1e-5`) triggers it.

## 3. Falsification of Irreducible History Dependence
- **Hypothesis tested:** Distinct preparation paths (`gradual_comp`, `abrupt_comp`, `perturb_recover`, `prior_partner`) produce history-dependent resistance beyond current configuration.
- **Negative result:** Once `grad_L_rms` landed in the same `4e-6 .. 2.4e-5` band (`iso_32`, `gradual_comp`, `abrupt_comp`, `prior_partner`), all four histories had indistinguishable Armijo resistance (`5/12`–`7/12` vs `iso_32`, median drift `0.056–0.072`), and under unnormalized flow all 6 histories (including `iso_128` and `perturb_recover`) were indistinguishable (`5/12`–`8/12`, median drift `0.026–0.032`). The apparent $\Delta R^2$ of history dummies in linear regression was entirely the `norm < 1e-13` cliff at `iso_128`.

## 4. Failure of Nonlinear Port-Perturbation Probes & Bare Local Curvature `K_port`
- **Hypothesis tested:** A standardized 0.08-rad port turn + 8-sweep relaxation probe (`probe_nonport_drift`, `probe_port_residual`, `probe_total_shift`) or local curvature `K_port` would predict held-out displacement winners across regimes.
- **Negative result:** On held-out seeds `2400..2411`, all three nonlinear probe metrics performed at or below chance on `equal_32vs32` (`5/12` Armijo, `2/12` unnormalized) and `degree_2vs6` (`5/12`–`6/12` Armijo, `2/12`–`3/12` unnormalized). Bare local curvature `K_port` inverted completely on `degree_2vs6` (`4/12` Armijo, **`0/12` unnormalized**, $\rho = +0.652$) due to per-neighbor score normalization.

## 5. Failure of Full Mutual Directional Adoption Over 8-Sweep Contact
- **Hypothesis tested:** Resistant (`prep32`) sides establish full mutual directional alignment (both sides nearer `prep32`'s initial reference, Phase 4J criterion).
- **Negative result:** Even under Armijo where `prep32` pulled its partner `~30%` of the way (`11/12` relative pull advantage), strict mutual adoption occurred in only `1/24` (`0 vs 32`) and `4/24` (`4 vs 32`) trials at `t = 32`; under unnormalized gradient flow, even relative partner pull vanished (`5/12` in `0 vs 32`, `7/12` in `4 vs 32`).
