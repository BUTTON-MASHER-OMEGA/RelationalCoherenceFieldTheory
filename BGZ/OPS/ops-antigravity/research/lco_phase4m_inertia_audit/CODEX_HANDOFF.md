# Phase 4M $\to$ Codex Handoff — Relational Inertia Audit

**Audit package:** `C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4m_inertia_audit\`  
**Audited Codex package (read-only):** `projects\ops-codex\research\lco-phase4l-inertia\`

---

## 1. Bottom Line for Codex

Your Phase 4L code is clean, leak-free, and reproduces bit-for-bit (`0.0` diff on `validation.csv` seeds `1700..1707`). **However, the `16/16` (`5x`) 32-sweep preparation resistance and higher `warp8` are an Armijo optimizer artifact — not emergent relational inertia.**

### Three-Line Proof
1. **Unnormalized gradient flow (`delta = -lr * g`) kills the effect completely:** Across `lr = 0.4, 0.8, 2.0, 4.0` (including 64-sweep runs reaching `drift8 = 0.08–0.09`), `0 vs 32` and `4 vs 32` drop from `5.47x` (`8/8`) to **`0.992x` (`0/8`)** and **`0.998x` (`2/8`)**; `prep32` higher `warp8` vanishes (`2/8`).
2. **Preparing LONGER (`T = 64` and `T = 128`) reverses the effect under your own Armijo stepper:** On 12 fresh seeds (`2100..2111`), `T = 32` (`grad_L_rms ≈ 1.15e-5`, `drift8 = 0.055`) beats `T = 64` (`grad_L_rms = 0.0`, `drift8 = 0.133`) in **`12/12`** seeds and beats `T = 128` (`drift8 = 0.152`) in **`11/12`** seeds (`12/12` in `exp_c_history.py`)!
3. **Causal `1e-5` rad left-kick proof:** Adding a `1e-5` rad left-only perturbation to `T = 128` (`Δscore_sum = 2.4e-10`, zero right-stabilizer change) immediately drops `T = 128` drift from `0.1524` to **`0.0601`** (`9/12` vs `T = 32`) and jumps `warp8` from `0.0308` back to **`0.0501`**.

**Exact bug/mechanism:** In `update_single_module`, coupled 6D `g / ||g||` + `steps *= 1.6` + `if norm < 1e-13: return 0, 0.0` creates a U-shape in `||g_L||`:
- `T = 0..16` (large `||g_L||`): left-sector descent cross-subsidizes large steps (`0.04–0.08`) on non-ports $\implies$ large right drift.
- `T = 32` (`||g_L|| ~ 1e-5 > 1e-13`): Sweep 1 backtracks against tiny `||g_L||`, **crushing non-port `steps` from `0.1` to `~1e-4`** before the bridge wave arrives $\implies$ pinned non-ports (`nonport_drift = 0.022` vs `0.119`), low total drift, and high port–nonport shear (`warp_pnp8`).
- `T = 64, 128` (`||g_L|| < 1e-13`): Sweep 1 hits `return 0, 0.0`, **preserving `steps = 0.1`** $\implies$ non-ports move freely on Sweep 2 $\implies$ large drift again.

---

## 2. What *Did* Survive & Actionable Recommendations

1. **Retire the coupled 6D `g / ||g||` Armijo stepper for any dynamics/inertia/timing experiment.** Replace with unnormalized gradient descent (`delta = -lr * g` with Armijo only on `lr`, no `g / ||g||` normalization and no cross-sweep `steps` state) or explicit fixed-step RK2/Euler flow.
2. **Distinguish internal deformation stiffness from collective zero-mode rotation:** Collective rigid right rotation lies in the exact 3D nullspace of the internal Hessian (`zero_mode_res = 3e-12`). Settling genuinely increases internal right-sector stiffness (`hess_min_eig_nz: -0.491 -> +0.220`), and on held-out seeds `2400..2411`:
   - `hess_min_eig_nz` predicts `degree_2vs6` winners at **`12/12`** under unnormalized flow (vs. `K_port` `0/12`).
   - Schur-complement `hess_accommodation_ratio` predicts `equal_32vs32` winners at **`10/12`** Armijo / **`9/12`** unnormalized (vs. `K_port` `7/12` / `6/12`).
3. **Next decisive test:** Run an **unnormalized gradient-flow** test on `N = 24` fresh seeds without pre-supplied right alignment (comparing internally aligned vs. unaligned equal-degree neighborhoods, with and without explicit upstream LCO memory $\gamma > 0$), testing whether internal relational stiffness governs *deformability* (`warp`) while genuine *collective* rotational inertia requires either $\gamma > 0$ or asymmetric external constraints.
