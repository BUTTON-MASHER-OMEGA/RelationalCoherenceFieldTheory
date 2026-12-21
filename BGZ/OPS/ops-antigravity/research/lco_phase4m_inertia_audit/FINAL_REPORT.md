# Phase 4M — Final Report: Independent Relational Inertia Audit

**Directory:** `C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4m_inertia_audit\`  
**Upstream & Codex directories audited (read-only):** `rcf/core/S∞.RCF.Invariants.v1.1.md`, `rcf/core/relational-constraints/{relational-inertia,dominance-and-alignment,persistence,non-markovian-admissibility}.md`, `rcf/modules/{lco,gco}/*`, `projects/ops-codex/research/lco-phase4{i,j,k,l}-*`.  
**Compute:** `C:\Users\blaur\anaconda3\envs\glyphnet\python.exe`, single CPU thread (`MKL=1`, `OpenMP=1`).  
**Verification:** [verify_and_plot.py](verify_and_plot.py) $\to$ [verification_report.json](verification_report.json) (`status: PASS`).

---

## 1. Executive Summary

Codex's Phase 4L numerical observation **independently reproduces bit-for-bit** (`0.0` validation diff on seeds `1700..1707`, `8/8` wins for `0 vs 32` and `4 vs 32`), **but its interpretation as emergent preparation-driven relational inertia is falsified**.

The `5x` resistance advantage of 32-sweep prepared neighborhoods — and their paradoxical higher internal right-stabilizer disagreement (`warp8`) — is a **non-monotonic U-shaped numerical artifact** of the inherited Phase 4E/4L normalized-gradient Armijo backtracking stepper (`direction = g / ||g||`, `steps *= 1.6`, early return `if norm < 1e-13`):

1. **Unsettled sides (`T = 0..16`, $\|g_L\| \sim 10^{-4}$–$10^{-2}$):** Large unresolved left-sector gradients pay for Armijo acceptance on the 6 non-port modules at large step sizes (`0.04–0.08`), dragging their right-sector components along for a free ride (`drift8 = 0.14–0.17`).
2. **Goldilocks sides (`T = 32`, $\|g_L\| \approx 1.15\times 10^{-5} > 10^{-13}$):** On Sweep 1 of contact, before the bridge torque reaches non-ports, tiny residual $\|g_L\|$ triggers Armijo backtracking and **crushes non-port step sizes from `0.1` down to `~1e-4`**, pinning the 6 non-ports for the rest of the 8-sweep encounter (`drift8 = 0.055`, high port–nonport shear `warp8 = 0.050`).
3. **Fully converged sides (`T = 64, 128`, $\|g_L\| < 10^{-13}$):** The `if norm < 1e-13: return 0, 0.0` guard **skips** Sweep-1 backtracking, leaving `steps = 0.1` intact; when the bridge wave arrives on Sweep 2, non-ports move freely again and **`T = 64` (`0/12`, `drift8 = 0.133`) and `T = 128` (`1/12`, `drift8 = 0.152`) lose almost unanimously to `T = 32`**!
4. **Causal proof:** Injecting a microscopic `1e-5`-radian left-only perturbation into `T = 128` (`Δscore_sum < 2.5e-10`, zero right-stabilizer change) immediately drops `T = 128`'s `drift8` from `0.1524` to **`0.0601`** (`9/12` vs `T = 32`) and restores `warp8` from `0.0308` to **`0.0501`**.
5. **Optimizer-free test:** Under unnormalized gradient flow (`delta = -lr * g`, `lr = 0.4..4.0`, 8 or 64 sweeps), the 0-vs-32 and 4-vs-32 resistance gap **vanishes completely (`ratio = 0.992x–1.010x`, `0/8`–`5/8`)** across all 8 preparation durations (`0..128`) and all 6 histories.

![U-Shape Artifact vs Unnormalized Flow](plot_b_u_shape.png)

---

## 2. Explicit Answers to the Eight Required Questions

1. **Does the Phase 4L preparation effect independently reproduce?**  
   **Yes, numerically.** On `1600..1607` (`max diff = 6.44e-10`) and `1700..1707` (`max diff = 0.0`), `prep32` had lower `drift8` in `8/8` (`0 vs 32`) and `8/8` (`4 vs 32`) and higher `warp8` in `8/8` (exploratory) and `6/8`–`7/8` (validation). It also survived contact-order reversal (`8/8`).

2. **Is it explained by ordinary relaxation?**  
   **No — it is explained by ordinary relaxation *interacting with a specific optimizer discontinuity*, NOT monotonic relaxation alone.** Ordinary relaxation genuinely increases internal right-sector Hessian stiffness (`hess_min_eig_nz: -0.491 -> +0.220`, saturating by `T = 16`). However, collective rigid right rotation has **exact zero internal score cost** (`zero_mode_res = 3.0e-12`). Under unnormalized gradient flow, settled (`T = 32, 64, 128`) and unsettled (`T = 0, 4`) sides displace identically (`ratio = 0.992x–1.010x`). Under Armijo, the resistance is **non-monotonic** (`T = 32` beats both `T = 0..16` and `T = 64, 128`), driven by `||g_L||` crossing the `1e-13` early-return threshold.

3. **Does preparation history provide information beyond the measured current-state observables?**  
   **No.** The reset-branch implementation is strictly Markovian in the current orientation state `p`. Across 6 histories (`iso_32`, `iso_128`, `gradual_comp`, `abrupt_comp`, `perturb_recover`, `prior_partner`; `seeds 2200..2211`), all histories that landed in the same `grad_L_rms` band (`4e-6 .. 2.4e-5`) gave indistinguishable Armijo drift (`0.056–0.072`, `5/12`–`7/12` vs `iso_32`). Under unnormalized flow, all 6 histories were indistinguishable (`0.026–0.032`).

4. **Is collective resistance distinguishable from local stiffness?**  
   **Yes — sharply.** Local single-port curvature `K_port` fails completely under unequal degree (`0/12` unnormalized on `degree_2vs6`, $\rho = +0.652$) because score normalization weights fewer neighbors more heavily, whereas the collective right-sector Hessian minimum non-zero eigenvalue `hess_min_eig_nz` (after projecting out the 3 rigid zero modes) captures true internal deformation stiffness (`12/12` unnormalized on `degree_2vs6`, $\rho = -0.657$). Crucially, *collective rigid reorientation* lies in the **exact 3D zero-mode nullspace** of the internal Hessian, so no purely internal conservative score can generate intrinsic collective rotational inertia without either external constraints, boundary-fraction asymmetry (`degree`), or explicit memory (`\gamma > 0`).

5. **Does greater resistance predict directional dominance?**  
   **Conditionally under Armijo (`11/12` relative pull), NO under unnormalized flow (`5/12`–`7/12`), and rarely reaches full mutual adoption (`1/24`–`4/24`).** Under Armijo, the step-pinned `prep32` side moves less (`12/12`) and pulls its partner `~30%` of the way toward its initial reference (`11/12` at `t = 8`, `10/12` at `t = 32`, and `11/12` within equal-prep `32 vs 32`). Removing the Armijo step-pinning artifact removes both the self-displacement and partner-pull asymmetries.

6. **Can a useful relational inertia proxy be derived without assigning memory weights?**  
   **For internal deformation and connectivity-mediated stiffness, yes; for memory-free equal-degree collective rotation, no.** On held-out seeds `2400..2411`, the Schur-complement **`hess_accommodation_ratio`** (effective relaxed port stiffness / bare local port stiffness) achieved `10/12` (`95% CI [0.516, 0.979]`) under Armijo and `9/12` unnormalized on `equal_32vs32` (beating `K_port` `7/12` and nonlinear probes `5/12`), and **`hess_min_eig_nz`** achieved `12/12` unnormalized on `degree_2vs6` (beating `K_port` `0/12`). None predicts equal-degree `0 vs 32` collective drift under unnormalized flow because no collective drift asymmetry exists there.

7. **Which observations survive adversarial controls?**  
   - **Survive:** (a) Exact Schur's Lemma decoupling ($g_R^{\text{int}} \equiv 0$) on right-aligned isolated sides; (b) genuine `20x+` growth of internal right-sector Hessian stiffness (`hess_min_eig_nz: -0.491 -> +0.220`) during settling; (c) connectivity-mediated resistance (`degree_2vs6`: `12/12` unnormalized, mediated by bridge score fraction `1/7` vs `1/3`); (d) rapid post-separation internal warp recovery (`~7.5–8.0` sweeps) with persistent collective offset (`retention ~ 1.0–1.12`); (e) modest held-out ranking by `hess_accommodation_ratio` (`10/12` Armijo, `9/12` unnormalized) in `equal_32vs32`.
   - **Fail adversarial controls:** (a) `0 vs 32` and `4 vs 32` preparation resistance (`0.992x` under unnormalized flow; `T = 64/128` loses `12/12` and `11/12` under Armijo); (b) higher `warp8` on prepared sides (caused by Armijo non-port step pinning, collapses to `2/8` under unnormalized flow and `0/8` when steps are retained); (c) preparation-driven directional dominance under unnormalized flow; (d) irreducible history dependence.

8. **What is the smallest next experiment to discriminate between remaining explanations?**  
   Test **unnormalized gradient flow (and/or symplectic / explicit-$\gamma$ LCO updates) on `equal_32vs32` (`N = 24` fresh seeds) WITHOUT pre-supplied right-stabilizer alignment**, comparing two genuinely distinct relational organizations (e.g., an internally crystallized $2T$-aligned ring vs. a disordered/partially aligned ring of equal degree and equal bridge weighting) to test whether `hess_accommodation_ratio` and `hess_min_eig_nz` predict **internal distortion resistance and bridge-load absorption** when collective rigid zero-mode artifacts are eliminated.

![Optimizer Ablation](plot_a_optimizer_ablation.png)
![Internal Accommodation Anatomy](plot_f_accommodation_anatomy.png)

---

## 3. Strict Separation of Findings

- **Reproduced findings:** Bit-for-bit reproduction of Phase 4L validation (`0.0` diff, `8/8` on `0 vs 32` and `4 vs 32`) and exploratory (`6.44e-10` diff, `8/8`) under the inherited Armijo stepper; poor equal-prep performance of `K_port` (`7/12`) and nonlinear perturbation probes (`5/12`); degree-6 resistance on `degree_2vs6`.
- **New findings:** (1) Exact Schur's Lemma proof that $g_R^{\text{int}} \equiv 0$ on isolated right-aligned sides; (2) U-shaped non-monotonicity of Armijo drift across `T = 0..128` (`T = 64` and `128` lose `12/12` and `11/12` to `T = 32`); (3) causal `1e-5` rad left-kick proof collapsing `T = 128` drift from `0.1524` to `0.0601`; (4) sweep-by-sweep non-port step-pinning anatomy explaining both low drift and high `warp_pnp8` at `T = 32`; (5) Schur-complement `hess_accommodation_ratio` (`10/12` on held-out `equal_32vs32`) and `hess_min_eig_nz` (`12/12` unnormalized on `degree_2vs6`).
- **Implementation artifacts:** Left-to-right Armijo step-size cross-subsidy (`5.47x -> 1.22x` upon L/R decoupling), normalized-gradient `g/||g||` amplification (`1.22x -> 0.992x` under unnormalized flow), and Sweep-1 step-crushing above `norm < 1e-13` (responsible for the entire `T = 32` vs `T = 64/128` reversal).
- **Negative findings:** Zero collective preparation inertia under unnormalized gradient flow (`0..128` sweeps); zero irreducible history dependence across 6 preparation paths; failure of `K_port` and nonlinear perturbation probes; rare strict mutual adoption (`1/24`–`4/24`).
- **Unresolved questions:** Whether `hess_accommodation_ratio`'s `10/12` (`p = 0.039`) advantage on `equal_32vs32` holds at larger $N$ (`N >= 32`) under strictly unnormalized flow; how resistance behaves when right-stabilizer alignment is *emergent* rather than supplied at $t=0$ and when explicit upstream LCO memory $\gamma > 0$ is included.
- **Speculative implications (strictly non-canonical):** In any $SO(4)$-invariant relational substrate, collective orientation zero modes cannot possess intrinsic conservative inertia without either symmetry-breaking boundary/environment coupling or explicit non-Markovian constraint inheritance ($\gamma > 0$ / mode elimination); internal relational stiffness governs *deformability* (shear/warp resistance), not rigid-body reorientation resistance.
