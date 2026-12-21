# Phase 4E — Pre-Registered Audit Protocol, Readouts, and Decision Rules

**Status:** Sealed *after* auditing Codex Phase 4B/4C/4D code and *before* running or inspecting any Phase 4E trials (`seeds 700..711`).

---

## 1. Audit Summary of Codex 4B/4C/4D vs. Pre-Inspection Predictions

1. **Conditional toy vs. authoritative LCO:**
   - Codex's 24-module model (`lco-phase4b-composite/free.py`, `lco-phase4c-neighborhood/pilot.py`, `lco-phase4d-compression/cycle.py`, `control.py`) represents each module $i \in \{0,\dots,23\}$ as a rigid 24-cell $P_i = q_{i,L} H q_{i,R} \subset S^3$ (24 unit quaternions, where $H = 2T$ is the binary tetrahedral group).
   - **Departures from `rcf/modules/lco`:** (a) No memory anchor $H_{\text{mem}}$ and no memory weight $\gamma$ exist in the code ($\gamma$ is effectively $0$; historical persistence resides solely in the frustrated geometric configuration $P$ and adaptive backtracking step sizes `steps`); (b) LCO's affine mismatch $1 - r \cdot m$ is replaced by a repulsive overlap kernel $z = \exp(8(x \cdot y - 1))$ with 24 zero slots per module, scored by $\text{mean}(z) + \text{var}(z)$; (c) updates use one-module-at-a-time Armijo projected-gradient descent over $SO(4)$ (6 Lie-algebra generators) rather than mutual R2 admissibility; (d) constraint-density narrowing is approximated by projecting each module's 6D gradient onto the first $d$ columns of a module-specific random $6 \times 6$ orthonormal basis (`d = 6 - round(5*L/19)`), paired with adding cross-edges (`level` $L \in \{0,\dots,19\}$).
2. **Gaps in Phase 4D (`control.py`, `random_core.py`, `fresh.py`):**
   - `control.py` tested **only one fixed, unrotated core state** (`ref`, always right-shared `[left=2, right=24]` in canonical coordinates) on 4 pilot seeds (`610..613`).
   - `fresh.py` (`620..631`, 12 random core starts) discarded exterior states `p[5:]` completely and skipped exterior updates after release (`t > 112`).
   - Neither experiment encoded a balanced binary initial distinction $B \in \{0,1\}$, checked disconnected-twin exterior leakage, measured boundary history, separated early pre-peak exposure (`t = 1..36`) from post-peak recovery (`t = 57..192`), or tested single-run decoding on unseen backgrounds.

---

## 2. Balanced Binary Core Encoding ($B \in \{0, 1\}$)

In the $SO(4)$ rigid-module toy, a regular 600-cell (120 vertices of $2I$) admits **two chiral decompositions** into five rigid 24-cells that are **exact enantiomers**:

- **$B = 0$ (Right-stabilized / left-coset 600-cell):** $T^{(0)}_m = A^m H$ ($m = 0,\dots,4$), where $A = \frac{1}{2}(\phi, 0, \phi^{-1}, 1)$ and $\phi = \frac{1+\sqrt{5}}{2}$. All 5 core modules share the common 24-element **right** $2T$ stabilizer ($\mathcal{A}_R = 1, \chi_0 > 0$; Codex `shared = [2, 24]`).
- **$B = 1$ (Left-stabilized / right-coset 600-cell):** $T^{(1)}_m = H \bar{A}^m$ ($m = 0,\dots,4$). All 5 core modules share the common 24-element **left** $2T$ stabilizer ($\mathcal{A}_L = 1, -\chi_0 < 0$; Codex `shared = [24, 2]`).

For each fresh environment $e \in \{0,\dots,11\}$ (seed $s_e = 700 + e$), a single environment setup draw generates:
1. A Haar-random common $SO(4)$ rotation $(u_e, v_e) \in S^3 \times S^3$ and a random permutation $\pi_e \in S_5$ of the 5 core module slots, setting:
   $$P_{\text{core}}(0; B, e)[i] = u_e \, T^{(B)}_{\pi_e(i)} \, v_e, \qquad i \in \{0,1,2,3,4\}.$$
2. Identical initial exterior orientations $P_{\text{ext}}(0; e) \in \mathbb{R}^{19 \times 24 \times 4}$ (`q_L H q_R` from normalized Gaussians), identical exterior ring permutation `outside`, identical $6 \times 6$ orthonormal tangent bases `basis[0:24]`, identical 192-sweep update-order permutations `order[0:192]` over all 24 modules, and identical step-reset policy (`steps[:] = 0.1` at sweeps `1, 19, 37, 77, 95, 113`).

**Invariance & balance guarantees (verified prior to analysis):**
- Exact invariance of the encoding class to all common proper 4D rotations $(u, v) \in SO(4)$, all core module relabelings $S_5$, and all intra-module vertex permutations $S_{24}^5$.
- Exact balance at $t=0$: identical internal $K_5$ overlap score (`|Δscore| < 1e-15`), identical 120-vertex sorted dot-product spectrum (`shell < 1e-14`), identical $36^\circ$ inter-module minimum angles, and zero initial internal gradient (`< 1e-14`), eliminating any "hot vs. cold core" scalar mismatch confound.
- *Explicit upstream note:* Pure inner-product ($O(4)$-reflection-even) readouts cannot distinguish enantiomers on an unseen isotropic background by mirror symmetry, whereas $SO(4)$-invariant stabilizer-chirality readouts can. We pre-register **both** readout families to test both $SO(4)$ chiral bit transfer and $O(4)$ paired geometric divergence.

---

## 3. Experimental Arms (12 Fresh Environments, Seeds `700..711`)

All arms use Codex Phase 4D's 24-module designated-core topology (`K_5` core on `0..4`, degree-4 circulant ring `C_19^(1,2)` on `5..23`, cross-edges `L(t) in {0..19}`) and 192-sweep horizon, updating **all 24 modules** on every sweep under identical `order`:

1. **`ramp_both` (Primary Coupled Compression & Release — 24 runs: $12 \times \{B=0, B=1\}$):**
   - Exact Phase 4D gradual schedule:
     - **Loading (Early exposure, `t = 1..36`):** $L = 1..18$ (2 sweeps each), $d_{\text{core}} = 6 - \text{round}(5L/19)$.
     - **Peak compression (`t = 37..76`):** 40 sweeps at $L = 19$ (all 95 cross-edges), $d_{\text{core}} = 1$ (peak midpoint `t = 56`).
     - **Unloading (`t = 77..112`):** $L = 18..1$ (2 sweeps each), $d_{\text{core}} = 1..6$.
     - **Post-release (`t = 113..192`):** 80 sweeps at $L = 0$ (0 cross-edges), $d = 6$, allowing both core and exterior to relax autonomously after release.
2. **`disconnected` (Leakage & Hysteresis Twin — 24 runs: $12 \times \{B=0, B=1\}$):**
   - Cross-edges severed ($L_{\text{cross}}(t) \equiv 0$ for all `t = 1..192`), while running the **exact same** 24-module array `p`, update permutations `order`, step resets, and core narrowing schedule $d_{\text{core}}(t)$ as `ramp_both`.
   - Serves two purposes: (a) strict zero-leakage gate on exterior readouts (`max |p_ext(B=1) - p_ext(B=0)| == 0`), and (b) uncoupled baseline for schedule hysteresis comparison.
3. **`late_from_peak` (Early-Exposure Removal / Late-Recovery Isolation — 24 runs: $12 \times \{B=0, B=1\}$):**
   - Branches from `ramp_both` at peak midpoint `t = 56`: retains the compressed core state `p_core(56)` and core step sizes from `ramp_both`, **replaces** the pre-exposed exterior `p_ext(56)` (and its step sizes) with the **unexposed** `t = 56` exterior from `disconnected` for the same environment $e$, and runs `t = 57..192` under `ramp_both`'s exact schedule and `order`.
   - Wipes 100% of pre-peak (`t = 1..56`) exterior imprinting while giving whatever relational information survived inside the compressed core at `t = 56` the full remaining peak + unloading + release horizon (`t = 57..192`) to transfer to the exterior.

---

## 4. Pre-Registered Readouts

For any module $i$ with vertices $P_i \in \mathbb{R}^{24 \times 4}$, define its intrinsic 24-element left and right stabilizer sets $L_i = P_i p_{i,0}^{-1}$ and $R_i = p_{i,0}^{-1} P_i$ (independent of vertex ordering because $H$ is a group), pairwise set alignment $\text{sim}(X, Y) = \frac{1}{24}\sum_{a=1}^{24} \max_{1 \le b \le 24} (X_a \cdot Y_b) \in [0,1]$, all-pairs subset alignments $\mathcal{A}_L(S) = \text{mean}_{i<j \in S} \text{sim}(L_i, L_j)$ and $\mathcal{A}_R(S) = \text{mean}_{i<j \in S} \text{sim}(R_i, R_j)$, and continuous stabilizer chirality:
$$\chi(S) = \mathcal{A}_R(S) - \mathcal{A}_L(S) \in [-1, 1].$$
All readouts below are strictly invariant to common $SO(4)$ rotations and all module/vertex relabelings (items marked `[O(4)]` are additionally invariant to improper reflections):

### A. Final Core Geometry (`t = 192`, plus checkpoints `t = 36, 56, 112`)
- **Primary core bit witness:** `core_chi_192` $= \chi(\text{core}, t=192)$.
- **Secondary core diagnostics:** Codex discrete `core_shared_L_192`, `core_shared_R_192`; `[O(4)]` 600-cell spectral error `core_shell_192` (`is_600` $< 10^{-4}$), `is_3plus2_192`, internal overlap `core_overlap_192`, and `[O(4)]` sorted 10-pair inter-module minimum-angle vector $D_{\text{core}}(192) \in \mathbb{R}^{10}$.

### B. Exterior-Only Relational Observables After Release (`t = 192`, plus checkpoints `t = 36, 56, 112`)
- **Primary exterior bit witness:** `ext_chi_192` $= \chi(\text{ext}, t=192)$ (computed strictly from `p[5:24]` at `t = 192`).
- **Ring-local exterior chiral witness:** `ext_ring_chi_192` (mean $\text{sim}(R_i, R_j) - \text{sim}(L_i, L_j)$ restricted to the 38 active degree-4 exterior ring edges).
- **Secondary `[O(4)]` exterior diagnostics:** `ext_shared_L_192`, `ext_shared_R_192`; mean & variance of active exterior ring overlap `ext_overlap_mean_192`, `ext_overlap_var_192`; sorted 171-pair inter-module minimum-angle vector $D_{\text{ext}}(192) \in \mathbb{R}^{171}$; sorted 38-edge ring overlap vector $O_{\text{ext}}(192) \in \mathbb{R}^{38}$.

### C. Boundary History (`t = 1..112`, strictly across active core–exterior edges)
Partitioned into three pre-specified windows — **Early (`t = 1..36`, loading pre-peak)**, **Peak (`t = 37..76`)**, and **Late (`t = 77..112`, unloading)**:
- **Primary boundary bit witnesses:** `bnd_chi_early` (early exposure), `bnd_chi_peak`, and `bnd_chi_late` (late decompression), where $\chi_{\text{bnd}}(t) = \text{mean}_{(i,j) \in E_{\text{cross}}(t)}[\text{sim}(R_i, R_j) - \text{sim}(L_i, L_j)]$.
- **Secondary `[O(4)]` boundary diagnostics:** `bnd_overlap_early`, `bnd_overlap_peak`, `bnd_overlap_late` (window-averaged cross-edge $z = \exp(8(x\cdot y - 1))$).

---

## 5. Pre-Registered Statistical Analysis, Null Controls, and Decision Rules

1. **Gate 0 — Leakage Verification (`disconnected`):**
   - Require `max |p_ext(B=1) - p_ext(B=0)| == 0.0` (`< 1e-15`) across all $12/12$ environments. Any violation invalidates exterior claims.
2. **Test 1 — Detecting a Paired Difference on Matched Backgrounds ($N = 12$ pairs):**
   - *Signed paired shift:* $\Delta_e = Y(B=1, e) - Y(B=0, e)$, tested via exact two-sided $2^{12} = 4,096$ sign-flip permutation test ($\alpha = 0.05$) and 10,000-resample paired bootstrap $95\%$ CI.
   - *Unsigned `[O(4)]` geometric divergence:* $d_{\text{core}, e} = \|D_{\text{core}}(1, e) - D_{\text{core}}(0, e)\|_2$ and $d_{\text{ext}, e} = \|D_{\text{ext}}(1, e) - D_{\text{ext}}(0, e)\|_2$, normalized by median between-environment distance $d_{\text{between}}$ to distinguish micro-perturbation from macro-geometry divergence.
3. **Test 2 — Decoding the Initial Bit $B \in \{0,1\}$ on a New Unseen Background ($N = 24$ single runs across $12$ environments, NO twin access):**
   - **Fixed independent witness (primary, zero fitted parameters):** Predict $\hat{B}(Y) = 0$ if $\chi > 0$, $\hat{B}(Y) = 1$ if $\chi < 0$ (ties $= 0.5$), evaluated separately on `core_chi_192`, `ext_chi_192`, `bnd_chi_early`, and `bnd_chi_late`.
   - **Held-out LOEO decoder (secondary check for sign-inversion or multi-feature encoding):** For each held-out environment $e^* \in \{0,\dots,11\}$, fit a 1D threshold/polarity rule (and standardized ridge-linear classifier on pre-registered channel features) strictly on the $22$ runs of the other $11$ environments, and classify each of the $2$ runs of $e^*$ **individually** without environment-centering.
   - **Null control & uncertainty:** Exact two-sided p-value computed over all $2^{12} = 4,096$ independent environment-level bit-swap permutations (re-running LOEO inside every permutation), paired with an explicit shuffled-label null run and environment-cluster bootstrap $95\%$ CI.
4. **Decision Matrix:**
   - **Recoverable bit on new background:** Gate 0 passes, AND cross-environment decoding achieves **accuracy $\ge 18/24$ ($75.0\%$) with exact permutation $p < 0.05$**.
   - **Paired difference ONLY (no background-independent bit recovery):** Gate 0 passes and Test 1 shows nonzero paired divergence ($d_e > 10^{-6}$ in $\ge 10/12$ environments or signed $p < 0.05$), **but** Test 2 fails ($p \ge 0.05$ or accuracy $< 18/24$).
   - **Ambiguous:** Accuracy $16/24$–$17/24$ or $0.05 \le p < 0.10$.
   - **Early exposure vs. late recovery:** Late recovery from the compressed core is supported **only if** `late_from_peak` (`t = 192`) independently meets the decoding criterion ($p < 0.05$, $\ge 18/24$); if `bnd_chi_early` (or `ramp_both`) decodes $B$ while `late_from_peak` drops to null ($p \ge 0.10$), any surviving signal is attributed to **direct early pre-compression exposure**.
