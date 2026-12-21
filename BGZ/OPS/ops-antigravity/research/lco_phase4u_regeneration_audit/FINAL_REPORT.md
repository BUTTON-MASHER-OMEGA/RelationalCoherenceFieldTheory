# Phase 4U Final Report | Independent Adversarial Audit of Relational Mismatch Regeneration

**Audit directory:** `projects/ops-antigravity/research/lco_phase4u_regeneration_audit/`  
**Preregistration (locked pre-execution):** [PREREGISTRATION.md](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/PREREGISTRATION.md)  
**Upstream sources audited (read-only):** `projects/ops-codex/research/lco-phase4t-adjacency/`, `lco-phase4s-rank/`, `lco-phase4r-contact/`, `projects/ops-antigravity/research/lco_phase3b_variable_adjacency/`, and `rcf/modules/lco/`.  
**Compute environment:** Single CPU thread (`OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1`), `python.exe -B` (NumPy 1.26.4, NetworkX 3.5, Pandas 2.3.3). Zero upstream edits, zero target geometry, zero projection, zero rank preferences.

---

## Executive Verdict

**Central question:** Can purely local 4R/4S alignment dynamics combined with local contact changes regenerate relational mismatch repeatedly without externally injecting a disturbance?

**Verdict: Not under 4T's existing gates (analytically impossible), and not sustainably under the minimal local reversible extension (`rev_local`, empirically transient / self-quenching).**

1. **Task 1 (Single-link 84 → 31 audit):** Phase 4T's numerical result is **reproduced to machine precision** (independent Gram vs factor max diff `1.38e-13`; exact match `0.0` to `one1.npz[:8]`; step-refinement error `5.89e-7` between $h=1.0$ and $h=0.25$). However, two adversarial caveats sharply qualify its interpretation:
   - **Threshold cliff at 0.99:** All 40 non-endpoint "separated" pairs remain tightly clustered in $G_{ij} \in [0.9514, 0.9879]$ (median `0.9867`). At $\tau = 0.95$ or $0.90$, **zero** non-endpoint pairs separate (`84 → 71`, leaving only the 13 pairs touching `{u, v}` separated).
   - **3D escape & floating-point roundoff:** In exact arithmetic, exact rank-2 has zero speed and stays frozen. Confined strictly to $\mathbb{R}^2$ (algebraic rank $\le 2$), any non-zero perturbation—even IEEE-754 roundoff in $\sqrt{3}/2$—triggers the unstable anti-symmetric saddle mode ($\lambda \approx +2.24$) and separates to **39** near pairs ($G_{uv} = +0.1504$, $\mathrm{PR} = 1.9994$, rank 2), **not** 31. Reaching **31** ($G_{uv} = -0.2278$, $\mathrm{PR} = 2.2386$) requires escaping into a 3rd dimension: in `long_32.npz` this amplifies pre-existing $\sim 1.5\times 10^{-4}$ out-of-plane eigenvalues, while in 24×24 floating-point Gram arithmetic on exact rank-2 (`eps = 0`) IEEE-754 roundoff (`6.62e-16` initial speed) breaks exact congruence rank preservation (`rank 2 → 3`) and reproduces `31` anyway.
2. **Task 2 (Causality & analytical bounds):**
   - Writing a single within-cluster link at $t = 0^+$ causes a **2,900× instantaneous spike** in `active_score` (`5.46e-6 → 0.015829`, driven by `+0.189884` new-edge weight injection vs `-5.46e-7` degree-denominator dilution at endpoints) with **zero** instantaneous jump on `registered_score` (`M_0`), `untouched_v_score`, or `untouched_orig_edge_mean_w`. Subsequent continuous flow relaxes `active_score` back to `8.2e-6` while modestly raising `registered_score` (+41%, to `7.7e-6`) and `untouched_v_score` (+30%, to `7.1e-6`)—a genuine but modest **one-off** propagation.
   - Finite capacity ($\kappa = 10$), monotone additions (`birth`), and permanent no-rebirth (`literal`, `weight`) analytically force 4T's topology to freeze in finite time ($\le 24$ births for `birth`; $\le 180$ births, $\le 276$ deletions, $\le 456$ total edits for `literal`/`weight`).
   - **Crucial analytical nuance:** A finite topology-switch bound alone does **not** decide whether fixed-graph continuous motion stops, because the fixed-graph 4R/4S vector field $J_i = \operatorname{proj}_{T_{x_i}}(\nabla_{x_i} S_i)$ is **provably not a gradient flow of any global potential** (Riemannian Jacobian antisymmetry $\|H_{\text{asym}}\|_F / \|H\|_F = 0.0120$ on the 8-regular graph and $0.0108$ on the 97-edge graph).
3. **Task 3 (Exploratory minimal local reversible policy `rev_local`):**
   - Tested with zero newly tuned thresholds (`theta_birth=0.25`, `theta_del=0.75`, `K_persist=2`, `cap=10`, local degree floor `d_min=8`, `allow_rebirth=True`) over $T = 48000$ on 12 matched starts (`4 late`, `4 native`, `4 random`) against `fixed`, `single_event`, `birth_only`, and `no_recycle` (`dead` ban on), plus `period=512` and `h=0.5` checks.
   - **Outcome: Self-quenching / no sustained recycling.** On `native` full-rank starts, `rev_local` and `no_recycle` are **bit-for-bit identical** (`0` rebirths; late events are delayed first-wave collapse onset). On `random` 8-regular starts, both are nearly inert (`1` rebirth across 4 trials). On `late` near-collapse starts, `rev_local` produced only `7` rebirths across 4 trials (`0, 5, 2, 0`), decaying to `5` events in Q4 `[36k, 48k]` (`0, 2, 3, 0`) and only `1` rebirth at `period=512`. By swapping out ~17% of original native edges (`orig_retention = 0.828`), `rev_local` destroys the tripartite symmetry that caused collapse in the first place, turning the graph into a disordered 8-regular graph that no longer generates aligned pairs ($G > 0.75$).

---

## 1. Task 1 | Independent Audit of Single-Link 84 → 31 Separation

Code: [audit_core.py](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/audit_core.py), [task1_single_link_audit.py](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task1_single_link_audit.py), [task1_addendum.py](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task1_addendum.py)  
Tables: [task1_single_link_trials.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task1_single_link_trials.csv), [task1_symmetry_check.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task1_symmetry_check.csv), [task1_rank2_perturbation_ladder.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task1_rank2_perturbation_ladder.csv), [task1_rank2_vs_gram_roundoff.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task1_rank2_vs_gram_roundoff.csv), [task1_step_refinement.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task1_step_refinement.csv)

### 1.1 Reproduction, Continuous Gram Divergence & Symmetry
Across all 8 late 4S native starts (`long_32.npz['end'][8:16]`, $T = 24000, h = 1.0$):
- **Near-pair count (`G > 0.99`):** `fixed = 84`, `cross = 84`, `within = 31` in **8/8 trials** (53 separated: **13** touching `{u, v}`, **40** excluding both endpoints).
- **Direct continuous Gram change (medians across 8 trials):**
  - $\|\Delta G_{\text{within} - \text{fixed}}\|_F = 3.0752$ vs $\|\Delta G_{\text{cross} - \text{fixed}}\|_F = 0.1148$ (26.8× larger for within-cluster contact).
  - Median PR: `fixed = 2.0001`, `cross = 2.0001`, `within = 2.2386`.
  - Added link final dot product: `within` $G_{uv} = -0.2278$ (from $+0.99995$); `cross` $G_{uv} \approx -0.500$.
- **24-cell symmetry check:** In the 24-cell native graph, **0** antipodal within-cluster pairs ($x_i \cdot x_j = -1$ in 4D) are 2-hop neighbors; all **72** available within-cluster 2-hop pairs are orthogonal ($x_i \cdot x_j = 0$ in 4D, sharing exactly 4 common neighbors) and sit in a single automorphism orbit. Thus the `84 → 31` outcome is independent of which 2-hop within-cluster pair is chosen.

### 1.2 Threshold Sensitivity & Pair Dot-Product Distribution
| Threshold $\tau$ | `fixed` near pairs | `cross` near pairs | `within` near pairs (min–max) | Separated excluding `{u,v}` |
|---:|---:|---:|---:|---:|
| `0.90` | 84 | 84 | 71 (71–71) | **0** |
| `0.95` | 84 | 84 | 71 (71–71) | **0** |
| `0.99` | 84 | 84 | 31 (31–31) | **40** |
| `0.999` | 84 | 84 | 22 (22–22) | 49 |
| `0.9999` | 84 | 70 | 14 (14–14) | 57 |

On witness trial 0 (`within` edge `(10, 15)`):
- The **13** separated pairs touching `{u, v}` genuinely broke apart: $G_{ij} \in [-0.2278, 0.6585]$ (median `0.6213`).
- The **40** separated pairs excluding `{u, v}` only tilted slightly: $G_{ij} \in [0.9514, 0.9879]$ (median `0.9867`).

### 1.3 Exact Rank-2 vs Residual Differences & Floating-Point Roundoff
| Regime (trial 0, edge `(10, 15)`, $T=24000, h=1$) | Algebraic rank cap | Near (`>0.99`) | Near (`>0.95`) | Final PR | Num rank | Final $G_{uv}$ |
|---|---:|---:|---:|---:|---:|---:|
| Exact 2D factor ($X \in \mathbb{R}^{24\times 2}$, no explicit noise) | 2 | **39** | **63** | 1.9994 | 2 | **+0.1504** |
| Perturbed 2D factor ($10^{-6}$ in $\mathbb{R}^2$) | 2 | **39** | **63** | 1.9994 | 2 | **+0.1504** |
| 24×24 Gram-space on exact `ideal_rank2_gram` (`eps = 0`) | 24 (roundoff) | **31** | **71** | 2.2381 | **3** | **-0.2277** |
| Actual `long_32.npz` trial 0 ($\lambda_{3..10} \sim 1.5\times 10^{-4}$) | 24 | **31** | **71** | 2.2386 | 10 | **-0.2278** |

**Key diagnostic:** At exact rank-2, $J_u = J_v = 0$ in exact arithmetic, so no motion occurs. However, the fixed point is linearly unstable to anti-symmetric separation $\delta x_u = -\delta x_v \perp x_u$ with growth rate $\approx 2.24$, so even $10^{-16}$ IEEE-754 roundoff grows to $O(1)$ within $t \approx 16$. When algebraic rank $\le 2$ is enforced ($\mathbb{R}^2$ factors), separation stays on $S^1$ (`39` near pairs, $G_{uv} = +0.1504$, $\mathrm{PR} \le 2$). The `31` near-pair state ($G_{uv} = -0.2278$, $\mathrm{PR} = 2.239$) is a **rank-3 (out-of-plane) saddle escape** that amplifies pre-existing out-of-plane residuals in `long_32.npz`—or, in 24×24 floating-point Gram arithmetic at `eps = 0`, amplifies floating-point roundoff that violates exact congruence rank preservation.

### 1.4 Numerical Verification (Independent Factor-Space & Step Refinement)
- Across all 8 `within` trials at $h = 1.0$: independent Gram-space vs factor-space max $|\Delta G_{ij}| = 1.38 \times 10^{-13}$.
- Witness trial 0 step refinement ($h \in \{1.0, 0.5, 0.25\}$): `near_0.99 = 31` and `PR = 2.238599` across all three steps in both Gram and factor implementations; max $|\Delta G_{ij}|$ vs $h=0.25$ is `5.89e-7` at $h=1.0$ and `5.62e-7` at $h=0.5$.

---

## 2. Task 2 | Causality, Denominators, and Analytical Bounds

Code: [task2_causality_audit.py](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task2_causality_audit.py)  
Tables: [task2_denominator_decomposition.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task2_denominator_decomposition.csv), [task2_causality_timeseries.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task2_causality_timeseries.csv), [task2_summary.json](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task2_summary.json)

### 2.1 Instantaneous Write Injection vs Subsequent Untouched-Edge Response
At $t = 0^+$, adding edge `(10, 15)` on trial 0 (before any Gram step) changes endpoint score $S_{10}$ by:
- **Pure denominator dilution** ($d_{10}: 9 \to 10$ with $w_{\text{new}}=0$): $\Delta S_{\text{denom}} = -5.462 \times 10^{-7}$.
- **New-edge weight injection** ($w_{10,15} = 0.99959$ at $d_{10}=10$): $\Delta S_{\text{weight}} = +0.189884$.
- **Exact sum:** $\Delta S_{\text{total}} = +0.189883$ (mean `active_score` across 24 vertices jumps **2,900×** from `5.46e-6` to `0.015829`).

| Arm (trial 0 / fullrank 8) | $t$ | Edges | `active_score` | `registered_score` ($M_0$) | `untouched_v_score` | `untouched_orig_w` | PR | Speed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `late_fixed` | `24000` | 96 | 5.46e-6 | 5.46e-6 | 5.46e-6 | 6.14e-6 | 2.0001 | 1.50e-9 |
| `late_single_within` | `0+` | 97 | **1.58e-2** | **5.46e-6** | **5.46e-6** | **6.14e-6** | 2.0002 | 4.61e-4 |
| `late_single_within` | `24000` | 97 | 8.2e-6 | **7.7e-6** | **7.1e-6** | **6.9e-6** | 2.2386 | 2.29e-6 |
| `late_single_cross` | `0+` | 97 | 5.46e-6 | 5.46e-6 | 5.46e-6 | 6.14e-6 | 2.0002 | 7.38e-6 |
| `late_single_cross` | `24000` | 97 | 5.46e-6 | 5.46e-6 | 5.46e-6 | 6.14e-6 | 2.0001 | 4.48e-8 |
| `late_birth_4t` | `0+` | 102 | **8.88e-2** | **5.46e-6** | **5.46e-6** | **6.14e-6** | 2.0002 | 5.27e-4 |
| `late_birth_4t` | `24000` | 117 | 4.39e-5 | **4.22e-5** | **3.51e-5** | — | 6.8823 | 2.34e-5 |
| `fullrank_literal_4t` | `512` | **0** | **0.0000** | **1.49e-4** | — | — | 19.581 | 0.0 |

This cleanly separates three confounded effects: (1) instantaneous write injection (`active_score` spike at $0^+$), (2) dissolution denominator collapse (`fullrank_literal_4t` dropping `active_score → 0` while `registered_score` stays `1.49e-4`), and (3) genuine subsequent flow propagation onto fixed untouched original edges (`registered_score` $+41\%$ for single within-link; $+673\%$ for `birth_late`).

### 2.2 Analytical Bounds on 4T & Non-Potentiality of Fixed-Graph Flow
1. **Finite topology-switch bounds for 4T ($N=24, |E_0|=96, \kappa=10$):**
   - `birth` (monotone additions, no deletions): $|E(t)|$ is non-decreasing and bounded by $\lfloor N\kappa/2 \rfloor = 120$, so total births $\le 24$ and deletions $= 0$ over $t \in [0, \infty)$.
   - `literal` and `weight` (permanent no-rebirth ledger `dead[u,v]`): each of the 96 initial edges can be deleted at most once; each of the $\binom{24}{2} - 96 = 180$ absent pairs can be born at most once and deleted at most once. Thus total births $\le 180$, total deletions $\le 276$, total edits $\le 456$ over all time.
   - **Implication:** 4T's existing gates **must** freeze topology at some finite $t_{\text{last}} < \infty$. They cannot sustain recurring contact regeneration.
2. **Does a finite switch bound alone decide fixed-graph motion? No.**
   - In 4R/4S, vertex $i$ follows $J_i = \operatorname{proj}_{T_{x_i}}(\nabla_{x_i} S_i)$, the gradient of its **own** local score $S_i$, ignoring $\nabla_{x_i} S_j$ for $j \in N(i)$. Because $\frac{1 + 2(w_{ij}-u_i)}{d_i} \neq \frac{1 + 2(w_{ij}-u_j)}{d_j}$ whenever $u_i \neq u_j$ or $d_i \neq d_j$, the Riemannian Jacobian $H$ on $(S^{d-1})^N$ is **asymmetric**:
     - Regular 8-regular graph ($N=24, \mathbb{R}^4$): $\|H_{\text{asym}}\|_F / \|H\|_F = 0.01203$ ($\|H_{\text{asym}}\|_F = 0.1006$).
     - Irregular 97-edge graph ($N=24, \mathbb{R}^4$): $\|H_{\text{asym}}\|_F / \|H\|_F = 0.01083$ ($\|H_{\text{asym}}\|_F = 0.0904$).
   - Therefore, fixed-graph 4R/4S flow is **not** a gradient flow of any global scalar potential. Freezing $M(t) \equiv M_\infty$ does **not** analytically guarantee that continuous motion ceases; relaxation on $M_\infty$ is an empirical dynamical property, not a corollary of a finite switch bound.
3. **Operational classification of regimes:**
   - **One-off response:** finite burst of edits that exhausts eligible pairs or slots, followed by monotonic decay of Gram speed (all 4T runs).
   - **Scheduler-driven switching:** edit rate scales proportionally with clock frequency $1/\text{period}$ or toggles edges regardless of endogenous state.
   - **Genuine state-driven recurring activity:** sustained late-window births, deletions, and rebirths across independent starts, persisting across multiple relaxation timescales and robust (non-vanishing) under cadence and step refinement.

---

## 3. Task 3 | Exploratory Minimal Local Reversible Policy (`rev_local`)

Code: [task3_reversible_policy.py](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task3_reversible_policy.py)  
Tables: [task3_main_trials.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task3_main_trials.csv), [task3_cadence_step_checks.csv](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task3_cadence_step_checks.csv), [task3_summary.json](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/task3_summary.json)

### 3.1 Main Matched Results ($T = 48000$, `period = 256`, `h = 1.0`, 4 trials per group)
| Group | Policy | Births | Drops | Rebirths | Late events `[24k,48k]` | Q4 events `[36k,48k]` | Med distinct | Med orig ret. | Med `reg_score` | Med PR | Med rank | Med final speed | Max comp |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `late` | `fixed` | 0 | 0 | 0 | 0 | 0 | 0.0 | 1.000 | 5.46e-6 | 2.000 | 10.0 | 8.5e-10 | 1 |
| `late` | `single_event` | 4 | 0 | 0 | 0 | 0 | 1.0 | 1.000 | 7.52e-6 | 2.255 | 10.0 | 1.7e-6 | 1 |
| `late` | `birth_only` | 73 | 0 | 0 | 0 | 0 | 18.0 | 1.000 | 3.74e-5 | 7.491 | 11.0 | 1.0e-5 | 1 |
| `late` | `no_recycle` | 101 | 99 | 0 | 10 | **0** | 39.5 | 0.828 | 3.38e-3 | 6.672 | 11.5 | 1.2e-5 | 1 |
| `late` | `rev_local` | 108 | 105 | **7** | 17 | **5** | 39.5 | 0.828 | 2.88e-3 | 6.912 | 12.0 | 2.4e-5 | 1 |
| `native` | `fixed` | 0 | 0 | 0 | 0 | 0 | 0.0 | 1.000 | 7.43e-6 | 2.728 | 23.0 | 8.2e-6 | 1 |
| `native` | `single_event` | 4 | 0 | 0 | 2 | 0 | 1.0 | 1.000 | 9.29e-6 | 2.991 | 22.0 | 8.5e-6 | 1 |
| `native` | `birth_only` | 49 | 0 | 0 | 46 | 7 | 12.0 | 1.000 | 3.06e-5 | 7.731 | 19.0 | 1.4e-5 | 1 |
| `native` | `no_recycle` | 76 | 74 | 0 | 149 | 41 | 26.5 | 0.911 | 1.36e-4 | 7.153 | 19.0 | 5.2e-5 | 1 |
| `native` | `rev_local` | 76 | 74 | **0** | 149 | 41 | 26.5 | 0.911 | 1.36e-4 | 7.153 | 19.0 | 5.2e-5 | 1 |
| `random` | `fixed` | 0 | 0 | 0 | 0 | 0 | 0.0 | 1.000 | 1.58e-5 | 6.461 | 21.0 | 4.4e-6 | 1 |
| `random` | `single_event` | 3 | 0 | 0 | 2 | 2 | 1.0 | 1.000 | 1.71e-5 | 6.869 | 21.0 | 6.5e-6 | 1 |
| `random` | `birth_only` | 4 | 0 | 0 | 3 | 2 | 1.0 | 1.000 | 1.78e-5 | 6.869 | 21.0 | 7.1e-6 | 1 |
| `random` | `no_recycle` | 4 | 4 | 0 | 6 | 4 | 1.0 | 1.000 | 1.60e-5 | 6.760 | 21.0 | 2.8e-5 | 1 |
| `random` | `rev_local` | 5 | 5 | **1** | 8 | 6 | 1.0 | 1.000 | 1.72e-5 | 6.798 | 21.0 | 6.3e-5 | 1 |

### 3.2 Cadence & Step Checks (4-start matched subset: `late` 0,1 + `native` 0 + `random` 0)
| Check | Policy | Total births / drops | Rebirths | Late events `[24k,48k]` | Q4 events `[36k,48k]` |
|---|---|---:|---:|---:|---:|
| Baseline (`period=256, h=1.0`) | `no_recycle` | 65 / 63 | 0 | 39 | 17 |
| Baseline (`period=256, h=1.0`) | `rev_local` | 70 / 68 | 5 | 41 | 19 |
| Cadence (`period=512, h=1.0`) | `no_recycle` | 62 / 60 | 0 | 37 | 17 |
| Cadence (`period=512, h=1.0`) | `rev_local` | 61 / 59 | **1** | 33 | 13 |
| Step (`period=256, h=0.5`) | `no_recycle` | 65 / 63 | 0 | 39 | 17 |
| Step (`period=256, h=0.5`) | `rev_local` | 71 / 69 | 6 | 45 | 23 |

### 3.3 Honest Diagnosis, Imposed Scaffolds, and Rank Caveat
- **Why `rev_local` self-quenches:** Because the local degree floor `d_min = 8` does not protect original edge IDs, `rev_local` (and `no_recycle`) replaces ~17% of original 24-cell native edges (`orig_retention = 0.828` on `late`), breaking the tripartite graph symmetry that drove alignment collapse. Once the graph becomes a disordered ~8-regular graph (like `random`), the repulsive flow keeps pairs well-separated ($G < 0.75$), so births dry up and the system approaches extinction (`0` rebirths on 2/4 `late` trials, `0` on 4/4 `native` trials, `1` on 4/4 `random` trials; only `1` rebirth at `period=512`).
- **Why `registered_score` jumped 500× on `late`:** Because ~17% of original $M_0$ edges were deleted, those unlinked original pairs relaxed closer together, inflating `registered_score` (`~3e-3`) while `active_score` stayed `~2.2e-5`. This is a topological-rewiring shift, not sustained active mismatch.
- **Imposed scaffolds / drivers explicitly identified:**
  1. `d_min = 8` is an explicit **local degree-floor scaffold** preventing total dissolution into isolated vertices.
  2. `period` is a **discrete examination/encounter clock** (halving check frequency from 256 to 512 cut `rev_local` rebirths from 5–6 down to 1).
- **Participation vs algebraic rank:** `PR` rose from `2.00` to `~6.9` on `late` starts, while `num_rank` stayed `11–12` (`10` fixed) and **algebraic rank never increased** (exact congruence preserves or lowers rank; `min_eig >= -5.4e-14`, `max_diag_dev <= 6.7e-16` across all runs).
