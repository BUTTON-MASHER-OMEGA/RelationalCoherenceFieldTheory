# Phase 4M — Independent Implementation Audit (`lco-phase4l-inertia`)

**Audited source packages (read-only):** `projects/ops-codex/research/lco-phase4l-inertia/{trial.py, measure.py, controls.py, validate.py}` and inherited `lco-phase4e_information/model_dynamics.py`.  
**Audit code & raw output:** [core_engine.py](core_engine.py), [audit_reproduce.py](audit_reproduce.py), [audit_reproduction.json](audit_reproduction.json).  
**Runtime:** Single CPU thread (`MKL=1`, `OpenMP=1`).

---

## 1. Exact Reproduction & Mathematical Checks

| Audit Check | Result | Verdict |
| :--- | :--- | :--- |
| **Exploratory reproduction** (`1600..1607`, `prepA`/`prepB` vs. `controls.csv`) | Max abs diff `6.44e-10`; `prep32` less `drift8`: **`8/8`**; higher `warp8`: **`8/8`** | **Reproduced** |
| **Validation reproduction** (`1700..1707`, `0 vs 32` & `4 vs 32` vs. `validation.csv`) | Max abs diff **`0.000e+00`** (bit-for-bit); `0 vs 32`: **`8/8`**, `4 vs 32`: **`8/8`** | **Exact match** |
| **6D $SO(4)$ gradient correctness** (central finite diff, $\epsilon = 10^{-6}$, connected ports) | Max abs error **`6.52e-12`** | **PASS** |
| **Schur's Lemma on right-aligned isolated sides** ($\|g_R^{\text{int}}\|$ across all 16 modules at $t=0$) | Max $\|g_R^{\text{int}}\| = \mathbf{2.60\times 10^{-17}}$ | **Exact identity** |
| **Right-sector rigid-rotation zero modes** (`H_sym @ V_rigid`, `h=1e-5`) | Residual **`3.52e-12`** (fresh), **`3.02e-12`** (prep32) | **Exact invariance** |
| **Disconnected twin isolation & leakage** | Zero cross-edges; isolated twins evolve independently (`0.0` cross-talk); `orders` shared without RNG branching | **Clean** |
| **Quaternion matching & handedness** | `stabilizers(x)[1]` + `linear_sum_assignment` chord distance is invariant to vertex order and left $SO(4)$ rotations; **however**, both sides are initialized with *exact supplied right-stabilizer alignment* (`shared_R = 24`, `warp = 0`) and identical handedness | **Supplied symmetry** |
| **Contact normalization** | `score()` divides by $24(24 \deg(i) + 1)$, so 1 bridge is $1/3$ of a deg-2 port vs. $1/7$ of a deg-6 port; equal-degree (`[4,4]`) tests are balanced (`1/5` each) | **Balanced at deg 4** |
| **Statistical independence** | `controls.py` and `validate.py` swap roles on the same seeds and properly average reversed roles within seed (`n = 24` and `n = 16` independent seeds); `0 vs 32` and `4 vs 32` share seeds `1700..1715` | **Valid per-seed pairing** |

---

## 2. Critical Implementation Finding: Optimizer Cross-Subsidy Artifact vs. Landscape Stiffness

Resetting `steps[:] = 0.1` at contact onset **does** remove stored optimizer step-size history (`armijo_retained_steps_no_reset` inflates the ratio from `5.47x` to `30.16x` because `steps` on the settled 32-sweep side had already decayed to $\sim 10^{-3}$).

**However, resetting `steps[:] = 0.1` does NOT remove the structural bias of the Phase 4E/4L normalized-gradient Armijo stepper (`update_single_module`):**
```python
direction = g / norm         # unit-norm coupled 6D (L + R) direction
y = rotate(x, -direction * a) # single adaptive step size 'a' growing by 1.6x up to 0.4
```

### Ablation Results on Validation Seeds `1700..1707` ($N = 8$ seeds, reversed roles averaged)

| Stepper / Control | `0 vs 32` Wins | `0 vs 32` Median Drift (`short / prep32`, Ratio) | `4 vs 32` Wins | `4 vs 32` Median Drift (`short / prep32`, Ratio) | `prep32` Higher `warp8` (`0vs32` / `4vs32`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Codex Baseline Armijo** (reset `0.1`) | **`8/8`** | `0.1918 / 0.0351` (**`5.47x`**) | **`8/8`** | `0.1984 / 0.0411` (**`4.82x`**) | `6/8` / `7/8` |
| **Armijo, Reversed Contact Order** | **`8/8`** | `0.1653 / 0.0723` (**`2.29x`**) | **`8/8`** | `0.1973 / 0.0778` (**`2.53x`**) | `8/8` / `8/8` |
| **Armijo, Retained Steps** (no reset) | **`8/8`** | `0.1860 / 0.0062` (**`30.16x`**) | **`8/8`** | `0.1763 / 0.0061` (**`28.72x`**) | `0/8` / `0/8` |
| **Decoupled L/R Armijo** (separate `steps_L`, `steps_R`) | `6/8` | `0.1616 / 0.1329` (**`1.22x`**) | `6/8` | `0.1501 / 0.1350` (**`1.11x`**) | `6/8` / `6/8` |
| **Unnormalized Gradient Flow** (`lr=0.8`, 8 sweeps) | `4/8` | `0.0104 / 0.0102` (**`1.024x`**) | `5/8` | `0.0107 / 0.0107` (**`1.004x`**) | `0/8` / `4/8` |
| **Unnormalized Gradient Flow** (`lr=2.0`, 8 sweeps) | `2/8` | `0.0277 / 0.0275` (**`1.010x`**) | `4/8` | `0.0293 / 0.0293` (**`0.999x`**) | `1/8` / `5/8` |
| **Unnormalized Gradient Flow** (`lr=4.0`, 8 sweeps) | `3/8` | `0.0626 / 0.0667` (**`0.938x`**) | `3/8` | `0.0675 / 0.0646` (**`1.046x`**) | `2/8` / `4/8` |
| **Unnormalized Gradient Flow** (`lr=0.8`, 64 sweeps) | **`0/8`** | `0.0811 / 0.0817` (**`0.992x`**) | **`2/8`** | `0.0894 / 0.0895` (**`0.998x`**) | `2/8` / `2/8` |

### Mechanism Identified

1. **Left-to-Right Armijo Cross-Subsidy (explains ~85% of the `5.5x` gap):** Because isolated relaxation leaves right stabilizers exact ($g_R^{\text{int}} \equiv 0$ by Schur's Lemma), an unsettled side (`0` or `4` sweeps) enters contact with **large unresolved left-sector gradients** ($\|g_L^{\text{int}}\| \gg 0$) on all 8 modules, whereas a 32-sweep side enters near left-sector stationarity ($\|g_L^{\text{int}}\| \approx 0$). During contact, the 6 non-ports on the unsettled side take **large accepted steps (`0.16 -> 0.40`) paid for by left-sector score descent**, dragging their right-sector components along for a free ride (`nonport_drift = 0.166` vs. `0.021` on `prep32` — a **`7.8x`** ratio, vs. only `2.4x` on ports!). On the settled side, with $\|g_L^{\text{int}}\| \approx 0$, Armijo backtracking slashes `steps` on the 6 non-ports down to $\sim 10^{-3}$, pinning them in place while the 2 ports stretch toward the partner (simultaneously causing **smaller collective drift AND higher internal `warp8`**!).
2. **Normalized-Direction `g / ||g||` Amplification (explains the remaining `1.22x` $\to$ `0.992x`):** Even after decoupling L and R step sizes (`decoupled_LR_armijo`), `g_R / ||g_R||` takes larger accepted right-sector steps on softer (lower-$K$) unsettled starts (`1.22x`). Removing `g / ||g||` normalization altogether (`unnormalized_gradflow`, even out to 64 sweeps where total drift `0.081` exceeds `prep32`'s Armijo drift `0.035`) eliminates the resistance asymmetry completely (`0.992x`, `0/8` wins) because a collective rigid right turn has **zero** internal score cost in both fresh and prepared sides.
3. **Genuine Landscape Change Does Exist — But Only for Internal Deformation, Not Collective Rigid Reorientation:** On seed 1700, 32 sweeps of isolated settling increases the smallest non-zero right-sector Hessian eigenvalue `hess_min_eig_nz` by **`20x`** (`0.0103 -> 0.2032`) and port curvature `K` from negative/small to `+0.30`. That genuine internal stiffness is **not** collective rotational inertia under unnormalized gradient flow, but it strongly interacts with Armijo backtracking!
