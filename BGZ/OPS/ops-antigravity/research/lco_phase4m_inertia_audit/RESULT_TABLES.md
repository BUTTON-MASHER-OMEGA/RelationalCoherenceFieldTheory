# Phase 4M — Complete Result Tables

All experiments executed on a single CPU thread (`MKL=1`, `OpenMP=1`) in `C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4m_inertia_audit\`. Raw per-trial CSVs and JSON summaries are co-located in this directory.

---

## Table 1: Investigation A — Phase 4L Reproduction & Optimizer Ablations (`seeds 1700..1707`, $N = 8$ seeds)

| Condition | `0 vs 32` Wins | `0 vs 32` Median `drift8` (`short / prep32`, Ratio) | `4 vs 32` Wins | `4 vs 32` Median `drift8` (`short / prep32`, Ratio) | `prep32` Higher `warp8` (`0v32` / `4v32`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Codex Baseline Armijo** (reset `0.1`, exact diff `0.0`) | `8/8` | `0.1918 / 0.0351` (`5.47x`) | `8/8` | `0.1984 / 0.0411` (`4.82x`) | `6/8` / `7/8` |
| **Armijo, Reversed Contact Order** | `8/8` | `0.1653 / 0.0723` (`2.29x`) | `8/8` | `0.1973 / 0.0778` (`2.53x`) | `8/8` / `8/8` |
| **Armijo, Retained Steps** (no branch reset) | `8/8` | `0.1860 / 0.0062` (`30.16x`) | `8/8` | `0.1763 / 0.0061` (`28.72x`) | `0/8` / `0/8` |
| **Decoupled L/R Armijo** (separate `steps_L`, `steps_R`) | `6/8` | `0.1616 / 0.1329` (`1.22x`) | `6/8` | `0.1501 / 0.1350` (`1.11x`) | `6/8` / `6/8` |
| **Unnormalized Flow** (`lr=0.8`, 8 sweeps) | `4/8` | `0.0104 / 0.0102` (`1.024x`) | `5/8` | `0.0107 / 0.0107` (`1.004x`) | `0/8` / `4/8` |
| **Unnormalized Flow** (`lr=2.0`, 8 sweeps) | `2/8` | `0.0277 / 0.0275` (`1.010x`) | `4/8` | `0.0293 / 0.0293` (`0.999x`) | `1/8` / `5/8` |
| **Unnormalized Flow** (`lr=4.0`, 8 sweeps) | `3/8` | `0.0626 / 0.0667` (`0.938x`) | `3/8` | `0.0675 / 0.0646` (`1.046x`) | `2/8` / `4/8` |
| **Unnormalized Flow** (`lr=0.8`, 64 sweeps) | `0/8` | `0.0811 / 0.0817` (`0.992x`) | `2/8` | `0.0894 / 0.0895` (`0.998x`) | `2/8` / `2/8` |

---

## Table 2: Investigation B — Preparation Duration $T$ vs. $T_{\text{ref}} = 32$ (`seeds 2100..2111`, $N = 12$ seeds, `exp_b_relaxation.csv`)

| Prep $T$ | `grad_L_rms` | `score_sum` | `K_port` | `hess_min_eig_nz` | Non-Port Contact Step | Armijo `drift8` (`T / ref32`) | Armijo `T < 32` | Armijo `warp8(T)` | Unnorm `drift8` (`T / ref32`) | Unnorm `T < 32` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `4.22e-2` | `0.359792` | `0.0072` | `-0.4909` | `0.0794` | `0.1589 / 0.0632` | `0/12` | `0.0381` | `0.0255 / 0.0264` | `7/12` |
| `1` | `2.60e-2` | `0.308319` | `0.1726` | `-0.0421` | `0.0654` | `0.1367 / 0.0644` | `0/12` | `0.0395` | `0.0211 / 0.0208` | `6/12` |
| `4` | `7.89e-3` | `0.271169` | `0.2960` | `+0.2003` | `0.0439` | `0.1717 / 0.0562` | `0/12` | `0.0391` | `0.0281 / 0.0281` | `7/12` |
| `8` | `2.92e-3` | `0.263789` | `0.3051` | `+0.2142` | `0.0268` | `0.1450 / 0.0570` | `0/12` | `0.0371` | `0.0278 / 0.0275` | `4/12` |
| `16` | `2.83e-4` | `0.259655` | `0.3059` | `+0.2195` | `0.0174` | `0.0926 / 0.0586` | `1/12` | `0.0371` | `0.0240 / 0.0240` | `7/12` |
| **`32`** | **`1.15e-5`** | `0.259521` | `0.3059` | `+0.2196` | **`0.0126`** | **`0.0603 / 0.0603`** | — | **`0.0499`** | `0.0241 / 0.0241` | — |
| `64` | `0.0` (`<1e-13`) | `0.259521` | `0.3059` | `+0.2196` | `0.0231` | `0.1334 / 0.0541` | **`0/12`** | `0.0308` | `0.0235 / 0.0234` | `3/12` |
| `128` | `0.0` (`<1e-13`) | `0.259521` | `0.3059` | `+0.2196` | `0.0252` | `0.1524 / 0.0548` | **`1/12`** | `0.0308` | `0.0235 / 0.0234` | `3/12` |
| **`128 + 1e-5 L-kick`** | `~1e-5` | `0.259521` (`Δ<3e-10`) | `0.3059` | `+0.2196` | *crushed* | **`0.0601 / 0.0634`** | **`9/12`** | **`0.0501`** | — | — |

---

## Table 3: Investigation C — Six Preparation Histories vs. `iso_32` (`seeds 2200..2211`, $N = 12$ seeds, `exp_c_history.csv`)

| History | `grad_L_rms` | `score_sum` | `K_port` | `hess_min_eig_nz` | Armijo `drift8` (`hist / iso_32`) | Armijo `hist < iso_32` | Unnorm `drift8` | Unnorm `hist < iso_32` |
| :--- |---:|---:|---:|---:|---:|---:|---:|---:|
| `iso_32` | `1.16e-5` | `0.259521` | `0.3057` | `0.2196` | `0.0718 / 0.0718` | — | `0.0317` | — |
| `iso_128` | `0.0` | `0.259521` | `0.3058` | `0.2196` | `0.1520 / 0.0554` | **`0/12`** | `0.0269` | `8/12` |
| `gradual_comp` | `2.43e-5` | `0.259521` | `0.3058` | `0.2196` | `0.0605 / 0.0796` | `7/12` | `0.0258` | `7/12` |
| `abrupt_comp` | `9.70e-6` | `0.259521` | `0.3058` | `0.2196` | `0.0700 / 0.0785` | `7/12` | `0.0290` | `5/12` |
| `perturb_recover` | `1.81e-4` | `0.259524` | `0.3058` | `0.2196` | `0.0943 / 0.0671` | `2/12` | `0.0298` | `7/12` |
| `prior_partner` | `4.20e-6` | `0.259521` | `0.3058` | `0.2196` | `0.0560 / 0.0563` | `5/12` | `0.0261` | `6/12` |

*Nested regression note:* Adding history dummies to a linear model of `log(grad_L_rms)` + scalar state observables raised $R^2$ from `0.1446` to `0.3681` ($\Delta R^2 = 0.2236$, $p = 0.0005$) **solely because of the non-monotonic `norm < 1e-13` discontinuity at `iso_128`** (which a linear `log(grad_L_rms)` term cannot fit!). Among the four histories above `1e-13` (`iso_32`, `gradual_comp`, `abrupt_comp`, `prior_partner`), all lie in `0.056–0.072` with `5/12`–`7/12` (chance).

---

## Table 4: Investigations D & F — Dominance & Internal Accommodation (`seeds 2300..2311`, $N = 12$ seeds, `exp_d_dominance.csv`)

| Comparison | Armijo `prep32` Less Self Drift | Armijo `prep32` More Partner Pull (`t=8` / `t=32`) | Median Partner Pull (`prep32 / short`, `t=8`) | Both Nearer `prep32` vs `short` Ref (`t=32`) | Median `warp_pnp8` (`prep32 / short`) | Median Recovery Sweeps (`prep32 / short`) | Unnorm Less Drift / More Pull |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`0 vs 32`** | `12/12` | `11/12` / `10/12` | `0.2736 / 0.0549` | `1/24` vs `0/24` | `0.0676 / 0.0441` | `7.5 / 8.0` | `1/12` / `5/12` |
| **`4 vs 32`** | `12/12` | `11/12` / `10/12` | `0.3181 / 0.0525` | `4/24` vs `0/24` | `0.0732 / 0.0543` | `8.0 / 8.0` | `5/12` / `7/12` |
| **`32 vs 32`** | — | `11/12` (less-drifted pulls more) | — | — | — | — | — |

---

## Table 5: Investigation E — Held-Out Candidate Relational Inertia Predictors (`seeds 2400..2411`, $N = 12$ seeds, `exp_e_predictors.csv`)

| Predictor (Expected Sign with `drift8`) | `mixed_4vs32` Armijo (`hits`, $\rho$) | `mixed_4vs32` Unnorm (`hits`, $\rho$) | `equal_32vs32` Armijo (`hits`, $\rho$) | `equal_32vs32` Unnorm (`hits`, $\rho$) | `degree_2vs6` Armijo (`hits`, $\rho$) | `degree_2vs6` Unnorm (`hits`, $\rho$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `grad_L_rms` (`+`) | **`12/12`** (`+0.682`) | `4/12` (`+0.016`) | `9/12` (`+0.391`) | `10/12` (`-0.087`) | `5/12` (`-0.470`) | `5/12` (`-0.256`) |
| `score_sum` (`+`) | `11/12` (`+0.704`) | `5/12` (`+0.124`) | `9/12` (`+0.373`) | `10/12` (`-0.084`) | `4/12` (`-0.436`) | `0/12` (`-0.630`) |
| `K_port` (`-`, Codex baseline) | `9/12` (`-0.390`) | `5/12` (`-0.058`) | `7/12` (`-0.084`) | `6/12` (`+0.093`) | `4/12` (`+0.206`) | **`0/12`** (`+0.652`) |
| **`hess_min_eig_nz`** (`-`) | `11/12` (`-0.650`) | `5/12` (`-0.044`) | `7/12` (`-0.007`) | `8/12` (`+0.095`) | `8/12` (`-0.233`) | **`12/12`** (`-0.657`) |
| `hess_eff_port_rel_stiff` (`-`) | `9/12` (`-0.208`) | `7/12` (`-0.709`) | `8/12` (`+0.046`) | `9/12` (`+0.224`) | `7/12` (`-0.297`) | `9/12` (`-0.530`) |
| **`hess_accommodation_ratio`** (`-`) | `8/12` (`-0.138`) | `8/12` (`-0.715`) | **`10/12`** (`+0.038`) | `9/12` (`+0.060`) | `6/12` (`-0.308`) | `10/12` (`-0.602`) |
| `probe_nonport_drift` (`+`) | `8/12` (`-0.172`) | `2/12` (`-0.210`) | `5/12` (`+0.190`) | `2/12` (`-0.304`) | `6/12` (`-0.270`) | `2/12` (`-0.230`) |
| `degree` / `prep_dur` (`-`) | `12/12` (`-0.710`) | `4/12` (`-0.036`) | *tied* | *tied* | `8/12` (`-0.385`) | **`12/12`** (`-0.771`) |
