# Phase 3B Complete Result Tables (`RESULT_TABLES.md`)

All numbers below are drawn directly from `results/preflight_verification.json` and `results/main_ensemble_summary.json`. Every run (`96` Stage-I formation runs and `384` Stage-II rotational-disturbance/control branches) is retained in every denominator.

---

## 1. Preflight Verification Gate (`results/preflight_verification.json`)

| Preflight Verification Gate | Key Quantitative Check | Measured Result | Verdict |
| :--- | :--- | :--- | :--- |
| **Fixed-Adjacency Phase 3A Reference** | `BW3` enabled / skipped $\Delta C_{\mathrm{B1}}$; `P2` sum; `SW1` split; `CW1a` `D1` barrier | `-0.140625` / `+0.078125`; `P2 = +0.78125`; `SW1`: $\Delta_u = -0.01203, \Delta_v = +0.00868$ (`R1 = -0.00335`); `CW1a` `D1 = True` | **PASS** |
| **Near-Dependent $O(3)$ Witness Check** | Constructive frame reconstruction error at $\varepsilon = 1.01 \times 10^{-8}$ | `6.661e-16` (`certified_equivalent`) | **PASS** |
| **Wedge $O(3)$ Covariance & Non-Flat Multipath** | Diamond $(u, v_1, v_2, w)$, $\|H - I_3\|_F = 2.0$, 12 random $O(3)$ frames incl. reflections | Path $v_1$: $\ell_{\mathrm{prosp}} = 0.034074 < 0.25$ (**admitted**); Path $v_2$: $\ell_{\mathrm{prosp}} = 0.741181 \ge 0.25$ (**rejected**); max gauge drift `6.661e-16`; post-birth witness err `1.110e-15` | **PASS** |
| **Bijective Relabeling & Mapped Schedules** | 6-cycle variable-adjacency run (`8` births, `1` elimination, EMA $\eta=0.25$) + storage permutation | Cycle counters 100% identical; inverse-relabeled `canonical_sha256` exact match; permuted-storage mapped schedule match `True` | **PASS** |
| **Slot Capacity, Persistence, Rollback & Rebirth** | $\operatorname{deg}=\kappa$ saturation; 5 invalid commits; $K_{\mathrm{persist}}=2$; accommodation reset; rebirth ledger | Saturation blocked birth; `5/5` invalid commits rolled back with identical SHA-256; unexamined edges stayed at `0`; elimination released slot enabling birth; `forbid_rebirth=True` blocked rebirth | **PASS** |
| **Deterministic Compressed Ledger Replay** | `.jsonl.gz` serialization + full state reconstruction (`94` preflight + `16,143` main events) | `16 / 16` main ensemble episodes (`16,143` atomic events) + preflight episode verified bit-exact by `canonical_sha256` | **PASS** |

---

## 2. Overall Four-Branch Stage-II Rotational Retention (`96` Runs per Branch)

Disturbance protocol (`T_ret = 12` periods on 3 matched external boundary contacts): forward turn $+25^\circ \to +100^\circ$ (`P1..P4`), reverse turn $+75^\circ \to 0^\circ$ (`P5..P8`), recovery hold at $0^\circ$ (`P9..P12`). Lost registered edges remain in the denominator $|E_{\mathrm{reg}}|$ and incur $\theta_{\mathrm{elim}} = 0.75$ per lost edge in `Loss-Penalized Mismatch`.

| Stage-II Branch | Runs ($N$) | Dissolved / Survived | Reg. Edge Retention (`P12`) | Peak Drive Mismatch (`P4`, $100^\circ$) | Recovery Loss-Penalized Mismatch (`P12`) | Recovery Live Mismatch (`P12`) | Mean $\lambda_2$ (`P12`) | Tree-Pulled-Back Gram RMS (`P12`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Live_Driven`** | 96 | `0 / 96` | `1.0000` | `0.011680` | **`0.003823`** | `0.003966` | `2.7326` | **`0.028235`** |
| **`Live_Undriven`** | 96 | `0 / 96` | `1.0000` | `0.006358` | `0.003087` | `0.003415` | `2.7403` | `0.028646` |
| **`Frozen_PostForm_Driven`** | 96 | `0 / 96` | `1.0000` | `0.011611` | **`0.004041`** | `0.004041` | `2.2973` | **`0.027252`** |
| **`Twin_InitFixed_Driven`** | 96 | `0 / 96` | `1.0000` | **`0.028698`** | **`0.017203`** | `0.017203` | **`0.8374`** | **`0.038959`** |

**Core Isolation Contrast (`Frozen_PostForm_Driven` vs `Twin_InitFixed_Driven`):** Both branches execute **identical fixed-adjacency Stage-II refinement** under the exact same $100^\circ$ rotational drive; they differ **solely** by whether Stage-I local wedge formation and mismatch elimination occurred prior to `t = T_form`. Stage-I variable adjacency reduces post-disturbance mismatch by **`4.26x`** (`0.004041` vs `0.017203`), reduces peak-drive mismatch by **`2.47x`** (`0.011611` vs `0.028698`), increases algebraic connectivity $\lambda_2$ by **`2.74x`** (`2.2973` vs `0.8374`), and lowers internal Gram distortion by **`30.1%`** (`0.027252` vs `0.038959`). Continuing live variable adjacency during Stage II (`Live_Driven`) further lowers recovery mismatch to `0.003823` (`4.50x` below `Twin_InitFixed_Driven`) and raises $\lambda_2$ to `2.7326`.

---

## 3. Degree-Matched Rewired Initial Topology Control (`48` Original vs `48` Maslov-Sneppen Twins)

| Initial Graph Ensemble | Runs ($N$) | Mean Post-Form $|E|$ | Mean Stage-I Births | Mean Stage-I Elims | `Live_Driven` Retention (`P12`) | `Live_Driven` Loss-Penalized Mismatch (`P12`) | Dissolved |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Original Seeded Simple Graphs** | 48 | `34.4583` | `16.8125` | `1.3542` | `1.0000` | `0.002606` | `0` |
| **Degree-Matched Rewired Twins** | 48 | `35.0417` | `17.3542` | `1.3125` | `1.0000` | `0.005040` | `0` |

Both original graphs and their exact degree-sequence-matched Maslov-Sneppen rewired twins exhibit the same qualitative Stage-I wedge densification (`~17` births, `~1.3` eliminations) and sharply outperform `Twin_InitFixed_Driven`, while higher-order initial cycle placement shifts residual `Loose_Modes` mismatch modestly (`0.002606` vs `0.005040`).

---

## 4. Complete 32-Cell Breakdown (`n = 3` Seeds per Cell; Original & Rewired Ensembles)

| Cell (`Density | Graph | Modes | Memory`) | Post-Form $|E|$ | Open Wedges | Cap+Ledg Eligible | Births / Elims | $\lambda_2$ Var / Fixed | `Live_Driven` Pen. $\ell$ (`P12`) | `Frozen_Post` Pen. $\ell$ (`P12`) | `Twin_InitFixed` Pen. $\ell$ (`P12`) | `Live_Driven` / `Twin_Fixed` Gram RMS |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `sparse | orig | tight | none` | 32.00 | 86.67 | 18.00 | 18.00 / 0.00 | 1.642 / 0.305 | 0.000610 | 0.000474 | 0.000531 | 0.00118 / 0.00220 |
| `sparse | orig | tight | fixed_aligned` | 32.00 | 86.67 | 18.00 | 18.00 / 0.00 | 1.642 / 0.305 | 0.000603 | 0.000602 | 0.000694 | 0.00132 / 0.00125 |
| `sparse | orig | tight | fixed_random` | 32.00 | 86.67 | 18.00 | 18.00 / 0.00 | 1.642 / 0.305 | 0.002241 | 0.002245 | 0.005877 | **0.00292 / 0.01549** |
| `sparse | orig | tight | adaptive_ema` | 32.00 | 86.67 | 18.00 | 18.00 / 0.00 | 1.642 / 0.305 | 0.000614 | 0.000479 | 0.000499 | 0.00116 / 0.00209 |
| `sparse | orig | loose | none` | 29.67 | 88.67 | 42.67 | 18.33 / 2.67 | 1.178 / 0.305 | **0.003347** | **0.003754** | **0.048596** | 0.06383 / 0.05898 |
| `sparse | orig | loose | fixed_aligned` | 29.67 | 88.67 | 42.67 | 18.33 / 2.67 | 1.178 / 0.305 | **0.007692** | **0.007807** | **0.053412** | 0.05144 / 0.05168 |
| `sparse | orig | loose | fixed_random` | 29.67 | 88.33 | 43.00 | 18.33 / 2.67 | 1.178 / 0.305 | **0.007083** | **0.007243** | **0.056458** | **0.06851 / 0.09107** |
| `sparse | orig | loose | adaptive_ema` | 29.67 | 88.67 | 42.67 | 18.33 / 2.67 | 1.178 / 0.305 | **0.004064** | **0.004349** | **0.047227** | 0.06295 / 0.06308 |
| `sparse | rewired | tight | none` | 32.00 | 67.67 | 18.00 | 18.00 / 0.00 | 1.624 / 0.256 | 0.000746 | 0.000805 | 0.003272 | **0.00245 / 0.01426** |
| `sparse | rewired | tight | fixed_aligned` | 32.00 | 67.67 | 18.00 | 18.00 / 0.00 | 1.624 / 0.256 | 0.001049 | 0.001082 | 0.002795 | **0.00327 / 0.01163** |
| `sparse | rewired | tight | fixed_random` | 32.00 | 67.67 | 18.00 | 18.00 / 0.00 | 1.624 / 0.256 | 0.004357 | 0.004173 | 0.004349 | **0.00711 / 0.01656** |
| `sparse | rewired | tight | adaptive_ema` | 32.00 | 67.67 | 18.00 | 18.00 / 0.00 | 1.624 / 0.256 | 0.001018 | 0.001086 | 0.002838 | **0.00318 / 0.01304** |
| `sparse | rewired | loose | none` | 28.67 | 61.67 | 35.33 | 16.00 / 1.33 | 0.935 / 0.256 | 0.014565 | 0.015313 | 0.040250 | 0.11625 / 0.14557 |
| `sparse | rewired | loose | fixed_aligned` | 28.67 | 61.67 | 35.33 | 16.00 / 1.33 | 0.935 / 0.256 | 0.016292 | 0.016653 | 0.043545 | 0.09971 / 0.12751 |
| `sparse | rewired | loose | fixed_random` | 29.33 | 64.33 | 37.00 | 16.33 / 1.00 | 0.935 / 0.256 | **0.016873** | **0.016861** | **0.081047** | 0.07263 / 0.08534 |
| `sparse | rewired | loose | adaptive_ema` | 28.67 | 61.67 | 35.33 | 16.00 / 1.33 | 0.935 / 0.256 | 0.015241 | 0.015247 | 0.042092 | 0.10627 / 0.13545 |
| `dense | orig | tight | none` | 39.33 | 74.33 | 15.33 | 15.33 / 0.00 | 3.500 / 1.528 | 0.000386 | 0.000133 | 0.000888 | 0.00103 / 0.00159 |
| `dense | orig | tight | fixed_aligned` | 39.33 | 74.33 | 15.33 | 15.33 / 0.00 | 3.500 / 1.528 | 0.000438 | 0.000336 | 0.001038 | 0.00157 / 0.00203 |
| `dense | orig | tight | fixed_random` | 39.33 | 74.33 | 15.33 | 15.33 / 0.00 | 3.500 / 1.528 | **0.000051** | **0.000062** | **0.002613** | **0.00047 / 0.00201** |
| `dense | orig | tight | adaptive_ema` | 39.33 | 74.33 | 15.33 | 15.33 / 0.00 | 3.500 / 1.528 | 0.000318 | 0.000115 | 0.000859 | 0.00092 / 0.00142 |
| `dense | orig | loose | none` | 36.67 | 74.67 | 30.67 | 15.33 / 2.67 | 2.207 / 1.528 | 0.002886 | 0.004868 | 0.011999 | **0.03987 / 0.06124** |
| `dense | orig | loose | fixed_aligned` | 36.67 | 74.33 | 30.33 | 15.33 / 2.67 | 2.207 / 1.528 | 0.004356 | 0.006132 | 0.015605 | **0.04533 / 0.06214** |
| `dense | orig | loose | fixed_random` | 37.33 | 73.33 | 31.00 | 16.33 / 3.00 | 2.427 / 1.528 | **0.004483** | **0.004885** | **0.020994** | **0.02931 / 0.06190** |
| `dense | orig | loose | adaptive_ema` | 36.67 | 74.67 | 30.67 | 15.33 / 2.67 | 2.207 / 1.528 | 0.002525 | 0.004645 | 0.013360 | **0.03989 / 0.06274** |
| `dense | rewired | tight | none` | 39.67 | 78.00 | 15.67 | 15.67 / 0.00 | 3.632 / 1.261 | 0.000097 | 0.000100 | 0.001531 | 0.00066 / 0.00314 |
| `dense | rewired | tight | fixed_aligned` | 39.67 | 78.00 | 15.67 | 15.67 / 0.00 | 3.632 / 1.261 | 0.000073 | 0.000078 | 0.001670 | 0.00049 / 0.00357 |
| `dense | rewired | tight | fixed_random` | 39.67 | 78.00 | 15.67 | 15.67 / 0.00 | 3.632 / 1.261 | 0.002284 | 0.001596 | 0.006209 | **0.00322 / 0.01189** |
| `dense | rewired | tight | adaptive_ema` | 39.67 | 78.00 | 15.67 | 15.67 / 0.00 | 3.632 / 1.261 | 0.000098 | 0.000099 | 0.001508 | 0.00064 / 0.00295 |
| `dense | rewired | loose | none` | 39.67 | 81.33 | 34.67 | 19.67 / 4.00 | 3.606 / 1.261 | **0.000793** | **0.000947** | **0.007348** | 0.02042 / 0.03267 |
| `dense | rewired | loose | fixed_aligned` | 39.67 | 81.33 | 34.67 | 19.67 / 4.00 | 3.606 / 1.261 | 0.002181 | 0.002551 | 0.010376 | 0.02063 / 0.03410 |
| `dense | rewired | loose | fixed_random` | 39.67 | 81.33 | 34.67 | 19.67 / 4.00 | 3.606 / 1.261 | **0.003383** | **0.003168** | **0.013333** | **0.01481 / 0.03444** |
| `dense | rewired | loose | adaptive_ema` | 39.67 | 81.33 | 34.67 | 19.67 / 4.00 | 3.606 / 1.261 | **0.001596** | **0.001438** | **0.007688** | 0.02008 / 0.03369 |

---

## 5. Post-Run Combinatorial Survivor Taxonomy (`N = 12` Exact Incidence Criteria)

| Taxonomy Class | Exact Combinatorial Criterion | Post-Formation (`t = T_form`) | Post-Disturbance `Live_Driven` (`P12`) |
| :--- | :--- | :---: | :---: |
| `exact_polyhedral:tetrahedral_K4` | Exact isomorphism to $K_4$ ($4\text{V}, 6\text{E}$) | `0` | `0` |
| `exact_polyhedral:octahedral_K222` | Exact isomorphism to $K_{2,2,2}$ ($6\text{V}, 12\text{E}$) | `0` | `0` |
| `exact_polyhedral:cubical_Q3` | Exact isomorphism to $Q_3$ ($8\text{V}, 12\text{E}$) | `0` | `0` |
| `exact_polyhedral:cuboctahedral` | Exact isomorphism to $L(Q_3)$ ($12\text{V}, 24\text{E}, [4]^{12}$) | `0` | `0` |
| `exact_polyhedral:icosahedral` | Exact isomorphism to icosahedron ($12\text{V}, 30\text{E}, [5]^{12}$) | `0` | `0` |
| **`dense_irregular_core`** | Non-polyhedral connected core with $|E| \ge \lfloor 1.75 N \rceil$ and 2-core $\ge \lceil 0.75 N \rceil$ | **`96`** | **`96`** |
| `dissolved` | $|V_{\mathrm{LCC}}| < 3$ or $|E| = 0$ *(see `SENSITIVITY_AND_CONTROLS.md` for attrition/dissolution stress regime)* | `0` | `0` |
