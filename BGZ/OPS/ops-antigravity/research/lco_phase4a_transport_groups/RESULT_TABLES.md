# LCO Phase 4A — Machine-Verified Result Tables

All tables below are extracted directly from `results/preflight_and_theorems.json`, `results/phase4a_summary.json`, `results/phase4a_all_arms.json`, and `results/phase4a_witness_traces.jsonl.gz` (`218` completed checkpointed arms; `26` bit-exact replayed witness traces / `1,952` events).

---

## 1. Seeded Quaternionic Group Families & Section 1 Positive Control

Positive control on `G5_binary_icosahedral_2I` with $\phi = (1+\sqrt{5})/2$, $A = (\phi, 0, \phi^{-1}, 1)/2$, $B = (\phi, 0, -\phi^{-1}, 1)/2$ in exact $\mathbb{Q}(\sqrt{5}, \sqrt{2})$ arithmetic:
- Power identities: $A^5 = -1$ (`True`), $B^5 = -1$ (`True`), $(AB)^3 = -1$ (`True`).
- Closure size: `120` distinct unit quaternions.
- Nearest-neighbor graph on $S^3 \subset \mathbb{R}^4$: `120` vertices, uniform degree `12`, `720` edges, nearest distinct inner product $\phi/2 = 0.809016994375$ (`abs_err = 0.0`).
- Graph isomorphism verified (`nx.is_isomorphic == True`) against:
  1. `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py` (`SixHundredCell`),
  2. `rcf/src/existing_python/600cell_adjacency.txt`,
  3. Independent standard 600-cell coordinate construction (`8` axis permutations + `16` half-integer sign combinations + `96` even permutations of $(\pm\phi, \pm 1, \pm\phi^{-1}, 0)/2$).

| Group Family | Finite | Generator Half-Angles ($^\circ$) | Ordinary $\|\mathcal{H}_0\|$ | $-1 \in \mathcal{H}_0$ | Enlarged $\|\widetilde{\mathcal{H}}_0\|$ | Central Quotient $\|\overline{\mathcal{H}}_0\|$ | Ambient Table / Qualification |
|---|:---:|---:|---:|:---:|---:|---:|---|
| `G0_trivial` | Yes | `(0.0, 0.0)` | `1` | No | `2` | `1` | Exact table (`size = 2`, includes $\pm 1$) |
| `G1_cyclic_C5` | Yes | `(72.0, 72.0)` | `5` | No | `10` | `5` | Exact table (`size = 10`, includes $\pm 1$) |
| `G2_dicyclic_2D5` | Yes | `(36.0, 90.0)` | `20` | Yes | `20` | `10` | Exact table (`size = 20`) |
| `G3_binary_tetrahedral_2T` | Yes | `(60.0, 60.0)` | `24` | Yes | `24` | `12` | Exact table (`size = 24`) |
| `G4_binary_octahedral_2O` | Yes | `(45.0, 60.0)` | `48` | Yes | `48` | `24` | Exact table (`size = 48`) |
| `G5_binary_icosahedral_2I` | Yes | `(36.0, 36.0)` | `120` | Yes | `120` | `60` | Exact table (`size = 120`, 600-cell) |
| `G6_generic_quaternionic` | No | `(36.8699, 36.8699)` | `null` ($\infty$) | No (at cap) | `null` ($\infty$) | `null` ($\infty$) | `float_bfs(depth=10, cap=512, tol=1e-8)` (`unresolved_exceeded_cap`) |

---

## 2. Section 1 & Section 2 Preflight & Operator-Algebra Verification Summary

| Verification Check | Target / Scope | Outcome | Numerical / Structural Detail |
|---|---|:---:|---|
| Alt root, spanning tree, & chord orientation | `Butterfly_5V` (`2I`) | **PASS** | Constructive $S^3$ conjugacy verified (`Hausdorff err = 4.653e-16`) |
| Random site-local $S^3$ frames + relabeling | `K4_4V` (`2I`) | **PASS** | Constructive $S^3$ conjugacy verified (`Hausdorff err = 9.232e-16`) |
| Odd-order $-1 \notin \mathcal{H}$ sign distinction | `G1_cyclic_C5` (`order 5`) | **PASS** | $q \neq -q$ preserved; central sign flip toggles $\|\mathcal{H}\|: 5 \to 10 \to 5$ while $\|\widetilde{\mathcal{H}}\| = 10$ |
| Open-edge product non-invariance control | Unrelated local $S^3$ frames | **PASS** | Raw open-edge product scalar trace shifts by `1.310811` (invalid as group diagnostic) |
| Exhaustive 1-step `WEDGE_SYNC` on `Butterfly_5V` (`2I`) | `6` elementary clones | **PASS** | `0 / 6` retain $2I$; **`6 / 6` (`100%`) collapse $120 \to 10$ ($C_{10}$)** |
| Exhaustive 1-step `WEDGE_SYNC` on `K4_4V` ($g_3 = AB$, `2I`) | `12` elementary clones | **PASS** | **`12 / 12` (`100%`) retain $2I$ (`120 -> 120`)** via non-flat base cycle redundancy |
| Exhaustive 1-step `WEDGE_SYNC` on `K4_alt_BA` ($g_3 = BA$, `2I`) | `12` elementary clones | **PASS** | **`6 / 12` retain $2I$ (`120`)**, **`6 / 12` collapse $2I \to C_{10}$ or $C_6$** (`3` no-ops on flat base) |
| Exhaustive 1-step `WEDGE_SYNC` on `K4_dup_A` ($g_3 = A$, `2I`) | `12` elementary clones | **PASS** | **`8 / 12` retain $2I$ (`120`)**, **`4 / 12` collapse $2I \to C_{10}$** |
| Multi-step $\widetilde{\mathcal{H}}_{t+1} \subseteq \widetilde{\mathcal{H}}_t$ monotonicity | `300` random 8-step chains | **PASS** | `0` subset violations; `345` strict losses observed; **`0` recoveries after strict loss** |
| LCO evaluation non-mutation & invalid-write rollback | `K4_alt_BA` (`2I`) | **PASS** | `0` evaluation drift; `4 / 4` malformed writes rolled back atomically |
| 6-sweep driven + EMA local $S^3$ frame covariance | `K4_alt_BA` (`2I`, $\gamma=0.4, \eta=0.25$) | **PASS** | `24` mode + `3` transport commits; max score drift `1.332e-15`, max final state drift `3.110e-16` |

---

## 3. Global & Cohort Opportunity and Decision Accounting (`218` Arms)

Across all `218` trajectories (`11,448` vertex opportunities, `15,696` edge opportunities):
- **Mode proposals:** `46,585` offered, `10,983` accepted, `35,602` rejected.
- **Transport proposals:** `16,872` non-noop offered (`16,301` duplicate/no-op skipped), `1,854` accepted (`1,315` `CENTRAL_SIGN_FLIP`s, including `1,189` in `diagnostic_blind_transport`; `539` noncentral `WEDGE_SYNC`s), `15,018` rejected.
- **Group-breaking vs. preserving transport offers:** `2,359` group-breaking offers (`503` accepted, `1,856` rejected by local score); `364` noncentral subgroup-preserving offers (`128` accepted, `236` rejected by local score).
- **Policy disagreements across trajectory offers:** `0` `R1` vs `R2` disagreements on trajectory offers (`2` `R1` vs `R2` disagreements found in frozen critical censuses on `G1_cyclic_C5`, where `R1` accepted $\Delta_{v_1} + \Delta_{v_3} = -0.0925 + 0.0614 = -0.0310 < 0$ while `R2` vetoed $\Delta_{v_3} > 0$); `5,478` `P2` vs `R2` disagreements; `15,749` same-state rejected offers where `diagnostic_blind_transport` would commit (`1,991` of which would immediately break the current subgroup).

| Cohort | Arms | Mode Off / Acc | Trans Off (`No-op`) | Sign / Wedge Acc | Trans Rej | Breaking Off / Acc / Rej | Noncentral Preserving Off / Acc | `R1` / `P2` vs `R2` Disagreements |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `primary_grid` | `84` | `18,057 / 4,437` | `6,981 (7,802)` | `78 / 220` | `6,683` | `853 / 130 / 723` | `176 / 76` | `0 / 2,481` |
| `k4_layout_control` (`K4_alt_BA`) | `24` | `3,404 / 1,148` | `2,074 (2,986)` | `18 / 78` | `1,978` | `184 / 46 / 138` | `34 / 16` | `0 / 503` |
| `move_and_blind_control` | `54` | `11,807 / 2,776` | `2,592 (383)` | `1,190 / 107` | `1,295` | `236 / 236 / 0` | `9 / 9` | `0 / 778` |
| `memory_policy_mode_control` (`2I`) | `36` | `7,209 / 1,661` | `3,221 (3,549)` | `29 / 109` | `3,083` | `525 / 72 / 453` | `62 / 21` | `0 / 938` |
| `mode_prerelaxed_control` (`24` sw) | `20` | `6,108 / 961` | `2,004 (1,581)` | `0 / 25` | `1,979` | `561 / 19 / 542` | `83 / 6` | `0 / 778` |
| **Total** | **`218`** | **`46,585 / 10,983`** | **`16,872 (16,301)`** | **`1,315 / 539`** | **`15,018`** | **`2,359 / 503 / 1,856`** | **`364 / 128`** | **`0 / 5,478`** |

---

## 4. Primary Grid Results (`84` Arms: `R2`, `M_fine`, `T_full`, $\gamma = 0$)

Initial internal mismatch mean is averaged across `seed_101` ($10^\circ$ cone), `seed_102` ($40^\circ$ cone), and `seed_103` (Haar $S^3$). Final ordinary orders are reported per seed `(s101, s102, s103)`.

| Carrier | Group Family | Half-Angles ($^\circ$) | Mean Init $\bar{\ell}_0$ | Undriven Retained ($\mathcal{H} / \widetilde{\mathcal{H}}$ of 3) | Driven Retained ($\mathcal{H} / \widetilde{\mathcal{H}}$ of 3) | Final $\|\mathcal{H}\|$ Undriven `(s101,s102,s103)` | Final $\|\mathcal{H}\|$ Driven `(s101,s102,s103)` | Wedge / Sign Acc | Breaking Off / Rej |
|---|---|---:|---:|:---:|:---:|---|---|---:|---:|
| `Butterfly_5V` | `G0_trivial` | `0, 0` | `0.4561` | `3 / 3` | `3 / 3` | `(1, 1, 1)` | `(1, 1, 1)` | `0 / 8` | `8 / 4` |
| `Butterfly_5V` | `G1_cyclic_C5` | `72, 72` | `0.6136` | `0 / 0` | `0 / 0` | `(1, 1, 1)` | `(1, 1, 1)` | `12 / 8` | `14 / 4` |
| `Butterfly_5V` | `G2_dicyclic_2D5` | `36, 90` | `0.6273` | `0 / 0` | `0 / 0` | `(1, 10, 1)` | `(1, 1, 1)` | `11 / 6` | `107 / 96` |
| `Butterfly_5V` | `G3_binary_tetrahedral_2T` | `60, 60` | `0.5506` | `0 / 0` | `0 / 0` | `(1, 6, 1)` | `(1, 1, 1)` | `11 / 6` | `102 / 89` |
| `Butterfly_5V` | `G4_binary_octahedral_2O` | `45, 60` | `0.5545` | `0 / 0` | `0 / 0` | `(1, 1, 2)` | `(1, 1, 2)` | `12 / 8` | `150 / 138` |
| `Butterfly_5V` | `G5_binary_icosahedral_2I` | `36, 36` | `0.5314` | `0 / 0` | `0 / 0` | `(1, 10, 1)` | `(1, 1, 1)` | `11 / 6` | `109 / 96` |
| `Butterfly_5V` | `G6_generic_quaternionic` | `36.9, 36.9` | `0.5330` | `1 / 1` | `0 / 0` | `(1, inf, 1)` | `(1, 1, 1)` | `11 / 6` | `49 / 44` |
| `K4_4V` ($g_3=AB$) | `G0_trivial` | `0, 0` | `0.5069` | `2 / 3` | `2 / 3` | `(1, 1, 2)` | `(1, 1, 2)` | `0 / 4` | `72 / 72` |
| `K4_4V` ($g_3=AB$) | `G1_cyclic_C5` | `72, 72` | `0.5949` | `0 / 0` | `0 / 0` | `(1, 1, 2)` | `(1, 1, 2)` | `10 / 4` | `78 / 72` |
| `K4_4V` ($g_3=AB$) | `G2_dicyclic_2D5` | `36, 90` | `0.5530` | `0 / 0` | `0 / 0` | `(1, 1, 1)` | `(1, 1, 1)` | `24 / 4` | `42 / 28` |
| `K4_4V` ($g_3=AB$) | `G3_binary_tetrahedral_2T` | `60, 60` | `0.6332` | `0 / 0` | `0 / 0` | `(1, 1, 1)` | `(1, 1, 1)` | `32 / 6` | `48 / 36` |
| `K4_4V` ($g_3=AB$) | `G4_binary_octahedral_2O` | `45, 60` | `0.6147` | `0 / 0` | `0 / 0` | `(1, 1, 1)` | `(1, 1, 1)` | `26 / 4` | `30 / 18` |
| `K4_4V` ($g_3=AB$) | `G5_binary_icosahedral_2I` | `36, 36` | `0.5284` | `0 / 0` | `0 / 0` | `(1, 1, 1)` | `(1, 1, 1)` | `30 / 4` | `30 / 18` |
| `K4_4V` ($g_3=AB$) | `G6_generic_quaternionic` | `36.9, 36.9` | `0.5247` | `0 / 0` | `0 / 0` | `(1, 1, 1)` | `(1, 1, 1)` | `30 / 4` | `14 / 8` |

*Note on `Butterfly_5V | G6_generic_quaternionic` (`s102 undriven`):* One triangle collapsed (`1` wedge sync accepted), leaving a single Pythagorean generator $g_2$ of irrational angle $\arccos(4/5)$, which still generates an infinite dense cyclic subgroup $\mathbb{Z} \subset S^1 \subset S^3$ (`is_closed = False`), whereas its non-abelian 2-generator structure was reduced to 1-generator abelian closure.

---

## 5. Control Set A — Same Initial Subgroup, Different Loop Layout on $K_4$ (`K4_4V` $g_3 = AB$ vs `K4_alt_BA` $g_3 = BA$)

| Group Family | `K4_4V` ($g_3 = AB$) Retained (`of 6`) | `K4_alt_BA` ($g_3 = BA$) Retained (`of 6`) | `K4_4V` Final Orders (`6` arms) | `K4_alt_BA` Final Orders (`6` arms) | `K4_4V` Noncentral Wedge Accepts | `K4_alt_BA` Noncentral Wedge Accepts |
|---|:---:|:---:|---|---|---:|---:|
| `G2_dicyclic_2D5` | `0 / 6` | `0 / 6` | `[1, 1, 1, 1, 1, 1]` | `[1, 1, 1, 1, 1, 1]` | `24` | `20` |
| `G3_binary_tetrahedral_2T` | `0 / 6` | `0 / 6` | `[1, 1, 1, 1, 1, 1]` | `[1, 1, 1, 1, 1, 1]` | `32` | `24` |
| `G4_binary_octahedral_2O` | `0 / 6` | `0 / 6` | `[1, 1, 1, 1, 1, 1]` | `[1, 1, 1, 1, 1, 1]` | `26` | `20` |
| `G5_binary_icosahedral_2I` | `0 / 6` | `0 / 6` | `[1, 1, 1, 1, 1, 1]` | `[1, 1, 1, 1, 3, 3]` | `30` | `14` |

---

## 6. Control Sets B & C — Move-Family, Diagnostic-Blind, Memory, `R1`, & `M_coarse` Controls

| Cohort / Variant | Carriers Tested | Arms | Ordinary Group Retained | Noncentral Wedge Accepts | Sign-Flip Accepts | Breaking Proposals Rejected by Score |
|---|---|---:|:---:|---:|---:|---:|
| `T_none` (frozen transport control) | `BF_5V, K4_4V, K4_alt_BA` | `18` (`12` on `2I`) | **`18 / 18` (`100%`)** | `0` | `0` | `0` (`0` offered) |
| `T_sign_only` (central sign flips only) | `BF_5V, K4_4V, K4_alt_BA` | `18` (`12` on `2I`) | **`18 / 18` (`100%`)** | `0` | `1` | `0` (`0` breaking offered on `2T, 2I`; `0` accepted on `C5`) |
| `diagnostic_blind_transport` (unscored `T_full`) | `BF_5V, K4_4V, K4_alt_BA` | `18` (`12` on `2I`) | **`0 / 18` (`0%`)** | `107` | `1,189` | `0` (all collapses to `{±1}` order `2`) |
| `mem_fixed_g04` ($\gamma=0.4$ fixed anchors, `2I` driven) | `BF_5V, K4_4V, K4_alt_BA` | `9` | **`0 / 9` (`0%`)** | `28` | `8` | `126` |
| `mem_ema_g04` ($\gamma=0.4, \eta=0.25$ EMA, `2I` driven) | `BF_5V, K4_4V, K4_alt_BA` | `9` | **`0 / 9` (`0%`)** | `28` | `8` | `126` |
| `policy_R1_sum` (`R1` endpoint sum, `2I` driven) | `BF_5V, K4_4V, K4_alt_BA` | `9` | **`0 / 9` (`0%`)** | `28` | `7` | `60` |
| `mode_M_coarse` (`M_coarse` mode bank, `2I` driven) | `BF_5V, K4_4V, K4_alt_BA` | `9` | **`0 / 9` (`0%`)** | `25` | `6` | `141` |

---

## 7. Control Set D — Mode-Prerelaxed (`24` Sweeps `T_none` Equilibration Prior to `t=0`, `20` Arms)

| Carrier | Group Family | Driven | Equilibrated $\bar{\ell}_0$ (`t=0`) | Retained Full Ordinary Group | Final $\|\mathcal{H}\|$ | Wedge Syncs Accepted | Breaking Offered / Rejected by `R2` | Mechanism / Notes |
|---|---|:---:|---:|:---:|---:|---:|---:|---|
| `Butterfly_5V` | `G1_cyclic_C5` | No / Yes | `0.127806` | No / No | `1 / 1` | `2 / 2` | `2/1`, `2/1` | Trapped at $(0^\circ, 36^\circ, 36^\circ)$ split; both loops collapse |
| `Butterfly_5V` | `G3_binary_tetrahedral_2T` | **No / Yes** | **`0.060307`** | **Yes / Yes** | **`24 / 24`** | **`0 / 0`** | **`72/72`, `72/72`** | Exact $(20^\circ, 20^\circ, 20^\circ)$ equipartition; **`R2` blocks 100% of breaking syncs even under $80^\circ$ drive** |
| `Butterfly_5V` | `G4_binary_octahedral_2O` | **No / Yes** | **`0.047191`** | **Yes / Yes** | **`48 / 48`** | **`0 / 0`** | **`72/72`, `72/72`** | Symmetric equipartition; **`R2` blocks 100% of breaking syncs even under $80^\circ$ drive** |
| `Butterfly_5V` | `G5_binary_icosahedral_2I` | No / Yes | `0.027244` | No / No | **`10 / 10`** | `1 / 1` | **`72/71`, `72/71`** | `C-D-E-C` equipartitioned at $(12^\circ,12^\circ,12^\circ)$ (`71/71` breaking syncs blocked even under $80^\circ$ drive!); `C-A-B-C` pinned at $(0^\circ, 18^\circ, 18^\circ)$ (`-4.5e-6` marginal collapse) |
| `Butterfly_5V` | `G6_generic_quaternionic` | No / Yes | `0.028567` | Yes* / Yes* | `inf / inf` | `1 / 1` | `34/34`, `34/34` | `C-A-B-C` collapses (`1` sync); `C-D-E-C` (`34/34` blocked) retains 1-generator infinite $\mathbb{Z}$ |
| `K4_alt_BA` | `G1_cyclic_C5` | **No** / Yes | `0.064689` | **Yes** / No | **`5`** / `1` | **`0`** / `1` | **`24/24`** / `7/6` | Undriven holds $C_5$ (`24/24` rejected); **$80^\circ$ boundary drive tips `R2` into collapse (`5 -> 1`)** |
| `K4_alt_BA` | `G3_2T`, `G4_2O`, `G5_2I`, `G6` | No / Yes | `0.0382–0.0982` | No / No | `1 / 1` | `2 / 2` | `1–4 / 0–2` | Shared tetrahedral edges prevent independent 3-cycle equipartition; flat base propagates collapse |

---

## 8. Representative Frozen Elementary Transport Censuses (`Initial`, `Critical`, `Final`)

| Arm ID | Stage (`Critical Trigger`) | Elem. Cands (`No-ops`) | `R2` / `R1` Admissible | Breaking Cands (`R2` Adm.) | Noncentral Preserving Cands (`R2` Adm.) |
|---|---|---:|---:|---:|---:|
| `prim_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven` | `initial` | `12 (0)` | `2 / 2` | `6 (2)` | `0 (0)` |
| `prim_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven` | `critical` (`pre_loss_sw1_wedge_sync_e_DE_via_C`) | `12 (0)` | `2 / 2` | `6 (2)` | `0 (0)` |
| `prim_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven` | `final` (`order = 1`) | `12 (6)` | `0 / 0` | `0 (0)` | `0 (0)` |
| `prim_K4_4V_G5_binary_icosahedral_2I_s101_driven` | `initial` ($g_3 = AB$, `0` 1-step breakers!) | `18 (0)` | `5 / 5` | **`0 (0)`** | **`12 (5)`** |
| `prim_K4_4V_G5_binary_icosahedral_2I_s101_driven` | `critical` (`pre_loss_sw1_wedge_sync_e_13_via_v0`) | `18 (3)` | `3 / 3` | **`6 (3)`** | **`3 (0)`** |
| `prim_K4_4V_G5_binary_icosahedral_2I_s101_driven` | `final` (`order = 1`) | `18 (12)` | `0 / 0` | `0 (0)` | `0 (0)` |
| `ctrl_layout_K4_alt_BA_G5_binary_icosahedral_2I_s101_driven` | `initial` ($g_3 = BA$, flat base) | `18 (3)` | `3 / 3` | **`6 (0)`** | **`3 (3)`** |
| `ctrl_layout_K4_alt_BA_G5_binary_icosahedral_2I_s101_driven` | `critical` (`pre_loss_sw1_wedge_sync_e_13_via_v0`) | `18 (3)` | `3 / 3` | **`6 (3)`** | `3 (0)` |
| `ctrl_prerelax_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven` | `initial` (`C-D-E-C` protected, `C-A-B-C` marginal) | `12 (0)` | `2 / 2` | `6 (2)` | `0 (0)` |
| `ctrl_prerelax_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven` | `final` (`order = 10` retained on `C-D-E-C`!) | `12 (3)` | `0 / 0` | **`3 (0)`** | `0 (0)` |
| `ctrl_prerelax_Butterfly_5V_G3_binary_tetrahedral_2T_s101_driven` | `initial / critical / final` (`order = 24` retained!) | `12 (0)` | `0 / 0` | **`6 (0)`** | `0 (0)` |

---

## 9. Section 4 — Exact Closed-Walk Accessibility vs. Edge-Step Budget $L$ (Inverse Steps Counted $+1$)

Operational physical-probe accessibility is marked **`OPEN`** (no upstream RCF physical probe or admissible walk-traversal sequence rule is defined).

| Carrier / Layout | Group Family | Algebraic Closure $\|\mathcal{H}_0\|$ | $L=0$ | $L=3$ | $L=6$ | $L=9$ | $L=12$ | $L=15$ | $L=18$ | $L=24$ | Min $L$ for Full Closure |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Butterfly_5V` | `G0_trivial` | `1` | `1` | `1` | `1` | `1` | `1` | `1` | `1` | `1` | `0` |
| `Butterfly_5V` | `G1_cyclic_C5` | `5` | `1` | `3` | `5` | `5` | `5` | `5` | `5` | `5` | `6` |
| `Butterfly_5V` | `G2_dicyclic_2D5` | `20` | `1` | `5` | `12` | `20` | `20` | `20` | `20` | `20` | `9` |
| `Butterfly_5V` | `G3_binary_tetrahedral_2T` | `24` | `1` | `5` | `17` | `24` | `24` | `24` | `24` | `24` | `9` |
| `Butterfly_5V` | `G4_binary_octahedral_2O` | `48` | `1` | `5` | `17` | `36` | `46` | `48` | `48` | `48` | `15` |
| `Butterfly_5V` | **`G5_binary_icosahedral_2I`** | **`120`** | `1` | `5` | `17` | `47` | `87` | `114` | **`120`** | `120` | **`18`** |
| `Butterfly_5V` | `G6_generic` (`float tol=1e-8`) | `inf` | `1` | `5` | `17` | `53` | `161` | — | — | — | `null` |
| `K4_4V` ($g_3=AB$) | `G3_binary_tetrahedral_2T` | `24` | `1` | `7` | `24` | `24` | `24` | `24` | `24` | `24` | `6` |
| `K4_4V` ($g_3=AB$) | `G4_binary_octahedral_2O` | `48` | `1` | `7` | `36` | `48` | `48` | `48` | `48` | `48` | `7` |
| `K4_4V` ($g_3=AB$) | **`G5_binary_icosahedral_2I`** | **`120`** | `1` | `7` | `35` | `94` | **`120`** | `120` | `120` | `120` | **`12`** |
| `K4_alt_BA` ($g_3=BA$) | **`G5_binary_icosahedral_2I`** | **`120`** | `1` | `7` | `27` | `66` | `108` | **`120`** | `120` | `120` | **`15`** |
