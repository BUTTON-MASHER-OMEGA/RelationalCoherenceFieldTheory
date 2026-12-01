# OPS Research Assignment — Phase B1
## Complete 600-Cell Baseline Relational Dynamics Report

**Status:** Exploratory research findings only; no upstream architectural promotion  
**Workspace Package:** `projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/`  
**Pre-Registered Operational Contract:** [`OPERATIONAL_CONTRACT_AND_ASSUMPTIONS.md`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/OPERATIONAL_CONTRACT_AND_ASSUMPTIONS.md)

---

## 1. Executive Summary and Primary Research Answers

Phase B1 tests what happens to Phase A's 12-edge belt-invisible witness (`B1-W`: 60 curved triangles forming 12 vertex-disjoint dual pentagons, zero native X40 belt readings, ambient curvature stabilizer order 120) compared against a matched trivial transport control (`B1-C`: $a_e(0) = 0$ on all 720 edges) when the complete 600-cell parent complex undergoes ordinary local coherence refinement under strict local descent, without any flatness, curvature-preservation, belt-preservation, or topological protection gates.

Four matched runs (`12` exogenous passes $\times$ `1,560` local update opportunities = `18,720` proposals per run) were executed under pre-registered fixed ($\eta = 0$) and adaptive ($\eta = 0.25$) vertex memory policies:

| Run ID | Initial Condition | Memory Policy ($\gamma = 0.25$) | Accepted Events (`/ 18,720`) | Parent LCO Score (`Init -> Final`) | Peak Curvature $\|F_{\max}\|$ | Final Curvature $\|F_T\|$ | Original Witness Retention $R(T)$ | Intact Original Pentagons (`/ 12`) | Final Dual Components (Deg-4 Junctions) | Final Nonzero Native Belts (`/ 1,440`) | Outcomes Classified |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `B1_C_fixed` | Trivial ($a_e=0$) | Fixed ($\eta=0$) | `1,642` | `143.18 -> 12.05` | `368` (ev `169`) | **`33`** | `n/a` ($N=33$) | `n/a` | `1` (`0`) | `174` | **B, H** |
| `B1_W_fixed` | 12-Edge Witness | Fixed ($\eta=0$) | `1,542` | `143.90 -> 13.73` | `368` (ev `160`) | **`40`** | **`5 / 60` (`8.33%`)** | **`0 / 12`** (`4` partial, `8` removed) | `1` (`0`) | `212` | **B, C, D** |
| `B1_C_adaptive` | Trivial ($a_e=0$) | Adaptive ($\eta=0.25$) | `1,704` | `143.18 -> 11.23` | `365` (ev `168`) | **`37`** | `n/a` ($N=37$) | `n/a` | `1` (`0`) | `194` | **B, H** |
| `B1_W_adaptive` | 12-Edge Witness | Adaptive ($\eta=0.25$) | `1,641` | `143.90 -> 4.06` | `370` (ev `147`) | **`16`** | **`2 / 60` (`3.33%`)** | **`0 / 12`** (`2` partial, `10` removed) | `1` (`0`) | `68` | **B, C, D** |

*(Note: Proposal indices, accepted event indices, and exogenous sweep counts are discrete ordering indices of the relational state trajectory and exogenous scheduler passes, **not** physical time.)*

### Direct Answers to the Five Primary Research Questions (Section 2)

1. **Does an initially nontrivial binary transport configuration persist, partially persist, reorganize, or unwind when local transport-modifying updates are admissible?**
   - **Original witness organization does not persist (Negative Result for Witness Persistence; Outcomes C & D).** Although nonzero curvature remains present at termination (`|F_T| = 40` under fixed memory, `|F_T| = 16` under adaptive memory), the original 60-triangle witness curvature is largely dismantled and replaced by newly generated curvature: only `5 / 60` (`8.33%`) of the original curved triangles survive under fixed memory (`N(T) = 35` newly curved, symmetric difference `D(T) = 90`), and only `2 / 60` (`3.33%`) survive under adaptive memory (`N(T) = 14`, `D(T) = 72`).
2. **How does dual curvature evolve across the parent complex, and do isolated pentagons persist, deform, merge, split, or annihilate?**
   - **The 12 isolated dual pentagons dismantle, merge into a transient branched dual web during early mode-sign frustration, and anneal into a single simple dual cycle.** None (`0 / 12`) of the initial pentagons survive intact in either witness run (`8 / 12` completely removed under fixed memory; `10 / 12` completely removed under adaptive memory). During Sweep 1, curvature surges across both control and witness runs (`|F| = 365–370`, up to `26` degree-4 dual junctions), undergoes `39–47` component merges and `24–34` splits, and anneals by Sweep 4–7 into a single connected simple-cycle dual loop (`0` degree-4 junctions) pinned by residual mode-anchor frustration.
3. **Do native X40 belt diagnostics remain blind to surviving curvature, or does dynamical evolution move transport out of the belt-unresolved subspace?**
   - **Dynamical evolution immediately moves transport out of the 93-dimensional belt-unresolved subspace.** On the very first accepted transport event (`accepted_event_index = 1`, `proposal_index = 2`), flipping edge `281` `(35, 77)` creates a 5-triangle dual pentagon around that primal edge that excites `10` native X40 belt readings. At termination, `B1_W_fixed` excites `212` belt readings (`136` collars with disagreeing internal belts, which cannot becone-factorized into flat X40 curvature) and `B1_W_adaptive` excites `68` belt readings (`60` collars with disagreeing belts). Zero accepted transport events across all four runs stayed inside the belt-unresolved kernel (`curvature_changed_belt_unchanged = []`).
4. **Do fivefold-invariant diagnostic observables detect transitions that native belt diagnostics miss?**
   - **At `t = 0`, yes; across accepted dynamical transitions, every curvature-changing event simultaneously changed native belt, 529-dim isoclinic, 585-dim axial, and 601-dim double-angle diagnostics.** At initialization in `B1-W`, native belts read `0 / 1,440`, whereas the Phase A / Codex-audit fivefold invariants immediately detect the 12-edge witness (`132 / 529` isoclinic, `69 / 585` axial, and `128 / 601` double-angle nonzero coordinates). Because single-edge flips have dual boundary weight 5 (a primal-edge star pentagon) whose support is **not** orthogonal to X40 belts, every accepted single-edge flip immediately registered across all four diagnostic tiers.
5. **What role do LCO scoring, dispersion penalties, admissibility rules, and memory play in accepting or rejecting transport-changing events?**
   - **High late-stage transport rejection (`~98%`, Outcome B) reflects single-edge local coherence alignment rather than witness protection, while adaptive memory accelerates curvature annihilation rather than stabilizing curvature.** Once neighboring modes settle into locally compatible $\pm 1$ orientations (`Sweeps 4–12`), flipping any single edge flips the relative sign across that edge and spikes both $\bar{\ell}$ and $\text{Disp}$, causing `8,467–8,492 / 8,640` `TRANSPORT_EDGE` proposals and `8,418–8,424 / 8,640` `JOINT_EDGE` proposals to be rejected. Comparing fixed ($\eta = 0$) vs. adaptive ($\eta = 0.25$) memory shows that fixed initial anchors trap frustrated sign domains (`|F_T| = 33` in `B1-C`, `40` in `B1-W`), whereas adaptive anchors co-drift with modes (`LCO: 143.90 -> 4.06` in `B1_W_adaptive`), unwinding curvature down to `|F_T| = 16` (`R(T) = 3.33%`).

---

## 2. Grounded Operational Realization Summary

Full equations, upstream RCF/RCMT citations, and pre-registered experimental choices are recorded in [`OPERATIONAL_CONTRACT_AND_ASSUMPTIONS.md`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/OPERATIONAL_CONTRACT_AND_ASSUMPTIONS.md) and implemented in [`phase_b1_engine.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/phase_b1_engine.py):

- **Parent State:** $S = (m, H, a)$ on the single shared 600-cell (`120` vertices, `720` edges, `1,200` triangles, `600` tetrahedra), with unit vertex modes $m_v \in S^3 \subset \mathbb{R}^4$, unit memory anchors $H_v \in S^3$, and reciprocal binary central-sign edge transports $a_e \in \{0,1\}$ representing $U_e = (-1)^{a_e} I_4$.
- **Vertex Coherence Objective:** Following `rcf/modules/lco/{lco-mismatch,lco-dispersion,lco-memory}.md` with uniform 1-hop degree-12 weights $w_{vu} = 1/12$ and memory coupling $\gamma = 0.25$:
  $$C_v(S) = \bar{\ell}_v(S) + \operatorname{Disp}_v(S), \qquad \bar{\ell}_v(S) = \frac{1}{1 + \gamma}\left(\frac{1}{12}\sum_{u \sim v} \ell_{\text{rel}}(v,u) + \gamma\,\ell_{\text{mem}}(v)\right)$$
  where $\ell_{\text{rel}}(v,u) = 1 - (-1)^{a_{\{v,u\}}} \langle m_v, m_u\rangle$ and $\ell_{\text{mem}}(v) = 1 - \langle m_v, H_v\rangle$. No transport-bit inertia or topological penalty exists.
- **Three Atomic Local Event Types (`1,560` proposals/sweep $\times$ `12` sweeps = `18,720` proposals/run):**
  1. `MODE_VERTEX` (`120`/sweep): single-vertex resultant alignment ($\alpha \in \{0.5, 1.0\}$), evaluated on $C_v$, accepted iff $\Delta C_v < -10^{-9}$.
  2. `TRANSPORT_EDGE` (`720`/sweep): single-edge flip $a_e \mapsto 1 - a_e$ with modes fixed, evaluated on $C_u + C_v$, accepted iff $\Delta(C_u + C_v) < -10^{-9}$.
  3. `JOINT_EDGE` (`720`/sweep): synchronous single-edge flip $a_e \mapsto 1 - a_e$ plus 1-step endpoint mode relaxation on $(u,v)$, accepted iff $C_{\text{joint}} < \min(C_{\text{before}}, C_{\text{best\_keep}}) - 10^{-9}$, ensuring transport is only flipped when the joint update strictly outperforms pure mode relaxation on $(u,v)$ with $a_e$ unchanged.
- **Matched Initialization:** Gauge-neutral i.i.d. isotropic modes $m_v(0) \sim \operatorname{Uniform}(S^3)$ (`seed_modes = 2026112901`), $H_v(0) = m_v(0)$, and identical proposal schedule (`seed_schedule = 2026112902`) across all four runs.

---

## 3. Comparative Trajectory Analysis (Stage B1.1)

Visual trajectories across all 12 exogenous sweeps are presented in:
- [`fig1_score_and_event_counts.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/figures/fig1_score_and_event_counts.png) — Parent LCO coherence objective vs. sweep and accepted event counts, plus proposed vs. accepted breakdown by event type.
- [`fig2_curvature_and_witness_retention.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/figures/fig2_curvature_and_witness_retention.png) — Triangle curvature weight $\|F(t)\|$, witness retention $R(t)$, newly generated curvature $N(t)$, and symmetric difference $D(t)$.
- [`fig3_dual_components_pentagons_and_diagnostics.png`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/figures/fig3_dual_components_pentagons_and_diagnostics.png) — Dual connected components, original 12-pentagon survival status, and multi-tier diagnostic activation (`belt`, `529`, `585`, `601`).

### 3.1 Three Dynamical Regimes Across Exogenous Sweeps

1. **Sweep 1 — Projective Sign Frustration & Curvature Surge (`Outcome H` in Control; Dismantling in Witness):**
   - Because initial modes $m_v(0) \in S^3$ are random unit vectors, roughly half of the 720 edges initially satisfy $\langle m_u(0), m_v(0)\rangle < 0$. Under local single-edge updates, flipping $a_e: 0 \mapsto 1$ immediately resolves negative inner products without disturbing other neighbors' signs.
   - Consequently, Sweep 1 accepts hundreds of `TRANSPORT_EDGE` and `JOINT_EDGE` flips in **both** `B1-C` and `B1-W`. Curvature surges from `0` (in `B1-C`) and `60` (in `B1-W`) to peaks of `365–370` curved triangles (`25–26` degree-4 dual junctions) mid-Sweep 1, ending Sweep 1 at `|F| = 212–237`.
   - In `B1-W`, the 12 original witness edges (`[33, 42, 101, 164, 225, 232, 289, 295, 328, 424, 473, 478]`) are treated identically to all other edges: by the end of Sweep 1, original witness retention has already dropped to `R = 13 / 60 = 21.67%` (`B1_W_fixed`) and `R = 15 / 60 = 25.00%` (`B1_W_adaptive`), and ambient stabilizer order drops from `120` to `1`.
2. **Sweeps 2–6 — Co-Alignment & Dual Loop Annealing:**
   - Vertex modes align into smooth local patches on $S^3 / \{\pm 1\}$, causing adjacent frustrated sign domain walls to annihilate via `TRANSPORT_EDGE` and `JOINT_EDGE` updates.
   - Dual curvature components merge (`39–47` total merges vs. `24–34` splits across the run), eliminating every degree-4 junction (`0` junctions from Sweep 2 onward in `B1_C_adaptive`/`B1_W_adaptive` and from Sweep 3–4 onward in fixed runs) and collapsing into a single simple closed dual loop (`1` connected component of uniform dual degree 2).
3. **Sweeps 7–12 — Pinned Residual Loop & Pure Mode Polishing (`Outcome B`):**
   - No transport-modifying event is accepted after `accepted_event_index = 979` (`B1_W_fixed`), `895` (`B1_C_adaptive`), `1,098` (`B1_W_adaptive`), and `1,611` (`B1_C_fixed`).
   - All remaining accepted events are `MODE_VERTEX` continuous refinements polishing mode directions against fixed transports and memory anchors. The residual simple dual cycle (`33` triangles in `B1_C_fixed`, `40` in `B1_W_fixed`, `37` in `B1_C_adaptive`, `16` in `B1_W_adaptive`) cannot be shortened by any **single-edge** flip without raising local $C_u + C_v$ above current coherence scores.

### 3.2 Event Proposal and Rejection Breakdown

| Run ID | `MODE_VERTEX` Acc / Rej | `TRANSPORT_EDGE` Acc / Rej | `JOINT_EDGE` Acc | `JOINT_EDGE` Rej (Dominated by Mode-Only Keep) | `JOINT_EDGE` Rej (Worse Than Current) | Pure-Gauge Accepted Transport Flips |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `B1_C_fixed` | `1,253 / 187` | `173 / 8,467` | `216` | `140` | `8,284` | `0` |
| `B1_W_fixed` | `1,172 / 268` | `148 / 8,492` | `222` | `124` | `8,294` | `0` |
| `B1_C_adaptive` | `1,333 / 107` | `169 / 8,471` | `202` | `137` | `8,301` | `0` |
| `B1_W_adaptive` | `1,267 / 173` | `151 / 8,489` | `223` | `125` | `8,292` | `0` |

Note that **zero** accepted transport events were pure-gauge (`D_1 \Delta a = 0`), because any single-edge binary flip $\Delta a = e_k$ on the 600-cell has coboundary weight $\|D_1 e_k\|_1 = 5 \neq 0$ (every edge bounds 5 triangles).

---

## 4. Stage B1.2 — First Transport-Event Reconstruction and Witness-Edge Audit

Complete machine-readable state and score reconstructions before and after the first proposed, first rejected, and first accepted transport-modifying events are stored in [`first_transport_event_examination.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/diagnostics/first_transport_event_examination.json).

### 4.1 First Proposed & First Rejected Transport Event (`proposal_index = 1` in All 4 Runs)
- **Event:** `JOINT_EDGE` on non-witness edge `479` `(68, 69)`, where $a_{479}(0) = 0$ and $\langle m_{68}, m_{69}\rangle = +0.43754$.
- **Why Rejected (`rejected_dominated_by_mode_only_keep`):** In all 4 runs, the local neighborhood of `(68, 69)` contains zero witness edges (`read_transports_before` all `0`). Before the proposal, $C_{68} + C_{69} = 2.26666$ ($\bar{\ell}_{68}=0.93037, \operatorname{Disp}_{68}=0.25523$; $\bar{\ell}_{69}=0.88540, \operatorname{Disp}_{69}=0.19565$). Flipping $a_{479}: 0 \mapsto 1$ with joint endpoint relaxation lowers $C_{68} + C_{69}$ to `2.06000`, **but** relaxing $(m_{68}, m_{69})$ while keeping $a_{479} = 0$ achieves a strictly better local score $C_{\text{best\_keep}} = 1.78533 < 2.06000$ because $\langle m_{68}, m_{69}\rangle > 0$ already favors $a_{479} = 0$.

### 4.2 First Accepted Transport Event (`proposal_index = 2`, `accepted_event_index = 1` in All 4 Runs)
- **Event:** `JOINT_EDGE` on edge `281` `(35, 77)`, flipping $a_{281}: 0 \mapsto 1$ alongside synchronous mode updates on vertices `35` and `77`.
- **Deciding Score Components:** Even though $\langle m_{35}(0), m_{77}(0)\rangle = +0.50384$, vertex `35` suffers high initial neighbor mismatch ($\bar{\ell}_{35} = 1.12043$) and high dispersion ($\operatorname{Disp}_{35} = 0.41464$) against its other 11 neighbors, whose resultant pulls $m_{35}$ into an orientation negatively aligned with $m_{77}$'s resultant. Keeping $a_{281} = 0$ yields $C_{\text{best\_keep}} = 2.16740$, whereas flipping $a_{281}: 0 \mapsto 1$ simultaneously drops $\bar{\ell}_{35}$ (`1.12043 -> 0.81954`) and $\operatorname{Disp}_{35}$ (`0.41464 -> 0.16598`), achieving $C_{\text{after}} = 2.09550 < 2.16740 < C_{\text{before}} = 2.64103$.
- **Immediate Curvature, Dual, Belt, and Symmetry Impact:**
  - **Control (`B1-C`):** Curvature jumps `0 -> 5` (creating 1 dual pentagon around edge `281`), native belts jump `0 -> 10` (`indices [506, 509, 514, 517, 577, 578, 657, 658, 721, 722]`), fivefold invariants jump to `21` (`529`), `79` (`585`), and `23` (`601`), and ambient stabilizer drops `14,400 -> 20`.
  - **Witness (`B1-W`):** Curvature jumps `60 -> 65` (`12 -> 13` disjoint dual pentagons), **breaking native belt invisibility at accepted event 1** (`0 -> 10` nonzero belts on the exact same 10 belt indices), fivefold invariants shift (`132 -> 145` isoclinic, `69 -> 130` axial, `128 -> 141` double-angle), and witness stabilizer drops `120 -> 2`.

### 4.3 First Accepted Transport-Only Event & First Direct Witness-Edge Unwinding Event
- **First `TRANSPORT_EDGE` Acceptance (`proposal_index = 7`, `accepted_event_index = 4` in all 4 runs):** Edge `147` flips $0 \mapsto 1$ with modes held fixed, lowering $C_u + C_v$ from `1.99514` to `1.92508`.
- **First Direct Modification of an Initial Witness Edge (`proposal_index = 147`, `accepted_event_index = 57` in `B1_W_fixed` and `B1_W_adaptive`):** Across `18,720` proposals, the 12 initial witness edges receive `288` transport/joint proposals (`24` each). In `B1_W_fixed`, `12 / 288` are accepted (`10 / 288` in `B1_W_adaptive`), beginning at `proposal_index = 147` (`JOINT_EDGE` on witness edge `225`), which flips $a_{225}: 1 \mapsto 0$ (`C_eval: 1.94035 -> 1.67799`), directly erasing an original witness dual pentagon.

---

## 5. Mandatory Persistence & Diagnostic Audit Questions (Section 14)

When transport curvature is observed at termination (`|F_T| = 40` in `B1_W_fixed`, `16` in `B1_W_adaptive`, `33` in `B1_C_fixed`, `37` in `B1_C_adaptive`), Section 14 requires explicit answers to eight diagnostic audit questions:

1. **Was transport modification proposed?**  
   **Yes.** Every edge received exactly `12` `TRANSPORT_EDGE` and `12` `JOINT_EDGE` proposals (`17,280` transport-modifying proposals per run; `288` directly targeting the 12 initial witness edges).
2. **Was transport modification admissible?**  
   **Yes (`100%` structural admissibility).** Every proposed binary flip $a_e \in \{0,1\}$ and normalized resultant mode $m_v \in S^3$ satisfied all RCF/RCMT structural domain constraints; zero topological, flatness, or belt-preservation gates existed.
3. **Was transport modification rejected or accepted?**  
   **Accepted frequently during early alignment (`370–389` accepted transport flips per run in Sweeps 1–6), then rejected (`~98%` overall rejection rate) once local mode neighborhoods aligned.** Specifically, `12` proposals on the original 12 witness edges were accepted in `B1_W_fixed` (`10` in `B1_W_adaptive`).
4. **Which score components caused the decision?**  
   Early acceptances were driven by large drops in mean relational mismatch $\bar{\ell}_v$ and neighborhood dispersion $\operatorname{Disp}_v$ when flipping edges across $\langle m_u, m_v\rangle < 0$ boundaries. Late rejections occurred because once $\langle m_u, (-1)^{a_e} m_v\rangle \approx +1$, flipping $a_e$ flips that edge term from $\approx 0$ to $\approx 2$, raising $\bar{\ell}$ by $\approx +0.133$ per endpoint and spiking $\operatorname{Disp}$ above the strict descent threshold.
5. **Did the original curvature survive, or only curvature count?**  
   **Only residual curvature count survived — the original witness curvature configuration did not survive.** In `B1_W_fixed`, final $\|F_T\| = 40$ includes only `5 / 60` (`8.33%`) of the initial witness triangles alongside `35` newly generated curved triangles (`0 / 12` intact pentagons), nearly matching the `33` curved triangles spontaneously created from `0` in `B1_C_fixed`! In `B1_W_adaptive`, only `2 / 60` (`3.33%`) of original witness triangles survived (`|F_T| = 16`).
6. **Did full gauge-invariant curvature survive, or only a reduced diagnostic?**  
   Where residual curvature survived (`|F_T| = 16–40`), **both** the exact gauge-invariant triangle curvature $f = D_1 a \pmod 2$ (`rank 601`) and all reduced diagnostic projections (`native belt`, `529`, `585`, `601`) survived and remained mutually consistent, forming a closed dual 1-cycle ($D_2 f = 0 \pmod 2$). Conversely, the initial witness's special **belt-invisible** character (`native belt = 0` while `|F_0| = 60`) did **not** survive past the first accepted event.
7. **Did memory prevent transport relaxation?**  
   **Fixed memory ($\eta = 0$) partially pinned frustrated curvature loops (`|F_T| = 33–40`), whereas adaptive memory ($\eta = 0.25$) substantially reduced curvature in the witness run (`|F_T| = 16`), and neither memory policy protected the original 12-edge witness (`R(T) = 8.33%` vs. `3.33%`).** Fixed memory anchors pull each $m_v$ back toward its random initial sign hemisphere $H_v(0) = m_v(0)$, trapping domain-wall loops; adaptive anchors co-rotate with $m_v$, allowing domain walls to contract further in `B1_W_adaptive` (`LCO = 4.06`).
8. **Would the same behavior occur in the trivial control?**  
   **Yes (`Outcome H`).** Starting from globally flat transport $a_e(0) = 0$, `B1_C_fixed` and `B1_C_adaptive` follow nearly the exact same macroscopic curvature trajectory as `B1-W`: surging to `|F| = 365–368` in Sweep 1 and annealing to single closed dual loops of length `33` (`B1_C_fixed`) and `37` (`B1_C_adaptive`). Thus late-stage trapped curvature loops are a generic property of single-edge descent from random $S^3$ modes/anchors on the 600-cell, **not** dynamical persistence of the Phase A witness.

---

## 6. Controls, Covariance Verification, and Replay Audit (Sections 10 & 12)

All verification results are stored in [`runs_comparative_summary.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/diagnostics/runs_comparative_summary.json) and [`replay_verification_results.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/diagnostics/replay_verification_results.json):

1. **Bit-Exact Discrete Frame-Sign Gauge Covariance (`63`-vertex random sign flip $s \in \{0,1\}^{120}$ on `B1_W_adaptive`):**
   - Applying the joint state transformation $m'_v = (-1)^{s_v} m_v$, $H'_v = (-1)^{s_v} H_v$, $a'_{\{u,v\}} = a_{\{u,v\}} \oplus s_u \oplus s_v$ produced **`1,641 / 1,641` identical accepted event indices**, `0.0` maximum floating-point deviation in $(-1)^{s_v} m'_v(T) - m_v(T)$ and $(-1)^{s_v} H'_v(T) - H_v(T)$, exact transport covariance $a'(T) = a(T) \oplus D_0 s$, and identical final triangle curvature $D_1 a'(T) = D_1 a(T)$.
   - **Transport-Only Gauge Non-Equivalence Check:** Applying $a_0 \oplus D_0 s$ *without* flipping $(m_0, H_0)$ immediately changed initial parent LCO score from `143.896700` to `144.083152` ($\Delta = +0.186452$), proving that transport coboundaries alone are not operational symmetries once vertex modes and memory anchors are coupled. *(Transparency note: in [`run_phase_b1.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/run_phase_b1.py#L623), the convenience boolean `naive_transport_only_breaks_equivalence` used a loose `> 1.0` comparator instead of `> 1e-6`, recording `false` next to the exact logged scores `143.896700` vs. `144.083152`; per Section 14's anti-post-hoc-modification rule, the baseline run output is preserved untouched and documented here.)*
2. **Global Orthogonal $O(4)$ Mode/Anchor Covariance (`1,560`-step sweep check):**
   - Rotating all initial modes and anchors by a seeded $Q \in O(4)$ ($\det Q = \pm 1$) produced `0` decision mismatches across `1,560` proposals and a maximum rotated mode rounding difference of `8.88e-16` (`2` ULPs in IEEE-754 float64).
3. **Deterministic Ledger Replay & Random-Access Checkpoint Reconstruction:**
   - Independent execution of [`replay_phase_b1.py`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/replay_phase_b1.py) verified **bit-exact** reconstruction (`all_runs_bit_exact: true`) across all `4` runs, `116` saved checkpoints (`28–30` per run), random-access checkpoint + delta fast-forwards, and all `8` initial/final SHA-256 state digests in [`state_hashes_summary.json`](file:///C:/Users/blaur/OneDrive/Desktop/theory/projects/OPS/ops-antigrav/research/phase_b1_600cell_dynamics/states/state_hashes_summary.json).

---

## 7. Strict Five-Part Separation of Conclusions (Section 14)

### 7.1 Exact Mathematical Consistency Results
1. Under the coupled operational state $S = (m, H, a)$, discrete vertex frame-sign transformations $(m_v, H_v, a_{uv}) \mapsto ((-1)^{s_v} m_v, (-1)^{s_v} H_v, a_{uv} \oplus s_u \oplus s_v)$ are an **exact operational symmetry** (verified to `0.0` float error across `18,720` proposals), whereas transport-only coboundaries $a \mapsto a \oplus D_0 s$ alter $\ell_{\text{rel}}$ and are not symmetries when modes are present.
2. Every single-edge binary transport flip on the 600-cell changes curvature on the 5 triangles incident to that edge ($\|D_1 e_k\|_1 = 5$) and preserves exact dual closure $D_2 f = 0 \pmod 2$ at every step (`dual_closure_D2_f_zero = true` across all `6,529` total accepted events in the 4 runs).
3. Native X40 cone factorization holds identically at every step (`cone_factorization_verified = true`): an X40 collar's two belts agree in parity iff its 30 radial cone triangles carry an even number of curved faces.

### 7.2 Direct Experimental Observations
1. **Outcome C & D in Witness (`B1-W`):** Under unprotected local LCO descent, the 12-edge belt-invisible witness is dismantled: `0 / 12` original dual pentagons survive intact, original triangle retention falls to `8.33%` (`fixed`) and `3.33%` (`adaptive`), belt invisibility is lost at `accepted_event_index = 1`, and the initial order-120 symmetry stabilizer collapses to `1`.
2. **Outcome H in Control (`B1-C`):** Starting from zero curvature ($a_e = 0$) and gauge-neutral random $S^3$ modes, ordinary local coherence descent spontaneously generates massive transient curvature (`|F| = 365–368`) that anneals into a single trapped dual simple cycle (`|F_T| = 33` fixed, `37` adaptive).
3. **Outcome B in Late Sweeps (`Sweeps 7–12`):** Single-edge transport proposals are completely rejected in the final sweeps of every run once local mode vectors settle into smooth patches around the pinned dual 1-cycle.
4. **Adaptive vs. Fixed Memory:** Adaptive memory ($\eta = 0.25$) lowers final parent mismatch more deeply (`4.06` vs. `13.73` in `B1-W`) and removes **more** curvature (`|F_T| = 16` vs. `40`), demonstrating that anchor plasticity facilitates unwinding rather than stabilizing the initial witness.

### 7.3 Properties of the Selected Operational Realization
1. **Isotropic $S^3$ Mode Initialization (`seed_modes = 2026112901`):** Initializing $m_v(0) \sim \operatorname{Uniform}(S^3)$ is completely neutral between `B1-C` and `B1-W`, which makes it an unbiased matched test, **but** it injects high initial sign frustration ($\sim 50\%$ negative inner products) that drives the Sweep 1 curvature surge (`|F| \approx 368`) in both control and witness runs.
2. **Single-Edge Atomic Transport Grammar:** Restricting elementary transport moves to single-edge flips (`TRANSPORT_EDGE` and `JOINT_EDGE`) means any move on an established dual simple cycle must flip 5 incident triangles at once: if 2 of those triangles lie on the cycle and 3 are currently flat, flipping that edge replaces 2 curved faces with 3 curved faces and flips the sign of an already-aligned edge, creating a local LCO barrier that pins 1D dual loops in late sweeps even without topological protection.

### 7.4 Candidate Interpretations
1. **Static Cohomological Visibility Blindness $\neq$ Dynamical Stability:** Phase A's 12-edge witness is algebraically invisible to native X40 belts (`ker M_belt`), yet local LCO coherence acts directly on **1-hop edge inner products** $\langle m_v, U_{vu} m_u\rangle$, which are completely sensitive to witness edges (`a_e = 1`) and feel zero restoring force toward `ker M_belt`.
2. **Domain-Wall Annealing Analogy:** Coupled $(m_v \in S^3, a_e \in \mathbb{Z}_2)$ relaxation behaves as continuous $S^3$ alignment coupled to dynamically mutable $\mathbb{Z}_2$ gauge links: initial random hemispheres nucleate a dense $\mathbb{Z}_2$ vortex web in Sweep 1 (`~368` dual edges) that coarsens via loop contraction into a single locally metastable dual cycle trapped by single-edge energy barriers and/or fixed memory anchors.

### 7.5 Unresolved Questions for Subsequent Investigation
1. **Cold / Pre-Aligned Mode Initialization vs. Random Initialization:** If $m_v(0)$ is initialized in a low-mismatch configuration already locally adapted to the 12-edge witness (rather than isotropic random $S^3$ modes), do the 12 disjoint dual pentagons remain locally metastable against single-edge flips, or do coordinated multi-edge / star-patch updates still unwind them?
2. **Multi-Edge / Star-Local Transport Moves:** Does permitting coordinated 2-edge or triangle/tetrahedron-star local transport updates (as studied statically in earlier X15/X40 patch audits) allow the late-stage trapped single dual cycles (`|F_T| = 16–40`) in both `B1-C` and `B1-W` to contract all the way to `|F_T| = 0`?
3. **Richer Transport Fibers:** Does noncentral quaternionic / spinorial transport (deferred beyond Phase B1) introduce genuine topological or dispersion-coupled local obstructions absent in binary central-sign transport $U_e = \pm I_4$?
