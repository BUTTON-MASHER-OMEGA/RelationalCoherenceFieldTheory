# Phase 4U Preregistration | Independent Adversarial Audit of Relational Mismatch Regeneration

**Locked prior to executing any new Phase 4U simulations.**  
**Output directory:** `projects/ops-antigravity/research/lco_phase4u_regeneration_audit/`  
**Upstream sources (strictly read-only):**
- `projects/ops-codex/research/lco-phase4t-adjacency/{CODEX_REPORT.md,PLAN.md,model.py,late.py,single.py,factor.py,checks.py,outcomes.csv}`
- `projects/ops-codex/research/lco-phase4s-rank/{experiment.py,wire.py,long_32.npz}`
- `projects/ops-codex/research/lco-phase4r-contact/{contact.py,verify.py}`
- `projects/ops-antigravity/research/lco_phase3b_variable_adjacency/PROTOCOL_PREREGISTRATION.md`
- `rcf/modules/lco/{interface.md,lco-update-policy.md}`

**Compute discipline:** Single CPU thread (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`), `python.exe -B`, no commits, no downloads, no upstream edits, no target geometry, no projection, no rank preferences.

---

## Central Audit Question

Can purely local alignment dynamics (4R/4S repulsive Gram flow) combined with local contact changes regenerate relational mismatch repeatedly without externally injecting a disturbance?

---

## Audit Part 1 | Independent Reproduction & Stress-Test of Single-Link 84 → 31 Separation

### Independent Implementation
- Implement both the **Gram-space** midpoint-projected congruence step and the **factor-space** ($X \in \mathbb{R}^{24 \times 24}$ via eigendecomposition of PSD $G$ with negative roundoff clipped at 0) midpoint-projected step from first principles without importing `single.py` or `model.py`.
- Reconstruct the 24-cell native 8-regular graph ($N=24$, 96 edges, tripartite into 3 independent clusters of 8 vertices) from first principles and verify exact match to `lco-phase4s-rank/long_32.npz['mask'][8:16]`.
- Load the 8 late 4S native starts `long_32.npz['end'][8:16]` (read-only).

### Experimental Arms & Controls (Horizon $T = 24000$, $h = 1.0$)
1. **`fixed` (no-edit control):** 96 original edges, no additions.
2. **`within` (single within-cluster 2-hop link):** exact `single.py` seeded selection (`rng(46000 + i)`), 97 edges, held fixed.
3. **`cross` (single cross-cluster 2-hop link):** exact `single.py` seeded selection (`rng(46000 + i)`), 97 edges, held fixed.
4. **Structural symmetry check (trial 0):** test both symmetry classes of within-cluster pairs in the 24-cell native graph (antipodal pairs in the 16-cell with $x_i \cdot x_j = -1$ in 4D vs orthogonal pairs with $x_i \cdot x_j = 0$ in 4D) to verify whether the 84 → 31 count depends on pair type.

### Pre-Specified Diagnostics
- Near-pair counts across thresholds $\tau \in \{0.90, 0.95, 0.99, 0.999, 0.9999\}$.
- Endpoint decomposition of separated pairs at $\tau = 0.99$: total separated, pairs touching $\{u, v\}$, pairs excluding both $u$ and $v$.
- Continuous Gram divergence relative to `fixed` and `cross`: $\|\Delta G\|_F$, $\max_{i,j}|\Delta G_{ij}|$, mean $|\Delta G_{ij}|$ over all off-diagonal pairs, over pairs excluding $\{u, v\}$, over untouched original edges $E_0 \setminus \text{incident}(u,v)$, and final $G_{uv}$ on the added link.
- **Exact rank-2 vs residual-difference check:**
  - Exact collapsed rank-2 Gram matrix $G_{\text{rank2}}$ ($+1$ within cluster, $-0.5$ across clusters) with a single within-cluster link: measure initial Gram speed and full $T=24000$ evolution.
  - Controlled perturbation ladder around $G_{\text{rank2}}$: blend $G(\epsilon) = (1 - \epsilon) G_{\text{rank2}} + \epsilon I$ for $\epsilon \in \{0, 10^{-10}, 10^{-6}, 10^{-4}\}$ (note: $\epsilon = 10^{-4}$ matches the $\sim 1.5\times 10^{-4}$ residual eigenvalues of `long_32.npz`) to test whether residual non-zero eigenvalues are necessary and sufficient for the instability.
- **Numerical verification:** Compare our independent Gram-space vs factor-space implementations on all 8 `within` trials at $h=1.0$, plus step-refinement check on witness trial 0 at $h \in \{1.0, 0.5, 0.25\}$.

---

## Audit Part 2 | Causality, Denominators, and Analytical Bounds

### Instantaneous vs Subsequent Change Decomposition
For single-link (`within`, `cross`) and multi-edit 4T replays (`birth_late`, `weight_late`), separate:
1. **Instantaneous write jump** at $t = t_{\text{edit}}^+$ (with $G$ frozen): $\Delta S_{\text{active}} = S(G, M^+) - S(G, M^-)$ split into new-edge weight contribution and degree-denominator dilution/reweighting at endpoints.
2. **Subsequent continuous-flow response** on fixed registered sets:
   - `registered_score`: $S(G(t), M_0)$ averaged over all 24 vertices (fixed degrees $d_i = 9$).
   - `untouched_vertex_score`: $S(G(t), M_0)$ averaged over vertices with unchanged neighborhood ($i \notin V_{\text{edited}}$).
   - `untouched_edge_mean_w`: mean $w_{ij} = \exp(8(G_{ij}-1))$ over untouched original edges $E_0 \setminus E_{\text{incident}}$ (completely independent of degree denominators).
   - `untouched_edge_mean_g`: mean $G_{ij}$ over untouched original edges.

### Analytical Audit of 4T
1. Derive exact finite upper bounds on total additions, deletions, and edits for 4T policies under finite capacity ($\kappa=10$), monotone additions (`birth`), and permanent no-rebirth (`literal`, `weight`).
2. Explicitly test and prove whether the fixed-graph 4R/4S vector field $J_i = \operatorname{proj}_{T_{x_i}}(\nabla_{x_i} S_i)$ is a global gradient flow of $F = \sum_k S_k$ (check symmetry of the cross-vertex Jacobian $\partial J_i / \partial x_j$ vs $(\partial J_j / \partial x_i)^\top$ analytically and numerically on a witness). Establish what a finite switch bound does and does **not** imply about fixed-graph continuous motion.
3. State explicit operational criteria distinguishing: (a) one-off response, (b) scheduler-driven switching, and (c) genuine state-driven recurring activity.

---

## Audit Part 3 | Exploratory Extension: One Minimal Local Reversible Policy

### Policy Specification (`rev_local`, locked before running)
Minimal local reversible extension of the 4T/3B gates with **zero newly tuned thresholds**:
- **Continuous dynamics:** Unchanged 4R/4S Gram congruence step (`h = 1.0`, plus step/cadence checks). Zero resets and zero external noise after $t = 0$.
- **Local birth gate (unchanged from 4T `birth` / 3B):** Every `period` solver units (starting at $t = 0$), draw 16 seeded 2-hop walks $a \to b \to c$ ($c \neq a$, $(a,c) \notin E$). Add $(a, c)$ iff $\deg(a) < \kappa$, $\deg(c) < \kappa$, and $1 - G_{ac} < \theta_{\text{birth}} = 0.25$ ($G_{ac} > 0.75$). Here $\kappa = 10$.
- **Local reversible release (deletion) gate:** Before births at each check, update local persistence counter on live edges: `count[i,j] = count[i,j] + 1` if $1 - G_{ij} > \theta_{\text{del}} = 0.75$ ($G_{ij} < 0.25$), else `0`. Edges with `count[i,j] >= K_persist = 2` are eligible for release. Process eligible edges in a seeded random permutation order (from the run's RNG, no label-sorting bias); delete $(i, j)$ iff $\deg(i) > d_{\min}$ and $\deg(j) > d_{\min}$, where $d_{\min} = 8$ (initial degree). Reset `count[i,j] = 0` on deletion. **No permanent `dead` ban (`allow_rebirth = True`).**
- **Explicit identification of imposed driver / scaffold:**
  - `d_min = 8` is a **local degree-floor scaffold** (prevents total dissolution into isolated vertices, without protecting specific edge IDs in $M_0$).
  - `period` is a **discrete examination/encounter clock** (tested across two cadences to audit clock dependence).

### Matched Controls
1. `fixed`: no topology changes.
2. `single_event`: at most 1 birth event (first eligible birth, then topology permanently locked; no deletions).
3. `no_recycle` (recycling-disabled): identical to `rev_local` (including `d_min = 8` deletions) EXCEPT `dead[i,j] = True` permanently forbids rebirth upon deletion.
4. `birth_only`: identical to 4T `birth` (no deletions, capacity $\kappa = 10$).

### Starts, Horizon, and Cadence / Step Checks
- **Starts (12 matched trajectories):**
  - 4 near-collapse late 4S native starts (`long_32.npz['end'][8:12]`, native 24-cell graph).
  - 4 independent full-rank native starts (`initial(24)[:4]` on native 24-cell graph).
  - 4 independent full-rank random 8-regular starts (`initial(24)[:4]` on random 8-regular graphs from `wire.py`).
- **Bounded Horizon:** $T = 48000$ solver units (twice 4T's 24000 to observe whether any activity survives or extinguishes in the late half $t \in [24000, 48000]$).
- **Cadence & Step Checks (on a matched 4-start subset: 2 late + 2 independent):**
  - Baseline: `period = 256, h = 1.0`.
  - Cadence check: `period = 512, h = 1.0` (tests whether event rate scales with clock vs state).
  - Step-refinement check: `period = 256, h = 0.5` (tests numerical stability of discrete event trajectory).

### Tracked Outcomes & Honest Reporting Criteria
- Total births, total deletions, **late event counts** ($t \in [24000, 48000]$ and final quarter $t \in [36000, 48000]$), distinct contacts ever touched, rebirthed edge count, original-edge retention $|E(T) \cap E_0| / |E_0|$.
- Fixed-edge mismatch: `registered_score` on $M_0$ and `untouched_edge_mean_w`.
- Connectivity: connected components count, min/max degree, algebraic connectivity $\lambda_2(L)$.
- Residual motion: Gram speed $\max_{i,j}|\dot{G}_{ij}|$ at $T$ and late-window mean speed.
- Effective rank: participation ratio $\mathrm{PR} = N^2 / \operatorname{tr}(G^2)$ and numerical rank ($\lambda > 10^{-6}\lambda_{\max}$), explicitly distinguished from algebraic rank (which cannot increase under congruence).
- **No parameter tuning:** If `rev_local` extinguishes, locks into a 2-cycle, or is inconclusive, report that outcome verbatim without retuning thresholds.
