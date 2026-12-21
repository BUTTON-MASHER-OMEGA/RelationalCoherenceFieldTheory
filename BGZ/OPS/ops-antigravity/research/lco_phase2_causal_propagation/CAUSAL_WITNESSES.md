# Causal Witnesses & Complexity Bounds — LCO Phase 2

All machine-readable initial states and proposed updates for these witnesses are stored in `fixtures/minimal_positive_and_negative_witnesses.json` and verified by `tests/test_phase2_experiments.py`.

---

## 1. Exact Minimum Simple-Graph Complexity Theorem (`|E| >= 3` without Memory)

**Classification:** *Exact mathematical result*

### Theorem
On any simple graph $G = (V, E)$ with $|E| \le 2$ (namely $K_2$ with $|E|=1$, or $P_3 = \{0\text{—}1\text{—}2\}$ with $|E|=2$) and zero historical memory ($\gamma_v = 0$), **no atomic single-mode or single-transport proposal can simultaneously generate net primary relational mismatch ($\Delta L_{\mathrm{seed}} = R - B > 0$), satisfy candidate-relative admissibility under `P1_initiating_B1` (or `P2, P3, P4, P5, P6`), and leave at least one relation outside $E_{\mathrm{aff}}(\text{seed})$.**

### Proof
1. On $K_2$ ($|E|=1$), every non-trivial update has $E_{\mathrm{aff}} = E$, so $E \setminus E_{\mathrm{aff}} = \emptyset$.
2. On $P_3 = \{0\text{—}1\text{—}2\}$ ($E = \{e_{01}, e_{12}\}$), any seed leaving an unaffected edge must satisfy $|E_{\mathrm{aff}}(\text{seed})| = 1$, without loss of generality $E_{\mathrm{aff}}(\text{seed}) = \{e_{01}\}$ with $\ell_{01}: x \mapsto y$ and $\Delta = y - x > 0$ ($x, y \in [0, 2]$), while $\ell_{12} = z \in [0, 2]$ is unchanged:
   - **Case A (Single-mode update at leaf $v_0$, $\deg(v_0)=1$):** With zero memory slot ($n=2$ slots: $[y, 0]$),
     $$C_{\mathrm{B1}}(v_0; y) = \frac{y}{2} + \frac{y^2}{4}, \qquad \Delta C_{\mathrm{B1}}(v_0) = \Delta\left(\frac{1}{2} + \frac{y + x}{4}\right) > \frac{\Delta}{2} > 0.$$
   - **Case B (Single-transport update on $e_{01}$, $V_{\mathrm{init}} = (0, 1)$):** Vertex $1$ has $3$ slots $[x, z, 0] \mapsto [y, z, 0]$, giving
     $$\Delta C_{\mathrm{B1}}(v_1) = \frac{\Delta}{3} + \frac{2\Delta(y + x - z)}{9}.$$
     Summing over $V_{\mathrm{init}} = \{0, 1\}$ yields:
     $$\Delta C_{\mathrm{B1}}(v_0) + \Delta C_{\mathrm{B1}}(v_1) = \Delta\left[\frac{5}{6} + \frac{17}{36}(y + x) - \frac{2}{9}z\right] \ge \Delta\left[\frac{5}{6} - \frac{4}{9}\right] = +\frac{7}{18}\Delta > 0.$$
   Both `P6_initiating_pure` ($\operatorname{Disp}_{\mathrm{rel}}(v_0) \equiv 0$, $\Delta C_{\mathrm{pure}}(v_0) = \Delta > 0$) and `P2/P3/P4/P5` likewise reject every $\Delta > 0$ seed on $e_{01}$. $\blacksquare$

---

## 2. Sharp Positive Secondary-Generation Witnesses (`|E| = 3` up to Multi-Hop Cascades)

### 2.1 `BW0_K3_minimal_graph` (`3` vertices, `3` edges — Sharp Minimum Simple Graph)
- **Classification:** *Reproducible computational witness* (matching the $|E| \ge 3$ lower bound)
- **Graph & Initial State ($\mathbb{R}^2$, zero memory):** Triangle $\{(v_0, v_1), (v_0, v_2), (v_1, v_2)\}$ with $U_{01} = +I_2$, $U_{02} = +I_2$, $U_{12} = -I_2$, modes $m_{v_0} = (1,0)$, $m_{v_1} = (1,0)$, $m_{v_2} = (-0.96, -0.28)$ (exact $(7, 24, 25)$ unit vector).
- **Seed Event (`v0: (1,0) -> (0,1)`):**
  - $E_{\mathrm{aff}}(\text{seed}) = \{e_{01}, e_{02}\}$ ($e_{12} \notin E_{\mathrm{aff}}(\text{seed})$).
  - $B_1 = 0.68$, $R_1 = 1.00$, $\Delta L_1 = +0.32 > 0$.
  - Accepted under `P1` ($\Delta C_{\mathrm{B1}} = -0.441956$), `P2` ($-0.255289$), `P4`, and `P6` ($-0.6192$).
- **Enabled Neighboring Event (`NEIGHBOR_MIX(v1, e_01, alpha=0.6)` or identical concrete `54 deg` mode):**
  - **Branch S (seed skipped):** Strictly rejected (covariant proposal is a no-op; concrete `54 deg` has $\Delta C_{\mathrm{B1}} = +0.2226 > 0$).
  - **Branch C (seed committed):** Strictly accepted under all `P1..P6` ($\Delta C_{\mathrm{B1}} = -0.4181 < 0$), increasing mismatch on untouched edge $e_{12}$ from $0.04 \to 0.2092$ ($\Delta \ell_{12} = +0.1692 > 0$, net step $\Delta L_2 = -0.6398 < 0$).

### 2.2 `BW0_P4_minimal_tree` (`4` vertices, `3` edges — Sharp Minimum Tree, Trivial Transports)
- **Classification:** *Reproducible computational witness*
- **Graph & Initial State ($\mathbb{R}^2$, zero memory, all $U_e = +I_2$):** Path $v_2 \text{—} v_0 \text{—} v_1 \text{—} v_3$ with $m_{v_2} = (-0.8, -0.6)$ and $m_{v_0} = m_{v_1} = m_{v_3} = (1, 0)$.
- **Seed Event (`v0: (1,0) -> (0,1)`):** $B_1 = 0.20$, $R_1 = 1.00$, $\Delta L_1 = +0.80 > 0$, accepted under `P1` ($\Delta C_{\mathrm{B1}} = -4/225 \approx -0.017778 < 0$), `P4`, and `P6`.
- **Enabled Neighboring Event (`NEIGHBOR_MIX(v1, e_01, alpha=0.5)` or concrete `45 deg`):** Rejected in Branch S; accepted in Branch C under all `P1..P6` ($\Delta C_{\mathrm{B1}} = -0.3412 < 0$), increasing mismatch on untouched $(v_1, v_3)$ from $0.0 \to 0.2929$ ($\Delta L_2 = -0.4142 < 0$).

### 2.3 `BW1_minimal_5node_redistributive` (`5` vertices, `4` edges — Cardinal Initial State)
- **Classification:** *Reproducible computational witness*
- **Graph & Initial State:** Star $\{hub, u_1, u_2, u_3\}$ plus tail $(u_1, out_1)$ with cardinal modes $(east, east, east, west, east)$ and all $U_e = +I_2$.
- **Seed (`hub: east -> north`):** $B_1 = 1.0$, $R_1 = 2.0$, $\Delta L_1 = +1.0 > 0$, accepted under `P1, P2, P4, P6`.
- **Enabled Event (`u1 -> 45 deg`):** Rejected in Branch S; accepted in Branch C under all `P1..P6`, generating $R_2 = 0.2929$ on untouched $(u_1, out_1)$ with net $\Delta L_2 = -0.4142 < 0$.

### 2.4 `BW3_covariant_net_amplifying` (`1` Stage: `14V, 13E`; `4` Stages `C2`: `38V, 37E`)
- **Classification:** *Reproducible computational witness* (Purely covariant `NEIGHBOR_MIX(alpha=1.0)` AND pure $90^\circ$ 4-cardinal bank, with **net mismatch amplification $\Delta L_k = +1.0 > 0$ at every hop**)
- **Mechanism (`(p=4, q=1)` threshold cell):** Each spine vertex $s_k$ starts at $+e_0$ with $1$ upstream spine link $s_{k-1}$ ($+e_0$), $4$ downstream $+e_0$ links, $1$ frustrated $-e_0$ link, and $1$ local $+e_1$ guide. Proposal `NEIGHBOR_MIX(s_k, e_{s_k, guide}, alpha=1.0)` proposes the **identical concrete vector $+e_1$** in both branches:
  - Before $s_{k-1}$ fires: $s_k$ sees $[0,0,0,0,0, 1, 2, 0] \mapsto [1,1,1,1,1, 0, 1, 0]$, $\Delta C_{\mathrm{B1}} = +0.078125 > 0$ (**strictly rejected in Branch S**).
  - After $s_{k-1}$ fires to $+e_1$: $s_k$ sees $[0,0,0,0, 1, 1, 2, 0] \mapsto [1,1,1,1, 0, 0, 1, 0]$, $\Delta C_{\mathrm{B1}} = -0.171875 < 0$ (**strictly accepted in Branch C** under `P1, P4, P6`), with $B_k = 3.0$, $R_k = 4.0$ (all $4$ downstream edges newly affected!), and **$\Delta L_k = +1.0 > 0$**.
- Across $4$ stages (`C2_BW3_domino_4stage`), total relational mismatch grows monotonically $17.0 \to 18.0 \to 19.0 \to 20.0 \to 21.0 \to 22.0$ across edge distances $d_E = 0, 1, 2, 3, 4$, then terminates cleanly on Pass 2. Intermediate skip forks (`skip_stage_k` for $k=1,2,3,4$) halt the cascade at exact hop $k - 1$.

### 2.5 `MW_memory_initiated_dispersion_free` (`3` vertices, `2` edges, with $\gamma_{v_0} = 0.8 \le 1$)
- **Classification:** *Reproducible computational witness*
- **Mechanism:** Aligned path $v_0 \text{—} v_1 \text{—} v_2$ at $east$ ($L_{\mathrm{rel}} = 0$), with pre-existing memory anchor $h_{v_0} = north, \gamma_{v_0} = 0.8$. Seed `v0 -> 60 deg` generates pure benefit-free primary relational mismatch ($B_1 = 0, R_1 = 0.50, \Delta L_1 = +0.50 > 0$) compensated by $\Delta \ell_{\mathrm{mem}} = -0.6928$, and is **accepted under dispersion-free `P5_initiating_mean`** ($\Delta \bar{\ell}_{\mathrm{comb}} = -0.0964 < 0$), enabling step-2 secondary relational mismatch generation on $(v_1, v_2)$ ($0 \to 0.1340$) also under `P5_initiating_mean`.

### 2.6 `W3` Matched Counterfactual Continuation (`24` vertices, `23` edges in $\mathbb{R}^4$)
- **Classification:** *Reproducible computational witness*
- Immediately at post-seed Step 1 (`st_c0` vs `st_s0`), `W3`'s orthogonal fan geometry produces $2$ `newly_admissible_pure_resolution` proposals and $0$ immediate outside-seed generation events. Along the multi-step matched continuation (`uv`-first schedule), once partial fan settlement breaks orthogonality, **Step 13 (`nmix_u_e_uv_a0.25`)** becomes newly admissible in Branch C and inadmissible in Branch S (verified under concrete-write replay), generating $R_{\mathrm{outside}} = 1.0136$ across all $11$ `eu_*` fan relations ($\Delta L = +0.6778 > 0$).
