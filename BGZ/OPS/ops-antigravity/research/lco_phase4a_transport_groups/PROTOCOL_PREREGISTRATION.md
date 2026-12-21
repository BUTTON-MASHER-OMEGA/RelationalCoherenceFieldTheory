# LCO Phase 4A Preregistered Experimental Protocol
## Survival of Finite Quaternionic Transport Groups Under Local Refinement and Boundary Disturbance

**Locked prior to trajectory simulation:** `2026-12-13`  
**Package root:** `research/lco_phase4a_transport_groups/`  
**Scope:** Phase 4A only (retention of supplied closed-path transport groups on fixed finite graphs under elementary local mode and transport refinement). Continuous transport creation/recovery (4B) and unseeded group selection (4C) are excluded.

---

## 1. Authoritative Upstream Contracts & Reuse / Departure Record

### 1.1 Cited Upstream & Prior-Phase Sources (Verified Repository Revisions)
- **`rcf` (`HEAD c419353214ee83d83376747064912544aee257b9`):**
  - Core invariants & event minimality: `rcf/core/S∞.RCF.Invariants.v1.1.md`, `rcf/core/calculus/event_axiom.md`, `rcf/core-adjacent/framework/event_filtration_D1.md`.
  - LCO scoring, invariants & update policy separation: `rcf/modules/lco/lco-core.md`, `rcf/modules/lco/lco-invariants.md`, `rcf/modules/lco/lco-update-policy.md`.
  - GCO read-only aggregation boundary: `rcf/modules/gco/interface.md`.
  - Discrete 600-cell & spinor closure references (read-only positive control): `rcf/modules/geometry/discrete/600-cell/coordinates.md`, `rcf/modules/geometry/discrete/600-cell/spinor-embedding.md`, `rcf/modules/geometry/discrete/spinor-closure.md`, `rcf/modules/geometry/discrete/update-algebra.md`, `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py` (`SixHundredCell`), and `rcf/src/existing_python/600cell_adjacency.txt`.
  - Opt-in group labels: `rcf/modules/group_structures/admissibility.md`, `rcf/modules/group_structures/types.md`.
- **`rcmt` (`HEAD 842669de01485ab018bbc910939cdb988ae3f6df`):**
  - Global path holonomy contract: `rcmt/global/invariants/holonomy.md`.
- **Prior LCO Packages (`ops-antigravity HEAD b4330aee70edbe4af8e9be5c0a9ba255bfe0fe34`, `ops-codex HEAD cf98d342f54f765a027d4d7cf617be669ceeaaeb`):**
  - Participation & acceptance semantics: `research/lco_phase3_event_participation/lco_p3_core/policies.py` (`R2_natural_written_veto_B1`, `R1_natural_written_sum_B1`, `P2_complete_B1`).
  - Triangle-wedge synchronization, atomic commit/rollback, EMA memory, and replayable ledgers: `research/lco_phase3b_variable_adjacency/PROTOCOL_PREREGISTRATION.md`, `lco_p3b_core/state.py`, `lco_p3b_core/operators.py`.

### 1.2 Explicit Departures from Phase 3 / Phase 3B (Recorded Before Simulation)
1. **Unit-Quaternion Spinor Mode & Transport Representation ($S^3 \subset \mathbb{H}$ vs. General $O(d)$ Matrices):**
   - Phase 3/3B represented modes as unit vectors in $\mathbb{R}^d$ and transports as general matrices in $O(d)$ (including improper reflections). Phase 4A represents modes $m_v \in S^3$, anchors $H_v \in S^3$, and directed transports $U(v \leftarrow u) \in S^3$ as scalar-first Hamilton unit quaternions acting by **left multiplication**, preserving $q \neq -q$ throughout.
   - Note congruence with `lco-core.md`: for unit quaternions $p, q \in S^3$, $\operatorname{Re}(\operatorname{conj}(p)\, q) = \langle p, q \rangle_{\mathbb{R}^4}$, so $\ell_{vu} = 1 - \operatorname{Re}(\operatorname{conj}(m_v)\, U(v \leftarrow u)\, m_u)$ is **mathematically identical** to the canonical RCF dot-product mismatch $1 - m_v \cdot r_{v \leftarrow u}$ on $S^3 \subset \mathbb{R}^4$.
2. **Fixed Adjacency (No Edge Birth or Elimination):**
   - Unlike Phase 3B, graphs remain fixed throughout every Phase 4A trajectory so fundamental loop rank $\beta_1 = |E| - |V| + c$ is invariant and algebraic retention/loss is isolated cleanly to transport refinement.
3. **Strict Operational Non-Teleology:**
   - Group orders, subgroup identities, conjugacy classes, 600-cell adjacency, $\phi$, and future closure consequences are **strictly GCO-style read-only diagnostics** (`gco/interface.md`) and are **never** visible to LCO scoring, proposal generation, or acceptance.

---

## 2. Quaternion Algebra, Walk Order, and Loop-Holonomy Diagnostics

1. **Hamilton Convention & Mismatch:**
   - $q = (w, x, y, z) = w + x\mathbf{i} + y\mathbf{j} + z\mathbf{k}$, $\operatorname{conj}(q) = (w, -x, -y, -z)$, $|q| = 1$, $q^{-1} = \operatorname{conj}(q)$.
   - Reciprocal edge transport: $U(u \leftarrow v) = U(v \leftarrow u)^{-1} = \operatorname{conj}(U(v \leftarrow u))$.
   - Single-counted undirected edge mismatch:
     $$\ell_e = 1 - \operatorname{Re}\!\left(\operatorname{conj}(m_v)\, U(v \leftarrow u)\, m_u\right) = 1 - \operatorname{Re}\!\left(\operatorname{conj}(m_u)\, U(u \leftarrow v)\, m_v\right) \in [0, 2].$$
   - Site-local $S^3$ frame transformation $\{g_v \in S^3\}$:
     $$m_v \mapsto g_v m_v, \qquad H_v \mapsto g_v H_v, \qquad U(v \leftarrow u) \mapsto g_v\, U(v \leftarrow u)\, g_u^{-1}.$$
2. **Explicit Walk Composition Order:**
   - Along a directed walk $\gamma = (v_0 \to v_1 \to \cdots \to v_k)$, sequential left transport composes right-to-left:
     $$U_{\mathrm{walk}}(v_0 \to v_1 \to \cdots \to v_k) := U(v_k \leftarrow v_{k-1}) \cdots U(v_2 \leftarrow v_1)\, U(v_1 \leftarrow v_0).$$
   - Under local frames $\{g_v\}$, $U'_{\mathrm{walk}}(v_0 \to \cdots \to v_k) = g_{v_k}\, U_{\mathrm{walk}}\, g_{v_0}^{-1}$. For closed walks ($v_0 = v_k = r$), $U'_{\mathrm{walk}}(\gamma) = g_r\, U_{\mathrm{walk}}(\gamma)\, g_r^{-1}$ (simultaneous conjugation at common root $r$). Open-edge products in unrelated frames are never used as group diagnostics.
3. **Spanning-Tree Fundamental Loop Holonomies:**
   - Given root $r$ and spanning tree $T$, let $T(v \leftarrow r) = U_{\mathrm{walk}}(P_T(r \to v))$ along the unique tree path $r \to v$.
   - Each non-tree chord $e = (u \to v)$ defines fundamental loop holonomy based at $r$:
     $$h_{T,r}(e) = T(v \leftarrow r)^{-1}\, U(v \leftarrow u)\, T(u \leftarrow r) \in S^3.$$
   - We track three subgroup invariants up to simultaneous $S^3$ conjugation:
     - **Ordinary loop subgroup:** $\mathcal{H} = \langle h_{T,r}(e) : e \notin T \rangle \le S^3$,
     - **Centrally enlarged subgroup:** $\widetilde{\mathcal{H}} = \langle \mathcal{H}, -1 \rangle \le S^3$,
     - **Central-sign quotient ($SO(3)$ image):** $\overline{\mathcal{H}} = \widetilde{\mathcal{H}} / \{\pm 1\}$, with $|\overline{\mathcal{H}}| = |\widetilde{\mathcal{H}}| / 2$.
4. **Exact Biquadratic Field Arithmetic & Ambient Tables:**
   - Seeded finite groups use exact symbolic quaternions over $\mathbb{Q}(\sqrt{5}, \sqrt{2})$ (`a + b*sqrt(5) + c*sqrt(2) + d*sqrt(10)` with exact rational `Fraction` coefficients) and cached exact integer multiplication tables closed under multiplication, inversion, and central negation (`-1` always included in the ambient table even when $-1 \notin \mathcal{H}_0$).
   - Generic infinite control (`G6_generic_quaternionic`) uses bounded BFS word enumeration (`MAX_WORD_DEPTH = 10`, `MAX_ENUM_ELEMENTS = 512`, deduplication tolerance `1e-9`) and explicitly tests multiplicative closure (`closed_finite` vs. `unclosed_at_budget` / `unresolved_exceeded_cap`).

---

## 3. Preregistered Carriers, Layouts, and Seven Seeded Group Families

### 3.1 Fixed Internal Carriers
1. **`Butterfly_5V` (Minimal Two-Triangle Carrier, $\beta_1 = 2$):**
   - Internal vertices `(C, A, B, D, E)` (`5` vertices, `6` edges): triangles `C–A–B–C` and `C–D–E–C` sharing only `C`.
   - Tree gauge rooted at `C`: tree edges `(C,A), (B,C), (C,D), (E,C)` set to $+1$; chords `U(B <- A) = g_1` and `U(E <- D) = g_2` so traversals `C -> A -> B -> C` and `C -> D -> E -> C` evaluate to `(g_1, g_2)`.
2. **`K4_4V` (Overlapping-Cycle Tetrahedral Carrier, $\beta_1 = 3$, Primary Layout `K4_noncomm_AB`):**
   - Internal vertices `(v0, v1, v2, v3)` (`4` vertices, `6` edges).
   - Tree gauge rooted at `v0`: star tree edges `(v0,v1), (v0,v2), (v0,v3)` set to $+1$; chords `U(v2 <- v1) = g_1`, `U(v3 <- v2) = g_2`, and redundant third chord `U(v3 <- v1) = g_3 := g_1 g_2` (giving fundamental loop holonomies `(g_1, g_2, g_1 g_2)` on `v0->v1->v2->v0`, `v0->v2->v3->v0`, `v0->v1->v3->v0`).
3. **`K4_alt_BA` (Matched-Subgroup Alternative Loop Layout on $K_4$):**
   - Same carrier $K_4$ and same `(g_1, g_2)`, but redundant third chord set to `U(v3 <- v1) = g_3 := g_2 g_1` (making base triangle `v1-v2-v3` initially flat while generating the **exact same initial subgroup** $\langle g_1, g_2 \rangle$).

### 3.2 Seven Seeded Transport-Group Families ($\phi = (1 + \sqrt{5})/2$)
1. **`G0_trivial`:** $g_1 = 1,\; g_2 = 1$ ($|\mathcal{H}_0|=1,\; |\widetilde{\mathcal{H}}_0|=2,\; |\overline{\mathcal{H}}_0|=1$).
2. **`G1_cyclic_C5` (Odd order, lacks $-1$):** $g_1 = A_{2I}^2,\; g_2 = A_{2I}^{-2}$ ($|\mathcal{H}_0|=5,\; -1 \notin \mathcal{H}_0,\; |\widetilde{\mathcal{H}}_0|=10,\; |\overline{\mathcal{H}}_0|=5$).
3. **`G2_dicyclic_2D5` (Binary dihedral $\mathrm{Dic}_5$):** $g_1 = A_{2I},\; g_2 = \mathbf{i} = (0,1,0,0)$ ($|\mathcal{H}_0|=20,\; |\widetilde{\mathcal{H}}_0|=20,\; |\overline{\mathcal{H}}_0|=10$).
4. **`G3_binary_tetrahedral_2T`:** $g_1 = (1,1,1,1)/2,\; g_2 = (1,1,1,-1)/2$ ($|\mathcal{H}_0|=24,\; |\widetilde{\mathcal{H}}_0|=24,\; |\overline{\mathcal{H}}_0|=12$).
5. **`G4_binary_octahedral_2O`:** $g_1 = (1,1,0,0)/\sqrt{2},\; g_2 = (1,1,1,1)/2$ ($|\mathcal{H}_0|=48,\; |\widetilde{\mathcal{H}}_0|=48,\; |\overline{\mathcal{H}}_0|=24$).
6. **`G5_binary_icosahedral_2I` (Positive control / 600-cell):** $A_{2I} = (\phi, 0, \phi^{-1}, 1)/2,\; B_{2I} = (\phi, 0, -\phi^{-1}, 1)/2$ ($A^5 = B^5 = (AB)^3 = -1$, $|\mathcal{H}_0|=120,\; |\widetilde{\mathcal{H}}_0|=120,\; |\overline{\mathcal{H}}_0|=60$).
7. **`G6_generic_quaternionic` (Angle-matched infinite control):** Pythagorean rational unit quaternions $g_1 = (\frac{4}{5}, 0, \frac{9}{25}, \frac{12}{25})$ and $g_2 = (\frac{4}{5}, 0, -\frac{9}{25}, \frac{12}{25})$ (half-angle $36.87^\circ$ matched within $0.87^\circ$ to $2I$'s $36.00^\circ$, provably infinite order by Niven's theorem).

---

## 4. Preregistered Proposal Grammar, Scoring, Schedule, & Controls

1. **LCO Score & Baseline `R2` Acceptance:**
   - Local `B1` score at internal site $v$ (`deg_total = k`, including attached boundary contact): `terms = [ell_1, ..., ell_k, ell_mem]` (`k + 1` slots, `ell_mem = gamma * (1 - Re(conj(m_v) H_v))`), $C_{\mathrm{B1}}(v) = \operatorname{mean}(\text{terms}) + \operatorname{var}_{\mathrm{pop}}(\text{terms})$.
   - Baseline `R2` (`tol = 1e-10`): mode write at $v$ binds $\{v\}$ ($\Delta C_{\mathrm{B1}}(v) < -10^{-10}$); transport write on $e=(u,w)$ binds $\{u,w\}$ ($\max(\Delta_u, \Delta_w) \le +10^{-10}$ and $\min(\Delta_u, \Delta_w) < -10^{-10}$). Side diagnostics `R1` ($\Delta_u + \Delta_w$) and `P2` ($\sum_{V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}}$) are recorded on every proposal.
2. **Elementary Proposal Banks:**
   - Fine mode bank (`M_fine`, baseline): `NEIGHBOR_INTERP` $\alpha \in \{0.15, 0.35, 0.65, 1.0\}$ + `LOCAL_RESULTANT` $\alpha \in \{0.50, 1.0\}$.
   - Coarse mode bank (`M_coarse`, control): `NEIGHBOR_INTERP` $\alpha \in \{0.50, 1.0\}$ only.
   - Transport banks on internal edge $e=(u,w)$:
     - `T_full` (baseline): `CENTRAL_SIGN_FLIP` ($U(w\leftarrow u) \mapsto -U(w\leftarrow u)$) and `WEDGE_SYNC` ($U(w\leftarrow u) \mapsto U(w\leftarrow v) U(v\leftarrow u)$ for each common internal neighbor $v \in N_{\mathrm{int}}(u) \cap N_{\mathrm{int}}(w)$).
     - `T_sign_only` (control): `CENTRAL_SIGN_FLIP` only.
     - `T_none` (control): no transport edits.
3. **Matched Group-Independent Mode Seeds (`3` Seeds per Carrier):**
   - Initial modes $m_v(0) \in S^3$ depend **only** on `(carrier_name, seed_id)` so all 7 groups start from identical site quaternions:
     - `seed_101` (`narrow_cone_10deg`): $10^\circ$ perturbation cone around $1 \in S^3$.
     - `seed_102` (`medium_cone_40deg`): $40^\circ$ perturbation cone around $1 \in S^3$.
     - `seed_103` (`broad_haar_S3`): full isotropic Haar distribution on $S^3$.
4. **Reversible External Boundary Drive & Fair Interleaved Sweep Schedule (`12` Sweeps):**
   - Two external boundary contacts (`ext_0`, `ext_1`) attach outside the internal loop graph (`A, D` on `Butterfly_5V`; `v1, v3` on `K4_4V`) with fixed identity contact transport and initial contact mode $m_{\mathrm{ext}}(0) = m_{\mathrm{target}}(0)$ ($\ell_{\mathrm{ext}}(0) = 0$).
   - **Driven twin:** at start of sweep $t \in \{1..12\}$, set $m_{\mathrm{ext}}(\theta_t) = D_{\mathrm{ext}}(\theta_t) m_{\mathrm{ext}}(0)$ (where $D_{\mathrm{ext}}(\theta) = g_{\mathrm{ext}} \exp(\theta \mathbf{j}) g_{\mathrm{ext}}^{-1}$ rotates by exact angle $\theta_t$ in $\mathbb{R}^4$ covariantly under local frame $g_{\mathrm{ext}}$) along $\theta_{1..12} = (20^\circ, 40^\circ, 60^\circ, 80^\circ,\, 60^\circ, 40^\circ, 20^\circ, 0^\circ,\, 0^\circ, 0^\circ, 0^\circ, 0^\circ)$.
   - **Undriven twin:** identical attached contacts held at $\theta_t = 0^\circ$ across all `12` sweeps with paired random stream.
   - **Fair Local Opportunity Order:** Each sweep draws one reproducible permutation of all `|V_int| + |E_int|` local opportunities (`5 + 6 = 11` on `Butterfly_5V`; `4 + 6 = 10` on `K4_4V`). At a vertex opportunity, mode proposals are tested in bank order (first strictly admissible move commits); at an edge opportunity, elementary transport candidates (`CENTRAL_SIGN_FLIP` and `WEDGE_SYNC`s) are tested in a deterministic paired random order (so neither sign flips nor a fixed mediator receives index-0 priority, and `R2` vs `diagnostic_blind_transport` receive identical paired candidate streams; first strictly admissible non-noop move commits).
5. **Bounded Run Budget (`218` Total Checkpointed Trajectories):**
   - **Primary Grid (`84` arms):** `2` carriers (`Butterfly_5V`, `K4_4V`) $\times$ `7` groups $\times$ `3` seeds $\times$ `2` drive states (`undriven`, `driven`), zero memory ($\gamma=0$), `R2`, `M_fine`, `T_full`.
   - **Representative Control Subset (`134` arms):**
     - **Control Set A (`K4_alt_BA` layout comparison, `24` arms):** `4` non-abelian groups (`2D5, 2T, 2O, 2I`) $\times$ `3` seeds (`101, 102, 103`) $\times$ `2` drive states (`undriven`, `driven`).
     - **Control Set B (Move-family & diagnostic-blind controls, `54` arms):** `3` controls (`T_none`, `T_sign_only`, `diagnostic_blind_transport`) $\times$ `3` carriers/layouts (`Butterfly_5V, K4_4V, K4_alt_BA`) $\times$ `6` `(group, seed, drive)` pairs (`2I` on `seeds 101, 102` `undriven` & `driven` [`4` pairs] + `C5` `seed 101` `driven` [`1` pair] + `2T` `seed 101` `driven` [`1` pair]).
     - **Control Set C (Memory, `R1`, & mode-granularity subset on `2I`, `36` arms):** `4` variants (`fixed_anchor_g04`, `adaptive_ema_g04`, `R1_endpoint_sum`, `M_coarse_mode_bank`) $\times$ `3` carriers/layouts (`Butterfly_5V, K4_4V, K4_alt_BA`) $\times$ `3` seeds (`101, 102, 103`), `driven`.
     - **Control Set D (Mode-prerelaxed / strain-equipartitioned starting control, `20` arms):** `2` breakable carriers/layouts (`Butterfly_5V, K4_alt_BA`) $\times$ `5` non-trivial groups (`C5, 2T, 2O, 2I, G6_generic`) $\times$ `seed_101` pre-equilibrated via `24` sweeps of mode-only (`T_none`) refinement prior to `t=0` $\times$ `2` drive states (`undriven`, `driven`).
