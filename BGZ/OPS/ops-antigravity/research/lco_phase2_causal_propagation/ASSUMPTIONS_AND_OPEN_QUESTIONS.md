# Assumptions, Limitations, and Open Questions — LCO Phase 2

## 1. Explicit Operational Assumptions in Phase 2

1. **Fixed Finite Graphs Only:** Adjacency, vertex count, and constraint topology are strictly invariant throughout every Phase 2 run. No relation recruitment, pruning, or dynamic degree capacity was permitted.
2. **Directional Modes & Orthogonal Transports:** Vertex states are unit vectors $m_v \in S^{d-1}$ ($d \in \{2, 3, 4\}$) with reciprocal orthogonal edge transports $U_{vu} = U_{uv}^\mathsf{T} \in O(d)$ and canonical affine dot-product mismatch $\ell_e = 1 - m_v^\mathsf{T} U_{vu} m_u \in [0, 2]$.
3. **Bounded Upstream Historical Memory:** Whenever state memory is enabled, $\gamma_v \in [0, 1]$ is enforced (`strict_upstream_gamma_bounds=True`). In `Phase B1`-style combined dispersion profiles (`P1, P2, P4, P5`), the memory slot enters the $(k_v + 1)$-slot mean/variance bundle even at $\gamma_v = 0$, whereas `P6_initiating_pure` evaluates mean and variance strictly over the $k_v$ resolved relational terms.
4. **Exogenous Deterministic / Seeded Schedules:** Because upstream RCF/RCMT leaves proposal generation and scheduling above the admissibility primitive, Phase 2 drives matched counterfactual branches (`Branch C` vs `Branch S`) with identical exogenous `OpportunityInstruction` streams (`NEIGHBOR_MIX`, `RESULTANT_MIX`, `TRANSPORT_FLIP`, and `CONCRETE_MODE` controls).

---

## 2. Certified Domain of General Frame Equivalence (`check_representational_equivalence`)

- `check_representational_equivalence` constructively certifies simultaneous $O(d)$ conjugacy across arbitrary connected or disconnected multigraphs whenever either (a) the Krylov closure of modes, anchors, and cycle holonomies spans $\mathbb{R}^d$, (b) the component has zero fundamental cycles on $W^\perp$, or (c) the linear intertwiner nullspace on $W^\perp$ has low dimension or yields a non-singular orthogonal polar factor verified directly against every mode, anchor, and edge transport (`max_witness_reconstruction_err < tol`).
- If a synthetic high-dimension non-abelian representation on an unobserved complement $W^\perp$ ever yields an unresolved high-nullity singular pencil, the checker returns `equivalent=False, certified=False, status='unsupported_ambiguous_complement'` rather than guessing. No Phase 1 or Phase 2 state triggers an uncertified status.

---

## 3. Open Questions Deferred Beyond Phase 2

1. **First-Order Continuous Stiffness vs. Non-Smooth Mismatch Primitives:** Under $\ell_e = 1 - m_v^\mathsf{T} U_{vu} m_u$, aligned relations ($\ell_e = 0$) have zero first-order slope $\frac{d}{d\epsilon}(1 - \cos\epsilon)|_{\epsilon=0} = 0$, giving $O(1/K)$ continuous angular susceptibility rather than a finite-force deadzone for $\alpha \to 0^+$. Whether upstream LCO intends smooth $O(1/K)$ compliance or discrete/quantized proposal steps remains an open architectural question.
2. **Initiating (`P1`/`P6`) vs. Complete-Affected (`P2`) Scope for Multi-Hop Amplification:** Net-amplifying domino propagation (`BW3`) succeeds under initiating-footprint admissibility (`P1, P4, P6`) but is blocked under complete-affected admissibility (`P2`) because passive downstream vertices experience pure mismatch increases when $s_k$ jumps. Resolving whether upstream candidate-relative admissibility scopes strictly over initiating vertices or over all affected endpoints materially governs whether net-amplifying cascades can occur.
3. **Endogenous Asynchronous Scheduling & Cyclic Holonomy Dynamics:** While zero exact cyclic recurrences occurred under deterministic/random mode-mixing schedules on fixed finite graphs in Phase 2, whether joint mode-and-transport updates on frustrated non-abelian holonomy cycles can sustain true discrete limit cycles on fixed graphs remains open.
4. **Coupling to Variable Adjacency / Coarse-Graining (Out of Scope Here):** All hypotheses connecting local mismatch generation to relation recruitment, constraint-capacity saturation, or geometric configuration persistence remain untested in Phase 2 by design.
