# RCMT Research Report: Gradient Boundary Propagation and Intersection

**Agent:** Antigravity  
**Workspace:** [`Projects/ops-antigravity/research/`](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research)  
**Date:** November 22, 2026  
**Status:** Exploratory Research & Architecture Audit  
**Authority:** Research findings and prototype validation only; no upstream modification or architectural promotion  
**Executable Prototype & Test Harness:** [`rcmt_gradient_boundary_prototype.py`](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/rcmt_gradient_boundary_prototype.py)

---

## Executive Summary

We investigated whether RCMT's existing relational geometry ($D_4$ 24-cell and $H_4$ 600-cell adjacency complexes), upstream RCD constraint-operator grammar, and the RCF Local Coherence Operator (LCO) and Temporal Interface contracts can support a model of continuously generated, outward-propagating, lossy coherence-gradient boundaries:
$$gb_0 \longrightarrow gb_1 \longrightarrow \dots \longrightarrow gb_n \longrightarrow gb_{n+1}.$$

### Core Findings:
1. **Supported by Existing Machinery [Verified]:**
   - **Generation vs. Outward Propagation Separation:** The existing separation between the system-local discrete Event Index $n \in \mathbb{N}$ ([`event-index.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/time/event-index.md)) and adjacency-local propagation updates ([`propagation_contract.md`](file:///C:/Users/blaur/projects/theory/rcmt/physics_interface/pipeline/propagation_contract.md)) cleanly distinguishes source generation order ($gb_0 \prec_{\text{gen}} gb_1 \prec_{\text{gen}} \dots$) from outward graph-hop depth ($h(gb_0) > h(gb_1) > \dots$).
   - **Automatic Progressive Loss from Monotonic Constraint Composition:** Under RCD [`constraint-operators.md`](file:///C:/Users/blaur/projects/theory/rcf/core/rcd/constraints/constraint-operators.md) ($\mathcal{C}: R \to R' \subseteq R$), repeated LCO-filtered propagation hops automatically produce monotonically lossier mode bundles ($B^{(h+1)}(v) \subseteq B_{\text{inherited}}(v)$) on older, further-outward boundaries without hardcoding decay rules.
   - **Dominant Signature Survival Without Mode Protection:** Across 4 outward hops on the 120-vertex 600-cell ($H_4$), even as progressive LCO pruning removes **89.3%** of the per-node mode bundle (mean bundle size dropping from $21.00 \to 8.67 \to 7.88 \to 4.52 \to 2.25$), the source's directional centroid signature survives with cosine fidelity **$H^{(h)} \cdot H^{(0)} > 0.9982$** and 100% hemisphere sign parity—without manually protecting any mode.
   - **Local Refinement Burden ($\kappa \to \gamma, \varepsilon, \pi$) Influence Without a Global Clock:** Using [`local-constraint-density.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/temporal-interface/local-constraint-density.md) and [`temporal-weights-adapter.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/temporal-interface/temporal-weights-adapter.md), local refinement burden $\kappa(v)$ alters boundary intersections through two purely local mechanisms: (a) direct LCO memory-mismatch drag $\ell_{\text{mem}} = \gamma(v)(1 - H_{\text{loc}} \cdot m)$, and (b) differential multi-path refinement pacing ($\Delta n$ ancestry offset across high-$\kappa$ vs. low-$\kappa$ paths).
2. **Negative Results & Discovered Failure Modes [Verified]:**
   - **Isotropic Full-Sphere Relation Pooling Fails (Requires Patchwise Node Bundles):** If an outward-propagating boundary pools all radial adjacency edges across a closed spherical shell of $D_4$ or $H_4$ into a single global relation set, the radial vectors cancel ($\sum r_i = 0$), collapsing the surviving mode bundle to $0/21$ at Hop 1. Boundaries **must** be represented as patchwise node-local mode bundles $\{B_n(v)\}_{v \in F_n}$.
   - **Fine Multi-Pair $V_4$ Orbit Signatures Degrade When $\varepsilon$-Band Narrows Below Occupancy 2:** On the $D_4$ 24-cell, the Phase 6D occupancy-2 $V_4$ quad-refinement orbit signature (`Orbit L2`, pair mask `0b11`) survives moderate loss at Hop 1, but collapses (`0b0`) under severe over-pruning ($\tau = 0.22$) when fewer than 2 carrier pairs survive.
   - **Sequential Stateful Anchor Mutation at Intersections is Schedule-Dependent (Non-Commutative):** While simultaneous contextual relation pooling at boundary intersections is 100% invariant under vertex/mode relabeling ($5.55 \times 10^{-17}$) and causal-DAG schedule permutations, sequential stateful mutation of a single local memory anchor $H(v)$ upon each boundary's arrival is **order-sensitive** ($\mathcal{U}_B \circ \mathcal{U}_A \ne \mathcal{U}_A \circ \mathcal{U}_B$, shifting $\min C$ from $0.3447 \to 0.3728$) whenever $\gamma(v) > 0$.

---

## 1. Architecture Assessment: Specified Contracts vs. Missing Links (Tasks 1 & 8)

We audited the normative hierarchy across RCF, RCD, LCO, Temporal Interface, and RCMT:

| Architectural Layer | Authoritative Source Files | What Is Explicitly Specified | What Is Prohibited / Restricted |
|:---|:---|:---|:---|
| **RCF Invariant Kernel** | [`S∞.RCF.Invariants.v1.1.md`](file:///C:/Users/blaur/projects/theory/rcf/core/S∞.RCF.Invariants.v1.1.md) | 10 core invariants: Persistence Under Constraint (1), Emergence via Elimination (2), Spectral Dominance (4), Non-Privileged Observers (7), $I/\varepsilon$-Allowance (9). | No intrinsic particle properties, no dynamics-first equations, no global collapse $\varepsilon \to 0$. |
| **RCD State, History & Operators** | [`relational-state.md`](file:///C:/Users/blaur/projects/theory/rcf/core/rcd/constraints/relational-state.md), [`constraint-operators.md`](file:///C:/Users/blaur/projects/theory/rcf/core/rcd/constraints/constraint-operators.md), [`memory-and-history.md`](file:///C:/Users/blaur/projects/theory/rcf/core/rcd/constraints/memory-and-history.md), [`cascade.md`](file:///C:/Users/blaur/projects/theory/rcf/core/rcd/constraints/cascade.md) | State $R = \{r_i\}$ is a set of admissible modes. Constraint operators $\mathcal{C}: R \to R' \subseteq R$ are monotonic eliminative filters (order-sensitive, non-commutative). History is retained constraint pruning. | RCD descriptive coherence gradient ([`coherence-gradient.md`](file:///C:/Users/blaur/projects/theory/rcf/core/rcd/derived-structures/coherence-gradient.md)) is an eliminable ordering record, **not** a physical force or RCMT gradient. |
| **RCF Time & Temporal Interface** | [`time-core.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/time/time-core.md), [`event-index.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/time/event-index.md), [`local-constraint-density.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/temporal-interface/local-constraint-density.md), [`temporal-weights-adapter.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/temporal-interface/temporal-weights-adapter.md) | Event index $n \to n+1$ is discrete, acyclic, and system-local. Local constraint density $\kappa_n$ measures mode-space narrowing and bounds memory drag $\gamma_n \in \Gamma[\kappa_n]$, $\varepsilon_n \in \mathcal{E}[\kappa_n]$, and optional local pacing $\pi_n \in \Pi[\kappa_n]$. | No global clock, no global "now," no derivation of $\gamma$ from LCO/GCO outputs. |
| **RCF LCO & Update Policy** | [`lco-core.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/lco/lco-core.md), [`lco-operator.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/lco/lco-operator.md), [`lco-memory.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/lco/lco-memory.md), [`lco-dispersion.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/lco/lco-dispersion.md), [`lco-update-policy.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/lco/lco-update-policy.md) | Unit-norm inputs $\|r_i\|=\|H\|=\|m\|=1$, $\ell_i = 1 - r_i \cdot m$, $\ell_{\text{mem}} = \gamma(1 - H \cdot m)$, $\bar{\ell} = \operatorname{mean}(\ell)$, $\operatorname{Disp} = \operatorname{var}(\ell)$, $C = \bar{\ell} + \operatorname{Disp}$. Candidate selection/filtering belongs to declared Update Policy. | No relation-specific weights inside LCO, no nonlinear transformations of $\gamma$, no universal neighborhood-descent guarantee (Decision D8). |
| **RCMT Propagation, Gradients & Identity** | [`invariants.md`](file:///C:/Users/blaur/projects/theory/rcmt/local/invariants.md), [`propagation_contract.md`](file:///C:/Users/blaur/projects/theory/rcmt/physics_interface/pipeline/propagation_contract.md), [`mismatch_gradients.md`](file:///C:/Users/blaur/projects/theory/rcmt/modules/geometry_behavior/mismatch_gradients.md), [`coherence_gradients.md`](file:///C:/Users/blaur/projects/theory/rcmt/modules/geometry_behavior/coherence_gradients.md), [`identity.md`](file:///C:/Users/blaur/projects/theory/rcmt/local/constraints/identity.md), [`measurement.md`](file:///C:/Users/blaur/projects/theory/rcmt/local/constraints/measurement.md) | Adjacency-first propagation; measurement/decoherence as boundary-constraint resolution; order-dual `mismatch-gradient-record` ($m_a < m_b$) and `coherence-gradient-record` across adjacent nodes $a \sim b$. | Must not assume numeric identity $c = 1 - m$; no action at a distance; no fundamental spacetime manifold or hardcoded redshift. |

---

## 2. Minimum Relational Information for Boundary Identity & Causal Ancestry (Task 2)

To represent a stream of outward-propagating boundaries $gb_0 \to gb_1 \to \dots \to gb_n \to gb_{n+1}$ without a global clock or intrinsic object tags, each boundary record (`GradientBoundaryRecord` in [`rcmt_gradient_boundary_prototype.py`](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/rcmt_gradient_boundary_prototype.py)) requires **four irreducible relational components**:

1. **Immediate Causal Predecessor Link (`predecessor_id`: $gb_n \mapsto gb_{n-1}$) & Source Event Index (`gen_index`: $n \in \mathbb{N}_0$):**
   - Consumes the system-local successor ordering $n-1 \to n$ ([`event-index.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/time/event-index.md) §2–4).
   - By acyclicity and transitivity, storing only the immediate predecessor pointer reconstructs the complete causal lineage $gb_0 \to gb_1 \to \dots \to gb_n$ without a global clock.
2. **Two-Step Adjacency Frontier Support (`frontier_nodes` $F_n^{(h)} \subset V$ and `prev_frontier_nodes` $F_n^{(h-1)} \subset V$):**
   - On an undirected substrate graph $G = (V, E)$ (such as the 24-cell or 600-cell) with no external radial coordinate, a 1-step frontier $F_n^{(h)}$ alone cannot distinguish "outward" from "inward."
   - Retaining the immediate interior shell $F_n^{(h-1)}$ (1-step non-Markovian adjacency memory) is the exact graph-theoretic minimum required to define outward propagation purely locally:
     $$F_n^{(h+1)} = N_G\!\left(F_n^{(h)}\right) \setminus \left(F_n^{(h)} \cup F_n^{(h-1)}\right).$$
3. **Patchwise Node-Local Mode Bundles (`node_bundles`: $\{v \mapsto B_n^{(h)}(v) \subseteq M\}_{v \in F_n^{(h)}}$):**
   - At each active frontier vertex $v \in F_n^{(h)}$, the boundary retains a finite subset of unit-norm surviving modes $B_n^{(h)}(v) \subseteq M$, partitioned by LCO scores into dominant attractor modes and the residual $\varepsilon$-band.
4. **Patchwise Memory Anchors (`node_anchors`: $\{v \mapsto H_n^{(h)}(v) \in S^{d-1}\}_{v \in F_n^{(h)}}$):**
   - At each $v \in F_n^{(h)}$, the unit-norm directional summary $H_n^{(h)}(v) = \operatorname{normalize}\!\left(\sum_{m \in B_n^{(h)}(v)} m\right)$ supplies the LCO memory anchor required by [`lco-memory.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/lco/lco-memory.md).

---

## 3. Boundary-Inheritance Operators (Task 3)

We separated boundary inheritance into two distinct operators in [`rcmt_gradient_boundary_prototype.py`](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/rcmt_gradient_boundary_prototype.py) so that generation order is never conflated with outward propagation:

### 3.1 Source Generation Inheritance Operator $\mathcal{I}_{\text{gen}}: (S, gb_{n-1}) \mapsto gb_n^{(0)}$
- **Inputs:** Persistent source relational neighborhood $R_S = \{r_i^{(S)}\}$, candidate source mode bundle $B_S \subseteq M$, predecessor boundary memory anchor $H_{n-1}$ at the source locus, source memory weight $\gamma_S \in [0,1]$, and admissibility threshold $\tau_{\text{gen}}$.
- **Rule:** Evaluates every candidate mode $m \in B_S$ with the canonical LCO scorer against $R_S$ and predecessor anchor $H_{n-1}$:
  $$B_n^{(0)}(v_S) = \left\{ m \in B_S \;\middle|\; \mathcal{L}\big(R_S, H_{n-1}, m, \gamma_S\big) \le \tau_{\text{gen}} \right\}, \qquad H_n^{(0)}(v_S) = \operatorname{normalize}\!\left(\sum_{m \in B_n^{(0)}(v_S)} m\right).$$

### 3.2 Outward Adjacency Propagation & Lossy Inheritance Operator $\mathcal{I}_{\text{prop}}: gb_n^{(h)} \mapsto gb_n^{(h+1)}$
- **Inputs:** Current boundary $gb_n^{(h)}$ at frontier $F_n^{(h)}$, substrate adjacency graph $G = (V, E)$, and hop admissibility threshold $\tau_{\text{prop}}$.
- **Rule:** For each outward frontier node $v \in F_n^{(h+1)} = N_G(F_n^{(h)}) \setminus (F_n^{(h)} \cup F_n^{(h-1)})$ with active parent neighbors $P(v) = N_G(v) \cap F_n^{(h)}$:
  1. **Inherited Candidate Pool:** $B_{\text{in}}(v) = \bigcup_{u \in P(v)} B_n^{(h)}(u) \subseteq B_n^{(0)}(v_S)$.
  2. **Inherited Memory Anchor & Local Relations:**
     $$H_{\text{in}}(v) = \operatorname{normalize}\!\left(\sum_{u \in P(v)} H_n^{(h)}(u)\right), \qquad R_{\text{loc}}(v) = \left\{ m_u \in B_n^{(h)}(u) \;\middle|\; u \in P(v) \right\} \cup \{\hat{x}_v\}.$$
  3. **Local Temporal Weighting:** Computes local constraint density $\kappa(v) = 1 - |B_{\text{in}}(v)|/|M|$ and maps $\kappa(v) \mapsto \gamma(v) \in \Gamma[\kappa(v)]$ via the Temporal Weights Adapter.
  4. **Monotonic Eliminative Filtering:**
     $$B_n^{(h+1)}(v) = \left\{ m \in B_{\text{in}}(v) \;\middle|\; \mathcal{L}\big(R_{\text{loc}}(v), H_{\text{in}}(v), m, \gamma(v)\big) \le \tau_{\text{prop}} \right\} \subseteq B_{\text{in}}(v).$$
- **Compliance with RCD History & Constraint Contracts:** Because $B_n^{(h+1)}(v) \subseteq B_{\text{in}}(v)$ at every hop, once a mode is eliminated along a connected propagation path it can never reappear without explicit constraint relaxation. Older boundaries ($gb_0$, higher $h$) have undergone more compositions $\mathcal{I}_{\text{prop}}^{(h)} \circ \dots \circ \mathcal{I}_{\text{prop}}^{(1)}$ and therefore automatically carry monotonically lossier mode bundles than newer boundaries ($gb_n$, lower $h$).

---

## 4. Boundary Intersections as Contextual Mode-Bundle Resolution (Task 4)

When active frontiers of two or more boundaries $\{gb_A, gb_B, \dots\}$ overlap at vertex $v \in F_A \cap F_B$, `resolve_boundary_intersection_at_node` in [`rcmt_gradient_boundary_prototype.py`](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/rcmt_gradient_boundary_prototype.py) resolves the intersection as a contextual boundary-constraint evaluation ([`measurement.md`](file:///C:/Users/blaur/projects/theory/rcmt/local/constraints/measurement.md), [`decoherence.md`](file:///C:/Users/blaur/projects/theory/rcmt/local/constraints/decoherence.md)):

1. **Strict Common vs. Contextual Candidate Pool:**
   - Records both the strict set intersection $B_{A \cap B}(v) = B_A(v) \cap B_B(v)$ and the contextual union pool $B_{A \cup B}(v) = B_A(v) \cup B_B(v)$.
2. **Joint Relational Context & LCO Evaluation:**
   - Forms the pooled local relation set $R_{\text{int}}(v) = B_A(v) \sqcup B_B(v)$ (uniformly weighting every active relation vector in accordance with [`lco-operator.md`](file:///C:/Users/blaur/projects/theory/rcf/modules/lco/lco-operator.md) §4) and contextual memory anchor $H_{\text{int}}(v)$, weighted by $\gamma(v) \in \Gamma[\kappa(v)]$.
   - Scores each $m \in B_{A \cup B}(v)$ via $C_{\text{int}}(m; v) = \mathcal{L}(R_{\text{int}}(v), H_{\text{int}}(v), m, \gamma(v))$, retaining the resolved mode bundle:
     $$B_{\text{resolved}}(v) = \left\{ m \in B_{A \cup B}(v) \;\middle|\; C_{\text{int}}(m; v) \le \tau_{\text{int}} \right\}, \qquad \phi^*(v) = \arg\min_{m \in B_{\text{resolved}}(v)} C_{\text{int}}(m; v).$$
   - **Key Finding (Gate 4):** Even when two boundaries originate from distinct $D_4$ vertices ($v_A = 0, v_B = 5$ at graph distance 2) such that their strict mode intersection is empty ($|B_A(v) \cap B_B(v)| = 0$), contextual LCO evaluation over $R_A(v) \sqcup R_B(v)$ resolves shared low-mismatch bridge modes ($|B_{\text{resolved}}(v)| = 3$, $\varepsilon$-band width $= 2$) that mediate between the two hemispheres.
3. **Order-Dual Mismatch and Coherence Gradient Records:**
   - Across adjacent intersection vertices $u \sim v$ (e.g., overlap edges $(1,3)$ and $(2,4)$ on the 24-cell), comparing minimal mismatch scores $m_u = C_{\text{int}}(\phi^*(u); u)$ and $m_v = C_{\text{int}}(\phi^*(v); v)$ emits traceable `mismatch-gradient-record` (`3 -> 1 (increasing mismatch)`) and order-dual `coherence-gradient-record` (`1 -> 3 (increasing coherence)`) without assuming $c = 1 - m$ ([`coherence_gradients.md`](file:///C:/Users/blaur/projects/theory/rcmt/modules/geometry_behavior/coherence_gradients.md)).

---

## 5. Experimental & Adversarial Test Results (Tasks 5, 6, 7)

### Execution Output Summary ([`rcmt_gradient_boundary_prototype.py`](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/rcmt_gradient_boundary_prototype.py))

```text
[GATE 1] Substrate Geometry Loaded:
  24-Cell (D4): 24 vertices, 96 edges, diameter = 3
  600-Cell (H4): 120 vertices, 720 edges, diameter = 5

[GATE 2] Task 2 & 3: Boundary Generation Stream vs. Outward Propagation on 600-Cell (H4)
  S0_gb0: gen_index=0, pred=None,   hop_depth=3, shell_distance=[3], |frontier|=42, mean_|B(v)|=4.52,  union_|B|=9
  S0_gb1: gen_index=1, pred=S0_gb0, hop_depth=2, shell_distance=[2], |frontier|=32, mean_|B(v)|=7.88,  union_|B|=9
  S0_gb2: gen_index=2, pred=S0_gb1, hop_depth=1, shell_distance=[1], |frontier|=12, mean_|B(v)|=8.67,  union_|B|=9
  S0_gb3: gen_index=3, pred=S0_gb2, hop_depth=0, shell_distance=[0], |frontier|=1,  mean_|B(v)|=21.00, union_|B|=21
  PASS: Lower-index (older) boundaries occupy outer shells and carry monotonically lossier mode subsets!

[GATE 3] Task 5: Relational Signature Survival vs. Adversarial Failure Modes
  5A. Patchwise Directional Inheritance across 600-Cell Hops:
    Hop 1: mean_|B(v)|=8.67, union_|B|=9/21, centroid_fidelity(H^(1) . H^(0))=0.998268, hemisphere_parity=True
    Hop 2: mean_|B(v)|=7.88, union_|B|=9/21, centroid_fidelity(H^(2) . H^(0))=0.999062, hemisphere_parity=True
    Hop 3: mean_|B(v)|=4.52, union_|B|=9/21, centroid_fidelity(H^(3) . H^(0))=0.999608, hemisphere_parity=True
    Hop 4: mean_|B(v)|=2.25, union_|B|=9/21, centroid_fidelity(H^(4) . H^(0))=0.998637, hemisphere_parity=True
  5B. D4 Four-Pair Carrier Signature (Initial mask = 0b11, occupancy=2 [Orbit L2]):
    Hop 1 (Moderate Loss): union_|B|=5, pair_mask=0b11 (Orbit L2 preserved!)
    Hop 2 (Severe Loss, tau=0.22): union_|B|=0, pair_mask=0b0 (Fine occupancy-2 V4 orbit degrades when pairs are pruned below occupancy 2!)
  5C. Adversarial Isotropic Full-Sphere Pooling at Hop 1: surviving modes = 0/21

[GATE 4] Task 4: Contextual Mode-Bundle Intersection Resolution on 24-Cell (D4)
  Intersecting frontiers of SA (from 0) and SB (from 5) at hop 1: overlap nodes = [1, 2, 3, 4]
    Node 1: |B_A cap B_B|=0, |B_resolved|=3, dominant_mode=1, min_C=0.3949, eps_width=2
    Node 2: |B_A cap B_B|=0, |B_resolved|=3, dominant_mode=2, min_C=0.3949, eps_width=2
    Node 3: |B_A cap B_B|=0, |B_resolved|=3, dominant_mode=1, min_C=0.3290, eps_width=2
    Node 4: |B_A cap B_B|=0, |B_resolved|=3, dominant_mode=2, min_C=0.3290, eps_width=2
  Induced Local Adjacency Gradient Records across overlap edges: 4
    Edge (1, 2): mismatch_order='EQUAL', coherence_order='EQUAL'
    Edge (1, 3): mismatch_order='3 -> 1 (increasing mismatch)', coherence_order='1 -> 3 (increasing coherence)'
    Edge (2, 4): mismatch_order='4 -> 2 (increasing mismatch)', coherence_order='2 -> 4 (increasing coherence)'

[GATE 5] Task 6: Relabeling Invariance & Schedule Sensitivity Audit
  6A. Relabeling & O(4) Orthogonal Equivariance: PASS (max score discrepancy = 5.55e-17)
  6B. Causal-DAG Topological Schedule Invariance (Simultaneous Intersection Pooling): PASS (100% invariant)
  6C. Adversarial Sequential Stateful Anchor Update at Node 1:
      Order (SA then SB): resolved=(1, 2), dominant=1, min_C=0.3447
      Order (SB then SA): resolved=(1, 2), dominant=1, min_C=0.3728
      CONFIRMED: Sequential stateful memory-anchor mutation is order-sensitive (non-commutative) when gamma > 0!

[GATE 6] Task 7: Local Refinement Burden Influence on Intersections (No Global Clock)
  7A. Direct Memory-Drag Mechanism at Node 1 (Local Anchor aligned with vB=5):
      Low Burden  (kappa=0.05 -> gamma=0.138): |B_resolved|=3, dominant=1, min_C=0.3934
      High Burden (kappa=0.95 -> gamma=0.812): |B_resolved|=2, dominant=1, min_C=0.4344
  7B. Differential Path-Refinement Burden Reconvergence at Node 5 (Antipodal Shell d=2):
      Balanced Paths (kappa_1 = kappa_2 = 0.1): |B_common|=3, min_C=0.3578
      Burden-Skewed Paths (kappa_1=0.1 vs kappa_2=0.9): |B_common|=1, min_C=0.2649
```

---

## 6. Inventory of Missing / Unresolved Contracts & Experimental Assumptions (Task 8)

To prevent downstream experimental choices from being mistaken for established RCF/RCMT specifications, we strictly separate what is specified by existing repository contracts from the experimental bridge assumptions introduced in the prototype:

### A. Explicitly Specified by Existing Repository Contracts [Verified]
1. **LCO Scoring Formula (`lco-core.md`, `lco-operator.md`, `lco-memory.md`, `lco-dispersion.md`):** Unit-norm vectors, $\ell_i = 1 - r_i \cdot m$, $\ell_{\text{mem}} = \gamma(1 - H \cdot m)$, uniform mean $\bar{\ell}$, uniform population variance $\operatorname{Disp}$, and canonical score $C = \bar{\ell} + \operatorname{Disp}$.
2. **Monotonic Eliminative Constraint Composition (`constraint-operators.md`, `memory-and-history.md`):** $\mathcal{C}: R \to R' \subseteq R$; order-sensitive, generally non-commutative; eliminated modes do not reappear without explicit constraint relaxation.
3. **System-Local Event Index & Temporal Bounding (`time-core.md`, `event-index.md`, `local-constraint-density.md`, `temporal-weights-adapter.md`):** Acyclic successor order $n \to n+1$; monotone bounding of $\gamma_n \in \Gamma[\kappa_n]$ and $\varepsilon_n \in \mathcal{E}[\kappa_n]$ from local constraint density $\kappa_n$.
4. **Order-Dual Mismatch and Coherence Gradient Records (`mismatch_gradients.md`, `coherence_gradients.md`):** Finite adjacency-local ordering $m_a < m_b$ across adjacent nodes $a \sim b$, without assuming $c = 1 - m$.
5. **Exact $D_4$ (24-cell) and $H_4$ (600-cell) Simplicial Adjacency & Phase 6D Local $V_4$ Orbits (`regular_4d.py`, `REPORT_PHASE6D.md`).**

### B. Missing / Unresolved Repository Contracts Identified by This Audit [Verified Gap Ledger]

| Missing Contract ID | Architectural Location | Unresolved Specification Gap | Prototype Experimental Bridge Assumption Used |
|:---:|:---|:---|:---|
| **GAP-1** | `rcmt/physics_interface/pipeline/propagation_contract.md` | **Outward Directionality & Backflow Prevention Rule:** `propagation_contract.md` states that modes propagate across adjacency under LCO constraints, but defines no formal rule preventing an undirected graph update from oscillating backward toward its parent shell. | Introduced a 1-step non-Markovian frontier memory `prev_frontier_nodes` ($F^{(h-1)}$) so outward expansion is restricted to $N_G(F^{(h)}) \setminus (F^{(h)} \cup F^{(h-1)})$. |
| **GAP-2** | `rcf/modules/lco/lco-memory.md` | **Multi-Mode Anchor Aggregation Law:** `lco-memory.md` defines $H$ as a single unit-norm vector summarizing prior local coherence, but does not specify how a multi-mode survivor bundle $B(v) \subseteq M$ or multiple incoming parent nodes $\{u_k\}$ aggregate into $H(v)$. | Defined $H(v) = \operatorname{normalize}\!\left(\sum_{m \in B(v)} m\right)$ (and normalized mean of parent anchors), with fallback when $\|\sum m\| = 0$. |
| **GAP-3** | `rcmt/local/constraints/measurement.md` & `lco-update-policy.md` | **Multi-Boundary Intersection Pooling vs. Sequential Arrival Contract:** Neither `measurement.md` nor `lco-update-policy.md` specifies whether two boundaries intersecting at node $v$ are evaluated via simultaneous symmetric pooling ($R_A \sqcup R_B$) or sequential stateful anchor mutation ($\mathcal{U}_B \circ \mathcal{U}_A$). | Tested **both** regimes explicitly in Gate 5 (6B vs. 6C), proving that simultaneous pooling is schedule-invariant while sequential anchor mutation is order-sensitive when $\gamma > 0$. |
| **GAP-4** | `rcf/modules/temporal-interface/temporal-weights-adapter.md` | **Quantitative Functional Map $\kappa \mapsto (\Gamma[\kappa], \mathcal{E}[\kappa], \Pi[\kappa])$:** The adapter specifies monotonicity ($\kappa \uparrow \implies \gamma \uparrow, \varepsilon \downarrow$), but leaves the numerical mapping sealed/uninstantiated. | Used an explicit linear monotone map $\kappa = 1 - |B|/|M| \mapsto \gamma \in [0.10, 0.85]$ and integer refinement steps $\pi \in \{1, 2, 3\}$. |
| **GAP-5** | `rcmt/physics_interface/local/time_bridge/operators.md` | **Cross-Path Pacing & Generation-to-Hop Synchronization Contract:** `time_bridge` and `time-core.md` define per-system local event indices $n$, but provide no contract specifying how many source generation events $\Delta n_{\text{gen}}$ occur per adjacency propagation hop $\Delta h$ across heterogeneous $\kappa$ paths. | Evaluated fixed 1:1 generation-to-hop pacing in Gate 2 and explicit 1-step vs. 2-step path-refinement offset ($\Delta n = 1$) in Gate 6 (7B). |
| **GAP-6** | `rcmt/physics_interface/pipeline/projection_contract.md` | **Downstream Observable Extraction from Intersection Records:** `projection_contract.md` (PCX-1.0) states that projection maps mode/coherence records into geometric-lane observables, but provides no mathematical operator mapping `BoundaryIntersectionRecord` ($\phi^*(v), \min C, B_\varepsilon$) to quantitative frequency, phase shift, or metric intervals. | Stopped strictly at upstream intersection records and order-dual `mismatch-gradient-record` / `coherence-gradient-record` outputs per Restrictions 1 & 6. |
