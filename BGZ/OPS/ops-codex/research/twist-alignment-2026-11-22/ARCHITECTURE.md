# Architecture audit

Independent source inspection, 2026-11-22. Paths below are relative to `C:/Users/blaur/projects/theory`. This experiment does not adopt SMG's particle mapping or implement a complete RCMT model. **Normative**, **Adapter**, **Derived**, and **Verified** identify different evidence categories.

## Source authority and implementation boundary

Inspected repository heads:

- RCF: `57af06b5ac7c73b66839f70ebba3293399a1c880`.
- RCMT: `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225`.

`source-manifest.json` also hashes individual inspected files, because HEAD alone does not establish working-tree contents. It verifies those files were unchanged across the run. The assignment attachment is a non-repository input. No previous research report or prototype was read.

| Source and useful location | Existing commitment | Consequence here |
|---|---|---|
| `rcf/core/S∞.RCF.Invariants.v1.1.md:58`; `rcf/core/rcd/rcd.md` | Relational primacy, constraint-first admissibility, residual alternatives | No intrinsic identity labels or physical coordinates in scoring; no claim that a chosen dynamics follows uniquely |
| `rcf/core/rcd/constraints/constraint-operators.md:26`; `non-markovian-admissibility.md:72` in the same directory | Eliminative constraints; history-dependent surviving options; no implicit restoration | Pruning uses monotone masks; continuation retains state and anchors |
| `rcf/core/rcd/constraints/dominance-and-alignment.md:42` | RCD alignment is eliminative, not selective | Primary mode reorientation is an operational alignment proxy, not a full implementation of RCD alignment; E tests elimination separately |
| `rcf/modules/lco/lco-operator.md:124–138` | Uniform relational treatment; mean mismatch plus dispersion is an admissible example | Instantiate this example; do not claim it is the unique LCO formula |
| `rcf/modules/lco/lco-memory.md:46`; `lco-dispersion.md:62–78` | Memory mismatch γ(1−H·m); population variance across relations plus memory | Retain the memory entry even at γ=0; test explicit and batched calculations agree |
| `rcf/modules/lco/lco-update-policy.md:78–104`; `lco-operator.md:176` | Policy and scheduler separate from scoring; no universal descent/convergence | Explicit local strict-descent policy; no global optimizer; stopping is policy-specific |
| `rcf/src/python/rcf_core/operators/lco.py:7–26` | Abstract numerical interface only | Subclass it with a disclosed concrete adapter; a ready-made numerical dynamics was not found in the targeted source search |
| `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py:85,152` | Existing 24-cell and 600-cell constructors | Import unchanged; verify actual simplex/adjacency counts |
| `rcf/modules/temporal-interface/local-constraint-density.md:69–112` | Bounded geometry-neutral density tied to admissibility; does not generate γ or ε | Port multiplicity is an experimental strength control, not canonical κ; choose γ independently |
| `rcmt/global/invariants/twist.md:15–57`; `holonomy.md`; `winding.md` | Global transport/orientation mismatch, LCO resistance, distinction from winding | Definitions do not supply numerical variables, admissible connection changes or a persistence proof for this carrier |
| `rcmt/local/constraints/identity.md:71–81` | RCMT identity is projection-dependent | A persistent loop proxy is not verification of full RCMT identity |
| `rcmt/local/constraints/projection.md:16,55–84` | Projection schema, locality, adjacency compatibility and finite representation | No actual projection map, physical length or scale operator implemented |
| `rcmt/modules/geometry_behavior/mismatch_gradients.md`; `coherence_gradients.md` | Finite adjacency-local ordering of imported/projected samples | Do not import differential flow or conserved mismatch into preprojection dynamics; global diagnostic means are read-only, never model inputs |
| `rcmt/physics_interface/pipeline/propagation_contract.md:60` | Propagation described as adjacency updates of mismatch/mode/survivor structure | Does not provide a numerical conservation/transport law or an automatic 120-cell constructor |

Line spans in this audit are navigation aids, not claims that all authority is contained in one line. Document headers and upstream dependencies determine scope.

## Existing closure and spinor material

**Normative profile / recorded mathematics:** `rcf/modules/geometry/discrete/spinor-closure.md:17–32` conditions closure on the adopted spinor-composition profile. `600-cell/spinor-embedding.md:24–60` records the 120 unit-icosian/binary-icosahedral quaternion realization and its multiplicative closure. This is a different question from a nontrivial loop transport product: a closed multiplication table alone supplies neither a connection nor an obstruction to relaxing that connection. This experiment does not test that quaternion profile or replace its definitions with U(1).

`rcf/core/algebra/hopf.md` supplies algebraic composition language. `rcf/core-adjacent/geometric-logic/hopf_geometry_mapping.md:29,127` explicitly describes a structural mapping pattern, not a classical Hopf fibration. `rcmt/smg_v2.1/translations/spinor_mapping.md:18–44` is a downstream interpretation, while `claims/dual_closure.md:16–45` scopes dual closure and historical indexing to SMG adoption. None of these is an executable twist-preserving transport law for the proposed substrate experiment.

`rcmt/local/constraints/symmetry_chain.md:16–18,60–90` requires explicit carrier/representation declarations and treats Sp(8,R) and the orthogonal factors as candidates. The present complex two-component unit-mode toy is not evidence for either full candidate or the two-lane realization. No symplectic or Lorentzian projection claim follows.

## Minimal experimental carrier

**Verified geometry:** actual upstream 600-cell adjacency: V=120, E=720, 1,200 triangles, 600 tetrahedra, degree 12. Source validity check passes. An inscribed 24-vertex D4 subset is selected using existing coordinates, after which only adjacency is used. The source's separate 24-cell has 96 edges. Those are not native edges between the selected vertices of the 600-cell graph. The selected subset is an interface-port set, not a topological boundary of a region. The full convex 4-polytope boundary is closed.

**Adapter modes:** each vertex has M=24 admissible complex unit phases, representing ordinary two-dimensional real unit vectors. One mode is active; no mode index is protected. Initial angles are π/3 plus seeded normal noise, quantized to the bank. Resolution controls use M=12,48,96. The 120 occupied vertices persist; candidate survival, active occupancy and distinct active indices are recorded separately.

**Adapter transport:** reciprocal edge values U_ij in U(1), U_ji=conj(U_ij). A neighbor contributes the local unit relation U_ij m_j. The nontrivial initial condition sets one edge of a native triangle to −1, all other edges to +1. The loop product W=U_ij U_jk U_ki is −1, with five nontrivial native triangle products around that edge. This is local curvature/holonomy, not a locally trivial global topological twist.

**Derived:** effective residual transport R_ij=conj(m_i) U_ij m_j changes under mode updates, but its loop product equals W because intermediate modes cancel. Therefore vertex refinement cannot change W when U is fixed. Persistence follows from the adapter's allowed transformations, regardless of the scorer. There is no loop predicate in acceptance, but the restriction still protects closure kinematically.

For mathematical background on link transport and loop products, see [David Tong, lattice gauge theory lecture notes](https://davidtong.org/pdfs/teaching/gauge-theory/gauge4.pdf). The cancellation used here is the elementary U(1) identity stated above; none of that lecture's gauge-field physics is assumed by this experiment.

No flat, nontrivial global holonomy is inferred: the full 600-cell boundary triangulates S³, which is simply connected. A locally flat nontrivial transport sector would require additional topology, removed defects, or specified boundary/connection restrictions. Conversely, our curved U(1) connection continuously unwinds through unit edge values: U_seam(t)=exp(iπ(1−t)), 0≤t≤1. Thus it supplies no protected topological sector.

**Adapter environment:** 24 interface vertices receive 0,1,4,12,48 or192 identical-orientation observations through distinct indexed external ports. A fixed maximum port universe is declared; changing activation count changes local influence without changing native adjacency. Uniform ports point to +1; competing ports split equally between +1 and −1, shuffled with an independent fixed seed. Ports are separate relations, uniformly scored, not per-relation weights. Their repeated values deliberately make multiplicity influential. This is not a derived boundary geometry or physical compression law.

**Concrete documented score:** for local relations r_a and memory anchor H,

`ell = [1−Re(conj(m)*r_a), ..., γ(1−Re(conj(m)*H))]`

`C(m) = mean(ell) + population_variance(ell)`.

The chosen policy accepts a unique minimum only on improvement greater than 1e−12; tied minima leave the current mode unchanged. It sees local scores/admissible candidates, not loop values or global diagnostics. Memory becomes the previous accepted mode; accepted event histories are retained. That anchor mutation is an adapter, not the entirety of RCD non-Markovian admissibility. Primary bands remain intact; E additionally records irreversible elimination. γ=0 or0.5 is supplied externally without a purported κ→γ law.

**Schedules:** eight graph color classes, sequential, seeded random, or synchronous whole-graph proposals. Nonadjacent updates within one color commute; alternative causal orders need not produce the same end state. Two no-change sweeps mean stability under this policy; 60 sweeps means the run is capped. Tied lower-score alternatives can prevent unique-choice motion. No stationarity, optimality or asymptotic convergence theorem is asserted.

**Independent diagnostics:** mean native-edge transported mismatch; internal-only LCO score and dispersion with the same memory; mean interface mismatch; actual loop and all native triangle products; candidate counts; active-mode changes; anchors; update attempts/events; local improvement opportunities. Diagnostics never feed back into the local chooser. At zero ports, interface mismatch measures a counterfactual reference frame, not active interaction.

## Missing contracts with practical consequences

1. A transport/state carrier realizing RCMT's locally trivial, globally nontrivial twist, with precisely specified allowed moves and a persistence proof or falsifier.
2. An operational boundary and a relational constraint-admissibility law, if port multiplicity is to become more than a strength proxy. RCD elimination and active-mode selection must remain distinct.
3. A contract mapping local histories to permitted γ/ε ranges, rather than equating density with an arbitrary scalar.
4. A local mismatch-transport kernel and its measured quantity; any conservation statement requires its own equation and balance test. Local refinement does not imply outward conserved flux.
5. An unprojected gradient record and persistence/update semantics compatible with the finite imported-sample gradient interfaces. A plotted diagnostic is not an outward field.
6. A finite 120-cell candidate construction, admissibility predicate and selection rule, followed separately by a projectability test. Duality or an existing constructor does not make emergence automatic.
7. An independently specified carrier-to-projection map and scale observable, with adjacency, finite representation and symmetry compatibility. No inference from mismatch to physical length or frequency is available.

These are scoped implementation gaps, not proposed changes to authoritative definitions.
