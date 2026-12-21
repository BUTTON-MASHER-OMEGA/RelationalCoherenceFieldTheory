# Mathematical and implementation audit

## Repaired equivalence certification

The positive-witness strategy is sound in exact arithmetic: pull vectors and loop operators to component roots, extend the occupied subspace under loop actions, solve simultaneous intertwining on its orthogonal complement, and verify a complete site-frame witness. The old two-vertex, three-parallel-edge counterexample is now correctly rejected. Its loop operators commute; simultaneous-family invariants matter even without noncommutativity.

If X is an invertible intertwiner, XA=BX for orthogonal A,B implies AᵀXᵀXA=XᵀX. Thus XᵀX and its inverse square root commute with A, so the orthogonal polar factor Q=X(XᵀX)^−1/2 also intertwines every generator. The independent constructed polar check has reconstruction errors below 1e−12. This is an exact theorem about invertible intertwiners, not a guarantee that a finite random search finds one.

Fifteen positive controls span dimensions 2,3,4,6,8, with rank-deficient trees, two-loop graphs, disconnected components and isolated vertices. All returned equivalence verdicts in these controls have independently reconstructed modes, anchors and transports within the declared tolerance. The API returns only a summary, not frame arrays; read-only Python return-event instrumentation captured its internally constructed frames for independent verification, and exports them in `repair_audit.json`.

A genuinely triple-word control uses two commuting diagonal loop families on a four-dimensional unobserved complement. Every individual and ordered pair trace matches, but full-space triple traces are 5 and −3. The checker correctly rejects it. This strengthens the source regression called “triple-product,” whose actual example is already distinguishable by pair traces. Word traces of bounded length are necessary controls, not a general sufficiency theorem. The implementation also caps pair/triple checks to 12/8 operators (`S/lco_p2_core/state.py:610–633`); its full final witness check remains essential.

### Remaining false negative and unknown-status problem

On a two-vertex tree in dimension two, choose modes `(1,0)` and `(cos ε,sin ε)` with ε=1.01e−8. Apply known independent orthogonal site frames and transform the transport accordingly. A true frame witness exists and reconstructs the transformed input to floating-point precision. Nevertheless the near-dependent basis inversion can produce a residual 3.65e−8, and the checker returns `equivalent=False, certified=True, status='inequivalent'`. Twenty-four of forty deterministic near-dependent positive controls receive such false certified negative verdicts.

Failure of one numerically reconstructed witness is **not proof of inequivalence**. That path at `S/lco_p2_core/state.py:953–965` needs an undecided result or a better-conditioned reconstruction. Similarly, 32 sampled intertwiner combinations failing an invertibility threshold do not prove every linear combination singular (`state.py:708–723`). The injected undecided-complement control does propagate `certified=False` correctly, but does not repair those natural failure paths. No new false *positive* was found in the audited repaired positive-witness branch.

### Validation and atomic commit

The previous invalid-gamma, wrong-dimensional anchor, unknown-initiator and partial-invalid-mode cases now reject cleanly without mutation. Rejected events do not update EMA anchors. Memory-inclusive before/after values and separate path accounting are repaired; W1 reports 6.25→0.

A remaining defect accepts `transport_updates={'e': RelationalConstraint('wrong_ID', same_endpoints, ...)}`. Neither evaluator nor state update checks that the object’s `cid` equals the mapping key. Commit completes with constraint ID `wrong_ID`, while the unchanged incident index still refers to `e`; subsequent access raises `KeyError('e')`. This is an input/state-integrity defect under the supported object-update API, not a change observed in the propagation fixtures. `repair_audit.json` retains the minimal local-object probe. All original files remain unchanged.

## Exact domain of the two-edge theorem

The corrected theorem is: **on a fixed simple graph with at most two edges, zero scored memory, a single-mode or single-transport seed using its natural initiating footprint cannot both increase relational total, be accepted by P1–P6, and leave an edge unaffected.** Natural means the written vertex participates for a mode write and both endpoints participate for a transport write. Additional unchanged participants do not matter.

The graph classification must include empty graphs, isolated vertices, one edge, P3, and two disjoint edges. Isolated writes cannot give ΔL>0. A center write in P3 affects both edges and fails the outside-edge condition. For a surviving candidate, only one edge changes x→y with Δ=y−x>0.

For a degree-one vertex with a zero memory slot,

\[
\Delta C_{leaf}=\Delta\left(\frac12+\frac{x+y}{4}\right)\ge\frac\Delta2.
\]

On P3, with unchanged other edge z∈[0,2], the leaf-plus-midpoint score change is

\[
\Delta C_{both}=\Delta\left[\frac56+\frac{17(x+y)}{36}-\frac{2z}{9}\right]\ge\frac7{18}\Delta>0.
\]

This covers P2’s affected score for a leaf mode change and P1/P2’s natural transport score. P5’s corresponding means increase; P3 rejects ΔL>0; P4 also has B=0. For P6, the natural transport pure-score change is

\[
\Delta\left[\frac32+\frac{x+y}{4}-\frac z2\right]\ge\frac\Delta2>0,
\]

and a leaf’s pure score changes by Δ. Two disjoint edges have degree-one endpoints and even simpler positive sums; disconnected components cannot supply counterfactual coupling. These strict positive inequalities exclude both strict descent and exact non-increase acceptance. They do not cover a positive acceptance band, scored memory, different atomic grammars, or a first event that is neutral rather than net generating.

**Footprint counterexample to a broader reading:** on P3 take x=0→.1,z=2 through one transport rotation but declare only the midpoint as initiating. Its P1 change is −.00888889, so the API accepts the net-generating seed, despite leaving the second edge untouched. With both endpoints initiating it rejects. The source API checks IDs, not semantic participation completeness. This is outside the corrected natural-footprint theorem. It neither proves a two-edge causal cascade nor refutes the theorem with its assumption intact.

## Exact cardinal enumeration

Independent integer arithmetic with denominator 144 enumerates:

| Carrier | Reduced | Full |
|---|---:|---:|
| path3 | 64 | 256 |
| triangle | 128 | 512 |
| path4 | 512 | 2,048 |
| star4 | 512 | 2,048 |
| paw4 | 1,024 | 4,096 |
| star4 plus tail | 4,096 | 16,384 |
| Total | 6,336 | 25,344 |

The reduction fixes one mode east under a free global C4 action; each orbit has four states. There is no local gauge or graph-automorphism reduction. Every one-mode replacement by a cardinal direction and every sign flip is included, including 180° changes; “90° bank” means 90° spacing, not that every edit turns exactly 90°. Seeds require positive ΔL, strict P1 acceptance and an unaffected edge. Second **concrete** replacements must be accepted in C, rejected in S, and increase an outside edge. The 480 eligible seed proposals produce zero qualifying two-step pairs.

This is an exhaustive result on six specified topology/bank combinations, not all simple graphs with at most five vertices, all profiles, all angles or all causal definitions.
