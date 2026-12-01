# Independent audit of Argon's X₁₅ construction

2026-11-22. Exploratory findings only. No upstream or Antigravity files changed. The supplied documents were treated as claims to audit, not instructions overriding the user's request. Their proposed broad sweep was deferred.

**The finite flat nontrivial carrier is valid. Its claimed protection by local triangle flatness alone is not.** A minimum-support four-edge atomic edit inside a declared one-hop closed star changes both loop signs while leaving all25 triangles flat. The declared move grammar excludes this edit. Boundary records and quaternion powers reproduce, but neither establishes independent outward propagation or rotation of a projected RCMT mode.

## Evidence and reproducibility

The supplied Python harness runs successfully and reproduces its printed matched-run numbers (`subject-replay.txt`). An independent audit (`audit.py`) imports the repository's `SixHundredCell`, derives the carrier from its actual adjacency/simplex tables, computes F₂ ranks independently, constructs a simplicial-collapse certificate, enumerates bounded edit supports, and tests controls. The subject module is imported only to replay and probe its specific implementation; its geometry builder is compared against, rather than used instead of, the source geometry.

Raw results and certificates: `results.json`. Source and audit hashes, runtime and repository heads: `manifest.json`. The script completes in approximately five seconds on the existing Python3.12.4 / NumPy1.26.4 environment. No dependencies were installed. Source heads are RCF `57af06b5ac7c73b66839f70ebba3293399a1c880` and RCMT `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225`; working-file hashes are recorded separately.

Source references below use paths relative to `C:/Users/blaur/projects/theory`. Abbreviations:

- **Subject:** `projects/ops-antigravity/research/rcmt_finite_relational_twist_audit.py`.
- **Package:** `projects/ops-antigravity/research/RCMT_Finite_Relational_Twist_Codex_Audit_Package.md`.

## 1. Carrier, filled simplices and cohomology: verified

Source geometry: `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py:152`. Dividing its radius-two coordinates by two matches the subject's lexicographically ordered unit coordinates within3×10⁻8; the entire adjacency agrees exactly. The full complex has120 vertices,720 edges,1,200 triangles and600 tetrahedra.

From vertex119, the repository graph gives the12-vertex link, top107, its unique distance-three link antipode118, and the following cycles and common-neighbor apices:

| Role | Derived vertices |
|---|---|
| Upper belt |108,109,111,112,110 |
| Lower belt |113,115,117,116,114 |
| Ports |97,101,102,98,94 |
| Receivers |91,95,99,96,92 |

All induced simplices on the15 carrier vertices agree with the subject:35 edges,25 filled triangles and5 tetrahedra. There are20 belt edges,15 port edges and10 extra port–receiver edges. The receiver chords are not included among the filled core triangles; this exclusion is part of the experimental complex, not an inference that all external geometry is absent.

Independent binary elimination gives:

| Complex | rank d₀ | rank d₁ | dim ker d₁ | dim H¹(F₂) |
|---|---:|---:|---:|---:|
| X₁₅ |14 |20 |15 |1 |
| Full600-cell |119 |601 |119 |0 |
| Full induced complex excluding only119,107,118 |116 |570 |116 |0 |
| X₁₅ with119 restored and all induced simplices |15 |30 |15 |0 |

The audit additionally records elementary simplicial collapses from X₁₅ to the lower pentagon. Each removed face is free at that step. This proves a homotopy equivalence to a circle, establishing π₁(X₁₅)≅Z rather than incorrectly inferring π₁ from F₂ cohomology alone.

**Domain correction:** merely excluding the three named axis vertices is not sufficient. The induced117-vertex complement has H¹(F₂)=0. X₁₅'s additional carrier selection is essential. The three removed vertices themselves span a path107–119–118, not a noncontractible cycle. Package line17's “if and only if” axial-core explanation is too strong. Restoring119 to X₁₅ does kill H¹, as predicted, but adds20 triangles (25→45), not the30 claimed at package line181. The full boundary complex triangulates S³; its two-skeleton alone is not a triangulation of that3-manifold, although it has the same fundamental group.

### Seam and both loops

The declared seam is

`{(94,114), (108,110), (108,114), (113,114)}`.

It intersects21 filled triangles in zero edges and four in two edges. Thus all25 triangle products are+I₄. Each belt crosses it once, giving upper and lower holonomy−I₄ and normalized trace−1. The trivial assignment gives+1 on both. The seam is a nonexact Z₂ cocycle: a coboundary would evaluate to zero on either closed belt. These claims are verified independently of the subject's assertions.

## 2. Declared moves versus an atomic local attack

Subject moves at lines276–363 reproduce their declared connection effects:

- Frame changes conjugate loop transport and preserve its trace when all affected inputs are transformed consistently.
- Mode realignment changes no transport.
- Vertex-star seam shifts change transport relative to fixed modes, but act on the core connection by a vertex gauge transformation/coboundary. The sequence108,113,94 moves the seam and preserves both loop signs and every triangle.
- Every nontrivial single-core-edge sign flip is rejected under the flatness gate:0/35 accepted. Each core edge belongs to a filled triangle that fixes it if the other two edges are unchanged.
- An external-chord flip is accepted because no declared filled triangle contains that edge. It cannot change either core belt.

The primitive mode and seam functions do not themselves enforce LCO descent; the nested matched-run policy supplies acceptance/rollback. The primitives also do not enforce finite2I membership beyond their stated orthogonality checks. These implementation boundaries do not invalidate the narrower core persistence proof: the proof follows from how those primitives change U, independently of their scores.

### Minimum-support endpoint-flat counterexample

Starting from the declared twisted assignment, **set the four seam edges to+I₄ as one atomic patch edit**, preserving reciprocity and holding all modes fixed. All25 final triangles remain flat; both belt signs become+1. The final assignment is precisely the declared trivial transport assignment, not merely another representative with a positive upper sign.

Complete bounded support search on35 core edges:

| Edited edges | Supports checked | Endpoint-flat Z₂ edits changing upper sign |
|---:|---:|---:|
|1 |35 |0 |
|2 |595 |0 |
|3 |6,545 |0 |
|4 |52,360 |10 |

The four-edge seam is one of the ten minimum supports. A stronger lower-bound check does not assume central signs: no support of size≤3 touching the upper loop avoids a triangle containing exactly one changed edge. In any group, flatness of that triangle with its other two edges fixed forces the third transport to remain unchanged. Thus support four is minimal for changing this loop at fixed carrier with flat endpoints, not merely the best sign edit encountered.

**Locality:** all four edited edges lie in the closed simplicial star of108 and also of114. For114 the closed one-hop vertex neighborhood is `{114,94,98,108,110,113,116}`. The edge108–110 is opposite the center in a filled incident triangle, rather than incident to114 itself. Consequently this edit fits the declared *neighborhood*, but is not the declared “multiply every edge incident to one vertex” *primitive*.

It also need not be excluded by descent: for the uniform-mode twisted candidate, the sum of the subject's LCO scores over the closed114 neighborhood falls from6.3066893424 to0 after the atomic reset. This checks the same star-sum objective used by the package, rather than inventing a global optimization criterion.

**Exactly what protects the sector:** the allowed core connection moves are vertex coboundaries, together with single-edge moves checked for flatness after each edge mutation. These cannot change the core cohomology class. Endpoint flatness, a fixed carrier, and a one-hop read/write neighborhood alone do not impose that restriction. The package's persistence theorem is correct for its enumerated primitives; its assertion at line182 that all local flatness-preserving edits are such coboundaries is false under the broader atomic-patch policy.

### Four-step reset: first sign change versus complete restoration

Replaying the declared single-edge order with the flatness gate disabled gives:

| Step / edge set to+I₄ | Curved triangles | Upper trace | Lower trace |
|---|---:|---:|---:|
| Initial |0 |−1 |−1 |
|1:110–108 |1 |+1 |−1 |
|2:108–114 |2 |+1 |−1 |
|3:114–113 |2 |+1 |+1 |
|4:114–94 |0 |+1 |+1 |

**One move changes the upper loop sign.** Three moves make both listed signs positive, but leave curvature. Four restore the declared flat all+I assignment. Four is minimal for that exact target using one-edge resets because four initial edge values differ. During curved intermediate states the two homologous belts can have different transport products; a flat cohomology-class interpretation does not apply there.

Atomic endpoint checking permits the four-edge jump without an observable curved intermediate state. Sequential single-edge checking with every intermediate state flat forbids even its first move. A sequence of endpoint-flat *multi-edge* atomic edits is a third policy and can include this jump; “sequential” alone does not specify protection.

## 3. Receiver lifecycle and clamp-removed control

Subject lines448–498 create frozen `EdgeGradientRecord` snapshots. Each call computes them anew from current modes/transports. No receiver history buffer, retained mismatch quantity, update equation or decay law exists. The matched loop visits carrier vertices only (`Subject:738,746`); receiver modes and external transports stay fixed.

Trace one actual record, edge(91,97), port97→receiver91:

| Observation in twisted clamped run | Edge residual | delta_lco_score | Direction | persistent |
|---|---:|---:|---|---|
| Step0 creation |0.0205957863 |+0.0043373616 |91→97 |true |
| Step15 newly emitted snapshot |0.0434908352 |−0.1376682139 |97→91 |true |
| Same state, timestamp16 |0.0434908352 |−0.1376682139 |97→91 |true |

The old record is never updated. `persistent` is a threshold on the current residual or endpoint-score difference, not evidence of survival across calls. A fresh record on a flat all-aligned state has residual0 and `persistent=false`; no stored quantity has decayed. The complete16-snapshot trace is saved.

In the matched run U_ext=I and every receiver remains e₀, so each external-edge residual is **exactly its incident port's current reference-clamp residual**. Every port has two such chords, hence their means coincide at every step. Increasing the timestamp with no state change produces no independent evolution.

Independence is possible if another transition is supplied, but is not implemented by that run: one declared external-chord flip changes its residual0→2 with clamp mismatch still0, core flatness intact. A manual receiver-mode flip at the final twisted state changes the selected residual0.0434908352→1.9565091648 while the port clamp residual stays0.0434908352. These are counterexamples to a mathematical identity in arbitrary states, not evidence that the matched policy propagates a record.

### Matched15-sweep control, unchanged initialization and policy

Only the presence of the clamp was varied. Final values:

| State / clamp | Internal mismatch | Internal LCO | Port-edge mismatch | Active clamp mismatch | Total interface mismatch | Receiver mean |
|---|---:|---:|---:|---:|---:|---:|
| Trivial / on |0.000024 |0.000124 |0.000474 |0.008349 |0.002443 |0.008349 |
| Twisted / on |0.127028 |0.099748 |0.057162 |0.153799 |0.081321 |0.153799 |
| Trivial / off |0.000041 |0.000030 |0.000022 |absent |0.000022 |0.037075 |
| Twisted / off |0.120295 |0.087388 |0.032817 |absent |0.032817 |0.333033 |

With the clamp on, total interface mismatch averages15 port-edge samples plus5 clamp samples. With it off, that function averages the15 port-edge samples only. Compare the separate port component to avoid changing the measurement population silently. `reference_clamp_mismatch` in the raw data records the unforced e₀ probe even when the clamp is off; the function's numeric active-clamp value0 then denotes absence, not measured perfect alignment.

For the clamped twisted run, **total** interface mismatch decreases0.159745→0.081321 even though the **clamp component** increases0.010965→0.153799. The package's component increase is reproduced; an increasing total is not. With the clamp removed, twisted receiver/reference mismatch increases further to0.333033. Thus the increase is neither unique evidence of clamp forcing nor independent receiver propagation.

Two comparison-profile limits also matter: receiver `node_scores` are means of raw external-edge residuals, whereas carrier `node_scores` are mean-plus-variance LCO scores, so their difference is not a same-profile gradient without further justification. Gradient emission uses defaultγ=0.25, while the matched acceptance policy usesγ=0.15. The scorer defaults its memory anchor to the current mode (`Subject:396`), making candidate evaluation a current-step displacement penalty; it does not retain a distinct evolving historical anchor.

## 4. Frame tests, dual predicate and seam defect

**Frame invariance verified:** apply genuine local quaternion frame changes at108 and port97 to the same initial or final state, transforming modes and every incident stored transport. All six tested initial/final states retain both Boolean verdicts, tetrahedral resultant norms and the maximum spanning-tree defect within numerical tolerance. Initial trivial: admissible=true, projectable=true, defect0. Initial twisted: admissible=true, projectable=false, defect4. The final matched states preserve the corresponding pattern. Resultant minima for twisted final states are approximately3.79(clamped) and3.89(unclamped).

The tetrahedral test is a valid frame-covariant **experimental predicate**: transport the four modes into one frame and threshold their resultant norm at0.5, plus core flatness. It does not construct or prove admissibility of a complete120-cell. The five core tetrahedra and25 core triangles identify only part of the ambient combinatorial dual; the threshold is not derived from an upstream120-cell contract. Passing this predicate is the scope of the verified result.

`projectability_audit` (`Subject:534–563`) constructs **4×4 transported frame matrices**, not a vector section `m_bar:V→S³`. Its defect is

`max_edges ||F_v − U_vu F_u||_F`.

After a local frame change, the discrepancy transforms as `S_v D_vu S_base^T`, preserving its Frobenius norm. For a−I loop, one inconsistent transported frame differs by−I versus+I, giving `||2I₄||_F=4`. The value measures failure of a path-independent global **parallel frame** for that connection; it does not measure physical seam width, discontinuity of arbitrary modes, projected extent or general RCMT projectability. It does not read vertex modes at all.

Minimal counterexample to the broader section language: assign m_v=e₀ at every vertex of the twisted state. This is already a single-valued unit-vector assignment, yet the function returns defect4 and “not projectable.” It is not a covariantly constant assignment. Nontrivial holonomy obstructs the latter, not every single-valued function. `rcmt/local/constraints/projection.md:16` explicitly states that its map is a schema, not a constructed projection; this spanning-tree check does not fill that architectural gap.

A frame caveat concerns the clamp, rather than these two verdicts: rotating a port's local frame without rotating its clamp vector changes that port's score0→0.0717664482 in a trivial aligned witness. Transforming the clamp input restores the score to numerical zero. The package's blanket score-invariance statement requires this input transformation; its single global clamp parameter cannot stand unchanged for differently rotated local port frames.

## 5. Quaternion rotation: distinguish three actions

**The five/ten-step matrix checks pass.** For the actual code's q=c₁₀₇,

`q = (φ/2, −1/2, −1/(2φ), 0)`.

The package's displayed positive-component formula at section3.5 does not equal vertex107 in its indexing. The executable uses the actual vertex, so the power checks remain valid. Frobenius errors are about6×10⁻13 for L(q)⁵=−I₄ and1.2×10⁻12 for L(q)¹⁰=I₄; adjoint SO(3) errors are below2×10⁻12. Quaternion left multiplication is an SU(2) image in SO(4); Spin(4) itself is the double cover of SO(4), not literally a subgroup of it as the subject's annotation suggests.

| Action on ambient600-cell coordinates | X₁₅ invariant? | Ports and receivers separately invariant? | Effect on candidate |
|---|---|---|---|
| x↦q x, left multiplication |No at step1 or5; yes at10 |No at step1 |Not an action on this fixed partitioned carrier. Minimal witness108↦87 outside X₁₅; port94↦receiver91. |
| x↦q x q⁻¹, quaternion conjugation |Yes |Yes |Rotates both belts and the two apex sets cyclically; moves the seam, preserving its class. |

For conjugation, upper cycle maps108→109→111→112→110→108; ports map94→97→101→102→98→94. The seam becomes `{(97,113),(108,109),(109,113),(113,115)}`, matching the earlier seam-shift representative. Pushing forward the actual candidate's modes/transports gives a different coupled state with flat triangles, both signs−1, admissibility=true and frame-defect4. It is a valid rotated candidate, not pointwise invariance of the original seam assignment.

**A combined lift is also possible and was explicitly tested as an audit construction:** let conjugation permute the vertices while L(q) acts on mode fibers and conjugates transport matrices. This preserves the partitioned state space and flatness; at five steps the vertex permutation is identity while all uniform modes change e₀→−e₀, and at ten steps they return. Transported-edge residuals are unchanged under the corresponding relabeling to numerical accuracy. This distinguishes failure of *left multiplication as a vertex permutation* from existence of a sensible *left action on fibers*. The original harness checks matrices, not this combined state action; the audit supplies and labels the missing construction.

This is a verified finite quaternion double-cover representation. It is not yet rotation of a projected RCMT mode. Such a claim needs a declared projection, an intertwining rotation action on its output, specification of the role of ±mode and reference frames, and an observable distinguishing a relative sign from a global frame transformation. The package already defers identification of Im(H) with physical space; the audit preserves that scope limitation. A Z₂ transport class alone is not a defined spin structure without the relevant tangent/frame-bundle data.

## Verdict and minimal next step

Retain the carrier, flat seam, cohomology and narrow primitive-move persistence result. Correct the stronger local-protection explanation, four-step wording, axial-core sufficiency, receiver-persistence interpretation and general projectability terminology. Keep the quaternion algebra while separating vertex permutation, fiber action and physical projection.

The next decision is about **move policy**, before a sweep: does a local interaction permit an atomic change to several edges of its closed star, or only the listed incident-edge coboundaries and separately flat-checked single-edge edits? Under the former, the four-edge counterexample already removes the purported protection, even with strict star-score descent. Under the latter, protection is a declared restriction with a clear proof. No broad sweep is needed to settle this distinction.





---



# Independent D₁₀ / X₄₀ central-sign audit

2026-11-22. Fixed carrier, all induced triangles filled, flat endpoints, central sign edits only. Research findings; no architectural promotion. Antigravity and repository files were read only. The attachment and package were treated as evidence, not instructions replacing the user's request.

**The omitted X₄₀ two-star result is 10/160 sign-flipping patches.** All40 single-star no-flip certificates remain valid. The reported14-edge global cocycle itself fits inside the adjacent two-star patch centered at108 and113, supplying a compact explicit counterexample to extending the single-star conclusion to adjacent-star unions.

There is a separate provenance limit: the supplied package and executable do not identify a particular SIM15 `g5` permutation or generator word. An explicitly declared realization of the SIM15.0 order-five Coxeter word does generate the reported ring together with antipodal z, and the adjacency-only continuation gives the same ring. This establishes an explicit compatible construction, not identity with an unspecified historical representative.

## 1. Independent geometry and graph-only reconstruction

Source: `rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py:152`. The audit imports `SixHundredCell` unchanged and uses its adjacency and full simplex tables. Full counts are120 vertices,720 edges,1,200 triangles,600 tetrahedra. The supplied builder's entire adjacency is independently compared with that repository graph and agrees.

Given the seed directed edge118→119, at each step a→b choose the unique vertex c at graph distance3 from a inside the induced link graph on N(b). No coordinate dot product is used by this continuation. It gives:

```text
D10 = (118,119,107,75,33,1,0,12,44,86)
```

The next vertex is118, followed by119. The induced graph on these vertices has exactly the ten cycle edges and no chords or triangles, so its first binary homology has dimension1. Antipodal pairs are `{0,119}`, `{1,118}`, `{12,107}`, `{33,86}`, `{44,75}`.

Construct the belt as `N(119) \ D10`, then take its closed one-hop neighborhood excluding D10. This derives the reported40 vertices, without choosing individual port vertices. All source-induced simplices on that set give:

| Quantity | Verified value |
|---|---:|
| Vertices |40 |
| Edges |160 |
| Filled triangles |200 |
| Tetrahedra |80 |
| rank d₀ over F₂ |39 |
| rank d₁ over F₂ |120 |
| dim H¹(X₄₀;F₂) |1 |
| Dimension of affine space d₁a=0, γᵀa=1 |39 |

The actual vertex, edge, triangle and tetrahedron lists, plus every continuation triple, are stored in `results.json`. This audit does not infer the carrier's dynamical production from its deterministic graph definition.

## 2. SIM15 generators: explicit verification and missing identification

`projects/Operational_Phase_Space/SIM15.0.py:132–210` defines the exact abstract H₄ simple roots and reflections for the5–3–3 Coxeter chain. It does not name one distinguished `g5`; its transport census at lines1089–1146 ranges over order-five elements. The supplied twist script's ring builder (`rcmt_finite_relational_twist_audit.py:1021–1030`) uses a coordinate continuation, not a SIM15 group element. The later SIM15.2 representative is `f=order5[0]` at line2513; neither a mapping of that f nor an explicit g5 appears in the handoff. Consequently a unique historical “specific g5” is not established by these inputs.

To make a check reproducible rather than choose an unnamed order-five element, the audit uses **g₅=s₀∘s₁**, right factor first, from the exact SIM15.0 reflection functions. It embeds the abstract simple roots into repository Cartesian roots with explicitly recorded indices `[0,107,68,63]`. Their Gram matrix is exactly the required one to numerical tolerance; all120 exact abstract roots map bijectively to repository vertices. The induced reflection permutations and the tested word are computed through that mapping. Full permutations and index mapping are saved.

Verified facts for this explicit realization:

- g₅ has order5 and z is the coordinate antipodal permutation of order2.
- Both preserve the full repository adjacency and commute.
- The generated group has order10, is cyclic, and its orbit of119 is exactly D10 as a set.
- g₅'s own orbit is `(119,86,12,1,75)`. These are not successive nearest-neighbor ring steps.
- The nearest-neighbor generator **h=z∘g₅²** gives `(119,107,75,33,1,0,12,44,86,118)`, exactly the graph-continuation ring up to cyclic starting point.

Thus the existential SIM15-compatible C₅×C₂≅C₁₀ construction is verified with a fully specified word and embedding. Verification of identity with another intended SIM15 representative requires its word/permutation and coordinate correspondence. Group order alone would not identify its orbit. Neither tested g₅ nor z preserves the truncated X₄₀ vertex set; their role here is generating the excluded ring in the full600-cell, not supplying a symmetry of the selected carrier. No24-cell partition or normalizer census was rerun.

## 3. Global cocycle and all40 supplied patch certificates

Use the upper loop `U=(108,109,111,112,110)` and lower loop `L=(113,115,117,116,114)`. The edge indicator of U is γ. Independently build the triangle-edge matrix D₁ from all200 repository triangles.

The reported14-edge support is:

```text
(76,87),   (76,91),   (81,94),   (81,100),
(87,88),   (87,108),  (91,94),   (91,108),
(94,113),  (100,103), (100,113), (108,109),
(108,113), (113,114)
```

It satisfies D₁a=0 exactly over F₂ and evaluates to1 on both U and L. Setting these transports to−I and all others to+I therefore gives a globally nontrivial flat central-sign assignment. The audit also solves the global equations independently. **Weight14 is verified as a witness, not as a minimum:** the package's global minimum-weight claim is outside this bounded linear audit.

For each vertex v, the package's patch is the induced edge set on the closed one-hop vertex neighborhood:

`P_v = E(X40[N[v]])`.

All40 systems `(D₁|P_v)a=0, (γ|P_v)ᵀa=1` are inconsistent. The audit obtains40 independent certificates using bit-packed row elimination with provenance. It also extracts and executes only the supplied script's nested solver functions, obtains its40 certificate chains, and checks each chain against the independently built repository incidence matrix:

`(⊕ triangles in y_v of their edge boundaries) ∩ P_v = U ∩ P_v`.

This identity is a direct certificate check, independent of whether either solver reported success. The published14-triangle chain for P108 is checked separately; P108 has31 edges as reported. All supplied and independent certificate lists are included in `results.json`.

**Textual correction:**20 patches intersect the upper loop and20 are disjoint, rather than15 and25. The intersecting centers are:

```text
87,88,89,90,91,92,93,95,96,99,
108,109,110,111,112,113,114,115,116,117
```

The missing five in the handoff's list are91,92,95,96,99. Each has a27-edge patch and the supplied solver returns a valid7-triangle certificate. This changes the stated partition, not the verified0/40 conclusion.

## 4. Adjacent two-star patches on X₄₀

All160 adjacency edges `{u,v}` of X₄₀ were tested, rather than importing counts from X₅₀ or X₁₁₀. Two patch conventions were checked explicitly:

1. The package's induced-neighborhood union: `E(X40[N[u] ∪ N[v]])`.
2. Literal union of the two allowed edge sets: `P_u ∪ P_v`.

Both give **10 solvable patches and150 certified inconsistent patches**. Every witness is checked for support containment, zero parity on all200 filled triangles, and odd parity on both belt loops. Every inconsistency certificate is checked by the same boundary identity used above. The ten solvable adjacent center pairs are:

```text
(108,113), (108,114), (109,113), (109,115), (110,114),
(110,116), (111,115), (111,117), (112,116), (112,117)
```

### Explicit sign-flipping patch

Choose centers **108 and113**; they are adjacent in the repository graph. The allowed two-star patch contains50 edges under either convention. The14-edge reported global support displayed in section3 is entirely inside **both** versions of this patch.

Multiply those14 edge transports and their reciprocals by−I atomically. Every final triangle remains flat, and both loop signs change. Starting from the reported14-edge twisted assignment, the same edit returns the all+I assignment; starting from all+I, it creates that twist. The Boolean support verification and parity results are recorded under `explicit_two_star_counterexample`. No claim of minimum support in this patch is needed or made. The independently solved particular witnesses, including some weight16 representatives, are also saved rather than presented as optimized.

## 5. Precisely scoped conclusion

For this fixed carrier and central sign edits:

- A flat atomic edit confined to **one** allowed closed-star patch cannot change the upper loop sign. Any sequence of such individually flat edits also preserves it, by parity additivity.
- Extending the atomic support policy to unions of **two adjacent** closed stars removes that protection on10 of160 pairs. A14-edge flat-endpoint counterexample is explicit.
- These atomic edits are not asserted to factor into a sequence of single-edge edits with flat intermediate states. Sequential per-edge flatness is a different policy.
- The proof and witnesses concern F₂ signs on fixed edges with all declared triangles flat at the endpoints. They do not establish results for arbitrary noncentral transport edits, carrier changes, continuous paths, LCO acceptance, physical dynamics, boundary propagation or projection.

This audit leaves the broad carrier sweep for later. X₅₀/X₁₁₀ paired counts were not independently rerun and were not used to infer the X₄₀ answer.

## Reproduction and provenance

From PowerShell:

```powershell
Set-Location C:\Users\blaur\projects\theory
& C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -X utf8 -B projects/ops-codex/research/x40-audit-2026-11-22/audit.py
```

The command takes approximately four seconds, writes only this workspace's artifacts, and does not execute a historical SIM15 main or broad simulation. Existing Python3.12.4 and NumPy1.26.4 were used; no installation. `-B` prevents source-tree Python caches. Geometry/root matching uses tolerances; all incidence, parity, witness and certificate arithmetic is exact binary arithmetic.

`manifest.json` records repository commits, inspected-source hashes and the audit-code hash, and verifies input files were unchanged. RCF HEAD is `57af06b5ac7c73b66839f70ebba3293399a1c880`; RCMT HEAD is `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225`. No authority is inferred from the commit labels. The non-repository attachment was also inspected. The full source histories and unrelated research outputs were not reviewed.
