# OPS-004A — 600-cell relational linking feasibility

Codex independent study, 2026-10-27. Exploratory; no architectural promotion.

**Finding:** Nontrivial links are mathematically feasible. Two distinct congruent 600-cells can share exactly an inscribed 24-cell, and two others can be sewn along a genuine tetrahedral facet with consistent primal and dual boundary incidence. These are different constructions. The shared-24 overlay is not automatically a manifold, does not specify a shared 120-cell face, and does not yet supply a projected persistent frame. Native facet sewing is the strongest verified control; shared-24 relational coupling remains worth investigating only with an explicit boundary/projection interface.

Classification throughout: **E** = proven or exact computationally verified under stated assumptions; **N** = numerically supported; **U** = plausible but unresolved; **F** = falsified under stated assumptions. None means physical validation or demonstrated LCO persistence.

Deliverables: [candidate-link catalog](candidate-link-catalog.md), [counterexamples](counterexamples.md), [read-only handoff](HANDOFF.md), executable scripts and JSON certificates in this directory.

## Scope, authority and inputs

Targeted sources were the copied OPS SIM15.5 implementation and recorded output, the Lisi/SMG graph-only 24-cell predicate and incidence artifacts, Phase 6B/6D reports, current SMG offset clarification, and the RCF/RCMT projection contracts. Original large simulations were not executed. Earlier OPS-001–003 results are context, not evidence of a geometric-to-OPS map.

Source paths below are relative to `C:/Users/blaur/projects/theory/`; `:n` denotes a one-based line. [source-manifest.json](source-manifest.json) records individual input/code/output hashes, source commits and runs. RCF HEAD is `57af06b5ac7c73b66839f70ebba3293399a1c880`; RCMT HEAD is `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225`. OPS and lisi-smg-test are copied, non-repository research inputs. No authoritative source, frozen OPS structure, historical output or compressed document was changed; no other agent output was inspected.

Euclidean coordinates below are an **external mathematical realization and comparison tool**. They do not replace relational adjacency with substrate-native distance. We independently cross-check the relevant antipodes and 24-cell edge relations using only native graph distances.

## A. Exact geometry and incidence

Use φ=(1+sqrt(5))/2 and radius-two coordinates:

1. Eight signed coordinate-axis vertices `(±2,0,0,0)` and permutations.
2. Sixteen vertices `(±1,±1,±1,±1)`.
3. Ninety-six even permutations of `(0,±1,±φ,±(φ−1))`, with independent nonzero signs.

Every coordinate is stored exactly as a pair `(a,b)=a+bφ`, with φ²=φ+1. Divide coordinates by two for S3 and unit-quaternion conventions. Historical SIM15.5 uses a different radius (sqrt(2)); its IDs and normalization are not silently reused (`projects/Operational_Phase_Space/SIM15.5.py:231–274`).

**E:** The new census verifies:

| Object | Vertices | Edges | 2-faces | 3-cells |
|---|---:|---:|---:|---:|
| Native 600-cell | 120 | 720 | 1,200 triangles | 600 tetrahedra |
| Incidence dual | 600 | 1,200 | 720 pentagons | 120 dodecahedra |
| Each inscribed 24-cell | 24 | 96 | 96 triangles | 24 octahedra |

Native edges are the exact raw-coordinate dot-product class 2φ. Triangles and tetrahedra are native 3- and 4-cliques. Every triangle has two incident tetrahedra, every edge five, and every vertex twenty. Every tetrahedron is certified as a supporting facet: for normal n equal to its vertex sum, all four vertices have n·v=c=4+6φ, all other vertices lie strictly below that support plane, and n·n=4c. Thus clique incidence is checked against actual convex geometry rather than assumed to be its boundary.

The 25 inscribed 24-cells are enumerated via all 75 orthogonal antipodal four-frames. Each frame supplies its eight signed vertices and sixteen half-sums. A regular 24-cell contains such a 16-cell frame, so this covers regular inscribed 24-cells, rather than searching arbitrary 24-subsets. The resulting 25 sets are also verified against the graph-only relation: antipodes are the unique native distance-five vertices; 24-cell edges are ambient distance-two relations, and each recovered graph is isomorphic to the standard 24-cell graph.

This agrees with the independently recorded graph-only predicate in `projects/lisi-smg-test/PHASE3A_VALIDITY_PREDICATE.md:9–55`, which explicitly requires independence in the native graph. **E:** each inscribed 24-cell has **zero native 600-cell edges**. Its triangles and octahedra are therefore not native triangular faces or tetrahedral facets of the ambient 600-cell.

### Intersections and stabilizers

**E:** among 300 unordered pairs of distinct inscribed 24-cells, 100 are disjoint and 200 share six vertices. Each vertex lies in five 24-cells. Overlap-six sets form three antipodal pairs in an A2 hexagon under the derived 24-cell adjacency, not a native 600-cell face.

The standard inscribed 24-cell has 1,152 orthogonal automorphisms, enumerated by its three orthogonal four-frames, frame orders and signs. Exactly 576 extend to the whole canonical 600-cell. The ambient stabilizer has orbits of sizes 1,8,16 on the 25 cells. Root reflections verify transitivity on the 25, yielding full symmetry order 25×576=14,400. An independent upper bound is 600 facets ×24 vertex orders: an ordered facet determines a linear isometry. The full group is the usual H4 reflection symmetry of this realization.

Ordered pairs of 24-cells have stabilizers 72 in the disjoint class and 36 in the overlap-six class. These independently reproduce the recorded N-stabilizer intersection results in `projects/Operational_Phase_Space/recorded_output/SIM15.5.txt:269–278`; they are not the smaller historical L192 intersection orders 8 and 12.

### Twelve pairs and the offset discussion

Every inscribed 24-cell contains exactly twelve antipodal pairs; the full 600-cell contains sixty. Pair IDs are recoverable directly from `cells24` and `antipodes` in geometry.json. This verifies the geometric pair carrier, not a three-regime interpretation.

`rcmt/smg_v2.1/smg_contract.md:16` and `REFACTOR_STATUS.md:17–19` distinguish those twelve pair indices from the historical target-driven three-regime choice, and keep Hopf-routing identities provisional. No map from the historical offset labels to quaternion phases, κ, or a new physical mechanism is supplied here.

## B. Multiple-enclosure links

The [catalog](candidate-link-catalog.md) distinguishes geometry, colored incidence and symmetry-equivalent controls. The principal executed pairs are:

### Complete shared 24-cell

**E:** take V and QV with Q swapping imaginary coordinates 1 and 2. Their intersection consists precisely of the standard integer-coordinate C24, and the union has 216 vertices. The golden-coordinate parts are distinct. Q preserves C24 but is not an ambient 600-cell symmetry.

Within congruent equal-scale copies with a specified complete isometric 24-cell correspondence, a full shared 24-cell fixes the relative isometry: it spans R4. There are two alignment classes because the ambient extension subgroup has index two in Aut(C24). Extending maps reproduce the same uncolored enclosure; nonextending maps give the distinct pair above. This is not a continuous flexibility or a universal classification of arbitrary relational realizations.

The point/derived-incidence correspondence is consistent, but it does not identify native facets. **E:** a shared vertex's link in the naive union boundary has two disconnected components of twelve vertices each, rather than one icosahedral 2-sphere. Therefore the overlay is a valid colored relational object but **F** as an automatically obtained manifold boundary.

### Native tetrahedral-facet sewing

**E:** choose native tetrahedron `(0,33,34,41)` and reflect the entire 600-cell affinely in its supporting hyperplane. The two convex 4-balls intersect exactly in that tetrahedron and have disjoint interiors. Their centers differ; no common-center assumption is imposed on this case.

Glue the balls along the facet, and remove the two facet interiors from their boundaries. The resulting boundary has

    f = (236, 1434, 2396, 1198).

Every remaining triangle has exactly two incident tetrahedra. Gluing two PL balls along a full boundary facet gives a PL ball, whose boundary is a 3-sphere. This establishes consistent topology and incidence, not a regular 120-cell tessellation or a dynamically generated frame.

**F control:** retaining one merged shared tetrahedron instead of removing the boundary facets gives four degree-three triangles. Merely identifying a face is not sufficient boundary bookkeeping.

### Smaller links, symmetries and relational-only cases

**E:** a rational SO(3) rotation defined by quaternion `(1,2,3,5)` on imaginary coordinates fixes only the real antipodal axis of the 600-cell. The two centered configurations share exactly vertices 0 and 119 and have 238 union vertices. Pointwise antipodal alignment leaves O(3), three continuous parameters, so it is much less rigid than full-24 matching.

The overlap-six A2 interface and overlap-zero interface give distinct relational choices without imposing coincident coordinates. A fixed centered rank-two hexagon correspondence would leave O(2), one continuous rotation parameter, but no additional literal hexagon-overlap pair is claimed: that geometric branch is **U**. Tagged incidence correspondences already make sense independently of Euclidean pose.

A two-coordinate sign flip is an H4 control preserving all 120 vertices. It supplies a nontrivial automorphism or correspondence between tagged copies but **F** as evidence of a distinct uncolored Euclidean enclosure. No mechanism is counted twice solely because it is named “symmetry-mediated” rather than “shared.”

## C. Hopf compatibility, phases and falsification

Use the explicit quaternion map h_u(q)=q u q⁻¹ on S3, where u is a chosen unit imaginary quaternion. Fibers are the complete circles `q exp(theta*u)`. This is the standard continuous construction described by mathematician Niles Johnson's [Hopf-fibration production notes](https://nilesjohnson.net/hopf-production.html). It requires an axis and handedness; the finite vertex set does not choose these automatically.

**E finite tests:**

- For coordinate u=i, the 120 vertices have 30 distinct Hopf images, each with four sample points.
- Select root 75, whose raw coordinates are `(φ,−1,φ−1,0)`. Its unit quaternion r has real part φ/2=cos(π/5). Use its imaginary direction for u. Right multiplication by r permutes all vertices into twelve ten-cycles, each made of native edges, with distinct constant Hopf images.
- Completing each ten-cycle using the explicit circle formula gives twelve actual Hopf fibers. For all 66 fiber pairs, the oriented spanning unit disks meet transversely at the origin. Exact four-column determinants have the same sign, −1 in the implemented quaternion orientation. Thus these *specified continuous completions* have pairwise linking number of magnitude one. Vertex cycles alone would not establish this result.

Twelve fibers of ten vertices are not the twelve antipodal pairs of a 24-cell. The cardinality coincidence has no indexing interpretation assigned here.

### What does Hopf information add to a link?

**E negative result:** with one common ambient Hopf map, coincident points have identical base labels by definition. That adds no constraint beyond coordinate coincidence. Global antipodal inversion gives h_u(−q)=h_u(q), a half-turn along each fiber; it is already a full configuration symmetry. It creates no new base-level coupling class.

**E conditional extra datum:** if each enclosure carries its *own transported* local Hopf decoration, the shared-24 coordinate-swap pair need not agree. Shared vertices `(0,45)` are in one fiber in one local convention and in different fibers in the other. Thus a chosen relative fiber assignment can constrain a gluing; it is not forced by ordinary incidence. Orientation-reversing ambient maps also reverse the oriented disk-linking sign when whole circles are transported.

For facet sewing, transporting the second decoration by the defining affine reflection makes its labels agree on the four fixed facet vertices. For antipodal-axis overlap only the antipodal pair is sampled, so base agreement is especially weak. Neither observation constructs a global Hopf fibration on the sewn polyhedral boundary: the circum-sphere circles and the polyhedral boundary are different embedded objects, and a radial/PL transport would be an additional declared map.

**F controls:** swapping a single antipodal pair of C24 preserves all Hopf labels but breaks its derived incidence; shifting only one of twelve decagons preserves all Hopf labels but breaks native edge `(24,106)`. Fiber-only or pair-only compatibility cannot replace incidence checking. Conversely, no necessary Hopf mechanism is supported: the incidence-only facet link is already well-defined.

## D. Duality and Delaunay comparison

### Dual incidence, metric polarity and shared boundaries

**E:** dual vertices are native tetrahedra, dual edges join tetrahedra sharing a triangle, dual pentagons correspond to native edges, and dual dodecahedra correspond to native vertices. All 120 induced dodecahedral cell graphs were independently checked. This is a regular 120-cell incidence structure, not just a matching f-vector.

Metric polarity is a further realization: in the raw radius-two convention, each tetrahedron gives polar vertex p=n/c with p·v=1 on its four vertices. All 600 polar vertices are distinct. Scaling or translating enclosures changes this metric realization; combinatorial duality does not require a common polarity center.

For the shared-24 link, its 24 native vertices correspond to **24 vertex-disjoint dual dodecahedra**, covering 480 dual vertices. There is no single shared 120-cell face. A vertex correspondence does not specify the internal 20-vertex/12-face star matching of each dual cell, so a complete dual gluing is **U** without additional maps. A whole-enclosure isomorphism extending the pointwise shared-24 correspondence cannot be assumed; the sampled correspondence is deliberately in the nonextending class.

For proper facet sewing, each shared native tetrahedron is one dual vertex. Remove that vertex from each individual dual graph and pair the four neighboring dual vertices using the four shared triangles. The actual sewn primal boundary gives exactly this dual graph: **1,198 vertices, 2,396 edges, degree four, connected, with four cross-enclosure edges**. This is a verified combined dual incidence, not one regular 120-cell and not a shared dual dodecahedral face.

### Conventional 4D Delaunay is not a native selection rule

All centered unit vertices have squared norm 1. Their paraboloid lifts therefore lie in an affine four-plane, not a general-position five-dimensional configuration. A non-simplicial Delaunay cell and arbitrary subdivisions are expected. [Qhull's documentation](https://www.qhull.org/html/qdelaun.htm) explicitly discusses cospherical non-simplicial regions and their triangulation/joggling; [SciPy's API](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.Delaunay.html) documents the Qhull wrapper and omission caveats. No QJ run or tie-breaking output is treated as exact structure.

**N:** four bounded point-cloud samples were compared: native, shared24, shared antipodal pair, and shared facet. The recorded unperturbed run returned:

| Sample | Points | Delaunay 4-simplices | Delaunay edges beyond native union | Native union edges omitted |
|---|---:|---:|---:|---:|
| Native | 120 | 580 | 107 | 0 |
| Shared24 | 216 | 1,156 | 668 | 501 |
| Shared pair | 238 | 1,598 | 1,061 | 415 |
| Shared facet | 236 | 2,430 | 801 | 0 |

These version-dependent numbers are diagnostics, not certificates of a preferred subdivision. The shared-facet cloud is not globally cospherical, but each native enclosure still supplies a large cospherical subset. Delaunay triangulates the *convex hull*, not necessarily the sewn nonconvex union, and can introduce bridges through unoccupied regions.

**N perturbation control:** independent Gaussian coordinate perturbations of scale 10⁻⁷, seeds 4 and 17, retained all 600 native hull facets but changed the interior to 938 and 922 four-simplices. Perturbations test stability only; they define no exact incidence.

**E correction to a tempting numerical inference:** the shared24 hull triangulation contains 13 native four-vertex tuples. Exact support checks show that **none** of enclosure A's 600 tetrahedra is a complete tetrahedral facet of the joint hull: 384 are violated by the other enclosure, and 216 lie inside larger flat supporting faces. Qhull's 13 tuples are triangulation choices in those larger faces. The analogous facet-link support counts are saved separately.

The appropriate native spherical alternative is the exact radial boundary triangulation on S3. Each certified support plane cuts an empty spherical cap, yielding the native 600 spherical tetrahedra. For the centered linked unions, the joint spherical hull has new combinatorics and does not preserve the two native boundaries automatically. We do not infer a new relational link from its numerical diagonals. No extra Delaunay neighborhood has been established as canonical.

## E. Projection feasibility and limits

`rcf/modules/geometry/projection/interface.md:14–26` requires a declared projection profile and loss/ambiguity metadata; it does not own survivor selection or metrics. `rcmt/local/constraints/projection.md:16,55–84` still supplies a mode-to-geometry schema. Neither gives a map from these 120 native vertices/600 dual vertices into the frozen OPS eight-state carrier or its B:R8→R4 observation. That adapter is **U**; no replacement is silently invented.

Two narrower tests are available:

1. **E incidence quotient:** tag two enclosure copies and identify a specified boundary correspondence. In proper facet sewing every surviving tetrahedron remains injective, no duplicate tetrahedron remains, shared triangles are consistently paired and the dual graph is well-defined. This is a combinatorial pushout with declared identifications, not demonstrated emergence of continuity. Shared24 gives consistent colored data but fails the manifold test above.
2. **E geometric-shadow cardinalities, Candidate projection profile:** explicitly forget real coordinate x0. The native 600-cell maps from 120 to 75 distinct points; the shared24 union from 216 to 135; pair union 238 to 149; facet union 236 to 176. The 600 polar dual vertices map to 330 points, with 20 dual edges collapsed. Common coordinate identifications survive, but configurations and boundaries are not faithfully distinguished by this shadow.

The shadow is an external geometric counterexample, not an OPS projection test or an exhaustion of possible projections. A generic finite-point shadow might avoid vertex collisions while still failing face/edge injectivity; no search is undertaken. No persistent continuous frame, LCO survival law or forced 120-cell tessellation follows from these checks. Euclidean continuity and the chosen gluing maps were explicit mathematical inputs.

## F. Recommendation, reproducibility and stopping point

**Recommend a larger investigation only after interface choices are declared.** Use the native tetrahedral-facet link as the primary positive reference: its boundary bookkeeping and sewn dual are explicit and incidence-consistent. Investigate the nonextending shared24 link as a secondary relational candidate, retaining enclosure labels and defining its dual-star correspondence before claiming a manifold or a shared dual boundary. Keep the flexible antipodal pair, broken offsets and incidence-only versions as controls. Hopf decoration should remain optional.

The highest-value next question is whether a declared link/projection interface preserves dual incidence **without** hard-coding a desired frame. The present positive examples do not meet that stronger emergence claim: their gluing relation is selected explicitly. This is a precise limit, not a reason to discard their feasibility.

Run all bounded checks from `C:/Users/blaur/projects/theory/`:

```powershell
& C:/Users/blaur/anaconda3/envs/glyphnet/python.exe -X utf8 -B projects/ops-codex/research/assignment-004a/run_all.py
& C:/Users/blaur/anaconda3/envs/glyphnet/python.exe -X utf8 -B projects/ops-codex/research/assignment-004a/read_only_verify.py
```

Final run: Python 3.12.4 / SciPy 1.16.3, **6.456 seconds total**, with each worker limited to 25 seconds; all exited successfully. Exact arithmetic and floating diagnostics are separately labeled. The read-only integrity check also passed. No dependency installation, expensive simulation or broad parameter sweep was required. [HANDOFF.md](HANDOFF.md) explains how Antigravity can inspect without writes and recompute in its own scratch directory.

The study is complete and stops here. No message was sent to Antigravity, and no larger exploration or theoretical extension was launched.
