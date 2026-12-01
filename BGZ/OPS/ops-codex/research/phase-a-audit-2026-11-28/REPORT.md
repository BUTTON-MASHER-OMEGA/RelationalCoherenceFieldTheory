# Independent audit — complete600-cell Phase A

2026-11-28. Static binary/combinatorial audit. No LCO, memory, recruitment, flatness gate, physical projection, SMG requirement or dynamics introduced. Original Carbon files and upstream sources were read only.

**Most numerical foundation claims survive independent reconstruction. Three stronger readings do not:** the maximum intersection is not a genus-three handlebody; the16-dimensional residual is not an obstruction to all fivefold-invariant diagnostics; and52/41 is not an even/odd eigenspace decomposition over F₂. Explicit corrections and certificates follow.

## Determination ledger

Statuses apply to the stated claim, not to any downstream interpretation. Artifacts named below are local to this audit directory. `claims.json` supplies a machine-readable version.

| Audit / claim | Status | Independent evidence |
|---|---|---|
| A: parent simplex counts;1,440 seeds; unique continuation;72 chordless isometric decagons | VERIFIED | `core.py`, `ensemble.json`, `core-results.json` |
| A: every edge in one decagon, every vertex in six;720 distinct pointed carriers | VERIFIED | Full seed/pointed enumeration; edge partition and degree2 of each cycle imply vertex multiplicity6 |
| A: all720 counts(40,160,200,80), cohomology(1,1,0,0), punctured two-ball identity | VERIFIED | Independent induced incidences and all720 exact binary cohomology calculations |
| A: two-hop ball is a3-ball; X40 is a solid torus | VERIFIED WITH QUALIFICATION | Newly supplied manifold-link and collapse certificates, beyond Carbon's cohomology argument |
| B: participation(240,160,120,96),258,840 pairs, full overlap distributions | VERIFIED | Four independently constructed incidence matrices; exact comparison with all saved overlap matrices |
| B:43 ambient pair-orbits,35 intrinsic classes,33 cardinality tuples; connected nonempty intersections | VERIFIED | Independent parent group, stabilizer/reversal orbits, graph-isomorphism classification |
| B: edge-/triangle-disjointness equivalence; maxima(2,2,2,3); no three-carrier vertex partition | VERIFIED | Exact clique search on representative neighborhoods, justified by carrier transitivity |
| B: maximum intersection counts(36,130,148,56), cohomology(1,3,0,0) | VERIFIED | Explicit induced complex and binary ranks |
| B: maximum intersection is a genus-three handlebody | REFUTED | Maximal nontetrahedral edges and disconnected vertex links; explicit counterexample below |
| C: group orders14400/7200; both ensemble actions transitive; stabilizers20/10; pointwise kernel trivial | VERIFIED | Independent ordered-tetrahedron flag realization and adjacency tests |
| C: intrinsic automorphism order20 and unique parent extension | VERIFIED | Independent graph matcher; every restriction matched, pointwise kernel trivial |
| C: stabilizer structures and full/proper equivariant edge obstruction | VERIFIED | Dihedral generator certificates; common fixed-vertex counts2 versus0 in both groups |
| C2: four positive equivariant correspondences, genuinely opposite dual faces | VERIFIED WITH QUALIFICATION | Exact pointed/link/dual-incidence bijections; unoriented axes, no extra algebraic interpretation |
| D: full dual incidence,720 pentagonal boundaries,120 dodecahedral cells, reference graph isomorphism | VERIFIED | Constructed exclusively from primal faces; explicit independent600-vertex graph isomorphism |
| E: coboundary identities/ranks(119,601,599), H¹=H²=0, complete curvature modulo sign gauge | VERIFIED | Exact bit-packed arithmetic and dimension argument |
| E: all even-degree dual chains realizable uniquely modulo vertex gauge | VERIFIED | D₂ equals dual boundary; ker D₂=im D₁, ker D₁=im D₀ |
| E/I: degree-four junction and nonunique continuation | VERIFIED WITH QUALIFICATION | Valid executable witness reproduced; simple-cycle and closed-walk decompositions distinguished below |
| F:1440 belts,720 supports twice, intrinsic recovery, opposite-edge matrix, cone/cylinder identities | VERIFIED | Independent intrinsic rim extraction and direct incidence equalities |
| F: rank508,93 unresolved; coaxial508; collar-supported C5 family585 | VERIFIED WITH QUALIFICATION | Independent cycle-space computation;18,000 is a basis-row count, not all individual cycle vectors |
| F:16-dimensional residual is necessary for all C5-symmetric diagnostics, or individual triangles uniquely required | REFUTED | Full-parent C5-invariant cycle span has rank601;601 explicit certificates |
| F2: power ranks508,448,400,400; Jordan and quotient structure | VERIFIED | Exact powers and gauge-quotient ranks, new characterization below |
| G:12-edge matching,60 curvatures, zero belts, nontrivial gauge class; dual organization | VERIFIED | Explicit support, connected components, full ambient stabilizers |
| G1: minimum weight12 within supplied basis | VERIFIED | Direct saved-basis weight check after independent reconstruction |
| G1: global transport/class/curvature minimality | NOT ESTABLISHED | Verified bounds and bounded search below; no global optimization claim |
| G2: independent93-dimensional unresolved curvature basis | VERIFIED | Different spanning-tree gauge, rank93 and equality of curvature spans with supplied basis |
| H: antipodal invariance, square/nilpotence identities, rank41/nullity52 | VERIFIED | Gauge-independent curvature-space action |
| H: positive/negative antipodal eigenspaces of dimensions52/41 | REFUTED | In characteristic2 the only eigenvalue is1; Jordan blocks replace that split |
| H1: full modular representation classification | NOT AUDITED | Optional task; no semisimplicity assumption made |
| I/J: all720 calibration responses, gauge, equivariance, cancellation and cylinder controls | VERIFIED WITH QUALIFICATION | Exact matrices and generator identities; report has one indexing typo |

## Reconstruction and topology

No saved carrier list supplied our construction. Native repository adjacency generated all links, unique link antipodes,72 canonical cycles and720 pointed carriers. All carriers satisfy `N[N(v)\D]\D=B2(v)\D`. All induced counts/cohomology and the reported incidence matrices agree exactly with Carbon's saved data after reconstruction. Pairwise isomorphism here means isomorphism of induced flag complexes, so graph isomorphism is sufficient; it does not identify an ambient embedding. The complete overlap histograms are in `core-results.json`; pair-orbit counts, intrinsic mergers and explicit representatives are in `symmetry-results.json`.

The topological qualifications are substantive:

- B₂ has counts(45,204,290,130), every vertex link a sphere/disk, connected spherical boundary(32,90,60), and an explicit collapse to a point.
- Representative X40 has valid sphere/disk links, connected torus boundary(40,120,80), and an explicit collapse to a six-edge circle. Thus π₁≅Z. Transitivity transfers this representative certificate to every embedding; cohomology was also checked individually on all720.
- These manifold and spine certificates support the PL3-ball/solid-torus identifications. The standard PL collapse/regular-neighborhood machinery is the additional mathematical input, rather than inferring homeomorphism from cohomology; see [Zeeman's TIFR PL topology lectures, §6](https://www.math.tifr.res.in/Documents/Publications/Lectures/tifr43.pdf) for regular neighborhoods and the collapsible-manifold ball criterion. Certificate replay is included in `verify.py`.

**Counterexample to the genus-three handlebody:** in our lexicographic ensemble numbering, intersect carriers0 and5. The full complex has the reported counts and collapses to a rank-three graph, hence has π₁≅F₃. Nevertheless edges(8,30) and(37,66) are maximal edges contained in no tetrahedron. At vertex8 the link consists of two triangles `(0,2,4)` and `(0,2,7)` glued along(0,2), **plus the isolated vertex30**. It is disconnected and neither a disk nor a sphere. Vertices30,37,66 are likewise singular. The intersection is not a3-manifold and cannot be a handlebody. Its tetrahedral part alone has counts(36,128,148,56), valid3-manifold links, torus boundary and a circle spine: it is a solid torus with two extra1-cells attached in the full intersection. Cohomology rank3 did not detect this distinction. Full links, maximal edges and collapse certificates are saved.

## Symmetry and positive correspondences

Every graph automorphism is determined by an ordered tetrahedron: the connected tetrahedral dual graph and unique opposite tetrahedron across each triangular face propagate the image. Hence600×24 bounds the group order. Independently realizing every ordered flag image orthogonally, then checking all native edges, attains14,400;7,200 have positive determinant. Coordinates are used here for independent realization/verification, not to define carriers or incidence.

The carrier stabilizer is dihedral of order20: generators r,s satisfy `ord(r)=10`, `s²=1`, `srs=r⁻¹` and generate the whole group. Its proper subgroup is dihedral of order10 with rotation order5. The edge stabilizers have these same abstract group structures, but different embeddings. The carrier stabilizer fixes two antipodal parent vertices pointwise; an edge stabilizer fixes none. The same2-versus0 distinction holds after restricting to the proper group. Thus the stabilizers cannot be conjugate in either group, ruling out equivariant bijections with parent edges for **both** group actions, not merely the full group. Generator permutations and fixed-vertex lists are saved.

The positive correspondences are canonical after axial orientation has already been forgotten:

`X(v,D) ↔ (v,D) ↔ {the two link-antipodal neighbors of v on D} ↔ {opposite faces in the dual cell v*}`.

Continuation recovers D from the neighbor pair; the unique720-element pointed-to-carrier enumeration recovers the **individual center v**, not only{v,−v}, from the embedding in the parent. The stabilizer's common fixed antipodal pair does not erase the distinguished center. Carbon's information table should preserve v explicitly. The two belt supports are intrinsically recovered from degree10 vertices and the two pentagonal rims, and mapped equivariantly. The dual dodecahedral cell retains v, and its face adjacency is the icosahedral link: the two chosen faces are distance3 in that face graph, genuinely opposite. Intrinsic unlabeled X40 alone supplies no external parent-vertex names.

## Duality and binary curvature

The dual construction has600 vertices,1,200 edges,720 pentagonal faces and120 dodecahedral cells. Every primal triangle gives the pair of incident tetrahedra, every edge gives a five-tetrahedron cyclic face, and every vertex gives a20-vertex/30-edge/12-face dodecahedron. All incidence reversals are checked. An independent pentagonal-angle propagation gives the saved isomorphism to repository `120cell_adjacency.txt`; its full permutation is in `extra-results.json`. This is combinatorial duality, not physical projection or projectability.

Exact arithmetic yields ranks(119,601,599), so ker D₁=im D₀ and ker D₂=im D₁. D₂ is exactly the dual edge-to-vertex boundary matrix. Therefore f=D₁a is a complete invariant of central-sign edge transport modulo vertex signs; every dual even-degree edge subgraph occurs, with a unique gauge class of antecedents. Closure follows algebraically for every assignment, not by organization or relaxation. The zero cochain and ordinary linear superposition controls require no statistical sampling.

The report's literal degree-four example `(0,1)+(2,11)` is invalid: `(2,11)` is not an edge under the confirmed repository indexing. The executable uses the opposite edges `(0,1)+(2,3)` of tetrahedron(0,1,2,3), and that witness works. Its10 dual edges form two pentagons meeting at one degree-four vertex. There are multiple continuation pairings/closed-walk routings through that junction, but its decomposition into **simple** cycles is the two pentagons. A single Euler circuit is a10-edge closed walk revisiting the junction, not a distinct simple10-cycle. A general closed-chain representation does not prescribe unique routing, but this example should not be described as having multiple simple-cycle decompositions. Both simple cycles and an Euler circuit are saved. The shared-triangle control `(0,1)+(1,2)` gives the expected8-edge cycle.

All720 elementary edits have the reported five curvatures, five tetrahedra,160 containing/responding carriers, ten changed readings in ten different carriers, and carrier-curvature multiplicities `{5:40,4:50,3:60,2:10}`. `single-edge.json` is the complete elementary response mapping. These are shared-simplex diagnostic responses, not independent relational events.

## Belt completeness, fivefold families and operator structure

All1,440 intrinsic belt records reduce to720 edge-link supports, each twice. The deduplicated matrix L is symmetric and5-regular; its entry is1 exactly for opposite edges in a tetrahedron. Exact cone factorization gives `L_belt=W D1`, and the ten-triangle cylinder boundary gives the XOR of the two belt rows. Thus gauge invariance and curved-parent belt discrepancy follow identically.

The independently verified ranks are:

| Family | Rank |
|---|---:|
| Native belts |508 |
| Added native coaxial pentagons, cross-belt/degree7 decagons and axial decagons |508 |
| All carrier-supported C5-invariant cycle subspaces |585 |
| All full-parent C5-invariant cycle subspaces |601 |
| Full triangle curvature |601 |

For a representative carrier's fivefold subgroup there are32 edge orbits and a25-dimensional invariant closed-cycle space. Twenty-five basis rows per carrier yield18,000 rows spanning the complete declared family; there are2²⁵ invariant vectors per carrier, not merely25 individual cycles. We explicitly verify closure of those rows. The585 number is hardcoded in Carbon's summary rather than computed by its executable, but the independent calculation confirms it.

**Stronger-family counterexample:** enumerate all624 order-five parent elements, deduplicate their156 cyclic subgroups, construct each full-parent invariant closed-cycle space, and take their sum. Its rank is601. `full-parent-C5-resolution.json` contains601 independent cycles, each with an explicit fivefold generator fixing it. Individual triangles provide one complete diagnostic family, but are not uniquely necessary. Invariance under one specified C5 subgroup also does not mean invariance under every parent symmetry.

**Feedback correction, independently verified:** the16-dimensional residual is specific to the **axial subgroup type**, not caused by restricting support to collars. All72 axial subgroups on the full parent still span exactly the same585-dimensional space as the collar-supported family. The12 isoclinic subgroups span529 dimensions; the72 double-angle subgroups span601. Combining axial and isoclinic families gives593. The previous support-based attribution was too broad. See the [feedback verification](C:/Users/blaur/projects/theory/projects/ops-codex/research/phase-a-feedback-2026-11-28/REPORT.md) for subgroup conjugacy and the additional three-edge simple-cycle witness.

For F₂ powers of the opposite-edge operator:

`rank(L^k)=508,448,400,400,400`.

The generalized zero space has dimension320. Its nilpotent Jordan blocks are152 blocks of size1,12 of size2 and48 of size3. The stabilized image has dimension400 and L is invertible on it. These are Fitting/Jordan statements, not transport dynamics.

Because L annihilates the119-dimensional gauge image, it induces an endomorphism on the601-dimensional edge gauge quotient. Its ranks are **473,424,400,400,…**, its kernel has dimension128, and the nilpotent blocks are79 of size1,25 of size2 and24 of size3. The raw image intersects gauge in35 dimensions. This reduced-output kernel128 must not be confused with the original **93-dimensional unresolved diagnostic space**: ordinary belt readings are not quotiented by output edge gauge. The original93 value remains correct.

## Unresolved kernel, witness and antipodal correction

An independently chosen BFS gauge rooted at119 gives93 basis vectors, whose curvature images are independent and span the same space as Carbon's different gauge-fixed basis. Curvature is the preferred representation for symmetry: no choice of tree changes its93-dimensional subspace. Several examples, including an antipodally fixed curvature example and junction-rich alternatives, are saved.

The specified12-edge assignment is a vertex-disjoint matching with24 endpoints. It has60 curved triangles, zero readings on all1,440 belts, nonzero curvature and therefore a nontrivial gauge class. Its dual graph is **twelve vertex-disjoint pentagons**, each5 vertices/5 edges:60 degree-two vertices, no degree-four vertices. Each component is a uniquely identifiable simple cycle. The gauge-fixed basis should not be mistaken for the intrinsic organization of the whole93-space.

This particular witness has genuine static symmetry: both its transport-support and curvature stabilizers have order120, fixing parent vertices25 and94. Its12 edited edges form one stabilizer orbit. Its antipodal curvature image is different and disjoint from it. Thus the witness is organized more specifically than “some even graph,” but that organization is a property of this representative, not of every belt-invisible class and not emergent physics.

The minimum weight among Carbon's93 supplied basis vectors is12. Bounded independent search through all transport supports of size≤4 finds no nonzero belt-kernel vector; searching our93 basis vectors and4,278 pairwise sums finds no witness below12. Verified bounds are therefore **5≤minimum nontrivial belt-invisible transport weight≤12**. They apply as bounds, not as a solved global code distance; minima in a chosen gauge-fixed space and minima over all representatives/classes remain unresolved. The dual graph has girth5 and its720 pentagons are exactly dual faces. A five-edge curvature is a single-edge diagnostic response and cannot be belt-invisible, giving **6≤minimum nonzero belt-invisible curvature weight≤60**. No exhaustive global optimizer was run.

For antipode A on the93-dimensional curvature space: it preserves the space, is gauge-representative independent, satisfies A²=I and(A−I)²=0, and has

`rank(A−I)=41`, `dim ker(A−I)=52`.

It consequently has41 two-dimensional unipotent Jordan blocks and11 one-dimensional fixed blocks. In F₂, +1=−1, so no distinct positive/negative eigenspaces exist. The52/41 split appears in Carbon's prose without an accompanying saved action calculation; our independent computation supplies its correct interpretation. A full modular decomposition was not attempted and complete reducibility is not assumed.

## Information preservation and readiness

| Correspondence | Exact information statement |
|---|---|
| Pointed unoriented axis↔carrier↔link pair↔dual opposite-face pair | Equivariant bijections; preserve center, unoriented axis and incidence. Choosing an orientation would add information not present in these domains. |
| Primal↔dual face posets | Incidence-reversing bijection at every dimension; loses no combinatorial information. |
| Raw binary edges→curvature | Gauge invariant, surjective onto dual cycles,119-dimensional kernel; induces a bijection from the601-dimensional gauge quotient. |
| Curvature→all belt readings | Equivariant linear map of rank508 with93-dimensional kernel. It is not a complete representation. Two-row repetition adds redundancy, not information. |
| Curvature→collar-C5 readings | Rank585,16 unresolved; family-specific. |
| Curvature→full-parent C5 family | Rank601 and injective on admissible curvature; explicit choice of diagnostic rows is not canonical. |

Invariance concerns unchanged outputs under gauge; equivariance means outputs are relabeled by symmetry. None of these binary claims extends automatically to directional modes, memory or non-Abelian transports.

The corrected static binary foundation is sufficient to design a subsequent full-parent dynamics study, but this audit does not implement it. Reusable diagnostics include parent incidences, exact duality, curvature/gauge equivalence, belt response and the independently verified kernel dimensions. **Blocking errors for a design relying on the stronger claims** are the false maximum-intersection handlebody model and the false universal16-dimensional fivefold obstruction. They do not invalidate the incidence calibration. Nonblocking corrections include the center-information table, characteristic-two terminology, junction indexing/routing language and hardcoded-summary provenance. Global witness minimality and optional modular structure remain open. Static closed dual chains, topology, symmetry and operator powers must not be treated as dynamical persistence or evolution laws. No new twist-protection rule or upstream change is proposed.

## Reproducibility

See `README.md` for exact commands and artifact index. The five independent stages take roughly45 seconds total on the recorded environment. `manifest.json` records actual local repository heads, dependencies, input hashes and code hashes; `stage-runtimes.json` records timings. Carbon's manifest refers to a different checkout/HEAD than this workspace, while the source geometry checksum and every compared saved matrix agree exactly. Its executable is not rerun, since it writes into its original package; saved results are compared only after reconstruction. No files outside the allowed theory tree were explored other than the provided assignment attachment. All original research artifacts are unchanged.
