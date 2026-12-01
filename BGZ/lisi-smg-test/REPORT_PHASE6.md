# Phase 6 Independent Structure Comparison

## Scope

This phase compares two independently constructed mathematical objects:

- the provenance-hidden transported object characterized in Phase 5; and
- the current SMG module in `references/smg_v2.1_concat.md`.

Neither input was modified. SHA-256 hashes of the SMG source and all consumed Phase 5 artifacts are recorded in `artifacts/interface_map.json` and checked by executable tests.

The comparison uses only explicit carriers, incidence, partitions, and group actions. It assigns no interpretation to either object and does not treat matching cardinalities as sufficient evidence of structural equivalence.

## Result

No full structure-preserving correspondence is established.

The strongest recovered relation is an assumption-dependent forgetful projection from a heterogeneous 36-record family in the transported object to SMG's 36-record index set. The projection preserves selected cardinalities and a three-way grouping. It necessarily forgets carrier rank, containment, adjacency, incidence, and automorphism data, and it requires non-invariant choices.

The resulting hierarchy classification is:

```text
independent objects with an assumption-dependent forgetful projection
```

It is not a verified equivalence, refinement, quotient, or extension.

## Object Inventories

### Transported Object

The Phase 5 artifacts explicitly supply:

- 24 dodecahedral fibers and a 24-vertex quotient;
- 12 quotient-antipodal pair carriers;
- 96 bridge edges and 96 canonical lifted nine-cycles;
- 24 residual stars and 24 associated octahedral facets;
- fiber, bridge, star, facet, and target incidence;
- five invariant fiber block systems;
- a verified order-96 action and a full order-576 fiber-preserving action.

### SMG Object

The supplied SMG module explicitly defines:

- a 12-element base index set;
- an ordered three-element plateau index;
- their 36-element Cartesian product;
- a per-plateau partition of the base set into blocks of sizes 8, 3, and 1.

SMG names an imported adjacency graph and sector map, but the supplied module does not contain their vertices, edges, or map payload. It also supplies no explicit permutation action, orbit decomposition, or stabilizer data. Those interfaces therefore cannot be reconstructed or compared in this phase.

## Correspondence Summary

| Interface | Transported carrier | SMG carrier | Classification | Verified boundary |
|---|---|---|---|---|
| `I_base12` | 12 antipodal pair carriers | 12 base indices | Partial, assumption-dependent | Cardinality and a chosen bijection only |
| `I_plateau3` | unique partition into three 8-fiber blocks | three ordered plateaus | Partial, assumption-dependent | Three-block count only |
| `I_heterogeneous36` | 24 fibers plus 12 pair carriers | 36 product records | Partial, assumption-dependent | Total count and three groups of `8+4` |
| `I_adjacency` | explicit graph and incidence data | named but absent graph payload | Unresolved | No executable SMG relation to test |
| `I_symmetry` | explicit order-96 and order-576 actions | no explicit action | No correspondence | No SMG action, orbit, or stabilizer map |
| `I_hierarchy` | full transported structure | supplied SMG structure | Independent with forgetful projection | Projection exists only after structural erasure |

No interface is classified as an exact object-level correspondence.

## Verified Interface Maps

### Twelve-Carrier Interface

`I_base12` maps the 12 quotient-antipodal pair carriers bijectively to the 12 SMG base indices. The machine-readable witness uses canonical pair IDs ordered lexicographically.

This map exactly preserves only:

- cardinality; and
- distinct identity under the selected witness.

It does not preserve the two-fiber containment of each pair, the order-96 action, or the antipodal relation from which the carriers were constructed. More decisively, the 12 pair carriers form one orbit under the verified action. Consequently, no invariant `8+3+1` partition of these carriers exists in the transported object.

### Three-Block Interface

`I_plateau3` maps the unique invariant partition of the 24 fibers into three blocks of size 8 to the three SMG plateau indices.

The transported blocks are intrinsically unordered. SMG's plateau list is ordered. Any bijection therefore adds an ordering not selected by the transported structure. The carrier populations also differ: each transported block contains 8 fibers, while each SMG plateau contains 12 product records.

### Heterogeneous 36-Record Interface

Each transported 8-fiber block contains exactly four quotient-antipodal pair carriers. Combining the eight fibers and four pairs in each block gives:

```text
3 x (8 fibers + 4 pair carriers) = 36 records
```

This supports a set-level witness to SMG's three copies of `8+3+1`. The witness assigns the eight fibers to the size-8 subset and partitions the four pair carriers into selected subsets of sizes 3 and 1.

The witness is not intrinsic:

- fibers and pair carriers are different carrier ranks;
- each pair contains fibers that already occur as separate records;
- the stabilizer of each 8-fiber block is transitive on its four contained pair carriers;
- no pair is invariantly distinguished as the size-1 member;
- selecting `3+1` therefore breaks verified symmetry;
- ordering the three transported blocks also requires an external choice.

The explicit witness in `artifacts/interface_map.json` uses lexicographic choices solely to make the test reproducible. Lexicographic determinism is not intrinsic canonicity.

## Incidence Comparison

The transported object has executable relations for adjacency, containment, overlap, attachment, and boundary incidence. These include fiber adjacency, bridge endpoints, pair containment, residual-star attachment, facet incidence, and lifted-cycle membership.

The current SMG module does not instantiate the adjacency graph or sector map that it references. Therefore:

- no graph homomorphism or graph isomorphism can be tested;
- no containment-preserving interface can be tested;
- no overlap or attachment relation can be compared;
- no boundary-incidence correspondence can be verified.

This is an unresolved interface caused by absent comparison data, not evidence that the incidence structures agree or disagree.

## Symmetry Comparison

The transported object supplies explicit permutations, invariant subsets, orbit decompositions, stabilizers, and canonical representatives. SMG supplies none of those structures as executable data.

The available evidence does establish one negative result: the proposed `3+1` selection within each four-pair set is incompatible with the transported block stabilizer, which is transitive on all four pairs. Thus the selected `3+1` split cannot be transported as an invariant partition under the verified action.

No SMG automorphism action is available against which the order-96 or order-576 transported actions could be compared.

## Partition Comparison

Two numerical similarities occur:

- 12 transported antipodal pair carriers and 12 SMG base indices;
- three transported 8-fiber blocks and three SMG plateaus.

Neither yields an exact partition correspondence. The transported 12-carrier action has no invariant `8+3+1` block system, and the transported three-block system partitions 24 fibers rather than 36 homogeneous product records.

The heterogeneous construction reproduces the numerical shape `3 x (8+3+1)` only after mixing carriers of two ranks and choosing a non-invariant singleton in each four-pair set. It is therefore a reproducible projection, not a recovered common block system.

## Information Preservation

| Interface | Preserved | Discarded | No counterpart or unresolved |
|---|---|---|---|
| `I_base12` | Count; witness identity | Pair containment; quotient separation; order-96 action; antipodal origin | SMG `8+3+1` ownership has no invariant pair-carrier counterpart |
| `I_plateau3` | Three-block count; membership under witness | Intrinsic lack of ordering; fiber adjacency | SMG's 12-record plateau population |
| `I_heterogeneous36` | Total count 36; three `8+4` groups | Carrier type; pair containment; all incidence and symmetry | Canonical `3+1` split among each block's four pairs |
| `I_adjacency` | Nothing verified | Nothing inferred | Explicit SMG graph payload absent |
| `I_symmetry` | Nothing verified | Nothing inferred | SMG permutations, orbits, and stabilizers absent |

The complete row-level representation is in `artifacts/preservation_table.json`.

## Unmatched Structures

Transported structures with no supplied SMG counterpart include:

- dodecahedral fiber graphs;
- bridge matching edges and lifted nine-cycles;
- residual stars and associated octahedral facets;
- fiber-star incidence;
- invariant fiber block systems;
- explicit order-96 and order-576 actions;
- target vertex and edge orbit decompositions.

SMG structures with no verified transported counterpart include:

- the canonical `8+3+1` partition on one common 12-element base set;
- homogeneous Cartesian-product mode carriers;
- ordered plateau structure;
- supplied boundary records and continuous-form records.

The sector map and adjacency graph are not classified as unmatched because their concrete payloads were not supplied. They remain unresolved.

## Rejected Forced Identifications

The executable comparison rejects the following as unsupported:

- identifying 24 fibers directly with 12 base indices;
- reducing 96 bridges to 36 records by cardinality alone;
- identifying residual stars with base or product records without an incidence map;
- treating an arbitrary `8+3+1` split of the transitive 12-pair carrier set as intrinsic;
- treating the heterogeneous 36-record witness as an isomorphism after its discarded relations are ignored.

## Negative Results

- No exact full-object correspondence was found.
- No invariant transported `8+3+1` partition was found on the 12 pair carriers.
- No canonical `3+1` split was found within the four pairs belonging to an 8-fiber block.
- No adjacency, containment, overlap, attachment, or boundary map could be verified against SMG.
- No symmetry-action correspondence could be constructed.
- Neither object was shown to refine, quotient, or extend the other.

## Recommended Future Investigations

Future comparison becomes executable if SMG supplies, without changing its current representation:

- the concrete vertex and edge payload of its imported adjacency graph;
- the concrete sector map;
- an explicit statement of the carrier assigned to each base index;
- any intended containment or overlap relations among its 36 records;
- explicit permutation generators, orbits, or stabilizers;
- a declaration of whether the `8+3+1` partition is required to be symmetry-invariant.

Those additions would permit new interface tests. They would not retroactively convert the current partial witnesses into exact correspondences.

## Executable Verification

Phase 6 artifacts are generated by:

```powershell
& 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe' -B -m src.phase6_verify
```

The complete test suite is run by:

```powershell
& 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe' -B -m pytest -q -p no:cacheprovider
```

Result: `31 passed`.

## Deliverables

- `REPORT_PHASE6.md`
- `artifacts/interface_map.json`
- `artifacts/preservation_table.json`
- `artifacts/unmatched_structures.json`

Phase 6 stops here. No SMG comparison target or transported-object input was altered.
