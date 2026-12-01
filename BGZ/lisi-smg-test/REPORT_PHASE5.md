# Phase 5 Intrinsic Transported-Object Analysis

## Scope

The transported structure was analyzed as a provenance-hidden mathematical object. The admissible data were:

- a 600-vertex regular target graph;
- a distinguished partition of 480 vertices into 24 fibers of size 20;
- 120 residual vertices;
- cross-fiber bridge edges;
- a verified order-96 automorphism action.

No external semantic labels or interpretive assumptions were used. Machine-readable outputs use generic fiber, bridge, star, orbit, cycle, and generator IDs.

## Complete Fiber Graph

The union of the 24 fibers induces a graph with:

- 480 vertices;
- 816 edges;
- degree distribution `{3: 288, 4: 192}`;
- connectedness;
- diameter 16;
- girth 5;
- vertex connectivity 3;
- edge connectivity 3;
- cycle rank 337;
- no triangles or cliques larger than edges.

Every fiber is an induced dodecahedral graph with 20 vertices, 30 edges, and degree 3. Fibers are pairwise disjoint.

Exactly 96 target edges cross between fibers. Contracting fibers gives a 24-vertex, 96-edge, degree-8 quotient isomorphic to the 24-cell graph. Fiber pairs fall into four intrinsic separation classes:

| Quotient distance | Minimum full-fiber distance | Bridge count | Pair count |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 96 |
| 2 | 5 | 0 | 72 |
| 2 | 7 | 0 | 96 |
| 3 | 12 | 0 | 12 |

The distance-3 class is the quotient antipodal pairing. The two distance-2 classes remain distinguishable in the complete fiber graph.

## Bridge Structure

The bridge-only graph is not connected and contains no cycles. It is a perfect matching of 96 disjoint `K2` components on 192 endpoints.

Under the verified order-96 action:

- all bridges form one orbit of size 96;
- the action on bridges is regular;
- the two bridge endpoints belong to two distinct 96-vertex target orbits;
- one bridge is sufficient as an orbit generator for the entire bridge set.

Bridge edges are not cut edges of the complete fiber graph. Removing a bridge leaves its endpoints connected. Every bridge lies on exactly three shortest bridge-containing cycles, each of length 9.

The quotient contains 96 triangles. Every quotient triangle lifts canonically to one induced 9-cycle consisting of:

- three bridge edges;
- one unique length-2 internal path in each of its three fibers.

Thus there are exactly 96 canonical lifted 9-cycles. They split into three verified-action orbits of size 32. Each bridge occurs in three lifted cycles.

## Intrinsic Polyhedral Motifs

Algorithmic isomorphism tests recover:

- 24 induced dodecahedral fibers;
- 288 internal pentagons, 12 per fiber;
- 96 quotient triangles;
- 96 induced lifted 9-cycles;
- 24 induced octahedral subgraphs in the quotient;
- 24 residual `K1,4` stars.

The internal pentagons split into three verified-action orbits of 96. The quotient triangles split into three orbits of 32. The quotient octahedra split into three orbits of 8.

Under the full fiber-partition-preserving automorphism group, each corresponding three-way split merges into one orbit.

## Residual Stars and Facets

Each residual star has one center, four leaves, and 12 boundary edges into the fiber union. It attaches to exactly six fibers, with two boundary edges to each fiber.

For every star, its six attached fibers induce an octahedral quotient subgraph. Conversely, every induced quotient octahedron occurs as the attachment set of exactly one residual star.

This establishes a canonical bijection:

```text
24 residual K1,4 stars <-> 24 quotient octahedral facets
```

The resulting fiber-facet incidence graph has:

- 48 vertices, comprising 24 fibers and 24 stars;
- 144 incidence edges;
- degree 6 everywhere;
- connectedness;
- diameter 4;
- girth 4.

Every quotient bridge belongs to exactly three octahedral facets. The residual stars therefore organize the bridges into 24 overlapping twelve-bridge facet sets.

## Intrinsic Partitions

The verified action on the 24 fibers is transitive but imprimitive. Exhaustive intermediate-stabilizer analysis recovers five nontrivial invariant block systems:

- one partition into 12 blocks of size 2;
- three distinct partitions into 6 blocks of size 4;
- one partition into 3 blocks of size 8.

Every block in all five systems is independent in the quotient graph. The size-2 system agrees with quotient antipodal pairs.

No invariant partition into eight blocks of size 3 is recovered. The three size-4 systems are equally valid; none is selected as preferred.

## Automorphism Action

### Verified Action

The verified group has order 96 and acts faithfully on both fibers and target vertices.

Its principal object orbits are:

- fibers: one orbit of 24;
- bridges: one orbit of 96;
- residual stars: three orbits of 8;
- quotient triangles: three orbits of 32;
- quotient octahedra: three orbits of 8;
- internal pentagons: three orbits of 96.

The 600 target vertices split into eleven verified-action orbits:

- five orbits of size 96 within the fiber union;
- three residual leaf orbits of size 32;
- three residual center orbits of size 8.

The target graph's 1,200 edges split into 16 verified-action orbits: ten of size 96, three of size 48, and three of size 32.

The two bridge-endpoint orbits account for 192 fiber vertices. The remaining three 96-vertex fiber orbits account for the 288 internal-only vertices. Each of those three internal orbits associates with one residual leaf orbit and one residual center orbit through boundary and star edges.

### Full Fiber-Preserving Symmetry

Exhaustive lifting of all 1,152 quotient automorphisms shows that 576 lift to automorphisms of the complete target graph preserving the fiber partition. The kernel on fibers is trivial, so the full fiber-partition-preserving automorphism group has order 576.

The verified group is an index-6 subgroup.

Under the full group:

- all 24 fibers remain one orbit;
- all 96 bridges remain one orbit;
- all 24 residual stars become one orbit;
- target vertices form four orbits of sizes 192, 288, 96, and 24.

Therefore the three-way motif and residual-family splits are properties of the distinguished order-96 action, not of the underlying fiber-partitioned graph alone.

## Minimal Generators

The verified group is not cyclic. Exhaustive testing of every unordered pair of its 96 elements finds no generating pair.

The minimum generator count is 3. A deterministic source-ID-relative representative has element orders `2`, `2`, and `6` and generates all 96 elements.

Element-order distribution:

- order 1: 1 element;
- order 2: 19 elements;
- order 3: 32 elements;
- order 4: 12 elements;
- order 6: 32 elements.

Orbit-generation requirements are:

- one fiber representative;
- one bridge representative;
- three residual-star representatives under the verified action;
- three quotient-triangle representatives;
- three quotient-octahedron representatives.

## Canonicalization

The artifacts assign deterministic IDs by lexicographically sorting supplied target IDs and complete vertex sets. This removes search-order dependence.

It does not produce an automorphism-invariant preferred fiber or bridge:

- the full group is transitive on fibers;
- the full group is transitive on bridges;
- the full group is transitive on residual stars;
- the verified group is transitive on fibers and bridges.

Canonical representatives in the artifacts are therefore label-relative representatives of symmetry orbits, not intrinsically distinguished objects. The intrinsic canonical data are the orbit partitions, incidence structures, block systems, and isomorphism classes.

## Negative Results and Ambiguities

- The bridge-only graph has no larger connected components or cycles beyond its 96 matching edges.
- The complete fiber graph has no triangles or higher cliques.
- No unique fiber, bridge, star, facet, or minimal-generator representative is intrinsically preferred.
- No generating set of size one or two exists for the verified action.
- No invariant eight-by-three fiber block system exists under the verified action.
- The three size-4 block systems are not canonically ordered.
- The three verified star/facet/cycle families merge under the full order-576 symmetry and are not absolute decompositions of the underlying fiber-partitioned graph.
- Canonicalization is conditional on treating the supplied fiber partition as part of the mathematical object. Erasing that partition defines a different canonicalization problem not tested here.

## Verification

Machine-readable artifacts:

- `artifacts/fiber_graph.json`
- `artifacts/bridge_graph.json`
- `artifacts/fiber_orbits.json`
- `artifacts/intrinsic_partitions.json`
- `artifacts/minimal_generators.json`

Executable result: `26 passed`.

Phase 5 stops here. No external comparison or interpretation was performed.
