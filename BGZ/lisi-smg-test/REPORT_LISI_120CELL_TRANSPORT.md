# Enriched Lisi Structure Transport to the 120-Cell

## Scope

This report composes the existing enriched Lisi embedding through:

```text
Lisi state
-> recovered C00 source vertex
-> incident 600-cell tetrahedra
-> verified dual vertices
-> supplied 120-cell source IDs
```

It characterizes the resulting finite structure without assigning physical interpretation. The existing Lisi embedding, Phase 3A incidence artifact, and Phase 1-2 dual witness were validated against regenerated data before composition.

## Why a Lift Is Required

The verified dual map does not accept 600-cell vertices. Its domain consists of the 600 tetrahedral cells of the 600-cell.

Each Lisi state is carried by one vertex of `C00`. That vertex is incident to 20 tetrahedra. Therefore the only complete incidence transport is set-valued:

```text
one Lisi state
-> one C00 vertex
-> 20 incident tetrahedra
-> 20 vertices of the supplied 120-cell
```

Selecting one tetrahedron or one target vertex would discard 19 valid incidences and is not structurally justified.

Because `C00` is independent in the 600-cell edge graph, no tetrahedron contains two `C00` vertices. The 24 lifted sets are therefore pairwise disjoint.

## Induced Target Fibers

The transport produces 24 labeled fibers of 20 target vertices each:

- labeled target vertices: 480;
- residual target vertices: 120;
- vertices per fiber: 20;
- internal edges per fiber: 30;
- internal degree: 3 at every fiber vertex;
- fiber graph: exactly the dodecahedral graph.

Each fiber has eight distinct external bridge endpoints and twelve internal-only vertices. Every external endpoint has one cross-fiber edge.

The induced graph on all 480 labeled target vertices has:

- 816 edges;
- 720 within-fiber edges;
- 96 cross-fiber bridge edges;
- 192 vertices of induced degree 4;
- 288 vertices of induced degree 3.

## Exact Quotient Recovery

Contracting each 20-vertex fiber to its Lisi state produces a quotient graph with:

- 24 vertices;
- 96 edges;
- degree 8 everywhere;
- exact edge equality with the Lisi 24-cell weight graph.

Every Lisi weight-graph edge corresponds to exactly one target bridge edge between the associated fibers. No target bridge occurs between nonadjacent Lisi states.

Thus the 24-cell weight graph is preserved exactly after fiber contraction. It is not preserved as a 24-vertex induced subgraph of the 120-cell because its carriers have changed.

## Structure Classification

### Preserved Exactly at Fiber or Quotient Level

- The 24 state identities are preserved as IDs of 24 disjoint fibers.
- Every exact rational weight remains attached to its corresponding fiber.
- The 24-cell weight adjacency is exactly recovered by the fiber quotient.
- The three eight-fiber partitions are preserved.
- The twelve antipodal state pairs become twelve antipodal fiber pairs.
- The eight triality orbits remain eight ordered three-fiber orbits.
- Composition of the named `C`, `P`, `T`, and `t` actions remains an order-96 permutation group.

### Requires Vertex-to-Tetrahedron Lifting

- Every state must lift from one source vertex to its complete 20-tetrahedron incidence set.
- Every weight must label a fiber rather than one target vertex.
- Every state action must first extend to an ambient 600-cell automorphism so that it can act on tetrahedra.
- Every state relation must be evaluated between fibers or in the fiber quotient.

### Necessarily Changes Carrier

| Source structure | Target carrier |
|---|---|
| One state on one 600-cell vertex | One 20-vertex dodecahedral fiber |
| One numerical weight | One exact fiber-level label |
| One weight-graph edge | One quotient edge represented by one target bridge edge |
| One state permutation | One 600-vertex automorphism of the supplied 120-cell |
| One antipodal state pair | Two paired fibers plus the induced target antipode automorphism |

There is no incidence-preserving one-state-to-one-target-vertex map.

## CPT Cube Relations

Each generation still forms an eight-fiber cube under its named `C`, `P`, and `T` generator relations. These 36 generator relations are not weight-graph edges and therefore do not produce target bridge edges.

The cube structure survives as an explicit relation layer on the fibers. It would be lost if only the bare target adjacency were retained.

All named generation-specific `C`, `P`, and `T` permutations extend uniquely from `C00` to ambient 600-cell automorphisms. Through tetrahedral duality they become verified automorphisms of all 600 target vertices.

## Triality

The order-three `t` action extends uniquely to the ambient 600-cell and induces a verified 120-cell automorphism.

Its eight three-fiber orbits have two quotient relation types:

- six orbits have all three pairs joined by quotient edges and target bridges;
- two orbits have all three pairs at quotient distance 2 and no target bridges.

Therefore triality is preserved as a named automorphism and ordered orbit structure. It cannot be reconstructed merely by declaring all triality-related fibers adjacent.

## Antipodes

The source negative-weight involution agrees with the recovered `C00` antipodes. Its ambient extension induces an involution on the supplied 120-cell.

For every target vertex, the induced image is its unique farthest graph vertex. The supplied 120-cell graph has diameter 15. Thus antipodality survives both as a fiber pairing and as an intrinsic target-graph antipode map.

## Action Group on the Target

The projective state permutations generated by `C1`, `P1`, `T1`, and `t` have order 96. Their induced permutations on all 600 target vertices also have order 96.

The pointwise stabilizer of all 24 `C00` vertices in the ambient 600-cell graph has order 1. Consequently, each tested state action has a unique ambient extension once its action on `C00` is fixed.

The target action has eleven vertex orbits:

- five incident orbits of size 96, covering all 480 labeled target vertices;
- three residual orbits of size 32;
- three residual orbits of size 8.

These are structural orbit measurements only.

## Residual Target Structure

The 120 target vertices not incident to any labeled `C00` vertex are invariant under the induced order-96 action. Their induced graph has:

- 120 vertices;
- 96 edges;
- degree distribution `{4: 24, 1: 96}`;
- 24 connected components;
- exact decomposition into 24 disjoint `K1,4` stars.

No interpretation is assigned to this residual structure.

## What Bare Target Adjacency Does Not Retain

The following remain explicit metadata or relation layers and are not recoverable solely from unlabeled 120-cell adjacency:

- numerical weight coordinates;
- state and generation names;
- the selected 24-fiber partition;
- CPT cube generator labels;
- the name and orientation of the triality generator;
- the representative source-ID assignment chosen by the dual isomorphism witness.

The stored dual isomorphism is a representative witness. Replacing it with another valid witness conjugates the complete transported structure by a 120-cell graph automorphism; it does not change the quotient or preservation results.

## Verdict

The enriched Lisi structure transports without relational loss when represented as 24 explicit dodecahedral fibers, their bridge-edge quotient, exact labels, and induced automorphisms.

It does not transport as 24 singleton target vertices. The vertex-to-tetrahedron lift and resulting carrier change are mathematically necessary.

## Evidence

The complete fibers, tetrahedral incidence, target IDs, 96 bridge edges, residual vertices, named 600-vertex automorphisms, group orbits, and preservation classifications are stored in:

```text
artifacts/lisi_120cell_transport.json
```

Executable verification result: `21 passed`.
