# Phase 3A Inscribed 24-Cell Validity Predicate

## Scope

This predicate uses only the validated 600-cell adjacency graph. It does not use coordinates, the Lisi mapping, CPT structure, triality, SMG, or particle labels.

## Ambient Relations

Let `G` be the normalized undirected 600-cell edge graph on source vertex IDs `1..120`. Let `d_G(u,v)` be graph distance in `G`.

The ambient antipode of `u` is the unique vertex `a(u)` satisfying `d_G(u,a(u)) = 5`. The supplied graph must establish uniqueness for every vertex, and the resulting map must be a fixed-point-free involution.

Define the ambient second-neighbor graph `G2` on the same vertices by:

```text
u ~G2 v iff d_G(u,v) = 2
```

## Abstract 24-Cell Graph

The comparison graph `Q24` is generated without stored geometric coordinates. Its vertices are signed two-element subsets:

```text
(i, j, si, sj)
where 0 <= i < j < 4 and si, sj are in {-1, +1}
```

Two vertices are adjacent when their formal signed basis sums have coefficient inner product `1`. This is a combinatorial construction of the 24-cell one-skeleton.

`Q24` has the following independently checked invariants:

- 24 vertices;
- 96 edges;
- degree 8 at every vertex;
- connected;
- diameter 3;
- distance distribution `1, 8, 14, 1` from every vertex;
- exactly one distance-3 antipode per vertex;
- 3 common neighbors for every adjacent pair;
- for nonadjacent pairs, common-neighbor multiplicities distributed as 96 pairs with 1, 72 pairs with 4, and 12 antipodal pairs with 0.

## Candidate Predicate

A subset `S` of vertices of `G` is accepted as an inscribed 24-cell if and only if all of the following hold:

1. `|S| = 24`.
2. `S` is independent in `G`; no pair in `S` is a 600-cell edge.
3. `S` is closed under the ambient antipode map `a`.
4. The induced graph `G2[S]` has 96 edges, is connected, and is 8-regular.
5. `G2[S]` is graph-isomorphic to `Q24`.
6. Under `G2[S]`, each ambient antipodal pair in `S` is the unique distance-3 pair for its vertices.

Vertex count alone, maximal independence alone, or degree alone is insufficient for acceptance.

## Exhaustive Search Contract

The search collapses the 120 vertices into the 60 antipodal pairs recovered from `G`. It constructs a compatibility graph whose nodes are antipodal pairs and whose edges join two pairs exactly when no 600-cell edge runs between their members.

```text
12-clique in antipodal-pair compatibility graph
    <=> 24 vertices satisfying size, independence, and antipodal closure
```

All maximal compatibility cliques are enumerated. Every 12-node subset of every maximal clique of size at least 12 is evaluated against the full candidate predicate above. This remains exhaustive even if the recovered maximum clique size exceeds 12. No expected candidate count or maximum clique size is supplied to the search. Search results are deduplicated and sorted lexicographically by source vertex IDs before canonical IDs are assigned, making IDs independent of discovery order.
