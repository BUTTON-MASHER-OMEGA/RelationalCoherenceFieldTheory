# Phase 1-2 Geometry and Dualization Report

## Scope

This report covers only:

1. normalization and validation of the supplied 600-cell and 120-cell artifacts;
2. independent reconstruction and verification of the 600-cell tetrahedral-cell dual.

No 24-cell detection, Lisi embedding, or SMG comparison was performed.

## Result

The supplied 600-cell and 120-cell adjacency graphs pass strict combinatorial validation. Independent tetrahedral-cell enumeration recovers 600 cells from the 600-cell graph. Dualizing their triangular-face incidence produces a graph isomorphic to the supplied 120-cell adjacency.

The supplied 120-cell coordinate table does not pass coordinate-to-adjacency alignment validation. It remains usable as a parseable source artifact, but not as an authoritative coordinate realization indexed by the supplied adjacency IDs.

## Phase 1: Normalized Geometry

### 600-Cell

- Source IDs: contiguous one-based IDs `1..120`
- Internal IDs: stable zero-based IDs `0..119`
- Vertices: 120
- Edges: 720
- Degree: 12 at every vertex
- Symmetry: every adjacency entry has its reverse in the source file
- Connectivity: connected
- Coordinates: none supplied

The source row order is non-sequential. Parsing uses explicit row IDs rather than file position, so this does not alter normalized indexing.

### 120-Cell Adjacency

- Source IDs: contiguous one-based IDs `1..600`
- Internal IDs: stable zero-based IDs `0..599`
- Vertices: 600
- Edges: 1,200
- Degree: 4 at every vertex
- Symmetry: every adjacency entry has its reverse in the source file
- Connectivity: connected

### 120-Cell Coordinate Inconsistencies

All 600 rows parse as four-dimensional coordinates with IDs `1..600`, but the table is not consistently aligned with the adjacency:

- Norm range: `1.4976708593419146` to `1.4977320954036784`
- Unique coordinate keys at eight decimals: 597 of 600
- Duplicate coordinate ID groups: `(326, 327)`, `(551, 552)`, `(575, 578)`
- Dominant adjacency-edge squared-distance class: `0.164`, containing 1,188 of 1,200 edges
- Outlier squared-distance classes: `0.000` (1), `0.428` (3), `1.978` (3), `3.365` (1), `5.179` (3), and `6.729` (1)
- Zero-length adjacency edge: `(326, 327)`
- Rounded antipode lookup: 595 vertices matched and IDs `27`, `231`, `252`, `278`, and `531` did not

The 12 outlier edges are:

```text
(202, 552)  3.3645509823152615
(222, 552)  1.9782797387148738
(274, 552)  1.9782797563970023
(297, 578)  6.7291019670452700
(326, 327)  0.0000000000000000
(327, 328)  0.4283813832140292
(327, 402)  0.4283813739329622
(327, 404)  0.4283813739329622
(546, 578)  5.1792035990505100
(552, 572)  1.9782785927164845
(556, 578)  5.1792035993154550
(558, 578)  5.1792036009478770
```

These measurements identify duplicate, corrupted, or misindexed coordinate rows as plausible explanations, but do not prove which explanation is correct. No coordinate values or reference artifacts were repaired.

## Phase 2: Independent Dual Verification

The supplied implementation finds maximal 4-cliques and joins two cells when they share three vertices. The independent verifier instead enumerates tetrahedra through edge common-neighbor intersections, validates every six-edge `K4`, rejects any non-maximal result, and builds dual edges through explicit triangular-face incidence.

Results:

- Independent tetrahedral cells: 600
- Equality with the supplied implementation's maximal 4-clique cell set: exact
- Distinct triangular faces: 1,200
- Tetrahedra incident to each triangular face: exactly 2
- Generated dual vertices: 600
- Generated dual edges: 1,200
- Generated dual degree: 4 at every vertex
- Generated dual connectivity: connected
- Isomorphism to supplied 120-cell adjacency: proven by a bijective VF2++ witness
- Mapped generated edges: 1,200
- Exact equality of mapped and supplied edge sets: yes

The canonical generated dual ID is the zero-based position of the lexicographically sorted source tetrahedron. The retained incidence record is:

```text
canonical generated dual ID
    -> supplied 120-cell source vertex ID
    -> four supplied 600-cell source vertex IDs
```

The generated-to-supplied isomorphism is a representative witness, not an intrinsic canonical labeling of the supplied 120-cell. Every other valid witness differs by postcomposition with an automorphism of the supplied 120-cell graph. The tetrahedron-to-generated-dual incidence is canonical under the declared source IDs; the final supplied 120-cell ID assignment is automorphism-relative.

## Reproducibility

The complete 600-record incidence map, input hashes, coordinate audit, and edge-set certificate are stored in `artifacts/phase12_dual_incidence.json`.

Input SHA-256 values:

```text
600cell_adjacency.txt  da389364a7bf1c087e58d0cef9b45bc2180eb53ae80101434de3cde2094af1ac
120cell_adjacency.txt  699318ee54bfb8ebecce242fab927ff5c196a0ef0de950e3d73cf745d3f42293
120cell_vertices.txt   c9f2c8d18df2b33ed9fc3f0b5284274a36a619a0adf6e1b8660b2ab8ea0682b8
```

Verification command:

```powershell
& 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe' -B -m pytest -q -p no:cacheprovider
```

Result: `5 passed`.

## Stop Condition

Phase 2 is complete under the scope requested in this run. Work stopped before 24-cell detection, Lisi embedding, and SMG comparison.
