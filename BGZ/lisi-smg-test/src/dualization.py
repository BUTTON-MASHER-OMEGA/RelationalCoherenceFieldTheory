"""Independent tetrahedral-cell dualization and isomorphism verification."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

import networkx as nx

from .geometry_loader import NormalizedGraph


Tetrahedron = tuple[int, int, int, int]
TriangularFace = tuple[int, int, int]


@dataclass(frozen=True)
class DualizationResult:
    """Canonical cell list, face incidence, and its cell-dual graph."""

    tetrahedra: tuple[Tetrahedron, ...]
    face_to_cells: dict[TriangularFace, tuple[int, int]]
    graph: nx.Graph


@dataclass(frozen=True)
class IsomorphismCertificate:
    """A checked witness from canonical dual IDs to supplied source IDs."""

    dual_to_reference_source_id: tuple[int, ...]
    mapped_edge_count: int
    exact_edge_set_match: bool
    witness_equivalence: str


def enumerate_tetrahedral_cells(source: NormalizedGraph) -> tuple[Tetrahedron, ...]:
    """Enumerate K4 cells by edge-neighborhood intersection, without clique APIs."""

    neighbors = {
        source.internal_to_source[node]: {
            source.internal_to_source[neighbor]
            for neighbor in source.graph.neighbors(node)
        }
        for node in source.graph.nodes
    }
    cells: set[Tetrahedron] = set()

    for u, v in sorted(source.source_edges()):
        common = sorted(vertex for vertex in neighbors[u] & neighbors[v] if vertex > v)
        for w, x in combinations(common, 2):
            if x in neighbors[w]:
                cells.add((u, v, w, x))

    for cell in cells:
        if any(v not in neighbors[u] for u, v in combinations(cell, 2)):
            raise ValueError(f"invalid tetrahedral clique: {cell}")
        common_neighbors = set.intersection(*(neighbors[vertex] for vertex in cell))
        if common_neighbors - set(cell):
            raise ValueError(f"non-maximal tetrahedral clique: {cell}")

    return tuple(sorted(cells))


def build_cell_dual(tetrahedra: tuple[Tetrahedron, ...]) -> DualizationResult:
    """Create one dual vertex per tetrahedron and one edge per shared face."""

    face_incidence: dict[TriangularFace, list[int]] = defaultdict(list)
    for cell_id, tetrahedron in enumerate(tetrahedra):
        for face in combinations(tetrahedron, 3):
            face_incidence[face].append(cell_id)

    invalid_faces = {
        face: tuple(cell_ids)
        for face, cell_ids in face_incidence.items()
        if len(cell_ids) != 2
    }
    if invalid_faces:
        sample = next(iter(invalid_faces.items()))
        raise ValueError(f"triangular face incidence is not two: {sample}")

    graph = nx.Graph(name="independent 600-cell tetrahedral dual")
    graph.add_nodes_from(range(len(tetrahedra)))
    for cell_id, tetrahedron in enumerate(tetrahedra):
        graph.nodes[cell_id]["tetrahedron_600_source_ids"] = tetrahedron
    for cell_ids in face_incidence.values():
        graph.add_edge(*cell_ids)

    return DualizationResult(
        tetrahedra=tetrahedra,
        face_to_cells={
            face: (cell_ids[0], cell_ids[1])
            for face, cell_ids in sorted(face_incidence.items())
        },
        graph=graph,
    )


def prove_isomorphism(
    dual: DualizationResult, reference: NormalizedGraph
) -> IsomorphismCertificate:
    """Find and independently check a VF2++ graph-isomorphism witness."""

    internal_mapping = nx.vf2pp_isomorphism(dual.graph, reference.graph)
    if internal_mapping is None:
        raise ValueError("generated cell dual is not isomorphic to supplied 120-cell")
    if set(internal_mapping) != set(dual.graph.nodes):
        raise ValueError("isomorphism witness does not cover every generated dual vertex")
    if len(set(internal_mapping.values())) != reference.graph.number_of_nodes():
        raise ValueError("isomorphism witness is not bijective")

    source_mapping = tuple(
        reference.internal_to_source[internal_mapping[cell_id]]
        for cell_id in range(dual.graph.number_of_nodes())
    )
    mapped_edges = {
        tuple(sorted((source_mapping[u], source_mapping[v])))
        for u, v in dual.graph.edges
    }
    reference_edges = reference.source_edges()
    if mapped_edges != reference_edges:
        raise ValueError("isomorphism witness fails exact mapped-edge equality")

    return IsomorphismCertificate(
        dual_to_reference_source_id=source_mapping,
        mapped_edge_count=len(mapped_edges),
        exact_edge_set_match=True,
        witness_equivalence=(
            "Representative witness only; every other valid witness is obtained by "
            "postcomposition with an automorphism of the supplied 120-cell graph."
        ),
    )
