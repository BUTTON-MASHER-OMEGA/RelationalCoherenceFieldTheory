"""Generate the graph-only Phase 3A artifacts."""

from __future__ import annotations

from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from .dualization import build_cell_dual, enumerate_tetrahedral_cells
from .geometry_loader import load_adjacency, validate_regular_graph
from .phase3a_geometry import (
    analyze_relations,
    build_abstract_24cell_graph,
    classify_ambient_embedding_orbits,
    graph_invariants,
    partition_families,
    recover_inscribed_24cells,
    relation_symmetry_summary,
)


ROOT = Path(__file__).resolve().parents[1]
GEOMETRY = ROOT / "reference_geometry"
ARTIFACTS = ROOT / "artifacts"


def _cell_name(cell_id: int) -> str:
    return f"C{cell_id:02d}"


def build_artifacts() -> tuple[dict[str, object], dict[str, object], dict[str, object]]:
    source = load_adjacency(GEOMETRY / "600cell_adjacency.txt", name="supplied 600-cell")
    validate_regular_graph(source, expected_nodes=120, expected_edges=720, expected_degree=12)
    search = recover_inscribed_24cells(source)
    template = build_abstract_24cell_graph()

    cell_records: list[dict[str, object]] = []
    for cell_id, vertices in enumerate(search.cells):
        induced = search.distance_two_graph.subgraph(vertices).copy()
        cell_records.append(
            {
                "canonical_id": _cell_name(cell_id),
                "canonical_index": cell_id,
                "canonical_key": list(vertices),
                "member_600cell_source_ids": list(vertices),
                "induced_600cell_edge_adjacency": {
                    str(vertex): [] for vertex in vertices
                },
                "induced_distance_two_adjacency": {
                    str(vertex): sorted(induced.neighbors(vertex)) for vertex in vertices
                },
                "invariants": graph_invariants(induced),
                "antipodal_pairs": [
                    [vertex, search.antipodes[vertex]]
                    for vertex in vertices
                    if vertex < search.antipodes[vertex]
                ],
                "symmetry": {
                    "abstract_24cell_graph_automorphism_group_order": 1152,
                    "ambient_embedding_orbit": 0,
                },
            }
        )

    template_automorphisms = sum(
        1 for _ in nx.isomorphism.GraphMatcher(template, template).isomorphisms_iter()
    )
    cells_artifact = {
        "schema": "lisi-smg-test.inscribed-24cells.v1",
        "scope": "graph-only Phase 3A",
        "input_600cell_adjacency_sha256": source.source_sha256,
        "coordinate_artifacts_used": False,
        "predicate_document": "PHASE3A_VALIDITY_PREDICATE.md",
        "search": {
            "ambient_antipodal_pairs": len(search.antipodes) // 2,
            "pair_compatibility_vertices": search.pair_compatibility_graph.number_of_nodes(),
            "pair_compatibility_edges": search.pair_compatibility_graph.number_of_edges(),
            "maximal_clique_size_distribution": search.maximal_clique_size_distribution,
            "candidates_before_full_predicate": search.candidates_before_full_predicate,
            "accepted_count": len(search.cells),
        },
        "abstract_24cell": {
            "invariants": graph_invariants(template),
            "automorphism_group_order": template_automorphisms,
        },
        "cells": cell_records,
    }

    disjoint_graph, relations, partitions = analyze_relations(search.cells)
    families = partition_families(partitions)
    overlap_histogram = dict(sorted(Counter(r["intersection_size"] for r in relations).items()))
    vertex_cell_incidence = Counter(vertex for cell in search.cells for vertex in cell)
    overlap_artifact = {
        "schema": "lisi-smg-test.24cell-overlap-graph.v1",
        "nodes": [_cell_name(cell_id) for cell_id in range(len(search.cells))],
        "complete_pair_relations": [
            {
                **relation,
                "left": _cell_name(int(relation["left"])),
                "right": _cell_name(int(relation["right"])),
            }
            for relation in relations
        ],
        "overlap_cardinality_histogram": overlap_histogram,
        "disjointness_adjacency": {
            _cell_name(cell_id): [
                _cell_name(neighbor) for neighbor in sorted(disjoint_graph.neighbors(cell_id))
            ]
            for cell_id in sorted(disjoint_graph)
        },
        "disjointness_invariants": graph_invariants(disjoint_graph),
        "source_vertex_cell_incidence_distribution": dict(
            sorted(Counter(vertex_cell_incidence.values()).items())
        ),
        "partitions": [
            {
                "partition_id": f"P{partition_id:02d}",
                "cells": [_cell_name(cell_id) for cell_id in partition],
                "covered_source_vertices": sorted(
                    set().union(*(set(search.cells[cell_id]) for cell_id in partition))
                ),
            }
            for partition_id, partition in enumerate(partitions)
        ],
        "partition_families": [
            [f"P{partition_id:02d}" for partition_id in family] for family in families
        ],
        "symmetry": relation_symmetry_summary(disjoint_graph),
        "ambient_embedding_orbits": classify_ambient_embedding_orbits(source, search.cells),
    }

    tetrahedra = enumerate_tetrahedral_cells(source)
    dual = build_cell_dual(tetrahedra)
    faces = tuple(sorted(dual.face_to_cells))
    incidence_records: list[dict[str, object]] = []
    tetrahedron_incidence_sets: list[set[int]] = []
    face_incidence_sets: list[set[int]] = []
    for cell_id, vertices in enumerate(search.cells):
        vertex_set = set(vertices)
        incident_tetrahedra = {
            tetrahedron_id
            for tetrahedron_id, tetrahedron in enumerate(tetrahedra)
            if vertex_set.intersection(tetrahedron)
        }
        incident_faces = {
            face_id for face_id, face in enumerate(faces) if vertex_set.intersection(face)
        }
        tetrahedron_incidence_sets.append(incident_tetrahedra)
        face_incidence_sets.append(incident_faces)
        nonincident_tetrahedra = set(range(len(tetrahedra))) - incident_tetrahedra
        residual_dual = dual.graph.subgraph(nonincident_tetrahedra).copy()
        residual_components = [
            residual_dual.subgraph(component).copy()
            for component in nx.connected_components(residual_dual)
        ]
        residual_is_24_stars = len(residual_components) == 24 and all(
            component.number_of_nodes() == 5
            and component.number_of_edges() == 4
            and sorted(dict(component.degree()).values()) == [1, 1, 1, 1, 4]
            for component in residual_components
        )
        incidence_records.append(
            {
                "24cell_id": _cell_name(cell_id),
                "vertices": list(vertices),
                "incident_tetrahedra": sorted(incident_tetrahedra),
                "nonincident_tetrahedra": sorted(nonincident_tetrahedra),
                "incident_triangular_faces": sorted(incident_faces),
                "nonincident_triangular_faces": sorted(set(range(len(faces))) - incident_faces),
                "incident_dual_vertices": sorted(incident_tetrahedra),
                "nonincident_dual_vertices": sorted(nonincident_tetrahedra),
                "nonincident_dual_induced_structure": {
                    "vertices": residual_dual.number_of_nodes(),
                    "edges": residual_dual.number_of_edges(),
                    "degree_distribution": dict(
                        sorted(Counter(dict(residual_dual.degree()).values()).items())
                    ),
                    "connected_components": len(residual_components),
                    "component_size_distribution": dict(
                        sorted(Counter(c.number_of_nodes() for c in residual_components).items())
                    ),
                    "is_24_disjoint_K1_4_stars": residual_is_24_stars,
                },
            }
        )

    tetra_to_cells = {
        str(tetrahedron_id): [
            _cell_name(cell_id)
            for cell_id, vertices in enumerate(search.cells)
            if set(vertices).intersection(tetrahedron)
        ]
        for tetrahedron_id, tetrahedron in enumerate(tetrahedra)
    }
    incidence_artifact = {
        "schema": "lisi-smg-test.24cell-incidence.v1",
        "definitions": {
            "incident_tetrahedron": "a source tetrahedron containing at least one 24-cell vertex",
            "incident_triangular_face": "a source triangular face containing at least one 24-cell vertex",
            "incident_dual_vertex": "the dual vertex corresponding to an incident source tetrahedron",
        },
        "tetrahedron_catalog": [
            {"tetrahedron_id": index, "source_vertices": list(tetrahedron)}
            for index, tetrahedron in enumerate(tetrahedra)
        ],
        "triangular_face_catalog": [
            {"face_id": index, "source_vertices": list(face)}
            for index, face in enumerate(faces)
        ],
        "24cell_incidence": incidence_records,
        "pair_incidence_statistics": [
            {
                "left_24cell_id": _cell_name(left),
                "right_24cell_id": _cell_name(right),
                "vertex_intersection": len(set(search.cells[left]) & set(search.cells[right])),
                "incident_tetrahedron_intersection": len(
                    tetrahedron_incidence_sets[left] & tetrahedron_incidence_sets[right]
                ),
                "incident_face_intersection": len(
                    face_incidence_sets[left] & face_incidence_sets[right]
                ),
                "nonincident_tetrahedron_intersection": len(
                    (set(range(len(tetrahedra))) - tetrahedron_incidence_sets[left])
                    & (set(range(len(tetrahedra))) - tetrahedron_incidence_sets[right])
                ),
            }
            for left, right in combinations(range(len(search.cells)), 2)
        ],
        "tetrahedron_to_24cells": tetra_to_cells,
        "tetrahedron_24cell_incidence_count_distribution": dict(
            sorted(Counter(map(len, tetra_to_cells.values())).items())
        ),
    }
    return cells_artifact, overlap_artifact, incidence_artifact


def main() -> None:
    cells, overlap, incidence = build_artifacts()
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    outputs = {
        "inscribed_24cells.json": cells,
        "24cell_overlap_graph.json": overlap,
        "24cell_incidence.json": incidence,
    }
    for filename, payload in outputs.items():
        (ARTIFACTS / filename).write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    print(
        json.dumps(
            {
                "recovered_24cells": cells["search"]["accepted_count"],
                "overlap_histogram": overlap["overlap_cardinality_histogram"],
                "partitions": len(overlap["partitions"]),
                "partition_families": overlap["partition_families"],
                "tetrahedron_incidence_distribution": incidence[
                    "tetrahedron_24cell_incidence_count_distribution"
                ],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
