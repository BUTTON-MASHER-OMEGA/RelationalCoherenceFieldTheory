"""Executable evidence for the graph-only Phase 3A claims."""

from __future__ import annotations

from collections import Counter
from itertools import combinations
from pathlib import Path

import networkx as nx

from src.dualization import build_cell_dual, enumerate_tetrahedral_cells
from src.geometry_loader import load_adjacency, validate_regular_graph
from src.phase3a_geometry import (
    analyze_relations,
    build_abstract_24cell_graph,
    classify_ambient_embedding_orbits,
    partition_families,
    recover_ambient_relations,
    recover_inscribed_24cells,
    relation_symmetry_summary,
)


ROOT = Path(__file__).resolve().parents[1]
SOURCE = load_adjacency(
    ROOT / "reference_geometry" / "600cell_adjacency.txt", name="600-cell"
)


def test_abstract_24cell_predicate_graph() -> None:
    graph = build_abstract_24cell_graph()
    assert graph.number_of_nodes() == 24
    assert graph.number_of_edges() == 96
    assert Counter(dict(graph.degree()).values()) == Counter({8: 24})
    assert nx.is_connected(graph)
    assert nx.diameter(graph) == 3
    assert all(
        Counter(nx.single_source_shortest_path_length(graph, node).values())
        == Counter({2: 14, 1: 8, 0: 1, 3: 1})
        for node in graph
    )
    assert sum(
        1 for _ in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter()
    ) == 1152


def test_ambient_antipodes_and_distance_two_relation() -> None:
    validate_regular_graph(SOURCE, expected_nodes=120, expected_edges=720, expected_degree=12)
    antipodes, distance_two = recover_ambient_relations(SOURCE)
    assert len({tuple(sorted((vertex, antipodes[vertex]))) for vertex in antipodes}) == 60
    assert all(antipodes[antipodes[vertex]] == vertex for vertex in antipodes)
    assert Counter(dict(distance_two.degree()).values()) == Counter({32: 120})


def test_exhaustive_recovery_and_search_order_independent_ids() -> None:
    first = recover_inscribed_24cells(SOURCE)
    second = recover_inscribed_24cells(SOURCE)
    assert first.cells == second.cells
    assert len(first.cells) == 25
    assert first.candidates_before_full_predicate == 25
    assert first.maximal_clique_size_distribution == {
        6: 1600,
        7: 10080,
        8: 43800,
        9: 26400,
        10: 2160,
        12: 25,
    }

    template = build_abstract_24cell_graph()
    for vertices in first.cells:
        induced = first.distance_two_graph.subgraph(vertices)
        assert nx.vf2pp_is_isomorphic(induced, template)
        assert {first.antipodes[vertex] for vertex in vertices} == set(vertices)


def test_overlap_graph_partitions_and_symmetry() -> None:
    recovered = recover_inscribed_24cells(SOURCE)
    disjoint, relations, partitions = analyze_relations(recovered.cells)
    assert Counter(relation["intersection_size"] for relation in relations) == Counter({6: 200, 0: 100})
    assert Counter(dict(disjoint.degree()).values()) == Counter({8: 25})
    assert len(partitions) == 10
    assert all(len(set().union(*(set(recovered.cells[i]) for i in partition))) == 120 for partition in partitions)
    families = partition_families(partitions)
    assert sorted(map(len, families)) == [5, 5]
    assert relation_symmetry_summary(disjoint) == {
        "isomorphic_to_5_by_5_rook_graph": True,
        "vertex_orbits": 1,
        "unordered_pair_orbits": ["disjoint", "six-vertex intersection"],
        "automorphism_group_order": 28800,
        "grid_label_ambiguity": (
            "independent permutations of the two five-element partition families, "
            "plus exchange of the families"
        ),
    }
    assert classify_ambient_embedding_orbits(SOURCE, recovered.cells) == {
        "cell_orbit_count": 1,
        "all_cells_in_one_ambient_600cell_automorphism_orbit": True,
        "unordered_pair_orbits": [
            {"intersection_size": 0, "pair_count": 100, "single_ambient_orbit": True},
            {"intersection_size": 6, "pair_count": 200, "single_ambient_orbit": True},
        ],
        "method": "colored graph isomorphism of the ambient 600-cell adjacency",
    }


def test_tetrahedral_face_and_dual_incidence() -> None:
    recovered = recover_inscribed_24cells(SOURCE)
    tetrahedra = enumerate_tetrahedral_cells(SOURCE)
    dual = build_cell_dual(tetrahedra)
    faces = tuple(sorted(dual.face_to_cells))
    tetrahedron_incidence: list[set[int]] = []
    face_incidence: list[set[int]] = []

    for vertices in recovered.cells:
        vertex_set = set(vertices)
        incident_tetrahedra = {
            index for index, tetrahedron in enumerate(tetrahedra) if vertex_set & set(tetrahedron)
        }
        incident_faces = {
            index for index, face in enumerate(faces) if vertex_set & set(face)
        }
        tetrahedron_incidence.append(incident_tetrahedra)
        face_incidence.append(incident_faces)
        assert len(incident_tetrahedra) == 480
        assert len(incident_faces) == 720

        residual = dual.graph.subgraph(set(range(600)) - incident_tetrahedra)
        components = [residual.subgraph(c) for c in nx.connected_components(residual)]
        assert len(components) == 24
        assert all(
            component.number_of_nodes() == 5
            and component.number_of_edges() == 4
            and sorted(dict(component.degree()).values()) == [1, 1, 1, 1, 4]
            for component in components
        )

    assert Counter(
        sum(tetrahedron_id in incidence for incidence in tetrahedron_incidence)
        for tetrahedron_id in range(600)
    ) == Counter({20: 600})
    pair_statistics = Counter()
    for left, right in combinations(range(25), 2):
        overlap = len(set(recovered.cells[left]) & set(recovered.cells[right]))
        pair_statistics[
            (
                overlap,
                len(tetrahedron_incidence[left] & tetrahedron_incidence[right]),
                len(face_incidence[left] & face_incidence[right]),
            )
        ] += 1
    assert pair_statistics == Counter({(6, 390, 450): 200, (0, 360, 360): 100})
