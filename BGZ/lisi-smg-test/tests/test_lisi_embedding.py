"""Executable tests for the pre-dual Lisi 24-cell embedding question."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from pathlib import Path

import networkx as nx

from src.geometry_loader import load_adjacency
from src.lisi_24cell_embedding import (
    IDENTITY,
    TRIALITY,
    build_lisi_structure,
    cube_edges,
    embed_in_recovered_cell,
    matrix_power,
)
from src.phase3a_geometry import recover_inscribed_24cells


ROOT = Path(__file__).resolve().parents[1]
SOURCE = load_adjacency(
    ROOT / "reference_geometry" / "600cell_adjacency.txt", name="600-cell"
)


def test_exact_weight_and_triality_construction() -> None:
    structure = build_lisi_structure()
    assert len(structure.weights) == len(set(structure.weights)) == 24
    assert Counter(sum(value * value for value in weight) for weight in structure.weights) == Counter({Fraction(1): 24})
    assert matrix_power(TRIALITY, 3) == IDENTITY
    assert len(structure.triality_orbits) == 8
    assert all(len(orbit) == 3 for orbit in structure.triality_orbits)


def test_weight_graph_and_cpt_cubes() -> None:
    structure = build_lisi_structure()
    graph = structure.polytope_graph
    assert graph.number_of_nodes() == 24
    assert graph.number_of_edges() == 96
    assert Counter(dict(graph.degree()).values()) == Counter({8: 24})
    assert nx.is_connected(graph)
    assert nx.diameter(graph) == 3

    for generation in range(3):
        cube = nx.Graph()
        cube.add_nodes_from(structure.generations[generation])
        cube.add_edges_from(cube_edges(structure, generation))
        assert nx.is_isomorphic(cube, nx.hypercube_graph(3))


def test_cpt_is_antipodal_and_all_actions_are_automorphisms() -> None:
    structure = build_lisi_structure()
    for generation in range(3):
        c = structure.actions[f"C{generation + 1}"]
        p = structure.actions[f"P{generation + 1}"]
        t_conjugation = structure.actions[f"T{generation + 1}"]
        for state in structure.generations[generation]:
            assert t_conjugation[p[c[state]]] == structure.antipodes[state]

    for action in structure.actions.values():
        assert len(set(action)) == 24
        assert all(
            structure.polytope_graph.has_edge(left, right)
            == structure.polytope_graph.has_edge(action[left], action[right])
            for left in range(24)
            for right in range(left + 1, 24)
        )


def test_embedding_preserves_all_relations_in_every_recovered_cell() -> None:
    structure = build_lisi_structure()
    recovered = recover_inscribed_24cells(SOURCE)
    for cell_index in range(25):
        mapping = embed_in_recovered_cell(
            structure, SOURCE, recovered, cell_index=cell_index
        )
        assert set(mapping.values()) == set(recovered.cells[cell_index])
        assert all(
            mapping[structure.antipodes[state]] == recovered.antipodes[mapping[state]]
            for state in range(24)
        )


def test_relation_types_after_embedding() -> None:
    structure = build_lisi_structure()
    recovered = recover_inscribed_24cells(SOURCE)
    mapping = embed_in_recovered_cell(structure, SOURCE, recovered)
    target = recovered.distance_two_graph.subgraph(recovered.cells[0])

    cube_distances = Counter(
        nx.shortest_path_length(target, mapping[left], mapping[right])
        for generation in range(3)
        for left, right in cube_edges(structure, generation)
    )
    triality_edges = {
        tuple(sorted((state, structure.actions["t"][state]))) for state in range(24)
    }
    triality_distances = Counter(
        nx.shortest_path_length(target, mapping[left], mapping[right])
        for left, right in triality_edges
    )
    assert cube_distances == Counter({2: 36})
    assert triality_distances == Counter({1: 18, 2: 6})

    assert sum(
        1
        for _ in nx.isomorphism.GraphMatcher(
            structure.polytope_graph, target
        ).isomorphisms_iter()
    ) == 1152
