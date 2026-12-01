"""Executable checks for the explicitly authorized Phase 1 and Phase 2 scope."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import networkx as nx
import pytest

from src.dualization import build_cell_dual, enumerate_tetrahedral_cells, prove_isomorphism
from src.geometry_loader import (
    audit_coordinate_alignment,
    load_adjacency,
    load_coordinates,
    validate_regular_graph,
)


ROOT = Path(__file__).resolve().parents[1]
GEOMETRY = ROOT / "reference_geometry"


@pytest.fixture(scope="module")
def supplied_graphs():
    return (
        load_adjacency(GEOMETRY / "600cell_adjacency.txt", name="600-cell"),
        load_adjacency(GEOMETRY / "120cell_adjacency.txt", name="120-cell"),
    )


def test_normalized_geometry_invariants(supplied_graphs) -> None:
    cell_600, cell_120 = supplied_graphs
    validate_regular_graph(cell_600, expected_nodes=120, expected_edges=720, expected_degree=12)
    validate_regular_graph(cell_120, expected_nodes=600, expected_edges=1200, expected_degree=4)
    assert cell_600.source_ids == tuple(range(1, 121))
    assert cell_120.source_ids == tuple(range(1, 601))
    assert cell_600.internal_to_source[0] == 1
    assert cell_120.source_to_internal[600] == 599


def test_coordinate_inconsistencies_are_detected(supplied_graphs) -> None:
    _, cell_120 = supplied_graphs
    audit = audit_coordinate_alignment(
        load_coordinates(GEOMETRY / "120cell_vertices.txt"), cell_120
    )
    assert audit.coordinate_count == 600
    assert audit.rounded_unique_coordinates == 597
    assert audit.duplicate_coordinate_groups == ((326, 327), (551, 552), (575, 578))
    assert audit.dominant_edge_squared_distance == pytest.approx(0.164)
    assert audit.dominant_edge_count == 1188
    assert len(audit.outlier_edges) == 12
    assert any(u == 326 and v == 327 and distance == 0.0 for u, v, distance in audit.outlier_edges)
    assert not audit.index_alignment_valid


def test_independent_dualization_matches_existing_clique_cell_set(supplied_graphs) -> None:
    cell_600, _ = supplied_graphs
    independent = enumerate_tetrahedral_cells(cell_600)
    existing_method = {
        tuple(sorted(cell_600.internal_to_source[node] for node in clique))
        for clique in nx.find_cliques(cell_600.graph)
        if len(clique) == 4
    }
    assert len(independent) == 600
    assert set(independent) == existing_method


def test_cell_dual_incidence_and_isomorphism(supplied_graphs) -> None:
    cell_600, cell_120 = supplied_graphs
    dual = build_cell_dual(enumerate_tetrahedral_cells(cell_600))
    assert len(dual.face_to_cells) == 1200
    assert Counter(len(cells) for cells in dual.face_to_cells.values()) == Counter({2: 1200})
    assert dual.graph.number_of_nodes() == 600
    assert dual.graph.number_of_edges() == 1200
    assert Counter(dict(dual.graph.degree()).values()) == Counter({4: 600})
    assert nx.is_connected(dual.graph)

    certificate = prove_isomorphism(dual, cell_120)
    assert len(certificate.dual_to_reference_source_id) == 600
    assert set(certificate.dual_to_reference_source_id) == set(range(1, 601))
    assert certificate.mapped_edge_count == 1200
    assert certificate.exact_edge_set_match


def test_cell_order_and_witness_are_deterministic_in_process(supplied_graphs) -> None:
    cell_600, cell_120 = supplied_graphs
    first = build_cell_dual(enumerate_tetrahedral_cells(cell_600))
    second = build_cell_dual(enumerate_tetrahedral_cells(cell_600))
    assert first.tetrahedra == second.tetrahedra
    assert prove_isomorphism(first, cell_120) == prove_isomorphism(second, cell_120)
