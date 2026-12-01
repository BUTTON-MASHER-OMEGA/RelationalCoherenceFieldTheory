"""Executable checks for enriched incidence and dual transport."""

from __future__ import annotations

from collections import Counter

import pytest

from src.lisi_dual_transport_verify import build_result


@pytest.fixture(scope="module")
def result() -> dict[str, object]:
    return build_result()


def test_vertex_to_tetrahedron_to_target_carrier_change(result) -> None:
    carrier = result["carrier_change"]
    assert carrier == {
        "source_state_count": 24,
        "tetrahedra_per_state": 20,
        "target_vertices_per_state": 20,
        "fibers_pairwise_disjoint": True,
        "labeled_target_vertices": 480,
        "residual_unlabeled_target_vertices": 120,
        "state_recovery": "connected dodecahedral fibers, retained explicitly as a partition",
    }
    assert len(result["fibers"]) == 24
    assert all(
        fiber["fiber_invariants"]["vertices"] == 20
        and fiber["fiber_invariants"]["edges"] == 30
        and fiber["fiber_invariants"]["degree_distribution"] == {3: 20}
        and fiber["fiber_invariants"]["is_dodecahedral_graph"]
        and fiber["fiber_invariants"]["external_bridge_endpoint_count"] == 8
        and fiber["fiber_invariants"]["internal_only_vertex_count"] == 12
        for fiber in result["fibers"]
    )


def test_fiber_union_and_exact_quotient(result) -> None:
    assert result["fiber_union"] == {
        "vertices": 480,
        "edges": 816,
        "degree_distribution": {4: 192, 3: 288},
        "within_fiber_edges": 720,
        "cross_fiber_bridge_edges": 96,
    }
    quotient = result["quotient"]
    assert quotient["vertices"] == 24
    assert quotient["edges"] == 96
    assert quotient["degree_distribution"] == {8: 24}
    assert quotient["exactly_equals_Lisi_weight_graph"]
    assert quotient["one_target_bridge_per_weight_graph_edge"]
    assert len(quotient["bridge_edges"]) == 96
    bridge_endpoints = {
        vertex
        for record in quotient["bridge_edges"]
        for vertex in record["target_bridge_edge"]
    }
    assert len(bridge_endpoints) == 192


def test_enriched_relations_remain_explicit_fiber_relations(result) -> None:
    relations = result["enriched_fiber_relations"]
    assert list(map(len, relations["generation_partitions"])) == [8, 8, 8]
    assert all(
        len(cube["generator_relations"]) == 12
        and all(
            not relation["is_weight_graph_edge"]
            and not relation["has_target_bridge_edge"]
            for relation in cube["generator_relations"]
        )
        for cube in relations["CPT_cubes"]
    )
    assert relations["triality_orbit_relation_types"] == {
        "three_quotient_edge_pairs": 6,
        "three_quotient_distance_two_pairs": 2,
    }


def test_named_actions_extend_and_preserve_the_full_target(result) -> None:
    assert set(result["actions"]) == {
        "C1",
        "C2",
        "C3",
        "CPT_antipode",
        "P1",
        "P2",
        "P3",
        "T1",
        "T2",
        "T3",
        "t",
    }
    assert all(
        action["ambient_extension_exists"]
        and action["ambient_extension_unique_given_C00_restriction"]
        and len(action["target_120cell_automorphism"]) == 600
        for action in result["actions"].values()
    )
    group = result["action_group"]
    assert group["state_fiber_permutation_group_order"] == 96
    assert group["induced_120cell_permutation_group_order"] == 96
    assert group["pointwise_C00_stabilizer_order"] == 1
    assert group["target_orbit_size_distribution"] == {96: 5, 32: 3, 8: 3}
    assert group["incident_orbit_size_distribution"] == {96: 5}
    assert group["residual_orbit_size_distribution"] == {32: 3, 8: 3}


def test_antipodes_and_residual_structure(result) -> None:
    assert len(result["antipodes"]["fiber_pairs"]) == 12
    assert result["antipodes"]["induced_target_action_is_unique_graph_farthest_map"]
    assert result["antipodes"]["target_graph_diameter"] == 15
    residual = result["residual_target_structure"]
    assert residual["vertices"] == 120
    assert residual["edges"] == 96
    assert residual["degree_distribution"] == {4: 24, 1: 96}
    assert residual["connected_components"] == 24
    assert residual["is_24_disjoint_K1_4_stars"]


def test_every_target_vertex_has_one_declared_group_orbit(result) -> None:
    orbits = result["action_group"]["target_orbits"]
    flattened = [vertex for orbit in orbits for vertex in orbit]
    assert len(flattened) == len(set(flattened)) == 600
    assert Counter(map(len, orbits)) == Counter({96: 5, 32: 3, 8: 3})
