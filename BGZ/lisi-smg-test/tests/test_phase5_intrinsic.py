"""Executable verification for provenance-blind Phase 5 discovery."""

from __future__ import annotations

from collections import Counter

import pytest

from src.lisi_dual_transport import permutation_closure
from src.phase5_verify import build_artifacts


@pytest.fixture(scope="module")
def artifacts():
    return build_artifacts()


def test_complete_fiber_graph_and_pair_separation(artifacts) -> None:
    payload = artifacts["fiber_graph.json"]
    graph = payload["graph"]
    assert {
        key: graph[key]
        for key in (
            "vertices",
            "edges",
            "connected",
            "diameter",
            "girth",
            "vertex_connectivity",
            "edge_connectivity",
            "degree_distribution",
            "cycle_rank",
            "triangle_count",
        )
    } == {
        "vertices": 480,
        "edges": 816,
        "connected": True,
        "diameter": 16,
        "girth": 5,
        "vertex_connectivity": 3,
        "edge_connectivity": 3,
        "degree_distribution": {4: 192, 3: 288},
        "cycle_rank": 337,
        "triangle_count": 0,
    }
    assert len(payload["fibers"]) == 24
    assert all(record["is_dodecahedral_graph"] for record in payload["fibers"])
    assert Counter(
        (
            record["quotient_distance"],
            record["minimum_full_fiber_graph_distance"],
            record["bridge_count"],
        )
        for record in payload["fiber_pairs"]
    ) == Counter({(1, 1, 1): 96, (2, 5, 0): 72, (2, 7, 0): 96, (3, 12, 0): 12})


def test_bridge_matching_cycles_and_larger_incidence(artifacts) -> None:
    payload = artifacts["bridge_graph.json"]
    assert payload["bridge_only_graph"]["vertices"] == 192
    assert payload["bridge_only_graph"]["edges"] == 96
    assert payload["bridge_only_graph"]["components"] == 96
    assert payload["bridge_only_graph"]["component_type"] == "K2"
    assert payload["bridge_only_graph"]["is_perfect_matching_between_two_verified_vertex_orbits"]
    assert payload["verified_action"] == {
        "bridge_orbit_sizes": [96],
        "regular_on_bridges": True,
    }
    assert len(payload["lifted_triangle_cycles"]) == 96
    assert payload["cycle_orbit_sizes"] == [32, 32, 32]
    assert all(
        bridge["shortest_cycle_length"] == 9
        and len(bridge["shortest_cycle_ids"]) == 3
        for bridge in payload["bridges"]
    )


def test_intrinsic_partitions_stars_and_motifs(artifacts) -> None:
    payload = artifacts["intrinsic_partitions.json"]
    assert payload["block_system_count_by_block_size"] == {2: 1, 4: 3, 8: 1}
    assert all(
        list(system["within_block_quotient_edge_distribution"].keys()) == [0]
        for system in payload["verified_action_block_systems"]
    )
    assert len(payload["residual_star_to_octahedron_bijection"]) == 24
    assert all(
        record["two_attachment_edges_per_fiber"]
        and len(record["attached_fibers"]) == 6
        and len(record["attachment_edges"]) == 12
        for record in payload["residual_star_to_octahedron_bijection"]
    )
    assert payload["fiber_star_incidence_graph"] == {
        "vertices": 48,
        "edges": 144,
        "degree_distribution": {6: 48},
        "connected": True,
        "diameter": 4,
        "girth": 4,
    }
    assert payload["motifs"] == {
        "dodecahedral_fibers": 24,
        "internal_pentagons": 288,
        "quotient_triangles": 96,
        "lifted_induced_nine_cycles": 96,
        "quotient_induced_octahedra": 24,
        "residual_K1_4_stars": 24,
        "higher_cliques_in_full_fiber_graph": 0,
    }


def test_verified_and_full_automorphism_orbits(artifacts) -> None:
    payload = artifacts["fiber_orbits.json"]
    verified = payload["verified_group"]
    assert verified["order"] == 96
    assert verified["fiber_orbit_sizes"] == [24]
    assert verified["bridge_orbit_sizes"] == [96]
    assert verified["star_orbit_sizes"] == [8, 8, 8]
    assert verified["triangle_orbit_sizes"] == [32, 32, 32]
    assert verified["octahedron_orbit_sizes"] == [8, 8, 8]
    assert verified["pentagon_orbit_sizes"] == [96, 96, 96]
    assert len(verified["target_edge_orbits"]) == 16
    assert Counter(record["size"] for record in verified["target_edge_orbits"]) == Counter(
        {96: 10, 48: 3, 32: 3}
    )

    full = payload["full_fiber_partition_automorphism_group"]
    assert full == {
        "order": 576,
        "faithful_fiber_action_order": 576,
        "verified_group_index": 6,
        "target_vertex_orbit_size_distribution": {192: 1, 288: 1, 96: 1, 24: 1},
        "fiber_orbit_sizes": [24],
        "bridge_orbit_sizes": [96],
        "star_orbit_sizes": [24],
    }


def test_minimal_generators_are_really_minimal(artifacts) -> None:
    payload = artifacts["minimal_generators.json"]
    assert payload["verified_group_order"] == 96
    assert payload["element_order_distribution"] == {1: 1, 2: 19, 3: 32, 4: 12, 6: 32}
    assert payload["minimum_generator_count"] == 3
    assert payload["no_single_generator"]
    assert payload["no_generating_pair"]
    assert sorted(generator["order"] for generator in payload["representative_generators"]) == [2, 2, 6]
    permutations = [
        tuple(
            int(generator["fiber_permutation"][f"F{index:02d}"][1:])
            for index in range(24)
        )
        for generator in payload["representative_generators"]
    ]
    assert len(permutation_closure(permutations)) == 96
