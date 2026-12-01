"""Executable verification of the Phase 6D local configuration object."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import pytest

from src.phase6d_local_four import PRIOR_ARTIFACTS, build_local_four_analysis


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def analysis():
    return build_local_four_analysis(ROOT)


def test_prior_artifacts_remain_byte_identical(analysis) -> None:
    space, _, _ = analysis
    recorded = space["immutability"]["prior_artifact_sha256"]
    assert set(recorded) == set(PRIOR_ARTIFACTS)
    for name in PRIOR_ARTIFACTS:
        assert recorded[name] == sha256((ROOT / "artifacts" / name).read_bytes()).hexdigest()


def test_local_group_is_independently_recovered_v4(analysis) -> None:
    space, _, _ = analysis
    symmetry = space["local_symmetry"]
    assert symmetry["containing_generation_stabilizer_order"] == 32
    assert symmetry["restriction_kernel_order"] == 8
    assert symmetry["restricted_image_order"] == 4
    assert symmetry["group_type"] == "V4"
    assert symmetry["is_regular_on_carriers"]
    assert symmetry["generator_closure_order"] == 4
    assert sorted(row["cycle_type"] for row in symmetry["cycle_types"]) == [
        [1, 1, 1, 1], [2, 2], [2, 2], [2, 2]
    ]


def test_complete_local_orbit_table(analysis) -> None:
    space, orbits, _ = analysis
    assert space["raw_configuration_count"] == 16
    assert sum(space["occupancy_counts"].values()) == 16
    assert orbits["orbit_count"] == 7
    assert orbits["orbit_counts_by_occupancy"] == {0: 1, 1: 1, 2: 3, 3: 1, 4: 1}
    assert orbits["orbit_stabilizer_verified"]
    assert not orbits["occupancy_is_complete"]
    assert all(record["orbit_size"] * record["stabilizer_order"] == 4 for record in orbits["records"])


def test_occupancy_two_is_exactly_quad_refinement_family(analysis) -> None:
    space, orbits, _ = analysis
    two = space["occupancy_two"]
    assert two["raw_configuration_count"] == 6
    assert two["orbit_count"] == 3
    assert len(two["quad_system_correspondence"]) == 3
    assert len({row["local_orbit_id"] for row in two["quad_system_correspondence"]}) == 3
    assert two["inherited_pair_carrier_adjacency_edges"] == 0
    exchange = two["equal_occupancy_exchange_graph"]
    assert exchange["vertices"] == 6
    assert exchange["edges"] == 12
    assert exchange["degree"] == 4
    assert set(exchange["edges_between_each_two_distinct_local_orbits"].values()) == {4}
    assert all(
        record["compatible_quad_system"] is not None
        for record in orbits["records"]
        if record["occupancy"] == 2
    )


def test_complement_and_local_lattices(analysis) -> None:
    _, orbits, lattice = analysis
    complement = orbits["complement"]
    assert complement["self_complementary_orbit_ids"] == ["L2", "L3", "L4"]
    assert complement["self_complementary_raw_configurations"] == []
    assert not complement["adds_new_orbit_partition"]
    assert lattice["raw"]["cover_edge_count"] == 32
    assert lattice["orbit_poset"]["rank_counts"] == {0: 1, 1: 1, 2: 3, 3: 1, 4: 1}
    assert lattice["orbit_poset"]["is_lattice"]
    assert not lattice["orbit_poset"]["is_distributive"]
    assert lattice["orbit_poset"]["middle_interval_type"] == "M3 diamond lattice"
    assert not lattice["complement"]["is_lattice_complement_on_orbit_lattice"]


def test_lifting_interface_is_complete_but_not_executed(analysis) -> None:
    space, orbits, _ = analysis
    rows = space["lifting_interface"]
    assert len(rows) == orbits["orbit_count"]
    assert {row["local_orbit_id"] for row in rows} == {
        record["orbit_id"] for record in orbits["records"]
    }
    assert all(
        row["required_interface_payload"] == [
            "generation ID",
            "bijection from P0..P3 to that generation's four pair carriers",
        ]
        for row in rows
    )
