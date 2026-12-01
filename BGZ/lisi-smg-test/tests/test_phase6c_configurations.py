"""Executable checks for Phase 6C configuration enumeration."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import pytest

from src.phase6c_configurations import PRIOR_ARTIFACTS, build_configuration_analysis


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def analysis():
    return build_configuration_analysis(ROOT)


def test_prior_artifacts_remain_byte_identical(analysis) -> None:
    space, _, _, _ = analysis
    recorded = space["immutability"]["prior_artifact_sha256"]
    assert set(recorded) == set(PRIOR_ARTIFACTS)
    for name in PRIOR_ARTIFACTS:
        assert recorded[name] == sha256((ROOT / "artifacts" / name).read_bytes()).hexdigest()


def test_complete_configuration_and_orbit_enumeration(analysis) -> None:
    space, orbits, _, _ = analysis
    assert space["raw_configuration_count"] == 2**24
    assert sum(space["occupancy_counts"].values()) == 2**24
    assert sum(
        count * record[2]
        for count, record in zip(
            [1] * len(orbits["records"]), orbits["records"], strict=True
        )
    ) == 2**24
    assert orbits["burnside_check"] == {
        "sum_of_orbit_sizes": 2**24,
        "equals_raw_configuration_count": True,
        "orbit_stabilizer_verified": True,
    }
    assert all(record[2] * record[3] == 96 for record in orbits["records"])


def test_occupancy_symmetry_and_complement(analysis) -> None:
    space, orbits, lattice, _ = analysis
    counts = space["orbit_counts_by_occupancy"]
    assert all(counts[str(k)] == counts[str(24 - k)] for k in range(25))
    assert orbits["records"][0] == ["0x000000", 0, 1, 96]
    full_id = space["distinguished_configurations"]["maximal_verified_symmetry"]["orbit_ids"][1]
    assert orbits["records"][full_id] == ["0xffffff", 24, 1, 96]
    complement = lattice["complement_orbit_by_orbit_id"]
    assert all(complement[complement[index]] == index for index in range(len(complement)))


def test_configuration_incidence_and_distinguished_classes(analysis) -> None:
    space, _, _, invariants = analysis
    assert space["distinguished_configurations"]["maximum_independent_occupancy"] == 8
    assert space["distinguished_configurations"]["minimum_stabilizer_order"] == 1
    assert len(space["distinguished_configurations"]["generation_block_orbit_ids"]) == 1
    assert len(space["distinguished_configurations"]["star_attachment_orbit_ids"]) == 3
    assert space["quantities_determined_by_occupancy_alone"][
        "intersection_with_each_verified_96_vertex_fiber_orbit"
    ] == "4*k"
    for row, orbit in zip(invariants["rows"], analysis[1]["records"], strict=True):
        occupancy = orbit[1]
        induced_edges = row[0]
        boundary = row[1]
        assert boundary == 8 * occupancy - 2 * induced_edges


def test_boolean_lattice_and_orbit_poset_boundary(analysis) -> None:
    _, orbits, lattice, _ = analysis
    full = lattice["full_configuration_structure"]
    quotient = lattice["orbit_poset"]
    assert full["hasse_edge_count"] == 24 * 2**23
    assert full["configuration_adjacency_degree"] == 24
    assert quotient["node_count"] == len(orbits["records"])
    assert quotient["upper_cover_csr"]["offsets"][-1] == quotient["cover_edge_count"]
    assert not quotient["is_lattice"]
    assert len(quotient["non_lattice_witness"]["distinct_minimal_upper_bounds"]) > 1


def test_minimal_descriptors_and_negative_results(analysis) -> None:
    space, _, _, invariants = analysis
    descriptor = invariants["minimal_complete_descriptor"]
    assert descriptor["canonical_mask_bits"] == 24
    assert 2 ** (descriptor["information_theoretic_minimum_bits_for_orbit_id"] - 1) < space["orbit_count"]
    assert space["orbit_count"] <= 2 ** descriptor["information_theoretic_minimum_bits_for_orbit_id"]
    assert not invariants["coarse_structural_signature"]["is_complete"]
    assert space["orbit_counts_by_occupancy"]["2"] > 1
