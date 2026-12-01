"""Executable checks for the Phase 6B necessity/freedom boundary."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import pytest

from src.phase6b_refinement import PRIOR_ARTIFACTS, build_refinement_analysis


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def analysis():
    return build_refinement_analysis(ROOT)


def test_every_prior_artifact_remains_byte_identical(analysis) -> None:
    refinement, _, _ = analysis
    recorded = refinement["immutability"]["prior_artifact_sha256"]
    assert set(recorded) == set(PRIOR_ARTIFACTS)
    for name in PRIOR_ARTIFACTS:
        actual = sha256((ROOT / "artifacts" / name).read_bytes()).hexdigest()
        assert recorded[name] == actual


def test_generation_incidence_is_forced(analysis) -> None:
    refinement, _, _ = analysis
    required = refinement["mathematically_required"]
    generation = required["generation_partition"]
    quotient = required["generation_quotient"]
    assert generation["block_count"] == 3
    assert generation["block_size"] == 8
    assert generation["induced_verified_action_order"] == 3
    assert generation["induced_action_type"] == "C3"
    assert generation["transitive"]
    assert quotient["within_generation_edges"] == 0
    assert quotient["between_generation_edge_counts"] == {
        "G0-G1": 32,
        "G0-G2": 32,
        "G1-G2": 32,
    }
    assert quotient["all_triangles_are_generation_transversals"]
    assert quotient["all_octahedra_have_two_fibers_per_generation"]
    assert quotient["all_residual_stars_attach_two_fibers_per_generation"]
    assert required["antipodal_pair_quotient"][
        "is_complete_tripartite_K4_4_4_with_multiplicity_2"
    ]


def test_all_verified_block_refinement_paths_are_recorded(analysis) -> None:
    refinement, extensions, _ = analysis
    paths = refinement["natural_refinements"]["compatible_block_chains"]
    assert len(paths) == 3
    assert all(path["refines_generation_system"] for path in paths)
    assert all(path["is_refined_by_pair_system"] for path in paths)
    assert all(
        len(split["quad_blocks"]) == 2
        and all(len(pair_ids) == 2 for pair_ids in split["pair_blocks_per_quad"])
        for path in paths
        for split in path["generation_splits"]
    )
    assert extensions["generation_refinement_paths"] == paths
    assert refinement["natural_refinements"][
        "local_size4_splits_exhaust_three_pair_matchings"
    ]


def test_design_choices_are_not_intrinsic(analysis) -> None:
    refinement, _, discriminators = analysis
    freedom = refinement["design_freedom"]
    assert freedom["generation_orderings"] == {
        "choice_count": 6,
        "verified_action_orbit_sizes": [3, 3],
        "fixed_ordering_count": 0,
    }
    sections = freedom["one_pair_per_generation_sections"]
    assert sections["choice_count"] == 64
    assert sections["verified_action_orbit_count"] == 4
    assert sections["verified_action_orbit_sizes"] == [16, 16, 16, 16]
    assert sections["fixed_section_count"] == 0
    assert sections["representative_stabilizer_orders"] == [6, 6, 6, 6]
    assert all(row["transitive_on_four_pairs"] for row in freedom["local_pair_actions"])
    assert discriminators["three_plus_one_classification"]["intrinsic"]["status"] == "RULED_OUT"


def test_minimum_partition_payload_and_extension_safety(analysis) -> None:
    _, extensions, discriminators = analysis
    minimum = discriminators["minimum_partition_level_payload"]
    assert minimum["choice_count"] == 64
    assert minimum["minimum_binary_information_bits"] == 6
    assert all(
        family.get("condition") or family.get("limit") or family["status"].startswith("MATHEMATICALLY_ADMISSIBLE")
        for family in extensions["families"]
    )
    assert len(extensions["forbidden_as_preserving_refinements"]) == 5
