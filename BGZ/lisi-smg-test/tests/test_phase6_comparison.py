"""Executable checks for the Phase 6 independent-object comparison."""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path

import pytest

from src.phase6_compare import build_comparison, parse_smg_structure


ROOT = Path(__file__).resolve().parents[1]


def file_hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def comparison():
    return build_comparison(ROOT)


def test_smg_explicit_structural_core() -> None:
    structure = parse_smg_structure(ROOT / "references" / "smg_v2.1_concat.md")
    assert structure.base_modes == tuple(range(1, 13))
    assert structure.plateaus == ("A", "B", "C")
    assert len(structure.survivor_modes) == 36
    assert {name: len(items) for name, items in structure.semantic_partition.items()} == {
        "Octet": 8,
        "Triplet": 3,
        "Singlet": 1,
    }
    assert structure.adjacency_declared_but_unspecified
    assert not structure.explicit_automorphism_action_present


def test_candidate_interfaces_have_exact_boundaries(comparison) -> None:
    interface_map, _, _ = comparison
    interfaces = interface_map["interfaces"]
    assert interface_map["overall_verdict"] == (
        "NO_FULL_STRUCTURE_PRESERVING_CORRESPONDENCE_ESTABLISHED"
    )
    assert interfaces["I_base12"]["classification"] == "PARTIAL_ASSUMPTION_DEPENDENT"
    assert len(interfaces["I_base12"]["witness_map"]) == 12
    assert set(interfaces["I_base12"]["witness_map"].values()) == set(range(1, 13))
    assert interfaces["I_plateau3"]["classification"] == "PARTIAL_ASSUMPTION_DEPENDENT"
    assert sorted(map(len, interfaces["I_plateau3"]["blocks"].values())) == [8, 8, 8]
    assert interfaces["I_adjacency"]["classification"] == "NO_TESTABLE_CORRESPONDENCE"
    assert interfaces["I_symmetry"]["classification"] == "NO_CORRESPONDENCE"


def test_heterogeneous_36_witness_is_partial_not_equivalent(comparison) -> None:
    interface_map, _, _ = comparison
    interface = interface_map["interfaces"]["I_heterogeneous36"]
    witness = interface["witness_map"]
    assert interface["classification"] == "PARTIAL_ASSUMPTION_DEPENDENT"
    assert len(witness) == 36
    assert len({tuple(record["smg_mode"]) for record in witness}) == 36
    assert sum(record["carrier_type"] == "fiber" for record in witness) == 24
    assert sum(record["carrier_type"] == "antipodal_pair" for record in witness) == 12
    assert interface_map["verified_structural_facts"] == {
        "pair_carriers_form_one_verified_action_orbit": True,
        "three_eight_fiber_block_system_is_unique": True,
        "each_eight_fiber_block_contains_four_pair_carriers": True,
        "four_pairs_are_transitive_under_each_block_stabilizer": True,
        "smg_adjacency_is_opaque": True,
        "smg_explicit_automorphism_action_present": False,
    }


def test_preservation_and_unmatched_tables_are_explicit(comparison) -> None:
    _, preservation, unmatched = comparison
    assert len(preservation["rows"]) == 5
    assert preservation["classification_counts"] == {
        "PARTIAL": 2,
        "PARTIAL_ASSUMPTION_DEPENDENT": 1,
        "UNRESOLVED": 1,
        "NO_CORRESPONDENCE": 1,
    }
    assert len(unmatched["transported_without_smg_counterpart"]) == 10
    assert len(unmatched["smg_without_transported_counterpart"]) == 6
    assert len(unmatched["unresolved_due_to_missing_smg_data"]) == 5
    assert len(unmatched["rejected_forced_identifications"]) == 4


def test_comparison_records_immutable_input_hashes(comparison) -> None:
    interface_map, _, _ = comparison
    immutable = interface_map["immutability"]
    assert immutable["inputs_read_only"]
    assert immutable["smg_sha256"] == file_hash(
        ROOT / "references" / "smg_v2.1_concat.md"
    )
    for name, expected_hash in immutable["phase5_artifact_sha256"].items():
        assert expected_hash == file_hash(ROOT / "artifacts" / f"{name}.json")
