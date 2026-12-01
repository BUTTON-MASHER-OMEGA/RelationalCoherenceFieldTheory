"""Read-only structural comparison between Phase 5 artifacts and the supplied SMG module."""

from __future__ import annotations

from collections import Counter, deque
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import json
import re

from .lisi_dual_transport import permutation_closure


@dataclass(frozen=True)
class SmgStructure:
    base_modes: tuple[int, ...]
    plateaus: tuple[str, ...]
    survivor_modes: tuple[tuple[int, str], ...]
    semantic_partition: dict[str, tuple[int, ...]]
    adjacency_declared_but_unspecified: bool
    explicit_automorphism_action_present: bool
    source_sha256: str


def _sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def parse_smg_structure(path: Path) -> SmgStructure:
    """Extract only explicit finite structural records from the supplied module."""

    text = path.read_text(encoding="utf-8")
    base_match = re.search(r"local binding form: `\[([0-9, ]+)\]`", text)
    plateau_match = re.search(r"local binding form: `\[([A-Z, ]+)\]`", text)
    if base_match is None or plateau_match is None:
        raise ValueError("SMG structural index records are missing")
    base_modes = tuple(int(token.strip()) for token in base_match.group(1).split(","))
    plateaus = tuple(token.strip() for token in plateau_match.group(1).split(","))
    if base_modes != tuple(range(1, 13)) or plateaus != ("A", "B", "C"):
        raise ValueError("SMG finite index records differ from the supplied contract")

    partition = {
        "Octet": tuple(range(1, 9)),
        "Triplet": tuple(range(9, 12)),
        "Singlet": (12,),
    }
    required_partition_lines = (
        "modes `1..8`: `Octet`",
        "modes `9..11`: `Triplet`",
        "mode `12`: `Singlet`",
    )
    if any(line not in text for line in required_partition_lines):
        raise ValueError("SMG 8+3+1 partition is missing")
    if "Psi_36 = Plateau[A,B,C] x BaseMode[1..12]" not in text:
        raise ValueError("SMG 36-mode export is missing")

    return SmgStructure(
        base_modes=base_modes,
        plateaus=plateaus,
        survivor_modes=tuple(
            (mode, plateau) for plateau in plateaus for mode in base_modes
        ),
        semantic_partition=partition,
        adjacency_declared_but_unspecified=(
            "Adjacency_Graph = G(V,E)" in text
            and not re.search(r"Adjacency_Graph\s*=\s*\{", text)
        ),
        explicit_automorphism_action_present=(
            "automorphism" in text.lower() or "permutation action" in text.lower()
        ),
        source_sha256=_sha256(path),
    )


def _load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _fiber_group(minimal_generators_payload) -> frozenset[tuple[int, ...]]:
    generators = []
    for record in minimal_generators_payload["representative_generators"]:
        generators.append(
            tuple(
                int(record["fiber_permutation"][f"F{index:02d}"][1:])
                for index in range(24)
            )
        )
    group = frozenset(permutation_closure(generators))
    if len(group) != 96:
        raise ValueError("Phase 5 minimal generators do not recover the verified group")
    return group


def _set_orbit(seed: frozenset[int], group) -> frozenset[frozenset[int]]:
    return frozenset(
        frozenset(permutation[index] for index in seed) for permutation in group
    )


def build_comparison(root: Path) -> tuple[dict, dict, dict]:
    """Build explicit interfaces without changing either compared object."""

    smg_path = root / "references" / "smg_v2.1_concat.md"
    smg = parse_smg_structure(smg_path)
    artifact_paths = {
        "fiber_graph": root / "artifacts" / "fiber_graph.json",
        "bridge_graph": root / "artifacts" / "bridge_graph.json",
        "fiber_orbits": root / "artifacts" / "fiber_orbits.json",
        "intrinsic_partitions": root / "artifacts" / "intrinsic_partitions.json",
        "minimal_generators": root / "artifacts" / "minimal_generators.json",
    }
    payloads = {name: _load_json(path) for name, path in artifact_paths.items()}
    fiber_graph = payloads["fiber_graph"]
    partitions = payloads["intrinsic_partitions"]
    generators = payloads["minimal_generators"]
    group = _fiber_group(generators)

    antipodal_system = next(
        system
        for system in partitions["verified_action_block_systems"]
        if system["block_size"] == 2
    )
    plateau_system = next(
        system
        for system in partitions["verified_action_block_systems"]
        if system["block_size"] == 8
    )
    antipodal_pairs = tuple(
        sorted(
            tuple(sorted(int(fiber[1:]) for fiber in block))
            for block in antipodal_system["blocks"]
        )
    )
    plateau_blocks = tuple(
        sorted(
            tuple(sorted(int(fiber[1:]) for fiber in block))
            for block in plateau_system["blocks"]
        )
    )
    pair_lookup = {
        fiber: pair_id
        for pair_id, pair in enumerate(antipodal_pairs)
        for fiber in pair
    }
    pairs_by_block = tuple(
        tuple(sorted({pair_lookup[fiber] for fiber in block}))
        for block in plateau_blocks
    )
    if any(len(pair_ids) != 4 for pair_ids in pairs_by_block):
        raise ValueError("the three eight-fiber blocks do not contain four pair blocks each")

    pair_action = frozenset(
        tuple(
            next(
                image_pair
                for image_pair, pair in enumerate(antipodal_pairs)
                if set(pair)
                == {permutation[fiber] for fiber in antipodal_pairs[pair_id]}
            )
            for pair_id in range(12)
        )
        for permutation in group
    )
    pair_orbit = {permutation[0] for permutation in pair_action}
    if pair_orbit != set(range(12)):
        raise ValueError("the verified action is not transitive on pair carriers")

    block_stabilizer_transitivity = []
    for block, pair_ids in zip(plateau_blocks, pairs_by_block, strict=True):
        stabilizer = [
            permutation
            for permutation in group
            if {permutation[fiber] for fiber in block} == set(block)
        ]
        orbit = {
            next(
                image_pair
                for image_pair, pair in enumerate(antipodal_pairs)
                if set(pair)
                == {
                    permutation[fiber]
                    for fiber in antipodal_pairs[pair_ids[0]]
                }
            )
            for permutation in stabilizer
        }
        block_stabilizer_transitivity.append(orbit == set(pair_ids))
    if not all(block_stabilizer_transitivity):
        raise ValueError("a four-pair block has a distinguished pair under its stabilizer")

    base_map = {
        f"P{pair_id:02d}": mode
        for pair_id, mode in enumerate(smg.base_modes)
    }
    plateau_map = {
        f"B{block_id}": plateau
        for block_id, plateau in enumerate(smg.plateaus)
    }
    heterogeneous_map = []
    for block_id, (block, pair_ids) in enumerate(
        zip(plateau_blocks, pairs_by_block, strict=True)
    ):
        plateau = smg.plateaus[block_id]
        for mode, fiber in zip(smg.semantic_partition["Octet"], block, strict=True):
            heterogeneous_map.append(
                {
                    "transported_carrier": f"F{fiber:02d}",
                    "carrier_type": "fiber",
                    "smg_mode": [mode, plateau],
                    "subset": "Octet",
                }
            )
        sorted_pairs = tuple(sorted(pair_ids))
        for mode, pair_id in zip(
            smg.semantic_partition["Triplet"], sorted_pairs[:3], strict=True
        ):
            heterogeneous_map.append(
                {
                    "transported_carrier": f"P{pair_id:02d}",
                    "carrier_type": "antipodal_pair",
                    "smg_mode": [mode, plateau],
                    "subset": "Triplet",
                }
            )
        heterogeneous_map.append(
            {
                "transported_carrier": f"P{sorted_pairs[3]:02d}",
                "carrier_type": "antipodal_pair",
                "smg_mode": [12, plateau],
                "subset": "Singlet",
            }
        )

    transported_counts = {
        "fibers": 24,
        "quotient_vertices": 24,
        "antipodal_pairs": 12,
        "residual_stars": 24,
        "octahedral_facets": 24,
        "bridges": 96,
        "lifted_nine_cycles": 96,
        "target_vertices": 600,
        "residual_vertices": 120,
    }
    smg_counts = {
        "base_modes": len(smg.base_modes),
        "plateaus": len(smg.plateaus),
        "composite_modes": len(smg.survivor_modes),
        "Octet": len(smg.semantic_partition["Octet"]),
        "Triplet": len(smg.semantic_partition["Triplet"]),
        "Singlet": len(smg.semantic_partition["Singlet"]),
    }

    interface_map = {
        "schema": "phase6.interface-map.v1",
        "immutability": {
            "inputs_read_only": True,
            "smg_sha256": smg.source_sha256,
            "phase5_artifact_sha256": {
                name: _sha256(path) for name, path in artifact_paths.items()
            },
        },
        "object_inventories": {
            "transported": transported_counts,
            "smg": smg_counts,
        },
        "interfaces": {
            "I_base12": {
                "classification": "PARTIAL_ASSUMPTION_DEPENDENT",
                "domain": "12 antipodal pair carriers",
                "codomain": "BaseMode_Index[1..12]",
                "witness_map": base_map,
                "exact_properties": ["cardinality", "bijection"],
                "failed_or_unsupported_properties": [
                    "SMG 8+3+1 partition has no invariant transported counterpart on the 12 pairs",
                    "witness depends on lexicographic target IDs",
                ],
            },
            "I_plateau3": {
                "classification": "PARTIAL_ASSUMPTION_DEPENDENT",
                "domain": "unique invariant partition into three eight-fiber blocks",
                "codomain": "ordered Gamma_Plateaus[A,B,C]",
                "witness_map": plateau_map,
                "blocks": {
                    f"B{index}": [f"F{fiber:02d}" for fiber in block]
                    for index, block in enumerate(plateau_blocks)
                },
                "exact_properties": ["three-block cardinality"],
                "failed_or_unsupported_properties": [
                    "transported blocks are unordered",
                    "transported blocks contain 8 fibers rather than 12 composite modes",
                ],
            },
            "I_heterogeneous36": {
                "classification": "PARTIAL_ASSUMPTION_DEPENDENT",
                "domain": "24 fibers plus their 12 containing antipodal pairs",
                "codomain": "Plateau[3] x BaseMode[12]",
                "witness_map": heterogeneous_map,
                "exact_properties": [
                    "36 record cardinality",
                    "three groups each shaped as 8 singleton fibers plus 4 pair carriers",
                ],
                "failed_or_unsupported_properties": [
                    "domain mixes two carrier ranks",
                    "pair carriers contain fibers already used as separate records",
                    "no invariant split of each four-pair set into 3+1",
                    "SMG declares no corresponding containment relation",
                ],
                "assumptions": [
                    "lexicographic ordering of the three transported blocks",
                    "lexicographic choice of one pair as Singlet in each block",
                    "forgetting carrier type and containment",
                ],
            },
            "I_adjacency": {
                "classification": "NO_TESTABLE_CORRESPONDENCE",
                "reason": "SMG names an upstream adjacency graph but supplies no vertices or edges",
            },
            "I_symmetry": {
                "classification": "NO_CORRESPONDENCE",
                "reason": "SMG supplies no explicit permutation action, orbit decomposition, or stabilizer",
            },
            "I_hierarchy": {
                "classification": "INDEPENDENT_WITH_ASSUMPTION_DEPENDENT_FORGETFUL_PROJECTION",
                "reason": (
                    "The heterogeneous 36-record witness reaches the SMG index shape only after "
                    "discarding carrier rank, containment, adjacency, and symmetry."
                ),
            },
        },
        "verified_structural_facts": {
            "pair_carriers_form_one_verified_action_orbit": True,
            "three_eight_fiber_block_system_is_unique": True,
            "each_eight_fiber_block_contains_four_pair_carriers": True,
            "four_pairs_are_transitive_under_each_block_stabilizer": True,
            "smg_adjacency_is_opaque": smg.adjacency_declared_but_unspecified,
            "smg_explicit_automorphism_action_present": smg.explicit_automorphism_action_present,
        },
        "overall_verdict": "NO_FULL_STRUCTURE_PRESERVING_CORRESPONDENCE_ESTABLISHED",
    }

    preservation_rows = [
        {
            "interface": "I_base12",
            "source_information": "12 antipodal pair carriers",
            "preserved": ["count", "distinct identity under witness"],
            "discarded": [
                "two-fiber containment",
                "quotient separation",
                "order-96 action",
                "antipodal origin",
            ],
            "no_counterpart": ["SMG 8+3+1 subset ownership"],
            "classification": "PARTIAL",
        },
        {
            "interface": "I_plateau3",
            "source_information": "three eight-fiber blocks",
            "preserved": ["three-block count", "block membership"],
            "discarded": ["lack of intrinsic block ordering", "fiber adjacency"],
            "no_counterpart": ["12-mode population per SMG plateau"],
            "classification": "PARTIAL",
        },
        {
            "interface": "I_heterogeneous36",
            "source_information": "24 fibers plus 12 pair carriers",
            "preserved": ["total count 36", "three 8+4 group sizes"],
            "discarded": [
                "carrier type",
                "pair containment",
                "all target adjacency",
                "bridge incidence",
                "residual-star incidence",
                "automorphism action",
            ],
            "no_counterpart": ["canonical 3+1 split within each four-pair set"],
            "classification": "PARTIAL_ASSUMPTION_DEPENDENT",
        },
        {
            "interface": "I_adjacency",
            "source_information": "complete fiber, bridge, quotient, and residual incidence",
            "preserved": [],
            "discarded": [],
            "no_counterpart": ["explicit SMG graph payload"],
            "classification": "UNRESOLVED",
        },
        {
            "interface": "I_symmetry",
            "source_information": "order-96 action and order-576 full partition symmetry",
            "preserved": [],
            "discarded": [],
            "no_counterpart": ["SMG permutation action", "SMG orbits", "SMG stabilizers"],
            "classification": "NO_CORRESPONDENCE",
        },
    ]
    preservation_table = {
        "schema": "phase6.preservation-table.v1",
        "rows": preservation_rows,
        "classification_counts": dict(Counter(row["classification"] for row in preservation_rows)),
    }

    unmatched = {
        "schema": "phase6.unmatched-structures.v1",
        "transported_without_smg_counterpart": [
            "24 dodecahedral fibers as graphs",
            "96 bridge matching edges",
            "96 lifted nine-cycles",
            "24 residual K1,4 stars",
            "24 star-associated octahedral facets",
            "fiber-star incidence graph",
            "five invariant fiber block systems",
            "order-96 verified action",
            "order-576 full fiber-preserving automorphism group",
            "target vertex and edge orbit decompositions",
        ],
        "smg_without_transported_counterpart": [
            "canonical 8+3+1 partition on a common 12-element base set",
            "36 homogeneous Cartesian-product mode carriers",
            "ordered plateau semantics",
            "sector map payload not supplied in the module",
            "boundary records B_T, B_g, B_alpha, and B_final",
            "continuous translation/export forms",
        ],
        "unresolved_due_to_missing_smg_data": [
            "sector adjacency vertices and edges",
            "mode containment or overlap rules",
            "automorphism group",
            "orbit and stabilizer data",
            "map from 120-cell objects to BaseMode_Index",
        ],
        "rejected_forced_identifications": [
            "24 fibers directly identified with 12 base modes",
            "96 bridges identified with 36 modes by count reduction",
            "residual stars identified with modes without an incidence rule",
            "arbitrary 8+3+1 split of the transitive 12-pair carrier set treated as intrinsic",
        ],
    }
    return interface_map, preservation_table, unmatched
