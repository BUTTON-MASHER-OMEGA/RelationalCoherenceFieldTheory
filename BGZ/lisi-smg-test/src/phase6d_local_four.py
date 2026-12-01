"""Local configuration analysis for four antipodal-pair carriers."""

from __future__ import annotations

from collections import Counter, deque
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

from .lisi_dual_transport import permutation_closure
from .phase6_compare import _fiber_group


PRIOR_ARTIFACTS = (
    "24cell_incidence.json",
    "24cell_overlap_graph.json",
    "admissible_extensions.json",
    "bridge_graph.json",
    "configuration_invariants.json",
    "configuration_lattice.json",
    "configuration_orbits.json",
    "configuration_space.json",
    "fiber_graph.json",
    "fiber_orbits.json",
    "inscribed_24cells.json",
    "interface_map.json",
    "intrinsic_partitions.json",
    "lisi_120cell_transport.json",
    "lisi_24cell_embedding.json",
    "minimal_discriminators.json",
    "minimal_generators.json",
    "phase12_dual_incidence.json",
    "preservation_table.json",
    "refinement_space.json",
    "unmatched_structures.json",
)


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _fiber_set(block) -> frozenset[int]:
    return frozenset(int(item[1:]) for item in block)


def _image_mask(mask: int, permutation: tuple[int, ...]) -> int:
    image = 0
    for point in range(4):
        if mask & (1 << point):
            image |= 1 << permutation[point]
    return image


def _cycle_type(permutation: tuple[int, ...]) -> list[int]:
    seen = set()
    lengths = []
    for start in range(len(permutation)):
        if start in seen:
            continue
        current = start
        length = 0
        while current not in seen:
            seen.add(current)
            current = permutation[current]
            length += 1
        lengths.append(length)
    return sorted(lengths)


def _orbit_partition(group: tuple[tuple[int, ...], ...]):
    remaining = set(range(16))
    orbits = []
    while remaining:
        representative = min(remaining)
        orbit = tuple(sorted({_image_mask(representative, element) for element in group}))
        orbits.append(orbit)
        remaining -= set(orbit)
    return tuple(orbits)


def _hasse_orbit_edges(orbits, orbit_by_mask):
    edges = set()
    for orbit_id, orbit in enumerate(orbits):
        for mask in orbit:
            for point in range(4):
                if not mask & (1 << point):
                    edges.add((orbit_id, orbit_by_mask[mask | (1 << point)]))
    return tuple(sorted(edges))


def _transitive_closure(nodes, edges):
    successors = {node: set() for node in nodes}
    for left, right in edges:
        successors[left].add(right)
    changed = True
    while changed:
        changed = False
        for node in nodes:
            expanded = set().union(*(successors[item] for item in successors[node])) if successors[node] else set()
            if not expanded <= successors[node]:
                successors[node] |= expanded
                changed = True
    return successors


def _lattice_tables(nodes, covers, occupancies):
    successors = _transitive_closure(nodes, covers)
    leq = lambda left, right: left == right or right in successors[left]
    meets = {}
    joins = {}
    for left in nodes:
        for right in nodes:
            lower = [node for node in nodes if leq(node, left) and leq(node, right)]
            upper = [node for node in nodes if leq(left, node) and leq(right, node)]
            maximal_lower = [
                node for node in lower if not any(node != other and leq(node, other) for other in lower)
            ]
            minimal_upper = [
                node for node in upper if not any(node != other and leq(other, node) for other in upper)
            ]
            if len(maximal_lower) != 1 or len(minimal_upper) != 1:
                return False, {}, {}
            meets[(left, right)] = maximal_lower[0]
            joins[(left, right)] = minimal_upper[0]
    return True, meets, joins


def build_local_four_analysis(root: Path) -> tuple[dict, dict, dict]:
    """Restrict the verified action and enumerate all local markings."""

    artifact_dir = root / "artifacts"
    prior_paths = {name: artifact_dir / name for name in PRIOR_ARTIFACTS}
    missing = [name for name, path in prior_paths.items() if not path.exists()]
    if missing:
        raise FileNotFoundError(f"missing verified artifacts: {missing}")

    partitions = _load(prior_paths["intrinsic_partitions.json"])
    generators = _load(prior_paths["minimal_generators.json"])
    refinement = _load(prior_paths["refinement_space.json"])
    transported_group = tuple(sorted(_fiber_group(generators)))

    systems = partitions["verified_action_block_systems"]
    pair_system = next(item for item in systems if item["block_size"] == 2)
    quad_systems = tuple(item for item in systems if item["block_size"] == 4)
    generation_system = next(item for item in systems if item["block_size"] == 8)
    pairs = tuple(_fiber_set(block) for block in pair_system["blocks"])
    generations = tuple(_fiber_set(block) for block in generation_system["blocks"])

    generation = generations[0]
    local_global_pair_ids = tuple(
        index for index, pair in enumerate(pairs) if pair <= generation
    )
    if len(local_global_pair_ids) != 4:
        raise ValueError("canonical generation does not contain four pair carriers")
    global_pair_lookup = {pair: index for index, pair in enumerate(pairs)}
    generation_stabilizer = tuple(
        element
        for element in transported_group
        if frozenset(element[point] for point in generation) == generation
    )
    restricted_elements = []
    for element in generation_stabilizer:
        local_permutation = []
        for pair_id in local_global_pair_ids:
            image_pair = frozenset(element[point] for point in pairs[pair_id])
            image_global_id = global_pair_lookup[image_pair]
            local_permutation.append(local_global_pair_ids.index(image_global_id))
        restricted_elements.append(tuple(local_permutation))
    local_group = tuple(sorted(set(restricted_elements)))
    if len(generation_stabilizer) != 32 or len(local_group) != 4:
        raise ValueError("verified local action orders changed")
    if len(generation_stabilizer) // len(local_group) != 8:
        raise ValueError("local restriction kernel order changed")

    identity = tuple(range(4))
    nonidentity = tuple(element for element in local_group if element != identity)
    is_klein_four = (
        len(nonidentity) == 3
        and all(_cycle_type(element) == [2, 2] for element in nonidentity)
    )
    if not is_klein_four:
        raise ValueError("local action is not the regular Klein four action")
    generator_pair = next(
        pair
        for pair in combinations(nonidentity, 2)
        if len(permutation_closure(list(pair))) == 4
    )

    orbits = _orbit_partition(local_group)
    orbit_by_mask = {
        mask: orbit_id for orbit_id, orbit in enumerate(orbits) for mask in orbit
    }
    complement_orbit = [orbit_by_mask[0xF ^ orbit[0]] for orbit in orbits]

    quad_matchings = []
    for system_id, system in enumerate(quad_systems):
        local_quad_masks = []
        for block in system["blocks"]:
            quad = _fiber_set(block)
            if quad <= generation:
                local_quad_masks.append(
                    sum(
                        1 << local_id
                        for local_id, pair_id in enumerate(local_global_pair_ids)
                        if pairs[pair_id] <= quad
                    )
                )
        if len(local_quad_masks) != 2:
            raise ValueError("quad system does not split the local generation")
        quad_matchings.append(
            {
                "quad_system_id": f"Q{system_id}",
                "local_configuration_masks": sorted(local_quad_masks),
                "local_orbit_id": orbit_by_mask[local_quad_masks[0]],
            }
        )
    if len({record["local_orbit_id"] for record in quad_matchings}) != 3:
        raise ValueError("quad systems do not match the three occupancy-two orbits")

    orbit_records = []
    for orbit_id, orbit in enumerate(orbits):
        representative = orbit[0]
        stabilizer = [
            element
            for element in local_group
            if _image_mask(representative, element) == representative
        ]
        matching = next(
            (
                record["quad_system_id"]
                for record in quad_matchings
                if record["local_orbit_id"] == orbit_id
            ),
            None,
        )
        orbit_records.append(
            {
                "orbit_id": f"L{orbit_id}",
                "representative_mask": f"0x{representative:x}",
                "representative": [
                    f"P{point}" for point in range(4) if representative & (1 << point)
                ],
                "member_masks": [f"0x{mask:x}" for mask in orbit],
                "occupancy": representative.bit_count(),
                "orbit_size": len(orbit),
                "stabilizer_order": len(stabilizer),
                "stabilizer_elements": [list(element) for element in stabilizer],
                "complement_orbit_id": f"L{complement_orbit[orbit_id]}",
                "compatible_quad_system": matching,
            }
        )

    occupancy_orbit_counts = Counter(record["occupancy"] for record in orbit_records)
    raw_cover_edges = tuple(
        (mask, mask | (1 << point))
        for mask in range(16)
        for point in range(4)
        if not mask & (1 << point)
    )
    orbit_cover_edges = _hasse_orbit_edges(orbits, orbit_by_mask)
    nodes = tuple(range(len(orbits)))
    occupancies = {index: orbits[index][0].bit_count() for index in nodes}
    is_lattice, meets, joins = _lattice_tables(nodes, orbit_cover_edges, occupancies)
    if not is_lattice:
        raise ValueError("local orbit poset unexpectedly fails to be a lattice")
    middle = tuple(index for index in nodes if occupancies[index] == 2)
    x, y, z = middle
    distributive_witness = {
        "x": f"L{x}",
        "y": f"L{y}",
        "z": f"L{z}",
        "x_meet_y_join_z": f"L{meets[(x, joins[(y, z)])]}",
        "x_meet_y_join_x_meet_z": f"L{joins[(meets[(x, y)], meets[(x, z)])]}",
    }
    if distributive_witness["x_meet_y_join_z"] == distributive_witness[
        "x_meet_y_join_x_meet_z"
    ]:
        raise ValueError("local orbit lattice distributivity witness failed")

    rank_two_masks = [mask for mask in range(16) if mask.bit_count() == 2]
    johnson_edges = tuple(
        (left, right)
        for left, right in combinations(rank_two_masks, 2)
        if (left ^ right).bit_count() == 2
    )
    johnson_orbit_edges = Counter(
        tuple(sorted((orbit_by_mask[left], orbit_by_mask[right])))
        for left, right in johnson_edges
    )
    if len(johnson_edges) != 12 or set(johnson_orbit_edges.values()) != {4}:
        raise ValueError("occupancy-two Johnson incidence changed")

    lifting_rows = []
    for record in orbit_records:
        occupancy = record["occupancy"]
        lifting_rows.append(
            {
                "local_orbit_id": record["orbit_id"],
                "survives": [
                    "local occupancy",
                    "local V4 orbit class",
                    "local stabilizer conjugacy class",
                ]
                + (["compatible member of the three-system quad family"] if occupancy == 2 else []),
                "lost_without_embedding_data": [
                    "identity of the containing generation",
                    "local-to-global pair-carrier IDs",
                    "choice of representative within the local orbit",
                ],
                "available_only_after_global_placement": [
                    "cross-generation pair-quotient incidence",
                    "fiber and bridge incidence carried by each pair",
                    "residual-star and motif incidence",
                    "stabilizer inside the full transported action",
                ],
                "required_interface_payload": [
                    "generation ID",
                    "bijection from P0..P3 to that generation's four pair carriers",
                ],
            }
        )

    prior_hashes = {name: _hash(path) for name, path in prior_paths.items()}
    local_space = {
        "schema": "phase6d.local-four-configuration-space.v1",
        "immutability": {
            "inputs_read_only": True,
            "prior_artifact_sha256": prior_hashes,
        },
        "definition": {
            "carrier_set": ["P0", "P1", "P2", "P3"],
            "carrier_origin": {
                f"P{local_id}": f"P{global_id:02d}"
                for local_id, global_id in enumerate(local_global_pair_ids)
            },
            "containing_generation": [f"F{point:02d}" for point in sorted(generation)],
            "configuration": "an abstract subset of the four local pair carriers",
        },
        "raw_configuration_count": 16,
        "raw_configurations": [
            {
                "mask": f"0x{mask:x}",
                "members": [f"P{point}" for point in range(4) if mask & (1 << point)],
                "occupancy": mask.bit_count(),
            }
            for mask in range(16)
        ],
        "occupancy_counts": dict(Counter(mask.bit_count() for mask in range(16))),
        "local_symmetry": {
            "containing_generation_stabilizer_order": len(generation_stabilizer),
            "restriction_kernel_order": len(generation_stabilizer) // len(local_group),
            "restricted_image_order": len(local_group),
            "group_type": "V4",
            "is_regular_on_carriers": all(
                sum(element[point] == point for point in range(4)) == 0
                for element in nonidentity
            ),
            "elements": [list(element) for element in local_group],
            "cycle_types": [
                {"permutation": list(element), "cycle_type": _cycle_type(element)}
                for element in local_group
            ],
            "generators": [list(element) for element in generator_pair],
            "generator_closure_order": len(permutation_closure(list(generator_pair))),
        },
        "occupancy_two": {
            "raw_configuration_count": 6,
            "orbit_count": occupancy_orbit_counts[2],
            "quad_system_correspondence": quad_matchings,
            "inherited_pair_carrier_adjacency_edges": 0,
            "equal_occupancy_exchange_graph": {
                "type": "Johnson graph J(4,2), equivalently the octahedral graph",
                "vertices": 6,
                "edges": len(johnson_edges),
                "degree": 4,
                "local_orbits_are_three_pairs_of_opposite_vertices": True,
                "edges_between_each_two_distinct_local_orbits": {
                    f"L{left}-L{right}": count
                    for (left, right), count in sorted(johnson_orbit_edges.items())
                },
            },
        },
        "lifting_interface": lifting_rows,
    }

    local_orbits = {
        "schema": "phase6d.local-four-orbits.v1",
        "group_order": len(local_group),
        "orbit_count": len(orbits),
        "orbit_counts_by_occupancy": dict(sorted(occupancy_orbit_counts.items())),
        "records": orbit_records,
        "orbit_stabilizer_verified": all(
            record["orbit_size"] * record["stabilizer_order"] == len(local_group)
            for record in orbit_records
        ),
        "occupancy_is_complete": all(count == 1 for count in occupancy_orbit_counts.values()),
        "occupancy_split": {
            "occupancy": 2,
            "orbit_ids": [record["orbit_id"] for record in orbit_records if record["occupancy"] == 2],
            "reason": "the three complementary pairings are the three recovered quad refinements",
        },
        "complement": {
            "orbit_map": {
                f"L{orbit_id}": f"L{target}"
                for orbit_id, target in enumerate(complement_orbit)
            },
            "self_complementary_orbit_ids": [
                f"L{orbit_id}"
                for orbit_id, target in enumerate(complement_orbit)
                if orbit_id == target
            ],
            "self_complementary_raw_configurations": [],
            "adds_new_orbit_partition": False,
        },
        "distinguished": {
            "maximal_symmetry_orbits": [
                record["orbit_id"] for record in orbit_records if record["stabilizer_order"] == 4
            ],
            "minimal_symmetry_orbits": [
                record["orbit_id"] for record in orbit_records if record["stabilizer_order"] == 1
            ],
            "exceptional_occupancy_two_orbits": [
                record["orbit_id"] for record in orbit_records if record["occupancy"] == 2
            ],
            "canonicality_boundary": "minimum masks are deterministic representatives; no occupancy-two orbit is preferred",
        },
    }

    local_lattice = {
        "schema": "phase6d.local-four-lattice.v1",
        "raw": {
            "type": ["Boolean algebra B4", "Boolean lattice", "face poset of a 3-simplex", "4-cube vertex graph"],
            "rank_counts": {0: 1, 1: 4, 2: 6, 3: 4, 4: 1},
            "cover_edge_count": len(raw_cover_edges),
            "cover_edges": [[f"0x{left:x}", f"0x{right:x}"] for left, right in raw_cover_edges],
        },
        "orbit_poset": {
            "rank_counts": dict(sorted(occupancy_orbit_counts.items())),
            "cover_edges": [[f"L{left}", f"L{right}"] for left, right in orbit_cover_edges],
            "diagram_layers": [
                [record["orbit_id"] for record in orbit_records if record["occupancy"] == rank]
                for rank in range(5)
            ],
            "is_lattice": is_lattice,
            "is_distributive": False,
            "middle_interval_type": "M3 diamond lattice",
            "distributivity_counterexample": distributive_witness,
        },
        "complement": {
            "is_order_reversing_involution_on_orbits": all(
                complement_orbit[complement_orbit[index]] == index for index in nodes
            ),
            "is_lattice_complement_on_orbit_lattice": False,
            "reason": "each occupancy-two orbit is fixed by set complementation, so its meet with its image is itself rather than the lattice bottom",
        },
    }
    return local_space, local_orbits, local_lattice
