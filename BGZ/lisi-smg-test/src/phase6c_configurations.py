"""Exact configuration-space analysis on the 24 transported fiber carriers."""

from __future__ import annotations

from array import array
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import ceil, comb, log2
from pathlib import Path
import json

from .phase6_compare import _fiber_group


PRIOR_ARTIFACTS = (
    "24cell_incidence.json",
    "24cell_overlap_graph.json",
    "admissible_extensions.json",
    "bridge_graph.json",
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


def _fiber_index(name: str) -> int:
    return int(name[1:])


def _mask(items) -> int:
    value = 0
    for item in items:
        value |= 1 << item
    return value


def _action_tables(group: tuple[tuple[int, ...], ...]):
    """Build two 12-bit lookup tables for each 24-point permutation."""

    tables = []
    for permutation in group:
        low = [0] * 4096
        high = [0] * 4096
        for value in range(1, 4096):
            bit = value & -value
            index = bit.bit_length() - 1
            low[value] = low[value ^ bit] | (1 << permutation[index])
            high[value] = high[value ^ bit] | (1 << permutation[index + 12])
        tables.append((low, high))
    return tuple(tables)


def _act(mask: int, table) -> int:
    return table[0][mask & 0xFFF] | table[1][mask >> 12]


def _canonical(mask: int, tables) -> int:
    return min(_act(mask, table) for table in tables)


def _enumerate_orbits(tables):
    """Enumerate all subset orbits and retain a direct mask-to-orbit index."""

    configuration_count = 1 << 24
    orbit_by_mask = array("i", [-1]) * configuration_count
    representatives: list[int] = []
    orbit_sizes: list[int] = []
    for candidate in range(configuration_count):
        if orbit_by_mask[candidate] != -1:
            continue
        images = {_act(candidate, table) for table in tables}
        orbit_id = len(representatives)
        representatives.append(candidate)
        orbit_sizes.append(len(images))
        for image in images:
            orbit_by_mask[image] = orbit_id
    if any(orbit_id < 0 for orbit_id in orbit_by_mask):
        raise ValueError("configuration orbit enumeration is incomplete")
    return orbit_by_mask, representatives, orbit_sizes


def _component_count(mask: int, neighbor_masks: tuple[int, ...]) -> int:
    remaining = mask
    components = 0
    while remaining:
        components += 1
        frontier = remaining & -remaining
        remaining ^= frontier
        while frontier:
            expanded = 0
            bits = frontier
            while bits:
                bit = bits & -bits
                bits ^= bit
                expanded |= neighbor_masks[bit.bit_length() - 1]
            frontier = expanded & remaining
            remaining ^= frontier
    return components


def _canonical_generation_profile(mask: int, generation_masks, generation_actions):
    profile = tuple((mask & block).bit_count() for block in generation_masks)
    return min(
        tuple(profile[permutation[index]] for index in range(3))
        for permutation in generation_actions
    )


def build_configuration_analysis(root: Path) -> tuple[dict, dict, dict, dict]:
    """Enumerate and characterize every order-96 orbit of fiber markings."""

    artifact_dir = root / "artifacts"
    prior_paths = {name: artifact_dir / name for name in PRIOR_ARTIFACTS}
    missing = [name for name, path in prior_paths.items() if not path.exists()]
    if missing:
        raise FileNotFoundError(f"missing verified artifacts: {missing}")

    fiber_graph = _load(prior_paths["fiber_graph.json"])
    partitions = _load(prior_paths["intrinsic_partitions.json"])
    generators = _load(prior_paths["minimal_generators.json"])
    refinement = _load(prior_paths["refinement_space.json"])
    group = tuple(sorted(_fiber_group(generators)))
    tables = _action_tables(group)

    systems = partitions["verified_action_block_systems"]
    pair_system = next(item for item in systems if item["block_size"] == 2)
    quad_systems = tuple(item for item in systems if item["block_size"] == 4)
    generation_system = next(item for item in systems if item["block_size"] == 8)
    pair_masks = tuple(_mask(_fiber_index(item) for item in block) for block in pair_system["blocks"])
    generation_masks = tuple(
        _mask(_fiber_index(item) for item in block) for block in generation_system["blocks"]
    )
    quad_masks = tuple(
        tuple(_mask(_fiber_index(item) for item in block) for block in system["blocks"])
        for system in quad_systems
    )
    generation_lookup = {block: index for index, block in enumerate(generation_masks)}
    generation_actions = tuple(
        sorted(
            {
                tuple(
                    generation_lookup[_act(block, table)] for block in generation_masks
                )
                for table in tables
            }
        )
    )

    quotient_edges = tuple(
        (_fiber_index(record["left"]), _fiber_index(record["right"]))
        for record in fiber_graph["fiber_pairs"]
        if record["bridge_count"] == 1
    )
    neighbor_masks = [0] * 24
    for left, right in quotient_edges:
        neighbor_masks[left] |= 1 << right
        neighbor_masks[right] |= 1 << left
    neighbor_masks = tuple(neighbor_masks)
    triangle_masks = tuple(
        _mask(_fiber_index(item) for item in triangle)
        for triangle in fiber_graph["quotient"]["triangles"]
    )
    octahedron_masks = tuple(
        _mask(_fiber_index(item) for item in octahedron)
        for octahedron in fiber_graph["quotient"]["induced_octahedra"]
    )
    star_masks = tuple(
        _mask(_fiber_index(item) for item in record["attached_fibers"])
        for record in partitions["residual_star_to_octahedron_bijection"]
    )

    orbit_by_mask, representatives, orbit_sizes = _enumerate_orbits(tables)
    orbit_count = len(representatives)
    occupancy_orbit_counts = Counter(mask.bit_count() for mask in representatives)
    stabilizer_distribution = Counter(len(group) // size for size in orbit_sizes)

    orbit_records = []
    invariant_rows = []
    coarse_signature_to_orbits = defaultdict(list)
    independent_orbits = []
    extrema = {
        occupancy: {"minimum_edges": None, "maximum_edges": None, "minimum_orbits": [], "maximum_orbits": []}
        for occupancy in range(25)
    }
    for orbit_id, (mask, orbit_size) in enumerate(zip(representatives, orbit_sizes, strict=True)):
        occupancy = mask.bit_count()
        internal_edges = sum((mask & neighbor_masks[index]).bit_count() for index in range(24) if mask & (1 << index)) // 2
        boundary_edges = 8 * occupancy - 2 * internal_edges
        components = _component_count(mask, neighbor_masks) if mask else 0
        degree_histogram = [0] * 9
        for index in range(24):
            if mask & (1 << index):
                degree_histogram[(mask & neighbor_masks[index]).bit_count()] += 1
        generation_profile = _canonical_generation_profile(
            mask, generation_masks, generation_actions
        )
        pair_histogram_counter = Counter((mask & pair).bit_count() for pair in pair_masks)
        pair_histogram = tuple(pair_histogram_counter[index] for index in range(3))
        star_histogram_counter = Counter((mask & star).bit_count() for star in star_masks)
        star_histogram = tuple(star_histogram_counter[index] for index in range(7))
        triangle_count = sum(mask & triangle == triangle for triangle in triangle_masks)
        octahedron_count = sum(mask & octahedron == octahedron for octahedron in octahedron_masks)
        quad_profiles = tuple(
            tuple(sorted((mask & quad).bit_count() for quad in system))
            for system in quad_masks
        )
        coarse_signature = (
            occupancy,
            internal_edges,
            components,
            tuple(degree_histogram),
            generation_profile,
            pair_histogram,
            star_histogram,
            triangle_count,
            octahedron_count,
            quad_profiles,
        )
        coarse_signature_to_orbits[coarse_signature].append(orbit_id)
        orbit_records.append(
            [f"0x{mask:06x}", occupancy, orbit_size, len(group) // orbit_size]
        )
        invariant_rows.append(
            [
                internal_edges,
                boundary_edges,
                components,
                degree_histogram,
                list(generation_profile),
                list(pair_histogram),
                list(star_histogram),
                triangle_count,
                octahedron_count,
                [list(profile) for profile in quad_profiles],
            ]
        )
        if internal_edges == 0:
            independent_orbits.append(orbit_id)
        row = extrema[occupancy]
        if row["minimum_edges"] is None or internal_edges < row["minimum_edges"]:
            row["minimum_edges"] = internal_edges
            row["minimum_orbits"] = [orbit_id]
        elif internal_edges == row["minimum_edges"]:
            row["minimum_orbits"].append(orbit_id)
        if row["maximum_edges"] is None or internal_edges > row["maximum_edges"]:
            row["maximum_edges"] = internal_edges
            row["maximum_orbits"] = [orbit_id]
        elif internal_edges == row["maximum_edges"]:
            row["maximum_orbits"].append(orbit_id)

    upper_offsets = [0]
    upper_neighbors = []
    upper_sets = []
    full_mask = (1 << 24) - 1
    for orbit_id, mask in enumerate(representatives):
        neighbors = sorted(
            {
                orbit_by_mask[mask | (1 << index)]
                for index in range(24)
                if not mask & (1 << index)
            }
        )
        if any(representatives[neighbor].bit_count() != mask.bit_count() + 1 for neighbor in neighbors):
            raise ValueError("orbit cover relation changes rank by more than one")
        upper_sets.append(frozenset(neighbors))
        upper_neighbors.extend(neighbors)
        upper_offsets.append(len(upper_neighbors))

    non_lattice_witness = None
    rank_two = [
        orbit_id for orbit_id, mask in enumerate(representatives) if mask.bit_count() == 2
    ]
    for left, right in combinations(rank_two, 2):
        common = sorted(upper_sets[left] & upper_sets[right])
        if len(common) > 1:
            non_lattice_witness = {
                "left_orbit": left,
                "right_orbit": right,
                "distinct_minimal_upper_bounds": common,
            }
            break
    if non_lattice_witness is None:
        raise ValueError("no executable non-lattice witness was recovered")

    complement_orbit = [orbit_by_mask[full_mask ^ mask] for mask in representatives]
    self_complementary_orbits = [
        orbit_id for orbit_id, complement in enumerate(complement_orbit) if orbit_id == complement
    ]
    maximum_independent_occupancy = max(
        representatives[orbit_id].bit_count() for orbit_id in independent_orbits
    )
    maximum_independent_orbits = [
        orbit_id
        for orbit_id in independent_orbits
        if representatives[orbit_id].bit_count() == maximum_independent_occupancy
    ]

    generation_orbit_ids = sorted({orbit_by_mask[mask] for mask in generation_masks})
    pair_orbit_ids_by_separation = defaultdict(set)
    for record in fiber_graph["fiber_pairs"]:
        left = _fiber_index(record["left"])
        right = _fiber_index(record["right"])
        key = (
            record["quotient_distance"],
            record["minimum_full_fiber_graph_distance"],
            record["bridge_count"],
        )
        pair_orbit_ids_by_separation[str(key)].add(orbit_by_mask[(1 << left) | (1 << right)])
    star_orbit_ids = sorted({orbit_by_mask[mask] for mask in star_masks})

    collision_histogram = Counter(
        len(orbit_ids) for orbit_ids in coarse_signature_to_orbits.values()
    )
    unique_coarse_orbits = sum(
        1 for orbit_ids in coarse_signature_to_orbits.values() if len(orbit_ids) == 1
    )

    prior_hashes = {name: _hash(path) for name, path in prior_paths.items()}
    fiber_vertex_orbit_refinement = refinement["natural_refinements"][
        "fiber_vertex_orbit_refinement"
    ]
    if len(fiber_vertex_orbit_refinement) != 5 or any(
        row["per_fiber_counts"] != [4] for row in fiber_vertex_orbit_refinement
    ):
        raise ValueError("verified fiber-vertex orbit incidence changed")
    configuration_space = {
        "schema": "phase6c.configuration-space.v1",
        "immutability": {
            "inputs_read_only": True,
            "prior_artifact_sha256": prior_hashes,
        },
        "definition": {
            "carrier_set": "24 canonical transported fibers F00..F23",
            "active_configuration": "a subset A of the carrier set; membership is an abstract binary marking",
            "equivalent_configuration": "two subsets in the same orbit under the verified order-96 transported action",
            "excluded_alternatives": "vertex-level, edge-level, motif-level, and heterogeneous markings require separate carrier declarations and are not inferred",
        },
        "raw_configuration_count": 1 << 24,
        "occupancy_counts": {str(k): comb(24, k) for k in range(25)},
        "orbit_count": orbit_count,
        "orbit_counts_by_occupancy": {
            str(k): occupancy_orbit_counts[k] for k in range(25)
        },
        "incidence_contract": {
            "active_fibers": "members of A",
            "active_internal_bridges": "quotient edges with both endpoints in A",
            "boundary_bridges": "quotient edges with exactly one endpoint in A",
            "active_quotient_graph": "subgraph induced by A",
            "star_overlap": "number of a residual star's six attached fibers lying in A",
            "partition_profile": "occupancy of A in generation, quad, and antipodal-pair blocks",
            "motif_containment": "a quotient triangle or octahedron is contained when all its fibers lie in A",
            "verified_invariant_vertex_subsets": "the active fiber union meets each of the five verified 96-vertex fiber orbits in 4*|A| vertices",
        },
        "quantities_determined_by_occupancy_alone": {
            "active_fibers": "k",
            "active_target_vertices_in_fibers": "20*k",
            "internal_dodecahedral_edges_before_cross_fiber_bridges": "30*k",
            "sum_of_quotient_degrees": "8*k",
            "intersection_with_each_verified_96_vertex_fiber_orbit": "4*k",
            "inactive_fibers": "24-k",
        },
        "distinguished_configurations": {
            "maximal_verified_symmetry": {
                "orbit_ids": [0, orbit_by_mask[full_mask]],
                "description": "empty and full markings are the only fixed configurations because the fiber action is transitive",
            },
            "minimum_stabilizer_order": min(stabilizer_distribution),
            "minimum_stabilizer_orbit_count": stabilizer_distribution[min(stabilizer_distribution)],
            "stabilizer_order_distribution": dict(sorted(stabilizer_distribution.items())),
            "generation_block_orbit_ids": generation_orbit_ids,
            "star_attachment_orbit_ids": star_orbit_ids,
            "pair_configuration_orbits_by_separation": {
                key: sorted(value) for key, value in pair_orbit_ids_by_separation.items()
            },
            "maximum_independent_occupancy": maximum_independent_occupancy,
            "maximum_independent_orbit_ids": maximum_independent_orbits,
            "self_complementary_orbit_count": len(self_complementary_orbits),
        },
        "edge_extrema_by_occupancy": {
            str(k): value for k, value in extrema.items()
        },
    }

    configuration_orbits = {
        "schema": "phase6c.configuration-orbits.v1",
        "group": {
            "name": "verified transported fiber action",
            "order": len(group),
        },
        "carrier_order": [f"F{index:02d}" for index in range(24)],
        "representative_encoding": "six-hex-digit 24-bit mask; bit i marks carrier Fi active",
        "record_columns": [
            "canonical_mask",
            "occupancy",
            "orbit_size",
            "stabilizer_order",
        ],
        "records": orbit_records,
        "burnside_check": {
            "sum_of_orbit_sizes": sum(orbit_sizes),
            "equals_raw_configuration_count": sum(orbit_sizes) == 1 << 24,
            "orbit_stabilizer_verified": all(
                size * (len(group) // size) == len(group) for size in orbit_sizes
            ),
        },
    }

    configuration_lattice = {
        "schema": "phase6c.configuration-lattice.v1",
        "full_configuration_structure": {
            "type": ["Boolean algebra B24", "Boolean lattice", "face poset of a 23-simplex", "24-cube vertex graph under one-bit adjacency"],
            "order": "subset inclusion",
            "meet": "intersection",
            "join": "union",
            "complement": "carrier-set complement",
            "rank": "occupancy",
            "hasse_edge_count": 24 * (1 << 23),
            "configuration_adjacency_degree": 24,
        },
        "orbit_poset": {
            "definition": "[A] <= [B] when representatives exist with A subset B",
            "node_count": orbit_count,
            "rank_counts": {str(k): occupancy_orbit_counts[k] for k in range(25)},
            "cover_edge_count": len(upper_neighbors),
            "upper_cover_csr": {
                "offsets": upper_offsets,
                "neighbors": upper_neighbors,
            },
            "canonical_neighborhood_rule": "upper covers are listed by orbit ID; lower covers are the reverse relation",
            "is_graded_poset": True,
            "is_lattice": False,
            "non_lattice_witness": non_lattice_witness,
        },
        "complement_orbit_by_orbit_id": complement_orbit,
        "self_complementary_orbit_ids": self_complementary_orbits,
    }

    configuration_invariants = {
        "schema": "phase6c.configuration-invariants.v1",
        "orbit_alignment": "row i describes orbit i in configuration_orbits.json",
        "row_columns": [
            "induced_quotient_edges",
            "boundary_bridges",
            "induced_component_count",
            "induced_degree_histogram_0_to_8",
            "canonical_C3_generation_occupancy",
            "antipodal_pair_occupancy_histogram_0_to_2",
            "star_overlap_histogram_0_to_6",
            "contained_quotient_triangles",
            "contained_quotient_octahedra",
            "three_quad_system_occupancy_profiles",
        ],
        "rows": invariant_rows,
        "minimal_complete_descriptor": {
            "self_contained": "canonical 24-bit representative under the named order-96 action",
            "indexed": "orbit ID in the canonical ascending representative table",
            "information_theoretic_minimum_bits_for_orbit_id": ceil(log2(orbit_count)),
            "canonical_mask_bits": 24,
        },
        "coarse_structural_signature": {
            "fields": [
                "occupancy",
                "induced edges and components",
                "induced degree histogram",
                "generation profile",
                "pair profile",
                "star profile",
                "contained triangle and octahedron counts",
                "quad-system profiles",
            ],
            "signature_count": len(coarse_signature_to_orbits),
            "uniquely_identified_orbit_count": unique_coarse_orbits,
            "collision_size_distribution": dict(sorted(collision_histogram.items())),
            "maximum_collision_size": max(collision_histogram),
            "is_complete": len(coarse_signature_to_orbits) == orbit_count,
        },
        "derived_or_redundant": {
            "occupancy": "derived from canonical mask popcount",
            "boundary_bridges": "derived as 8*occupancy - 2*induced_edges",
            "stabilizer_order": "derived as 96/orbit_size",
            "orbit_size": "derived from the canonical mask and group action",
            "complement_occupancy": "derived as 24-occupancy",
        },
        "necessity_vs_freedom": [
            {
                "property": "configuration carrier set",
                "classification": "MATHEMATICALLY_REQUIRED_BY_PHASE6C_DEFINITION",
                "boundary": "fiber carriers are selected explicitly; other carrier theories are unconstrained",
            },
            {
                "property": "subset configuration space and Boolean operations",
                "classification": "MATHEMATICALLY_REQUIRED",
                "boundary": "forced once binary fiber marking is defined",
            },
            {
                "property": "orbit equivalence, size, and stabilizer",
                "classification": "MATHEMATICALLY_EQUIVALENT_UNDER_SYMMETRY",
                "boundary": "fixed by the verified order-96 action",
            },
            {
                "property": "incidence signatures",
                "classification": "MATHEMATICALLY_REQUIRED",
                "boundary": "derived from verified adjacency, stars, motifs, and partitions",
            },
            {
                "property": "choice of orbit representative",
                "classification": "MATHEMATICALLY_EQUIVALENT_UNDER_SYMMETRY",
                "boundary": "minimum numeric mask is a deterministic convention",
            },
            {
                "property": "selection of a particular active configuration",
                "classification": "MATHEMATICALLY_UNCONSTRAINED",
                "boundary": "no selection rule is present",
            },
            {
                "property": "meaning of activity",
                "classification": "MATHEMATICALLY_UNCONSTRAINED",
                "boundary": "activity is only set membership",
            },
            {
                "property": "transition or neighborhood preference",
                "classification": "MATHEMATICALLY_UNCONSTRAINED",
                "boundary": "one-bit adjacency exists, but no preferred move or direction exists",
            },
        ],
        "negative_results": [
            "occupancy does not classify configuration orbits",
            "the tested coarse incidence signature is not a complete invariant" if len(coarse_signature_to_orbits) != orbit_count else "the tested coarse incidence signature is complete",
            "the orbit poset is not a lattice",
            "no nontrivial configuration is fixed by the full verified order-96 action",
            "no active configuration is selected by the transported object",
            "no transition rule or preferred configuration adjacency is present",
        ],
    }
    return configuration_space, configuration_orbits, configuration_lattice, configuration_invariants
