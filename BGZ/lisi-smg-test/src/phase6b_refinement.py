"""Constrained exploration of refinements of the verified transported object."""

from __future__ import annotations

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
import json

from .phase6_compare import _fiber_group


PRIOR_ARTIFACTS = (
    "24cell_incidence.json",
    "24cell_overlap_graph.json",
    "bridge_graph.json",
    "fiber_graph.json",
    "fiber_orbits.json",
    "inscribed_24cells.json",
    "interface_map.json",
    "intrinsic_partitions.json",
    "lisi_120cell_transport.json",
    "lisi_24cell_embedding.json",
    "minimal_generators.json",
    "phase12_dual_incidence.json",
    "preservation_table.json",
    "unmatched_structures.json",
)


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _ids(block: list[str]) -> frozenset[int]:
    return frozenset(int(item[1:]) for item in block)


def _name_set(block: frozenset[int]) -> list[str]:
    return [f"F{item:02d}" for item in sorted(block)]


def _image(block: frozenset[int], permutation: tuple[int, ...]) -> frozenset[int]:
    return frozenset(permutation[item] for item in block)


def _action_on_blocks(group, blocks: tuple[frozenset[int], ...]):
    lookup = {block: index for index, block in enumerate(blocks)}
    return tuple(
        tuple(lookup[_image(block, permutation)] for block in blocks)
        for permutation in group
    )


def _section_orbits(
    group,
    generation_action,
    pair_action,
    pairs_by_generation: tuple[tuple[int, ...], ...],
):
    choices = set(product(*pairs_by_generation))
    remaining = set(choices)
    orbits = []
    for seed in sorted(choices):
        if seed not in remaining:
            continue
        orbit = set()
        for permutation, generation_permutation, pair_permutation in zip(
            group, generation_action, pair_action, strict=True
        ):
            image = [None] * len(seed)
            for generation, pair_id in enumerate(seed):
                image[generation_permutation[generation]] = pair_permutation[pair_id]
            orbit.add(tuple(image))
        orbits.append(tuple(sorted(orbit)))
        remaining -= orbit
    return tuple(orbits)


def build_refinement_analysis(root: Path) -> tuple[dict, dict, dict]:
    """Return Phase 6B records while treating all prior files as read-only."""

    artifact_dir = root / "artifacts"
    prior_paths = {name: artifact_dir / name for name in PRIOR_ARTIFACTS}
    missing = [name for name, path in prior_paths.items() if not path.exists()]
    if missing:
        raise FileNotFoundError(f"missing verified artifacts: {missing}")

    fiber_graph = _load(prior_paths["fiber_graph.json"])
    bridge_graph = _load(prior_paths["bridge_graph.json"])
    orbit_data = _load(prior_paths["fiber_orbits.json"])
    partition_data = _load(prior_paths["intrinsic_partitions.json"])
    generators = _load(prior_paths["minimal_generators.json"])
    group = tuple(sorted(_fiber_group(generators)))

    systems = partition_data["verified_action_block_systems"]
    pair_system = next(item for item in systems if item["block_size"] == 2)
    quad_systems = tuple(item for item in systems if item["block_size"] == 4)
    generation_system = next(item for item in systems if item["block_size"] == 8)
    pairs = tuple(_ids(block) for block in pair_system["blocks"])
    generations = tuple(_ids(block) for block in generation_system["blocks"])
    pair_lookup = {pair: index for index, pair in enumerate(pairs)}
    pairs_by_generation = tuple(
        tuple(index for index, pair in enumerate(pairs) if pair <= generation)
        for generation in generations
    )

    generation_action = _action_on_blocks(group, generations)
    pair_action = _action_on_blocks(group, pairs)
    induced_generation_action = tuple(sorted(set(generation_action)))
    induced_pair_action = tuple(sorted(set(pair_action)))

    local_pair_actions = []
    for generation_id, local_pairs in enumerate(pairs_by_generation):
        stabilizer_rows = [
            pair_permutation
            for generation_permutation, pair_permutation in zip(
                generation_action, pair_action, strict=True
            )
            if generation_permutation[generation_id] == generation_id
        ]
        local_action = {
            tuple(local_pairs.index(permutation[pair_id]) for pair_id in local_pairs)
            for permutation in stabilizer_rows
        }
        local_pair_actions.append(
            {
                "generation_id": f"G{generation_id}",
                "stabilizer_order": len(stabilizer_rows),
                "induced_local_action_order": len(local_action),
                "local_orbit_sizes": [
                    len({permutation[point] for permutation in local_action})
                    for point in (0,)
                ],
                "transitive_on_four_pairs": len(
                    {permutation[0] for permutation in local_action}
                )
                == 4,
            }
        )

    section_orbits = _section_orbits(
        group, generation_action, pair_action, pairs_by_generation
    )
    ordering_set = set(permutations(range(3)))
    ordering_orbits = []
    remaining_orderings = set(ordering_set)
    while remaining_orderings:
        seed = min(remaining_orderings)
        orbit = {
            tuple(permutation[index] for index in seed)
            for permutation in generation_action
        }
        ordering_orbits.append(tuple(sorted(orbit)))
        remaining_orderings -= orbit

    refinement_paths = []
    for system_id, system in enumerate(quad_systems):
        quads = tuple(_ids(block) for block in system["blocks"])
        generation_refinement = all(
            any(quad <= generation for generation in generations) for quad in quads
        )
        pair_refinement = all(any(pair <= quad for quad in quads) for pair in pairs)
        splits = []
        for generation_id, generation in enumerate(generations):
            local_quads = tuple(quad for quad in quads if quad <= generation)
            splits.append(
                {
                    "generation_id": f"G{generation_id}",
                    "quad_blocks": [_name_set(quad) for quad in local_quads],
                    "pair_blocks_per_quad": [
                        [
                            f"P{pair_id:02d}"
                            for pair_id, pair in enumerate(pairs)
                            if pair <= quad
                        ]
                        for quad in local_quads
                    ],
                }
            )
        refinement_paths.append(
            {
                "path_id": f"Q{system_id}",
                "chain": "8-fiber generation -> two 4-fiber blocks -> four 2-fiber antipodal pairs -> fibers",
                "refines_generation_system": generation_refinement,
                "is_refined_by_pair_system": pair_refinement,
                "generation_splits": splits,
            }
        )

    local_quad_splits_exhaust_perfect_matchings = []
    for generation_id, local_pairs in enumerate(pairs_by_generation):
        recovered = set()
        for path in refinement_paths:
            pair_blocks = path["generation_splits"][generation_id]["pair_blocks_per_quad"]
            recovered.add(
                frozenset(
                    frozenset(int(pair_id[1:]) for pair_id in pair_block)
                    for pair_block in pair_blocks
                )
            )
        expected = {
            frozenset((frozenset(pair), frozenset(set(local_pairs) - set(pair))))
            for pair in combinations(local_pairs, 2)
        }
        local_quad_splits_exhaust_perfect_matchings.append(recovered == expected)

    generation_of_fiber = {
        fiber: generation_id
        for generation_id, generation in enumerate(generations)
        for fiber in generation
    }
    quotient_edges = [
        (int(record["left"][1:]), int(record["right"][1:]))
        for record in fiber_graph["fiber_pairs"]
        if record["bridge_count"] == 1
    ]
    generation_edge_counts = Counter(
        tuple(sorted((generation_of_fiber[left], generation_of_fiber[right])))
        for left, right in quotient_edges
    )
    local_neighbor_profiles = []
    for fiber in range(24):
        counts = Counter(
            generation_of_fiber[right if left == fiber else left]
            for left, right in quotient_edges
            if fiber in (left, right)
        )
        local_neighbor_profiles.append(tuple(counts.get(index, 0) for index in range(3)))

    pair_of_fiber = {
        fiber: pair_id for pair_id, pair in enumerate(pairs) for fiber in pair
    }
    pair_edge_multiplicity = Counter(
        tuple(sorted((pair_of_fiber[left], pair_of_fiber[right])))
        for left, right in quotient_edges
    )
    pair_simple_edges = tuple(sorted(pair_edge_multiplicity))
    pair_generation = {
        pair_id: generation_id
        for generation_id, pair_ids in enumerate(pairs_by_generation)
        for pair_id in pair_ids
    }
    complete_tripartite = (
        len(pair_simple_edges) == 48
        and all(pair_generation[left] != pair_generation[right] for left, right in pair_simple_edges)
        and set(pair_edge_multiplicity.values()) == {2}
    )

    def generation_profile(fiber_names):
        return tuple(
            sorted(Counter(generation_of_fiber[int(name[1:])] for name in fiber_names).values())
        )

    triangle_profiles = Counter(
        generation_profile(triangle) for triangle in fiber_graph["quotient"]["triangles"]
    )
    octahedron_profiles = Counter(
        generation_profile(octahedron)
        for octahedron in fiber_graph["quotient"]["induced_octahedra"]
    )
    star_profiles = Counter(
        generation_profile(star["attached_fibers"])
        for star in partition_data["residual_star_to_octahedron_bijection"]
    )

    verified_orbits = orbit_data["verified_group"]
    full_orbits = orbit_data["full_fiber_partition_automorphism_group"]
    target_fiber_orbits = [
        record
        for record in verified_orbits["target_vertex_orbits"]
        if record["fiber_vertices"]
    ]
    fiber_vertex_orbit_counts = []
    fiber_records = fiber_graph["fibers"]
    for orbit in target_fiber_orbits:
        vertices = set(orbit["vertices"])
        counts = [
            len(vertices & set(record["target_vertices"])) for record in fiber_records
        ]
        fiber_vertex_orbit_counts.append(
            {
                "orbit_id": orbit["orbit_id"],
                "global_size": orbit["size"],
                "per_fiber_counts": sorted(set(counts)),
            }
        )

    hashes = {name: _hash(path) for name, path in prior_paths.items()}
    reference_paths = {
        "lisi_pdf": root / "references" / "cpt_and_triality_lisi.pdf",
        "smg": root / "references" / "smg_v2.1_concat.md",
    }

    refinement_space = {
        "schema": "phase6b.refinement-space.v1",
        "immutability": {
            "inputs_read_only": True,
            "prior_artifact_sha256": hashes,
            "reference_sha256": {
                name: _hash(path) for name, path in reference_paths.items()
            },
        },
        "classification_contract": {
            "mathematically_required": "present in and forced by the verified input structure",
            "mathematically_admissible": "can be added consistently but is not selected by the verified input structure",
            "mathematically_unconstrained": "not determined by the verified structure; arbitrary decorations form an unbounded family",
        },
        "mathematically_required": {
            "generation_partition": {
                "block_count": 3,
                "block_size": 8,
                "blocks": [_name_set(block) for block in generations],
                "induced_verified_action_order": len(set(generation_action)),
                "induced_action_type": "C3",
                "transitive": len({permutation[0] for permutation in generation_action}) == 3,
            },
            "antipodal_pairs_per_generation": [
                [f"P{pair_id:02d}" for pair_id in pair_ids]
                for pair_ids in pairs_by_generation
            ],
            "generation_quotient": {
                "within_generation_edges": sum(
                    count for pair, count in generation_edge_counts.items() if pair[0] == pair[1]
                ),
                "between_generation_edge_counts": {
                    f"G{left}-G{right}": generation_edge_counts[(left, right)]
                    for left, right in combinations(range(3), 2)
                },
                "fiber_neighbor_profile_distribution": {
                    str(profile): count for profile, count in Counter(local_neighbor_profiles).items()
                },
                "all_triangles_are_generation_transversals": triangle_profiles == {(1, 1, 1): 96},
                "triangle_profile_distribution": {
                    str(profile): count for profile, count in triangle_profiles.items()
                },
                "all_octahedra_have_two_fibers_per_generation": octahedron_profiles == {(2, 2, 2): 24},
                "octahedron_profile_distribution": {
                    str(profile): count for profile, count in octahedron_profiles.items()
                },
                "all_residual_stars_attach_two_fibers_per_generation": star_profiles == {(2, 2, 2): 24},
                "star_profile_distribution": {
                    str(profile): count for profile, count in star_profiles.items()
                },
            },
            "antipodal_pair_quotient": {
                "vertices": 12,
                "simple_edges": len(pair_simple_edges),
                "edge_multiplicity_distribution": dict(Counter(pair_edge_multiplicity.values())),
                "is_complete_tripartite_K4_4_4_with_multiplicity_2": complete_tripartite,
            },
        },
        "natural_refinements": {
            "compatible_block_chains": refinement_paths,
            "direct_chain": "8-fiber generation -> four antipodal pairs -> fibers",
            "three_size4_systems_are_alternatives_not_an_ordering": True,
            "collective_size4_family_is_canonical_under_verified_action": True,
            "local_size4_splits_exhaust_three_pair_matchings": all(
                local_quad_splits_exhaust_perfect_matchings
            ),
            "fiber_vertex_orbit_refinement": fiber_vertex_orbit_counts,
            "verified_action_orbit_predicates": {
                "target_vertex_orbits": len(verified_orbits["target_vertex_orbits"]),
                "target_edge_orbits": len(verified_orbits["target_edge_orbits"]),
                "star_orbits": len(verified_orbits["star_orbit_sizes"]),
                "triangle_orbits": len(verified_orbits["triangle_orbit_sizes"]),
                "octahedron_orbits": len(verified_orbits["octahedron_orbit_sizes"]),
                "pentagon_orbits": len(verified_orbits["pentagon_orbit_sizes"]),
                "bridge_orbits": len(verified_orbits["bridge_orbit_sizes"]),
            },
            "full_action_coarsening": {
                "target_vertex_orbit_count": sum(full_orbits["target_vertex_orbit_size_distribution"].values()),
                "star_orbit_count": len(full_orbits["star_orbit_sizes"]),
                "bridge_orbit_count": len(full_orbits["bridge_orbit_sizes"]),
            },
        },
        "design_freedom": {
            "generation_orderings": {
                "choice_count": 6,
                "verified_action_orbit_sizes": sorted(map(len, ordering_orbits)),
                "fixed_ordering_count": 0,
            },
            "one_pair_per_generation_sections": {
                "choice_count": 64,
                "verified_action_orbit_count": len(section_orbits),
                "verified_action_orbit_sizes": sorted(map(len, section_orbits)),
                "representatives": [
                    [f"P{pair_id:02d}" for pair_id in min(orbit)]
                    for orbit in section_orbits
                ],
                "fixed_section_count": sum(len(orbit) == 1 for orbit in section_orbits),
                "representative_stabilizer_orders": [
                    len(group) // len(orbit) for orbit in section_orbits
                ],
            },
            "local_pair_actions": local_pair_actions,
            "unbounded_decorations": "Arbitrary labels, weights, operators, and added relations are not finitely enumerable without a declared extension language.",
        },
        "unconstrained_structures": [
            "names and interpretations of carriers",
            "ordering of the three generation blocks",
            "selection among the three compatible size-4 block systems",
            "selection of one pair from the four-pair local orbit",
            "meaning assigned to bridges, stars, facets, cycles, or boundaries",
            "choice of projection codomain and projection labels",
            "operator choice and spectral data not present in verified artifacts",
            "implementation indexing, seeds, and representative choices",
        ],
    }

    admissible_extensions = {
        "schema": "phase6b.admissible-extensions.v1",
        "preservation_rule": "An extension retains the complete verified object and adds explicit data; it may reduce the automorphism subgroup only when the new datum is declared as symmetry-breaking.",
        "exhaustiveness_boundary": "The listed families exhaust refinements directly generated by verified block systems, incidence relations, and orbit decompositions. Arbitrary external decorations are unbounded and are classified by source rather than enumerated.",
        "families": [
            {
                "family": "invariant_block_refinement",
                "status": "MATHEMATICALLY_ADMISSIBLE_AND_INTRINSIC",
                "instances": ["direct antipodal-pair refinement", "three alternative size-4 intermediate systems"],
                "preserves_verified_action": True,
            },
            {
                "family": "orbit_union_predicate",
                "status": "MATHEMATICALLY_ADMISSIBLE_AND_INTRINSIC",
                "instances": ["vertex-orbit unions", "edge-orbit unions", "motif-orbit unions"],
                "preserves_verified_action": True,
                "limit": "cannot distinguish members of a transitive orbit",
            },
            {
                "family": "incidence_signature_refinement",
                "status": "MATHEMATICALLY_ADMISSIBLE_AND_INTRINSIC",
                "instances": ["fiber-star", "bridge-cycle", "bridge-facet", "fiber-pair multiplicity"],
                "preserves_verified_action": True,
                "limit": "existing signatures do not select one of four local pair carriers",
            },
            {
                "family": "equivariant_quotient_or_projection",
                "status": "MATHEMATICALLY_ADMISSIBLE_CONDITIONAL",
                "instances": ["generation quotient", "antipodal-pair quotient", "orbit quotient"],
                "preserves_verified_action": True,
                "condition": "kernel classes must be invariant under the action being retained",
            },
            {
                "family": "marked_section",
                "status": "MATHEMATICALLY_ADMISSIBLE_SYMMETRY_BREAKING",
                "instances": ["one marked antipodal pair per generation"],
                "preserves_verified_action": False,
                "retained_symmetry": "stabilizer of the selected section",
            },
            {
                "family": "boundary_or_projection_discriminator",
                "status": "MATHEMATICALLY_ADMISSIBLE_CONDITIONAL",
                "instances": ["marked boundary subset", "nonuniform projection fiber"],
                "preserves_verified_action": False,
                "condition": "new datum and its covariance rule must be explicit",
            },
            {
                "family": "operator_derived_discriminator",
                "status": "MATHEMATICALLY_ADMISSIBLE_CONDITIONAL",
                "instances": ["orbit-separating invariant", "selected vector in a degenerate invariant subspace"],
                "preserves_verified_action": "depends_on_operator",
                "condition": "operator is additional payload; no operator is supplied or invented here",
            },
            {
                "family": "implementation_labeling",
                "status": "MATHEMATICALLY_UNCONSTRAINED_NONCANONICAL",
                "instances": ["index order", "seeded representative", "lookup table"],
                "preserves_verified_action": False,
                "condition": "must be recorded as implementation data, not recovered structure",
            },
        ],
        "generation_refinement_paths": refinement_paths,
        "forbidden_as_preserving_refinements": [
            "deleting or merging verified vertices, edges, fibers, stars, or incidence records",
            "changing the verified dual or transport maps",
            "calling a non-invariant singleton selection intrinsic",
            "replacing an existing automorphism action rather than recording its stabilizer after extension",
            "assigning semantics as if forced by incidence",
        ],
    }

    minimal_discriminators = {
        "schema": "phase6b.minimal-discriminators.v1",
        "three_plus_one_classification": {
            "intrinsic": {
                "status": "RULED_OUT",
                "reason": "each generation stabilizer is transitive on its four pair carriers",
            },
            "induced": {
                "status": "ADMISSIBLE",
                "minimum_form": "a marked section selecting one pair in each generation",
            },
            "boundary_defined": {
                "status": "ADMISSIBLE_CONDITIONAL",
                "minimum_form": "a boundary predicate whose restriction selects one local pair",
            },
            "operator_defined": {
                "status": "ADMISSIBLE_CONDITIONAL",
                "minimum_form": "an explicit operator plus a selection rule; an invariant scalar alone cannot split a transitive orbit",
            },
            "projection_defined": {
                "status": "ADMISSIBLE_CONDITIONAL",
                "minimum_form": "an explicit projection with one distinguished local fiber",
            },
            "implementation_defined": {
                "status": "ADMISSIBLE_NONCANONICAL",
                "minimum_form": "three recorded pair IDs or an equivalent six-bit section index",
            },
        },
        "minimum_partition_level_payload": {
            "carrier_declaration": "within each fixed generation, use its eight fibers and four containing antipodal pair carriers as distinct records",
            "new_choice": "one antipodal pair per generation",
            "choice_count": 64,
            "minimum_binary_information_bits": 6,
            "effect": "selected pairs form three singleton roles; the other nine pairs form three local triplets; fibers supply three local octets",
            "symmetry_requirement": "record the section stabilizer; do not claim full order-96 invariance after selection",
        },
        "additional_payload_for_labeled_map": {
            "generation_labels": "a bijection from the three blocks to three labels; 6 choices",
            "within_octet_labels": "a bijection from each generation's eight fibers to eight slots",
            "within_triplet_labels": "a bijection from each generation's three unselected pairs to three slots",
            "incidence_contract": "an explicit list of relations the map must preserve",
            "carrier_rank_contract": "a declaration that fibers and pair carriers are heterogeneous and pairs contain already-used fibers",
        },
        "candidate_discriminator_locations": [
            {
                "location": "existing automorphism invariants",
                "result": "INSUFFICIENT",
                "reason": "constant on the four-pair local orbit",
            },
            {
                "location": "existing incidence signatures",
                "result": "INSUFFICIENT_FOR_3_PLUS_1",
                "reason": "verified stabilizer transitivity preserves all existing incidence",
            },
            {
                "location": "new marked boundary data",
                "result": "POSSIBLE_CONDITIONAL",
                "required_record": "boundary subset and covariance rule",
            },
            {
                "location": "new projection data",
                "result": "POSSIBLE_CONDITIONAL",
                "required_record": "projection, fibers, and preserved relations",
            },
            {
                "location": "new operator data",
                "result": "POSSIBLE_CONDITIONAL",
                "required_record": "operator, domain, covariance, and selection rule",
            },
            {
                "location": "implementation choice",
                "result": "POSSIBLE_NONCANONICAL",
                "required_record": "stable selected IDs and declared symmetry loss",
            },
        ],
        "negative_results": [
            "no intrinsic generation ordering",
            "no invariant one-of-four pair discriminator",
            "no existing bridge, star, facet, cycle, or incidence interpretation is forced",
            "no coherent labeled carrier map is determined without a codomain and preservation contract",
            "no new operator is recoverable from the verified artifacts alone",
        ],
    }
    return refinement_space, admissible_extensions, minimal_discriminators
