"""Generate provenance-blind Phase 5 structural artifacts."""

from __future__ import annotations

from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import networkx as nx

from .intrinsic_phase5 import (
    five_cycles,
    invariant_block_systems,
    lifted_triangle_cycles,
    load_intrinsic_object,
    minimal_generating_set,
    permutation_order,
    quotient_octahedra,
    quotient_triangles,
    recover_fiber_preserving_automorphisms,
    residual_stars,
    set_orbits,
)
from .lisi_dual_transport import permutation_orbits


ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS = ROOT / "artifacts"


def _fiber_name(index: int) -> str:
    return f"F{index:02d}"


def _orbit_name(index: int) -> str:
    return f"V{index:02d}"


def _target_orbits(obj, group):
    return tuple(
        tuple(obj.target_ids[index] for index in orbit)
        for orbit in permutation_orbits(set(group))
    )


def _target_set_orbits(objects, obj, group):
    index = {vertex: position for position, vertex in enumerate(obj.target_ids)}
    remaining = {tuple(sorted(item)) for item in objects}
    orbits = []
    while remaining:
        representative = min(remaining)
        orbit = {
            tuple(
                sorted(
                    obj.target_ids[permutation[index[vertex]]]
                    for vertex in representative
                )
            )
            for permutation in group
        }
        orbits.append(tuple(sorted(orbit)))
        remaining -= orbit
    return tuple(sorted(orbits, key=lambda orbit: orbit[0]))


def _edge_orbits(obj, group):
    edges = {tuple(sorted(edge)) for edge in obj.target_graph.edges}
    return _target_set_orbits(edges, obj, group)


def build_artifacts():
    obj = load_intrinsic_object(ROOT)
    fiber_union = frozenset().union(*obj.fibers)
    fiber_graph = obj.target_graph.subgraph(fiber_union).copy()
    triangles = quotient_triangles(obj.quotient_graph)
    octahedra = quotient_octahedra(obj.quotient_graph)
    stars = residual_stars(obj)
    lifted_cycles = lifted_triangle_cycles(obj, triangles)
    pentagons = tuple(
        cycle
        for fiber in obj.fibers
        for cycle in five_cycles(obj.target_graph.subgraph(fiber))
    )

    verified_target_orbits = _target_orbits(obj, obj.verified_target_group)
    target_orbit_by_vertex = {
        vertex: orbit_id
        for orbit_id, orbit in enumerate(verified_target_orbits)
        for vertex in orbit
    }
    bridge_orbits = _target_set_orbits(obj.bridges, obj, obj.verified_target_group)
    star_sets = {tuple(record["vertices"]) for record in stars}
    star_orbits = _target_set_orbits(star_sets, obj, obj.verified_target_group)
    triangle_orbits = set_orbits(set(triangles), obj.verified_fiber_group)
    octahedron_orbits = set_orbits(set(octahedra), obj.verified_fiber_group)
    pentagon_orbits = _target_set_orbits(set(pentagons), obj, obj.verified_target_group)

    full_target_group, full_fiber_group = recover_fiber_preserving_automorphisms(obj)
    full_target_orbits = _target_orbits(obj, full_target_group)
    full_bridge_orbits = _target_set_orbits(obj.bridges, obj, full_target_group)
    full_star_orbits = _target_set_orbits(star_sets, obj, full_target_group)

    fiber_pair_records = []
    fiber_distances = dict(nx.all_pairs_shortest_path_length(fiber_graph))
    for left, right in combinations(range(24), 2):
        cross_edges = [
            tuple(sorted((u, v)))
            for u in obj.fibers[left]
            for v in obj.fibers[right]
            if obj.target_graph.has_edge(u, v)
        ]
        fiber_pair_records.append(
            {
                "left": _fiber_name(left),
                "right": _fiber_name(right),
                "overlap": 0,
                "bridge_count": len(cross_edges),
                "quotient_distance": nx.shortest_path_length(
                    obj.quotient_graph, left, right
                ),
                "minimum_full_fiber_graph_distance": min(
                    fiber_distances[u][v]
                    for u in obj.fibers[left]
                    for v in obj.fibers[right]
                ),
            }
        )

    fiber_payload = {
        "schema": "intrinsic-transport.fiber-graph.v1",
        "provenance_visible": False,
        "graph": {
            "vertices": fiber_graph.number_of_nodes(),
            "edges": fiber_graph.number_of_edges(),
            "connected": nx.is_connected(fiber_graph),
            "diameter": nx.diameter(fiber_graph),
            "girth": nx.girth(fiber_graph),
            "vertex_connectivity": nx.node_connectivity(fiber_graph),
            "edge_connectivity": nx.edge_connectivity(fiber_graph),
            "degree_distribution": dict(Counter(dict(fiber_graph.degree()).values())),
            "cycle_rank": fiber_graph.number_of_edges()
            - fiber_graph.number_of_nodes()
            + 1,
            "triangle_count": sum(nx.triangles(fiber_graph).values()) // 3,
            "adjacency": {
                str(vertex): sorted(fiber_graph.neighbors(vertex))
                for vertex in sorted(fiber_graph)
            },
        },
        "fibers": [
            {
                "fiber_id": _fiber_name(fiber_id),
                "target_vertices": sorted(fiber),
                "internal_edges": [
                    list(sorted(edge))
                    for edge in sorted(obj.target_graph.subgraph(fiber).edges)
                ],
                "is_dodecahedral_graph": nx.is_isomorphic(
                    obj.target_graph.subgraph(fiber), nx.dodecahedral_graph()
                ),
            }
            for fiber_id, fiber in enumerate(obj.fibers)
        ],
        "fiber_pairs": fiber_pair_records,
        "pair_class_histogram": {
            str(key): count
            for key, count in sorted(
                Counter(
                    (
                        record["quotient_distance"],
                        record["minimum_full_fiber_graph_distance"],
                        record["bridge_count"],
                    )
                    for record in fiber_pair_records
                ).items()
            )
        },
        "quotient": {
            "vertices": 24,
            "edges": obj.quotient_graph.number_of_edges(),
            "degree_distribution": dict(
                Counter(dict(obj.quotient_graph.degree()).values())
            ),
            "triangles": [[_fiber_name(i) for i in item] for item in triangles],
            "induced_octahedra": [
                [_fiber_name(i) for i in item] for item in octahedra
            ],
        },
        "distinguished_cycles": {
            "internal_five_cycles": len(pentagons),
            "lifted_nine_cycles": len(lifted_cycles),
        },
    }

    bridge_endpoint_orbit_pairs = Counter(
        tuple(sorted(target_orbit_by_vertex[vertex] for vertex in bridge))
        for bridge in obj.bridges
    )
    bridge_records = []
    for bridge_id, bridge in enumerate(obj.bridges):
        containing_cycles = [
            record["cycle_id"]
            for record in lifted_cycles
            if bridge in record["bridge_edges"]
        ]
        bridge_records.append(
            {
                "bridge_id": f"B{bridge_id:03d}",
                "edge": list(bridge),
                "endpoint_vertex_orbits": [
                    _orbit_name(target_orbit_by_vertex[vertex]) for vertex in bridge
                ],
                "shortest_cycle_length": 9,
                "shortest_cycle_ids": [f"N{cycle_id:03d}" for cycle_id in containing_cycles],
            }
        )
    bridge_payload = {
        "schema": "intrinsic-transport.bridge-graph.v1",
        "bridges": bridge_records,
        "bridge_only_graph": {
            "vertices": len({vertex for bridge in obj.bridges for vertex in bridge}),
            "edges": len(obj.bridges),
            "components": len(obj.bridges),
            "component_type": "K2",
            "is_perfect_matching_between_two_verified_vertex_orbits": len(
                bridge_endpoint_orbit_pairs
            )
            == 1,
            "endpoint_orbit_pair_counts": {
                str(key): value for key, value in bridge_endpoint_orbit_pairs.items()
            },
        },
        "verified_action": {
            "bridge_orbit_sizes": list(map(len, bridge_orbits)),
            "regular_on_bridges": len(bridge_orbits) == 1
            and len(bridge_orbits[0]) == len(obj.verified_target_group),
        },
        "lifted_triangle_cycles": [
            {
                "cycle_id": f"N{record['cycle_id']:03d}",
                "quotient_fibers": [
                    _fiber_name(index) for index in record["quotient_triangle"]
                ],
                "bridge_edges": [list(edge) for edge in record["bridge_edges"]],
                "internal_paths": [list(path) for path in record["internal_paths"]],
                "cycle_vertices": list(record["cycle_vertices"]),
            }
            for record in lifted_cycles
        ],
        "cycle_orbit_sizes": list(map(len, triangle_orbits)),
        "larger_object_incidence": {
            "cycles_per_bridge": 3,
            "octahedral_facets_per_bridge": 3,
            "bridges_per_lifted_cycle": 3,
            "bridges_per_octahedral_facet": 12,
        },
    }

    verified_edge_orbits = _edge_orbits(obj, obj.verified_target_group)
    orbit_payload = {
        "schema": "intrinsic-transport.fiber-orbits.v1",
        "verified_group": {
            "order": len(obj.verified_target_group),
            "target_vertex_orbits": [
                {
                    "orbit_id": _orbit_name(orbit_id),
                    "size": len(orbit),
                    "vertices": list(orbit),
                    "fiber_vertices": sum(vertex in fiber_union for vertex in orbit),
                    "residual_centers": sum(
                        vertex == record["center"] for vertex in orbit for record in stars
                    ),
                }
                for orbit_id, orbit in enumerate(verified_target_orbits)
            ],
            "target_vertex_orbit_size_distribution": dict(
                Counter(map(len, verified_target_orbits))
            ),
            "fiber_orbit_sizes": list(
                map(len, set_orbits({(i,) for i in range(24)}, obj.verified_fiber_group))
            ),
            "bridge_orbit_sizes": list(map(len, bridge_orbits)),
            "star_orbit_sizes": list(map(len, star_orbits)),
            "triangle_orbit_sizes": list(map(len, triangle_orbits)),
            "octahedron_orbit_sizes": list(map(len, octahedron_orbits)),
            "pentagon_orbit_sizes": list(map(len, pentagon_orbits)),
            "target_edge_orbits": [
                {
                    "orbit_id": f"E{orbit_id:02d}",
                    "size": len(orbit),
                    "representative": list(orbit[0]),
                    "endpoint_vertex_orbits": [
                        _orbit_name(target_orbit_by_vertex[vertex])
                        for vertex in orbit[0]
                    ],
                }
                for orbit_id, orbit in enumerate(verified_edge_orbits)
            ],
        },
        "full_fiber_partition_automorphism_group": {
            "order": len(full_target_group),
            "faithful_fiber_action_order": len(full_fiber_group),
            "verified_group_index": len(full_target_group)
            // len(obj.verified_target_group),
            "target_vertex_orbit_size_distribution": dict(
                Counter(map(len, full_target_orbits))
            ),
            "fiber_orbit_sizes": list(
                map(len, set_orbits({(i,) for i in range(24)}, full_fiber_group))
            ),
            "bridge_orbit_sizes": list(map(len, full_bridge_orbits)),
            "star_orbit_sizes": list(map(len, full_star_orbits)),
        },
    }

    block_systems = invariant_block_systems(obj.verified_fiber_group)
    star_attached_sets = {tuple(record["attached_fibers"]) for record in stars}
    if star_attached_sets != set(octahedra):
        raise ValueError("residual stars do not match quotient octahedra bijectively")
    fiber_star_incidence = nx.Graph()
    fiber_star_incidence.add_nodes_from(("fiber", i) for i in range(24))
    fiber_star_incidence.add_nodes_from(("star", i) for i in range(24))
    for record in stars:
        fiber_star_incidence.add_edges_from(
            (("star", record["star_id"]), ("fiber", fiber_id))
            for fiber_id in record["attached_fibers"]
        )
    partition_payload = {
        "schema": "intrinsic-transport.partitions.v1",
        "verified_action_block_systems": [
            {
                "block_size": len(system[0]),
                "block_count": len(system),
                "blocks": [[_fiber_name(index) for index in block] for block in system],
                "within_block_quotient_edge_distribution": dict(
                    Counter(
                        obj.quotient_graph.subgraph(block).number_of_edges()
                        for block in system
                    )
                ),
            }
            for system in block_systems
        ],
        "block_system_count_by_block_size": dict(
            Counter(len(system[0]) for system in block_systems)
        ),
        "residual_star_to_octahedron_bijection": [
            {
                "star_id": f"S{record['star_id']:02d}",
                "residual_vertices": list(record["vertices"]),
                "center": record["center"],
                "leaves": list(record["leaves"]),
                "attached_fibers": [
                    _fiber_name(index) for index in record["attached_fibers"]
                ],
                "attachment_edges": [list(edge) for edge in record["attachment_edges"]],
                "two_attachment_edges_per_fiber": set(
                    record["attachment_multiplicities"].values()
                )
                == {2},
            }
            for record in stars
        ],
        "fiber_star_incidence_graph": {
            "vertices": fiber_star_incidence.number_of_nodes(),
            "edges": fiber_star_incidence.number_of_edges(),
            "degree_distribution": dict(
                Counter(dict(fiber_star_incidence.degree()).values())
            ),
            "connected": nx.is_connected(fiber_star_incidence),
            "diameter": nx.diameter(fiber_star_incidence),
            "girth": nx.girth(fiber_star_incidence),
        },
        "motifs": {
            "dodecahedral_fibers": 24,
            "internal_pentagons": len(pentagons),
            "quotient_triangles": len(triangles),
            "lifted_induced_nine_cycles": len(lifted_cycles),
            "quotient_induced_octahedra": len(octahedra),
            "residual_K1_4_stars": len(stars),
            "higher_cliques_in_full_fiber_graph": 0,
        },
    }

    generators = minimal_generating_set(obj.verified_fiber_group)
    fiber_to_target = {}
    for target_permutation in obj.verified_target_group:
        fiber_permutation = tuple(
            next(
                image_id
                for image_id, image in enumerate(obj.fibers)
                if image
                == frozenset(
                    obj.target_ids[
                        target_permutation[obj.target_ids.index(vertex)]
                    ]
                    for vertex in fiber
                )
            )
            for fiber in obj.fibers
        )
        fiber_to_target[fiber_permutation] = target_permutation
    generator_payload = {
        "schema": "intrinsic-transport.minimal-generators.v1",
        "verified_group_order": len(obj.verified_fiber_group),
        "element_order_distribution": dict(
            Counter(permutation_order(permutation) for permutation in obj.verified_fiber_group)
        ),
        "minimum_generator_count": len(generators),
        "no_single_generator": len(generators) > 1,
        "no_generating_pair": len(generators) > 2,
        "representative_is_label_relative": True,
        "representative_generators": [
            {
                "generator_id": f"G{generator_id}",
                "order": permutation_order(permutation),
                "fiber_permutation": {
                    _fiber_name(index): _fiber_name(image)
                    for index, image in enumerate(permutation)
                },
                "target_permutation": {
                    str(vertex): obj.target_ids[
                        fiber_to_target[permutation][position]
                    ]
                    for position, vertex in enumerate(obj.target_ids)
                },
            }
            for generator_id, permutation in enumerate(generators)
        ],
        "orbit_generator_requirements": {
            "fibers": 1,
            "bridges": 1,
            "residual_stars": len(star_orbits),
            "quotient_triangles": len(triangle_orbits),
            "quotient_octahedra": len(octahedron_orbits),
        },
        "canonical_representatives": {
            "fiber": _fiber_name(0),
            "bridge": "B000",
            "star_per_verified_orbit": [
                f"S{next(i for i, record in enumerate(stars) if tuple(record['vertices']) == orbit[0]):02d}"
                for orbit in star_orbits
            ],
            "status": "deterministic under supplied target IDs, not intrinsic under automorphisms",
        },
    }
    return {
        "fiber_graph.json": fiber_payload,
        "bridge_graph.json": bridge_payload,
        "fiber_orbits.json": orbit_payload,
        "intrinsic_partitions.json": partition_payload,
        "minimal_generators.json": generator_payload,
    }


def main() -> None:
    outputs = build_artifacts()
    for filename, payload in outputs.items():
        (ARTIFACTS / filename).write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    print(
        json.dumps(
            {
                "fiber_graph": {
                    key: outputs["fiber_graph.json"]["graph"][key]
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
                },
                "verified_orbits": {
                    key: outputs["fiber_orbits.json"]["verified_group"][key]
                    for key in (
                        "fiber_orbit_sizes",
                        "bridge_orbit_sizes",
                        "star_orbit_sizes",
                        "triangle_orbit_sizes",
                        "octahedron_orbit_sizes",
                    )
                },
                "full_partition_automorphism_order": outputs["fiber_orbits.json"][
                    "full_fiber_partition_automorphism_group"
                ]["order"],
                "minimum_generator_count": outputs["minimal_generators.json"][
                    "minimum_generator_count"
                ],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
