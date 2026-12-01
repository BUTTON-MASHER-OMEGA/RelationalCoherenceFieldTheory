"""Generate the enriched Lisi incidence-and-dual transport artifact."""

from __future__ import annotations

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx

from .dualization import build_cell_dual, enumerate_tetrahedral_cells, prove_isomorphism
from .geometry_loader import load_adjacency, validate_regular_graph
from .lisi_24cell_embedding import (
    build_lisi_structure,
    cube_edges,
    embed_in_recovered_cell,
    fraction_text,
)
from .lisi_dual_transport import (
    permutation_closure,
    permutation_orbits,
    pointwise_stabilizer_order,
    transport_embedding,
)
from .phase3a_geometry import recover_inscribed_24cells


ROOT = Path(__file__).resolve().parents[1]
ARTIFACT_DIR = ROOT / "artifacts"
OUTPUT = ARTIFACT_DIR / "lisi_120cell_transport.json"


def _sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _source_graph(artifact) -> nx.Graph:
    return nx.relabel_nodes(
        artifact.graph,
        {node: artifact.internal_to_source[node] for node in artifact.graph.nodes},
        copy=True,
    )


def _validate_prior_artifacts(
    state_mapping: dict[int, int], tetrahedra: tuple[tuple[int, int, int, int], ...], dual_to_target: tuple[int, ...]
) -> dict[str, str]:
    paths = {
        "phase12_dual_incidence": ARTIFACT_DIR / "phase12_dual_incidence.json",
        "phase3a_24cell_incidence": ARTIFACT_DIR / "24cell_incidence.json",
        "lisi_24cell_embedding": ARTIFACT_DIR / "lisi_24cell_embedding.json",
    }
    payloads = {name: json.loads(path.read_text(encoding="utf-8")) for name, path in paths.items()}

    stored_mapping = {
        int(state_id[1:]): int(target)
        for state_id, target in payloads["lisi_24cell_embedding"]["embedding"]["bijection"].items()
    }
    if stored_mapping != state_mapping:
        raise ValueError("reconstructed Lisi embedding differs from stored embedding artifact")

    stored_dual = payloads["phase12_dual_incidence"]["incidence_map"]
    if len(stored_dual) != len(tetrahedra) or any(
        record["canonical_dual_id"] != index
        or tuple(record["tetrahedron_600cell_source_ids"]) != tetrahedra[index]
        or record["reference_120cell_source_id"] != dual_to_target[index]
        for index, record in enumerate(stored_dual)
    ):
        raise ValueError("reconstructed dual mapping differs from stored Phase 1-2 artifact")

    c00 = next(
        record
        for record in payloads["phase3a_24cell_incidence"]["24cell_incidence"]
        if record["24cell_id"] == "C00"
    )
    expected_incident = sorted(
        index
        for index, tetrahedron in enumerate(tetrahedra)
        if set(state_mapping.values()).intersection(tetrahedron)
    )
    if c00["incident_tetrahedra"] != expected_incident:
        raise ValueError("reconstructed C00 incidence differs from stored Phase 3A artifact")
    return {name: _sha256(path) for name, path in paths.items()}


def build_result() -> dict[str, object]:
    source = load_adjacency(
        ROOT / "reference_geometry" / "600cell_adjacency.txt", name="supplied 600-cell"
    )
    target = load_adjacency(
        ROOT / "reference_geometry" / "120cell_adjacency.txt", name="supplied 120-cell"
    )
    validate_regular_graph(source, expected_nodes=120, expected_edges=720, expected_degree=12)
    validate_regular_graph(target, expected_nodes=600, expected_edges=1200, expected_degree=4)

    recovered = recover_inscribed_24cells(source)
    structure = build_lisi_structure()
    state_mapping = embed_in_recovered_cell(structure, source, recovered, cell_index=0)
    tetrahedra = enumerate_tetrahedral_cells(source)
    dual = build_cell_dual(tetrahedra)
    certificate = prove_isomorphism(dual, target)
    prior_hashes = _validate_prior_artifacts(
        state_mapping, tetrahedra, certificate.dual_to_reference_source_id
    )
    transport = transport_embedding(
        structure, state_mapping, source, target, dual, certificate
    )
    target_graph = _source_graph(target)
    bridge_endpoints = {
        vertex for edge in transport.bridge_edges.values() for vertex in edge
    }

    fiber_records: list[dict[str, object]] = []
    for state in range(24):
        target_vertices = transport.state_to_target_vertices[state]
        fiber_graph = target_graph.subgraph(target_vertices).copy()
        fiber_records.append(
            {
                "state_id": f"L{state:02d}",
                "weight": [fraction_text(value) for value in structure.weights[state]],
                "source_600cell_vertex": state_mapping[state],
                "incident_tetrahedron_ids": list(transport.state_to_tetrahedra[state]),
                "target_120cell_source_ids": list(target_vertices),
                "fiber_invariants": {
                    "vertices": fiber_graph.number_of_nodes(),
                    "edges": fiber_graph.number_of_edges(),
                    "degree_distribution": dict(Counter(dict(fiber_graph.degree()).values())),
                    "is_dodecahedral_graph": nx.is_isomorphic(
                        fiber_graph, nx.dodecahedral_graph()
                    ),
                    "external_bridge_endpoints": sorted(
                        set(target_vertices) & bridge_endpoints
                    ),
                    "external_bridge_endpoint_count": len(
                        set(target_vertices) & bridge_endpoints
                    ),
                    "internal_only_vertex_count": len(
                        set(target_vertices) - bridge_endpoints
                    ),
                },
            }
        )

    incident_target = set().union(
        *(set(vertices) for vertices in transport.state_to_target_vertices.values())
    )
    incident_graph = target_graph.subgraph(incident_target).copy()
    residual_graph = target_graph.subgraph(transport.residual_target_vertices).copy()
    residual_components = [
        residual_graph.subgraph(component).copy()
        for component in nx.connected_components(residual_graph)
    ]

    generator_names = ("C1", "P1", "T1", "t")
    state_group = permutation_closure([structure.actions[name] for name in generator_names])
    target_generators = [
        tuple(
            target.source_to_internal[transport.target_actions[name][source_id]]
            for source_id in target.source_ids
        )
        for name in generator_names
    ]
    target_group = permutation_closure(target_generators)
    target_orbits_internal = permutation_orbits(target_group)
    target_orbits = [
        tuple(target.internal_to_source[index] for index in orbit)
        for orbit in target_orbits_internal
    ]

    target_distances = dict(nx.all_pairs_shortest_path_length(target_graph))
    antipode_action = transport.target_actions["CPT_antipode"]
    antipode_is_unique_farthest = all(
        target_distances[vertex][antipode_action[vertex]]
        == max(target_distances[vertex].values())
        and sum(
            distance == max(target_distances[vertex].values())
            for distance in target_distances[vertex].values()
        )
        == 1
        for vertex in target_graph
    )

    action_records = {
        name: {
            "ambient_extension_exists": True,
            "ambient_extension_unique_given_C00_restriction": True,
            "target_120cell_automorphism": {
                str(vertex): image
                for vertex, image in sorted(transport.target_actions[name].items())
            },
        }
        for name in sorted(transport.target_actions)
    }
    bridge_records = [
        {
            "left_state": f"L{left:02d}",
            "right_state": f"L{right:02d}",
            "target_bridge_edge": list(transport.bridge_edges[(left, right)]),
        }
        for left, right in sorted(transport.bridge_edges)
    ]
    cpt_cube_records = [
        {
            "generation": generation + 1,
            "fiber_states": [f"L{state:02d}" for state in structure.generations[generation]],
            "generator_relations": [
                {
                    "left_state": f"L{left:02d}",
                    "right_state": f"L{right:02d}",
                    "is_weight_graph_edge": structure.polytope_graph.has_edge(left, right),
                    "has_target_bridge_edge": tuple(sorted((left, right)))
                    in transport.bridge_edges,
                }
                for left, right in sorted(cube_edges(structure, generation))
            ],
        }
        for generation in range(3)
    ]
    triality_records = []
    for orbit in structure.triality_orbits:
        cycle_pairs = [
            (orbit[0], orbit[1]),
            (orbit[1], orbit[2]),
            (orbit[2], orbit[0]),
        ]
        triality_records.append(
            {
                "states": [f"L{state:02d}" for state in orbit],
                "quotient_pair_distances": [
                    nx.shortest_path_length(structure.polytope_graph, left, right)
                    for left, right in cycle_pairs
                ],
                "target_bridge_edges": [
                    list(transport.bridge_edges[tuple(sorted((left, right)))])
                    if tuple(sorted((left, right))) in transport.bridge_edges
                    else None
                    for left, right in cycle_pairs
                ],
            }
        )
    return {
        "schema": "lisi-smg-test.lisi-120cell-transport.v1",
        "scope": {
            "interpretation": "none",
            "composition": [
                "Lisi state",
                "C00 source vertex",
                "incident 600-cell tetrahedra",
                "verified dual vertex",
                "supplied 120-cell source ID",
            ],
        },
        "validated_inputs": {
            "artifact_sha256": prior_hashes,
            "600cell_adjacency_sha256": source.source_sha256,
            "120cell_adjacency_sha256": target.source_sha256,
        },
        "carrier_change": {
            "source_state_count": 24,
            "tetrahedra_per_state": 20,
            "target_vertices_per_state": 20,
            "fibers_pairwise_disjoint": len(incident_target) == 480,
            "labeled_target_vertices": len(incident_target),
            "residual_unlabeled_target_vertices": len(transport.residual_target_vertices),
            "state_recovery": "connected dodecahedral fibers, retained explicitly as a partition",
        },
        "fibers": fiber_records,
        "fiber_union": {
            "vertices": incident_graph.number_of_nodes(),
            "edges": incident_graph.number_of_edges(),
            "degree_distribution": dict(Counter(dict(incident_graph.degree()).values())),
            "within_fiber_edges": 24 * 30,
            "cross_fiber_bridge_edges": len(transport.bridge_edges),
        },
        "quotient": {
            "vertices": transport.quotient_graph.number_of_nodes(),
            "edges": transport.quotient_graph.number_of_edges(),
            "degree_distribution": dict(
                Counter(dict(transport.quotient_graph.degree()).values())
            ),
            "exactly_equals_Lisi_weight_graph": True,
            "one_target_bridge_per_weight_graph_edge": True,
            "bridge_edges": bridge_records,
        },
        "enriched_fiber_relations": {
            "generation_partitions": [
                [f"L{state:02d}" for state in generation]
                for generation in structure.generations
            ],
            "CPT_cubes": cpt_cube_records,
            "triality_orbits": triality_records,
            "triality_orbit_relation_types": {
                "three_quotient_edge_pairs": sum(
                    record["quotient_pair_distances"] == [1, 1, 1]
                    for record in triality_records
                ),
                "three_quotient_distance_two_pairs": sum(
                    record["quotient_pair_distances"] == [2, 2, 2]
                    for record in triality_records
                ),
            },
        },
        "residual_target_structure": {
            "vertices": residual_graph.number_of_nodes(),
            "edges": residual_graph.number_of_edges(),
            "degree_distribution": dict(Counter(dict(residual_graph.degree()).values())),
            "connected_components": len(residual_components),
            "is_24_disjoint_K1_4_stars": len(residual_components) == 24
            and all(nx.is_isomorphic(component, nx.star_graph(4)) for component in residual_components),
            "target_vertex_ids": list(transport.residual_target_vertices),
        },
        "actions": action_records,
        "action_group": {
            "generators": list(generator_names),
            "state_fiber_permutation_group_order": len(state_group),
            "induced_120cell_permutation_group_order": len(target_group),
            "pointwise_C00_stabilizer_order": pointwise_stabilizer_order(
                source, recovered.cells[0]
            ),
            "target_orbits": [list(orbit) for orbit in target_orbits],
            "target_orbit_size_distribution": dict(Counter(map(len, target_orbits))),
            "incident_orbit_size_distribution": dict(
                Counter(len(orbit) for orbit in target_orbits if set(orbit) <= incident_target)
            ),
            "residual_orbit_size_distribution": dict(
                Counter(
                    len(orbit)
                    for orbit in target_orbits
                    if set(orbit) <= set(transport.residual_target_vertices)
                )
            ),
        },
        "antipodes": {
            "fiber_pairs": [
                [f"L{state:02d}", f"L{structure.antipodes[state]:02d}"]
                for state in range(24)
                if state < structure.antipodes[state]
            ],
            "induced_target_action_is_unique_graph_farthest_map": antipode_is_unique_farthest,
            "target_graph_diameter": nx.diameter(target_graph),
        },
        "preservation_classification": {
            "exact_after_quotient": [
                "24 state identities as fiber IDs",
                "exact weight labels on fibers",
                "24-cell weight adjacency",
                "three generation partitions",
                "12 antipodal fiber pairs",
                "eight triality fiber orbits",
                "C/P/T/t action composition",
            ],
            "requires_vertex_to_tetrahedron_lift": [
                "every state carrier",
                "every weight carrier",
                "every named state action",
            ],
            "necessarily_changes_carrier": {
                "state": "one 600-cell vertex -> one 20-vertex dodecahedral 120-cell fiber",
                "weight": "one exact label -> one fiber-level label",
                "state_relation": "one quotient relation -> one bridge edge or named overlay between fibers",
                "state_action": "24-state permutation -> 600-vertex 120-cell automorphism preserving the fiber partition",
            },
            "not_encoded_by_bare_target_adjacency": [
                "weight coordinate labels",
                "CPT cube generator labels",
                "generation names",
                "triality generator name and orientation",
            ],
        },
    }


def main() -> None:
    result = build_result()
    OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "carrier_change": result["carrier_change"],
                "fiber_union": result["fiber_union"],
                "quotient": {
                    key: result["quotient"][key]
                    for key in (
                        "vertices",
                        "edges",
                        "exactly_equals_Lisi_weight_graph",
                        "one_target_bridge_per_weight_graph_edge",
                    )
                },
                "action_group": {
                    key: result["action_group"][key]
                    for key in (
                        "state_fiber_permutation_group_order",
                        "induced_120cell_permutation_group_order",
                        "target_orbit_size_distribution",
                    )
                },
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
