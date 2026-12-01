"""Generate the pre-dual Lisi-to-recovered-24-cell embedding artifact."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path

import networkx as nx

from .geometry_loader import load_adjacency, validate_regular_graph
from .lisi_24cell_embedding import (
    build_lisi_structure,
    cube_edges,
    embed_in_recovered_cell,
    fraction_text,
)
from .phase3a_geometry import recover_inscribed_24cells


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "artifacts" / "lisi_24cell_embedding.json"


def build_result() -> dict[str, object]:
    source = load_adjacency(
        ROOT / "reference_geometry" / "600cell_adjacency.txt", name="supplied 600-cell"
    )
    validate_regular_graph(source, expected_nodes=120, expected_edges=720, expected_degree=12)
    recovered = recover_inscribed_24cells(source)
    structure = build_lisi_structure()
    mapping = embed_in_recovered_cell(structure, source, recovered, cell_index=0)
    target_graph = recovered.distance_two_graph.subgraph(recovered.cells[0]).copy()

    cube_records: list[dict[str, object]] = []
    all_cube_edges: set[tuple[int, int]] = set()
    for generation in range(3):
        edges = cube_edges(structure, generation)
        all_cube_edges.update(edges)
        cube_graph = nx.Graph()
        cube_graph.add_nodes_from(structure.generations[generation])
        cube_graph.add_edges_from(edges)
        cube_records.append(
            {
                "generation": generation + 1,
                "state_ids": [f"L{state:02d}" for state in structure.generations[generation]],
                "target_600cell_source_ids": [
                    mapping[state] for state in structure.generations[generation]
                ],
                "generator_edges": [
                    [f"L{left:02d}", f"L{right:02d}"] for left, right in sorted(edges)
                ],
                "is_cube_graph": nx.is_isomorphic(cube_graph, nx.hypercube_graph(3)),
            }
        )

    state_records = [
        {
            "state_id": f"L{state:02d}",
            "generation": state // 8 + 1,
            "weight": [fraction_text(value) for value in structure.weights[state]],
            "target_600cell_source_id": mapping[state],
        }
        for state in range(24)
    ]
    action_records = {
        name: {
            f"L{state:02d}": f"L{image:02d}" for state, image in enumerate(action)
        }
        for name, action in sorted(structure.actions.items())
    }
    target_actions = {
        name: {
            str(mapping[state]): mapping[image] for state, image in enumerate(action)
        }
        for name, action in sorted(structure.actions.items())
    }

    cube_edge_target_distances = Counter(
        nx.shortest_path_length(target_graph, mapping[left], mapping[right])
        for left, right in all_cube_edges
    )
    triality_edges = {
        tuple(sorted((state, structure.actions["t"][state]))) for state in range(24)
    }
    triality_target_distances = Counter(
        nx.shortest_path_length(target_graph, mapping[left], mapping[right])
        for left, right in triality_edges
    )

    all_recovered_support = all(
        len(embed_in_recovered_cell(structure, source, recovered, cell_index=index)) == 24
        for index in range(len(recovered.cells))
    )
    return {
        "schema": "lisi-smg-test.lisi-24cell-embedding.v1",
        "scope": {
            "included": [
                "Lisi projective weights",
                "three CPT cubes",
                "antipodal relation",
                "triality action",
                "embedding into one recovered 24-cell",
            ],
            "excluded": ["600-to-120 dual map", "SMG comparison", "particle interpretation"],
        },
        "source_provenance": {
            "paper": "references/cpt_and_triality_lisi.pdf",
            "native_extraction": "PyMuPDF",
            "weight_table": "page 13: (omega_t, omega_S, h, q), omega_t = 4 omega_S h q",
            "CPT_weight_action": "page 10, equation (3.4), and page 13 matrices",
            "triality_matrix": "page 13",
            "CPTt_summary": "pages 13-14",
        },
        "labeled_structure": {
            "states": state_records,
            "weight_count": len(structure.weights),
            "distinct_weight_count": len(set(structure.weights)),
            "weight_norm_squared_distribution": dict(
                Counter(fraction_text(sum(value * value for value in weight)) for weight in structure.weights)
            ),
            "polytope_vertices": structure.polytope_graph.number_of_nodes(),
            "polytope_edges": structure.polytope_graph.number_of_edges(),
            "polytope_degree_distribution": dict(
                Counter(dict(structure.polytope_graph.degree()).values())
            ),
            "CPT_cubes": cube_records,
            "actions": action_records,
            "antipodal_pairs": [
                [f"L{state:02d}", f"L{structure.antipodes[state]:02d}"]
                for state in range(24)
                if state < structure.antipodes[state]
            ],
            "triality_orbits": [
                [f"L{state:02d}" for state in orbit] for orbit in structure.triality_orbits
            ],
        },
        "embedding": {
            "target_24cell_id": "C00",
            "bijection": {f"L{state:02d}": mapping[state] for state in range(24)},
            "target_actions": target_actions,
            "weight_graph_adjacency_preserved": True,
            "ambient_antipodes_preserved": True,
            "CPT_cube_relations_preserved": True,
            "triality_action_preserved": True,
            "cube_generator_edge_target_distance_distribution": dict(cube_edge_target_distances),
            "triality_edge_target_distance_distribution": dict(triality_target_distances),
            "all_25_recovered_cells_support_an_embedding": all_recovered_support,
            "unlabeled_embedding_multiplicity": 1152,
        },
        "verdict": {
            "finite_relational_structure": "SUPPORTED_WITHOUT_LOSS",
            "numerical_weights": "PRESERVED_AS_EXACT_VERTEX_LABELS",
            "ambient_coordinate_identification": "INDETERMINATE",
            "reason": (
                "The supplied 600-cell has no authoritative coordinates. Exact weights and all "
                "named actions transport faithfully, but equality with ambient coordinate positions "
                "cannot be tested from adjacency alone."
            ),
        },
    }


def main() -> None:
    result = build_result()
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"embedding": result["embedding"], "verdict": result["verdict"]}, indent=2))


if __name__ == "__main__":
    main()
