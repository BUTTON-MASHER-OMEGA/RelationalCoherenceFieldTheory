"""Run only the normalized-geometry and cell-dual verification phases."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path

import networkx as nx

from .dualization import build_cell_dual, enumerate_tetrahedral_cells, prove_isomorphism
from .geometry_loader import (
    audit_coordinate_alignment,
    load_adjacency,
    load_coordinates,
    validate_regular_graph,
)


ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DIR = ROOT / "reference_geometry"
DEFAULT_OUTPUT = ROOT / "artifacts" / "phase12_dual_incidence.json"


def build_result() -> dict[str, object]:
    cell_600 = load_adjacency(
        REFERENCE_DIR / "600cell_adjacency.txt", name="supplied 600-cell"
    )
    cell_120 = load_adjacency(
        REFERENCE_DIR / "120cell_adjacency.txt", name="supplied 120-cell"
    )
    validate_regular_graph(
        cell_600, expected_nodes=120, expected_edges=720, expected_degree=12
    )
    validate_regular_graph(
        cell_120, expected_nodes=600, expected_edges=1200, expected_degree=4
    )

    coordinates = load_coordinates(REFERENCE_DIR / "120cell_vertices.txt")
    coordinate_audit = audit_coordinate_alignment(coordinates, cell_120)

    tetrahedra = enumerate_tetrahedral_cells(cell_600)
    dual = build_cell_dual(tetrahedra)
    if len(tetrahedra) != 600:
        raise ValueError(f"expected 600 tetrahedral cells, found {len(tetrahedra)}")
    if dual.graph.number_of_edges() != 1200:
        raise ValueError("generated dual does not have 1,200 edges")
    if set(dict(dual.graph.degree()).values()) != {4}:
        raise ValueError("generated dual is not 4-regular")
    if not nx.is_connected(dual.graph):
        raise ValueError("generated dual is disconnected")

    certificate = prove_isomorphism(dual, cell_120)
    incidence = [
        {
            "canonical_dual_id": cell_id,
            "reference_120cell_source_id": (
                certificate.dual_to_reference_source_id[cell_id]
            ),
            "tetrahedron_600cell_source_ids": list(tetrahedron),
        }
        for cell_id, tetrahedron in enumerate(dual.tetrahedra)
    ]

    audit_data = asdict(coordinate_audit)
    audit_data["index_alignment_valid"] = coordinate_audit.index_alignment_valid
    return {
        "schema": "lisi-smg-test.phase12-dual-incidence.v1",
        "scope": {
            "completed": [
                "Phase 1: normalize and validate supplied geometry",
                "Phase 2: independently verify tetrahedral-cell dualization",
            ],
            "excluded": [
                "24-cell detection",
                "Lisi embedding",
                "SMG comparison",
            ],
        },
        "inputs": {
            "600cell_adjacency_sha256": cell_600.source_sha256,
            "120cell_adjacency_sha256": cell_120.source_sha256,
            "120cell_vertices_sha256": coordinates.source_sha256,
        },
        "normalized_geometry": {
            "600cell": {"vertices": 120, "edges": 720, "degree": 12},
            "120cell": {"vertices": 600, "edges": 1200, "degree": 4},
            "source_ids": "one-based and contiguous; normalized IDs are zero-based",
            "coordinate_audit": audit_data,
        },
        "dualization": {
            "tetrahedral_cells": len(dual.tetrahedra),
            "triangular_faces": len(dual.face_to_cells),
            "face_incidence": 2,
            "dual_vertices": dual.graph.number_of_nodes(),
            "dual_edges": dual.graph.number_of_edges(),
            "dual_degree": 4,
            "isomorphic_to_supplied_120cell": True,
            "mapped_edge_count": certificate.mapped_edge_count,
            "exact_mapped_edge_set_match": certificate.exact_edge_set_match,
            "witness_equivalence": certificate.witness_equivalence,
        },
        "incidence_map": incidence,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    result = build_result()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: result[key] for key in ("scope", "dualization")}, indent=2))


if __name__ == "__main__":
    main()
