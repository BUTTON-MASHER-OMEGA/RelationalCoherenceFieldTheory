"""Strict loaders and validation records for supplied polytope artifacts."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import re

import networkx as nx
import numpy as np


ADJACENCY_PATTERN = re.compile(r"^\s*(\d+)\(([^)]*)\)\s*$")
COORDINATE_PATTERN = re.compile(r"^\s*(\d+):\s*(.*?)\s*$")


@dataclass(frozen=True)
class NormalizedGraph:
    """A graph with stable zero-based IDs and preserved source IDs."""

    name: str
    graph: nx.Graph
    source_ids: tuple[int, ...]
    source_to_internal: dict[int, int]
    internal_to_source: tuple[int, ...]
    source_path: Path
    source_sha256: str

    def source_edges(self) -> set[tuple[int, int]]:
        return {
            tuple(
                sorted(
                    (
                        self.internal_to_source[u],
                        self.internal_to_source[v],
                    )
                )
            )
            for u, v in self.graph.edges
        }


@dataclass(frozen=True)
class CoordinateTable:
    """Source-indexed coordinate rows without assumed graph correspondence."""

    coordinates: dict[int, np.ndarray]
    source_path: Path
    source_sha256: str


@dataclass(frozen=True)
class CoordinateAudit:
    """Measured consistency between a coordinate table and graph indexing."""

    coordinate_count: int
    dimension: int
    norm_min: float
    norm_max: float
    rounded_unique_coordinates: int
    duplicate_coordinate_groups: tuple[tuple[int, ...], ...]
    edge_count: int
    edge_squared_distance_histogram: dict[str, int]
    dominant_edge_squared_distance: float
    dominant_edge_count: int
    outlier_edges: tuple[tuple[int, int, float], ...]
    rounded_antipode_matched_vertices: int
    rounded_antipode_missing_vertices: tuple[int, ...]

    @property
    def index_alignment_valid(self) -> bool:
        return not self.duplicate_coordinate_groups and not self.outlier_edges


def _file_sha256(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def load_adjacency(path: str | Path, *, name: str) -> NormalizedGraph:
    """Load a one-based adjacency list and reject any structural repair need."""

    source_path = Path(path)
    rows: dict[int, tuple[int, ...]] = {}

    for line_number, raw_line in enumerate(
        source_path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        line = raw_line.strip()
        if not line:
            continue
        match = ADJACENCY_PATTERN.fullmatch(line)
        if match is None:
            raise ValueError(f"{source_path}:{line_number}: malformed adjacency row")

        source_id = int(match.group(1))
        if source_id in rows:
            raise ValueError(f"{source_path}:{line_number}: duplicate source ID {source_id}")

        tokens = [token.strip() for token in match.group(2).split(",")]
        if not tokens or any(not token for token in tokens):
            raise ValueError(f"{source_path}:{line_number}: empty neighbor token")
        neighbors = tuple(int(token) for token in tokens)
        if source_id in neighbors:
            raise ValueError(f"{source_path}:{line_number}: self-loop at {source_id}")
        if len(set(neighbors)) != len(neighbors):
            raise ValueError(f"{source_path}:{line_number}: duplicate neighbor")
        rows[source_id] = neighbors

    if not rows:
        raise ValueError(f"{source_path}: no adjacency rows")

    source_ids = tuple(sorted(rows))
    expected_ids = tuple(range(source_ids[0], source_ids[-1] + 1))
    if source_ids != expected_ids:
        raise ValueError(f"{source_path}: source IDs are not contiguous")

    source_id_set = set(source_ids)
    for source_id, neighbors in rows.items():
        unknown = set(neighbors) - source_id_set
        if unknown:
            raise ValueError(f"{source_path}: {source_id} references unknown IDs {unknown}")
        for neighbor in neighbors:
            if source_id not in rows[neighbor]:
                raise ValueError(
                    f"{source_path}: asymmetric adjacency {source_id}->{neighbor}"
                )

    source_to_internal = {
        source_id: internal_id for internal_id, source_id in enumerate(source_ids)
    }
    graph = nx.Graph(name=name)
    graph.add_nodes_from(range(len(source_ids)))
    for internal_id, source_id in enumerate(source_ids):
        graph.nodes[internal_id]["source_id"] = source_id
    for source_id, neighbors in rows.items():
        for neighbor in neighbors:
            if source_id < neighbor:
                graph.add_edge(
                    source_to_internal[source_id], source_to_internal[neighbor]
                )

    return NormalizedGraph(
        name=name,
        graph=graph,
        source_ids=source_ids,
        source_to_internal=source_to_internal,
        internal_to_source=source_ids,
        source_path=source_path,
        source_sha256=_file_sha256(source_path),
    )


def validate_regular_graph(
    artifact: NormalizedGraph,
    *,
    expected_nodes: int,
    expected_edges: int,
    expected_degree: int,
) -> None:
    """Validate load-bearing graph invariants without modifying the graph."""

    graph = artifact.graph
    if graph.number_of_nodes() != expected_nodes:
        raise ValueError(f"{artifact.name}: unexpected node count")
    if graph.number_of_edges() != expected_edges:
        raise ValueError(f"{artifact.name}: unexpected edge count")
    degree_counts = Counter(dict(graph.degree()).values())
    if degree_counts != Counter({expected_degree: expected_nodes}):
        raise ValueError(f"{artifact.name}: unexpected degree distribution")
    if not nx.is_connected(graph):
        raise ValueError(f"{artifact.name}: graph is disconnected")
    if nx.number_of_selfloops(graph):
        raise ValueError(f"{artifact.name}: graph contains self-loops")


def load_coordinates(path: str | Path, *, expected_dimension: int = 4) -> CoordinateTable:
    """Load labeled coordinates while preserving source IDs exactly."""

    source_path = Path(path)
    coordinates: dict[int, np.ndarray] = {}
    for line_number, raw_line in enumerate(
        source_path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        line = raw_line.strip()
        if not line:
            continue
        match = COORDINATE_PATTERN.fullmatch(line)
        if match is None:
            raise ValueError(f"{source_path}:{line_number}: malformed coordinate row")
        source_id = int(match.group(1))
        if source_id in coordinates:
            raise ValueError(f"{source_path}:{line_number}: duplicate source ID")
        values = np.fromstring(match.group(2), sep=" ", dtype=np.float64)
        if values.size != expected_dimension:
            raise ValueError(
                f"{source_path}:{line_number}: expected {expected_dimension} coordinates"
            )
        coordinates[source_id] = values

    return CoordinateTable(
        coordinates=coordinates,
        source_path=source_path,
        source_sha256=_file_sha256(source_path),
    )


def audit_coordinate_alignment(
    table: CoordinateTable,
    graph: NormalizedGraph,
    *,
    coordinate_decimals: int = 8,
    distance_decimals: int = 3,
) -> CoordinateAudit:
    """Audit coordinates against source graph IDs without repairing either artifact."""

    if set(table.coordinates) != set(graph.source_ids):
        missing = set(graph.source_ids) - set(table.coordinates)
        extra = set(table.coordinates) - set(graph.source_ids)
        raise ValueError(f"coordinate/graph ID mismatch: missing={missing}, extra={extra}")

    ordered = np.vstack([table.coordinates[source_id] for source_id in graph.source_ids])
    norms = np.linalg.norm(ordered, axis=1)

    rounded_groups: dict[tuple[float, ...], list[int]] = defaultdict(list)
    for source_id in graph.source_ids:
        key = tuple(np.round(table.coordinates[source_id], coordinate_decimals))
        rounded_groups[key].append(source_id)
    duplicate_groups = tuple(
        sorted(
            tuple(sorted(ids))
            for ids in rounded_groups.values()
            if len(ids) > 1
        )
    )

    edge_distances: list[tuple[int, int, float]] = []
    for source_u, source_v in sorted(graph.source_edges()):
        delta = table.coordinates[source_u] - table.coordinates[source_v]
        edge_distances.append((source_u, source_v, float(np.dot(delta, delta))))

    rounded_distance_counts = Counter(
        round(distance, distance_decimals) for _, _, distance in edge_distances
    )
    dominant_distance, dominant_count = max(
        rounded_distance_counts.items(), key=lambda item: (item[1], -item[0])
    )
    outlier_edges = tuple(
        (source_u, source_v, distance)
        for source_u, source_v, distance in edge_distances
        if round(distance, distance_decimals) != dominant_distance
    )

    rounded_key_set = set(rounded_groups)
    missing_antipodes: list[int] = []
    for source_id in graph.source_ids:
        antipode_key = tuple(
            np.round(-table.coordinates[source_id], coordinate_decimals)
        )
        if antipode_key not in rounded_key_set:
            missing_antipodes.append(source_id)

    histogram = {
        f"{distance:.{distance_decimals}f}": count
        for distance, count in sorted(rounded_distance_counts.items())
    }
    return CoordinateAudit(
        coordinate_count=len(table.coordinates),
        dimension=ordered.shape[1],
        norm_min=float(norms.min()),
        norm_max=float(norms.max()),
        rounded_unique_coordinates=len(rounded_groups),
        duplicate_coordinate_groups=duplicate_groups,
        edge_count=len(edge_distances),
        edge_squared_distance_histogram=histogram,
        dominant_edge_squared_distance=dominant_distance,
        dominant_edge_count=dominant_count,
        outlier_edges=outlier_edges,
        rounded_antipode_matched_vertices=len(graph.source_ids) - len(missing_antipodes),
        rounded_antipode_missing_vertices=tuple(missing_antipodes),
    )
