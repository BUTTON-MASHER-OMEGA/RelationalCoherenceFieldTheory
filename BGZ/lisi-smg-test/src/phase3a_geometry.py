"""Graph-only recovery and characterization of inscribed 24-cells."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from itertools import combinations
from math import factorial

import networkx as nx

from .geometry_loader import NormalizedGraph


@dataclass(frozen=True)
class SearchResult:
    """Exhaustive antipodal-pair search results and audit statistics."""

    antipodes: dict[int, int]
    distance_two_graph: nx.Graph
    pair_compatibility_graph: nx.Graph
    maximal_clique_size_distribution: dict[int, int]
    candidates_before_full_predicate: int
    cells: tuple[tuple[int, ...], ...]


def build_abstract_24cell_graph() -> nx.Graph:
    """Build the 24-cell graph from formal signed two-element subsets."""

    labels = [
        (i, j, sign_i, sign_j)
        for i, j in combinations(range(4), 2)
        for sign_i in (-1, 1)
        for sign_j in (-1, 1)
    ]

    def formal_vector(label: tuple[int, int, int, int]) -> tuple[int, ...]:
        i, j, sign_i, sign_j = label
        return tuple(
            sign_i if axis == i else sign_j if axis == j else 0
            for axis in range(4)
        )

    vectors = {label: formal_vector(label) for label in labels}
    graph = nx.Graph(name="abstract signed-two-subset 24-cell graph")
    graph.add_nodes_from(labels)
    for left, right in combinations(labels, 2):
        coefficient_inner_product = sum(
            a * b for a, b in zip(vectors[left], vectors[right], strict=True)
        )
        if coefficient_inner_product == 1:
            graph.add_edge(left, right)
    return graph


def recover_ambient_relations(
    source: NormalizedGraph,
) -> tuple[dict[int, int], nx.Graph]:
    """Recover unique distance-five antipodes and the distance-two graph."""

    source_graph = nx.relabel_nodes(
        source.graph,
        {node: source.internal_to_source[node] for node in source.graph.nodes},
        copy=True,
    )
    distances = dict(nx.all_pairs_shortest_path_length(source_graph))
    antipodes: dict[int, int] = {}
    for vertex in sorted(source_graph):
        farthest = sorted(
            other for other, distance in distances[vertex].items() if distance == 5
        )
        if len(farthest) != 1:
            raise ValueError(f"vertex {vertex} does not have one distance-five antipode")
        antipodes[vertex] = farthest[0]
    if any(antipodes[antipodes[vertex]] != vertex for vertex in antipodes):
        raise ValueError("recovered antipode map is not an involution")
    if any(antipodes[vertex] == vertex for vertex in antipodes):
        raise ValueError("recovered antipode map has a fixed point")

    distance_two = nx.Graph(name="600-cell exact-distance-two graph")
    distance_two.add_nodes_from(source_graph)
    distance_two.add_edges_from(
        (left, right)
        for left, right in combinations(sorted(source_graph), 2)
        if distances[left][right] == 2
    )
    return antipodes, distance_two


def _candidate_is_valid(
    vertices: tuple[int, ...],
    source_graph: nx.Graph,
    distance_two: nx.Graph,
    antipodes: dict[int, int],
    template: nx.Graph,
) -> bool:
    if len(vertices) != 24 or len(set(vertices)) != 24:
        return False
    vertex_set = set(vertices)
    if any(source_graph.has_edge(left, right) for left, right in combinations(vertices, 2)):
        return False
    if {antipodes[vertex] for vertex in vertices} != vertex_set:
        return False

    induced = distance_two.subgraph(vertices).copy()
    if induced.number_of_edges() != 96:
        return False
    if Counter(dict(induced.degree()).values()) != Counter({8: 24}):
        return False
    if not nx.is_connected(induced):
        return False
    if nx.vf2pp_is_isomorphic(induced, template) is not True:
        return False
    for vertex in vertices:
        local_distances = nx.single_source_shortest_path_length(induced, vertex)
        distance_three = {other for other, distance in local_distances.items() if distance == 3}
        if distance_three != {antipodes[vertex]}:
            return False
    return True


def recover_inscribed_24cells(source: NormalizedGraph) -> SearchResult:
    """Exhaustively recover every subset satisfying the documented predicate."""

    antipodes, distance_two = recover_ambient_relations(source)
    source_graph = nx.relabel_nodes(
        source.graph,
        {node: source.internal_to_source[node] for node in source.graph.nodes},
        copy=True,
    )
    antipodal_pairs = sorted(
        {tuple(sorted((vertex, antipodes[vertex]))) for vertex in antipodes}
    )

    compatibility = nx.Graph(name="antipodal-pair independence compatibility")
    compatibility.add_nodes_from(range(len(antipodal_pairs)))
    for left, right in combinations(compatibility.nodes, 2):
        if not any(
            source_graph.has_edge(u, v)
            for u in antipodal_pairs[left]
            for v in antipodal_pairs[right]
        ):
            compatibility.add_edge(left, right)

    maximal_cliques = [tuple(sorted(clique)) for clique in nx.find_cliques(compatibility)]
    size_distribution = dict(sorted(Counter(map(len, maximal_cliques)).items()))
    pair_candidates: set[tuple[int, ...]] = set()
    for clique in maximal_cliques:
        if len(clique) >= 12:
            pair_candidates.update(combinations(clique, 12))

    template = build_abstract_24cell_graph()
    valid_cells: set[tuple[int, ...]] = set()
    for pair_candidate in sorted(pair_candidates):
        vertices = tuple(
            sorted(vertex for pair_id in pair_candidate for vertex in antipodal_pairs[pair_id])
        )
        if _candidate_is_valid(vertices, source_graph, distance_two, antipodes, template):
            valid_cells.add(vertices)

    return SearchResult(
        antipodes=antipodes,
        distance_two_graph=distance_two,
        pair_compatibility_graph=compatibility,
        maximal_clique_size_distribution=size_distribution,
        candidates_before_full_predicate=len(pair_candidates),
        cells=tuple(sorted(valid_cells)),
    )


def graph_invariants(graph: nx.Graph) -> dict[str, object]:
    """Return stable invariants used in artifacts and tests."""

    degree_distribution = dict(sorted(Counter(dict(graph.degree()).values()).items()))
    distance_distributions = Counter(
        tuple(sorted(Counter(nx.single_source_shortest_path_length(graph, node).values()).items()))
        for node in graph
    )
    return {
        "vertices": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "degree_distribution": degree_distribution,
        "connected": nx.is_connected(graph),
        "diameter": nx.diameter(graph),
        "per_vertex_distance_distribution_classes": [
            {
                "distance_distribution": dict(distribution),
                "vertex_count": count,
            }
            for distribution, count in sorted(distance_distributions.items())
        ],
    }


def analyze_relations(
    cells: tuple[tuple[int, ...], ...]
) -> tuple[nx.Graph, list[dict[str, object]], tuple[tuple[int, ...], ...]]:
    """Build all pair intersections and recover disjoint five-cell partitions."""

    disjoint_graph = nx.Graph(name="inscribed 24-cell disjointness graph")
    disjoint_graph.add_nodes_from(range(len(cells)))
    relations: list[dict[str, object]] = []
    for left, right in combinations(range(len(cells)), 2):
        intersection = sorted(set(cells[left]) & set(cells[right]))
        if not intersection:
            disjoint_graph.add_edge(left, right)
        relations.append(
            {
                "left": left,
                "right": right,
                "intersection_size": len(intersection),
                "intersection_vertices": intersection,
            }
        )

    source_universe = set().union(*(set(cell) for cell in cells))
    partitions = {
        tuple(sorted(clique))
        for clique in nx.find_cliques(disjoint_graph)
        if len(clique) == 5
        and set().union(*(set(cells[cell_id]) for cell_id in clique)) == source_universe
    }
    return disjoint_graph, relations, tuple(sorted(partitions))


def partition_families(
    partitions: tuple[tuple[int, ...], ...]
) -> tuple[tuple[int, ...], ...]:
    """Recover families of mutually cell-disjoint five-cell partitions."""

    graph = nx.Graph(name="partition-family graph")
    graph.add_nodes_from(range(len(partitions)))
    graph.add_edges_from(
        (left, right)
        for left, right in combinations(range(len(partitions)), 2)
        if set(partitions[left]).isdisjoint(partitions[right])
    )
    return tuple(sorted(tuple(sorted(component)) for component in nx.connected_components(graph)))


def relation_symmetry_summary(disjoint_graph: nx.Graph) -> dict[str, object]:
    """Identify the relation graph and state its resulting labeling ambiguity."""

    rook_graph = nx.cartesian_product(nx.complete_graph(5), nx.complete_graph(5))
    is_rook = nx.vf2pp_is_isomorphic(disjoint_graph, rook_graph)
    return {
        "isomorphic_to_5_by_5_rook_graph": bool(is_rook),
        "vertex_orbits": 1 if is_rook else None,
        "unordered_pair_orbits": (
            ["disjoint", "six-vertex intersection"] if is_rook else None
        ),
        "automorphism_group_order": 2 * factorial(5) ** 2 if is_rook else None,
        "grid_label_ambiguity": (
            "independent permutations of the two five-element partition families, "
            "plus exchange of the families"
            if is_rook
            else "unclassified"
        ),
    }


def classify_ambient_embedding_orbits(
    source: NormalizedGraph, cells: tuple[tuple[int, ...], ...]
) -> dict[str, object]:
    """Use colored isomorphism tests to classify cell and pair embedding orbits."""

    graph = nx.relabel_nodes(
        source.graph,
        {node: source.internal_to_source[node] for node in source.graph.nodes},
        copy=True,
    )

    def marked_cell(vertices: tuple[int, ...]) -> nx.Graph:
        marked = graph.copy()
        vertex_set = set(vertices)
        nx.set_node_attributes(
            marked, {vertex: int(vertex in vertex_set) for vertex in marked}, "mark"
        )
        return marked

    representative_cell = marked_cell(cells[0])
    one_cell_orbit = all(
        nx.vf2pp_is_isomorphic(representative_cell, marked_cell(cell), node_label="mark")
        for cell in cells
    )

    pairs = list(combinations(range(len(cells)), 2))
    pair_classes: dict[int, list[tuple[int, int]]] = {}
    for left, right in pairs:
        overlap = len(set(cells[left]) & set(cells[right]))
        pair_classes.setdefault(overlap, []).append((left, right))

    def marked_pair(pair: tuple[int, int]) -> nx.Graph:
        left, right = pair
        left_set = set(cells[left])
        right_set = set(cells[right])
        marked = graph.copy()
        nx.set_node_attributes(
            marked,
            {
                vertex: int(vertex in left_set) + 2 * int(vertex in right_set)
                for vertex in marked
            },
            "mark",
        )
        return marked

    pair_orbits: list[dict[str, object]] = []
    for overlap, members in sorted(pair_classes.items()):
        representative = marked_pair(members[0])
        one_orbit = all(
            nx.vf2pp_is_isomorphic(representative, marked_pair(pair), node_label="mark")
            for pair in members
        )
        pair_orbits.append(
            {
                "intersection_size": overlap,
                "pair_count": len(members),
                "single_ambient_orbit": one_orbit,
            }
        )

    return {
        "cell_orbit_count": 1 if one_cell_orbit else None,
        "all_cells_in_one_ambient_600cell_automorphism_orbit": one_cell_orbit,
        "unordered_pair_orbits": pair_orbits,
        "method": "colored graph isomorphism of the ambient 600-cell adjacency",
    }
