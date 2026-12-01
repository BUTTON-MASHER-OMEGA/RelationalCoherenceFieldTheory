"""Provenance-blind analysis of the transported fibered target graph."""

from __future__ import annotations

from collections import Counter, deque
from dataclasses import dataclass
from itertools import combinations
from math import lcm
from pathlib import Path
import json

import networkx as nx

from .geometry_loader import load_adjacency
from .lisi_dual_transport import permutation_closure, permutation_orbits


Permutation = tuple[int, ...]


@dataclass(frozen=True)
class IntrinsicObject:
    target_graph: nx.Graph
    target_ids: tuple[int, ...]
    fibers: tuple[frozenset[int], ...]
    residual_vertices: frozenset[int]
    bridges: tuple[tuple[int, int], ...]
    quotient_graph: nx.Graph
    verified_target_group: frozenset[Permutation]
    verified_fiber_group: frozenset[Permutation]


def load_intrinsic_object(root: Path) -> IntrinsicObject:
    """Load only the verified target graph, partition, bridges, and action."""

    payload = json.loads(
        (root / "artifacts" / "lisi_120cell_transport.json").read_text(encoding="utf-8")
    )
    target = load_adjacency(
        root / "reference_geometry" / "120cell_adjacency.txt", name="target graph"
    )
    graph = nx.relabel_nodes(
        target.graph,
        {node: target.internal_to_source[node] for node in target.graph.nodes},
        copy=True,
    )
    target_ids = tuple(sorted(graph))
    target_index = {vertex: index for index, vertex in enumerate(target_ids)}

    fibers = tuple(
        sorted(
            (
                frozenset(int(vertex) for vertex in record["target_120cell_source_ids"])
                for record in payload["fibers"]
            ),
            key=lambda fiber: tuple(sorted(fiber)),
        )
    )
    fiber_union = frozenset().union(*fibers)
    residual = frozenset(graph) - fiber_union
    if len(fibers) != 24 or any(len(fiber) != 20 for fiber in fibers):
        raise ValueError("invalid transported fiber partition")
    if sum(map(len, fibers)) != len(fiber_union):
        raise ValueError("transported fibers overlap")

    vertex_to_fiber = {
        vertex: fiber_id for fiber_id, fiber in enumerate(fibers) for vertex in fiber
    }
    bridges = tuple(
        sorted(
            tuple(sorted((left, right)))
            for left, right in graph.edges
            if left in fiber_union
            and right in fiber_union
            and vertex_to_fiber[left] != vertex_to_fiber[right]
        )
    )
    quotient = nx.Graph(name="fiber quotient")
    quotient.add_nodes_from(range(len(fibers)))
    quotient.add_edges_from(
        (vertex_to_fiber[left], vertex_to_fiber[right]) for left, right in bridges
    )

    generator_names = payload["action_group"]["generators"]
    target_generators = [
        tuple(
            target_index[
                int(payload["actions"][name]["target_120cell_automorphism"][str(vertex)])
            ]
            for vertex in target_ids
        )
        for name in generator_names
    ]
    target_group = frozenset(permutation_closure(target_generators))
    fiber_lookup = {fiber: fiber_id for fiber_id, fiber in enumerate(fibers)}
    fiber_group = frozenset(
        tuple(
            fiber_lookup[
                frozenset(target_ids[permutation[target_index[vertex]]] for vertex in fiber)
            ]
            for fiber in fibers
        )
        for permutation in target_group
    )
    if len(target_group) != 96 or len(fiber_group) != 96:
        raise ValueError("verified action does not induce faithful order-96 actions")
    return IntrinsicObject(
        target_graph=graph,
        target_ids=target_ids,
        fibers=fibers,
        residual_vertices=residual,
        bridges=bridges,
        quotient_graph=quotient,
        verified_target_group=target_group,
        verified_fiber_group=fiber_group,
    )


def set_orbits(
    objects: set[tuple[int, ...]], group: frozenset[Permutation]
) -> tuple[tuple[tuple[int, ...], ...], ...]:
    remaining = set(objects)
    orbits: list[tuple[tuple[int, ...], ...]] = []
    while remaining:
        representative = min(remaining)
        orbit = {
            tuple(sorted(permutation[item] for item in representative))
            for permutation in group
        }
        orbits.append(tuple(sorted(orbit)))
        remaining -= orbit
    return tuple(sorted(orbits, key=lambda orbit: orbit[0]))


def quotient_triangles(graph: nx.Graph) -> tuple[tuple[int, int, int], ...]:
    return tuple(
        candidate
        for candidate in combinations(sorted(graph), 3)
        if graph.subgraph(candidate).number_of_edges() == 3
    )


def quotient_octahedra(graph: nx.Graph) -> tuple[tuple[int, ...], ...]:
    return tuple(
        candidate
        for candidate in combinations(sorted(graph), 6)
        if graph.subgraph(candidate).number_of_edges() == 12
        and set(dict(graph.subgraph(candidate).degree()).values()) == {4}
    )


def residual_stars(obj: IntrinsicObject) -> tuple[dict[str, object], ...]:
    residual_graph = obj.target_graph.subgraph(obj.residual_vertices)
    vertex_to_fiber = {
        vertex: fiber_id for fiber_id, fiber in enumerate(obj.fibers) for vertex in fiber
    }
    records: list[dict[str, object]] = []
    for star_id, component_nodes in enumerate(
        sorted(nx.connected_components(residual_graph), key=lambda nodes: tuple(sorted(nodes)))
    ):
        component = residual_graph.subgraph(component_nodes)
        center = next(vertex for vertex, degree in component.degree if degree == 4)
        leaves = tuple(sorted(set(component_nodes) - {center}))
        attachment_edges = tuple(
            sorted(
                (residual_vertex, neighbor)
                for residual_vertex in component_nodes
                for neighbor in obj.target_graph.neighbors(residual_vertex)
                if neighbor not in obj.residual_vertices
            )
        )
        attachment_counts = Counter(
            vertex_to_fiber[target_vertex] for _, target_vertex in attachment_edges
        )
        attached_fibers = tuple(sorted(attachment_counts))
        attached_quotient = obj.quotient_graph.subgraph(attached_fibers)
        records.append(
            {
                "star_id": star_id,
                "vertices": tuple(sorted(component_nodes)),
                "center": center,
                "leaves": leaves,
                "attachment_edges": attachment_edges,
                "attached_fibers": attached_fibers,
                "attachment_multiplicities": dict(sorted(attachment_counts.items())),
                "attached_fibers_induce_octahedron": (
                    attached_quotient.number_of_nodes() == 6
                    and attached_quotient.number_of_edges() == 12
                    and set(dict(attached_quotient.degree()).values()) == {4}
                ),
            }
        )
    return tuple(records)


def lifted_triangle_cycles(
    obj: IntrinsicObject, triangles: tuple[tuple[int, int, int], ...]
) -> tuple[dict[str, object], ...]:
    bridge_by_pair: dict[tuple[int, int], tuple[int, int]] = {}
    vertex_to_fiber = {
        vertex: fiber_id for fiber_id, fiber in enumerate(obj.fibers) for vertex in fiber
    }
    for edge in obj.bridges:
        pair = tuple(sorted(vertex_to_fiber[vertex] for vertex in edge))
        bridge_by_pair[pair] = edge

    records: list[dict[str, object]] = []
    for triangle_id, triangle in enumerate(triangles):
        bridge_edges = [
            bridge_by_pair[tuple(sorted(pair))] for pair in combinations(triangle, 2)
        ]
        internal_paths: list[tuple[int, ...]] = []
        cycle_vertices: set[int] = set()
        for fiber_id in triangle:
            endpoints = sorted(
                vertex
                for edge in bridge_edges
                for vertex in edge
                if vertex in obj.fibers[fiber_id]
            )
            fiber_graph = obj.target_graph.subgraph(obj.fibers[fiber_id])
            paths = list(nx.all_shortest_paths(fiber_graph, endpoints[0], endpoints[1]))
            if len(paths) != 1 or len(paths[0]) != 3:
                raise ValueError("quotient triangle does not have a unique length-two fiber path")
            internal_paths.append(tuple(paths[0]))
            cycle_vertices.update(paths[0])
        cycle_vertices.update(vertex for edge in bridge_edges for vertex in edge)
        cycle_graph = obj.target_graph.subgraph(cycle_vertices)
        if cycle_graph.number_of_nodes() != 9 or cycle_graph.number_of_edges() != 9:
            raise ValueError("lifted quotient triangle is not an induced nine-cycle")
        records.append(
            {
                "cycle_id": triangle_id,
                "quotient_triangle": triangle,
                "bridge_edges": tuple(sorted(bridge_edges)),
                "internal_paths": tuple(internal_paths),
                "cycle_vertices": tuple(sorted(cycle_vertices)),
            }
        )
    return tuple(records)


def five_cycles(graph: nx.Graph) -> tuple[tuple[int, ...], ...]:
    """Enumerate undirected simple five-cycles canonically."""

    cycles: set[tuple[int, ...]] = set()

    def canonical(path: list[int]) -> tuple[int, ...]:
        rotations = []
        for sequence in (path, list(reversed(path))):
            rotations.extend(
                tuple(sequence[offset:] + sequence[:offset])
                for offset in range(len(sequence))
            )
        return min(rotations)

    for start in sorted(graph):
        stack = [(start, [start])]
        while stack:
            current, path = stack.pop()
            if len(path) == 5:
                if graph.has_edge(current, start):
                    cycles.add(canonical(path))
                continue
            for neighbor in graph.neighbors(current):
                if neighbor not in path and neighbor >= start:
                    stack.append((neighbor, path + [neighbor]))
    return tuple(sorted(cycles))


def invariant_block_systems(
    group: frozenset[Permutation], point: int = 0
) -> tuple[tuple[tuple[int, ...], ...], ...]:
    """Enumerate all nontrivial block systems via intermediate stabilizer subgroups."""

    stabilizer = frozenset(permutation for permutation in group if permutation[point] == point)
    subgroups = {stabilizer}
    queue = deque([stabilizer])
    while queue:
        subgroup = queue.popleft()
        for permutation in group - subgroup:
            generated = frozenset(permutation_closure(list(subgroup) + [permutation]))
            if generated not in subgroups:
                subgroups.add(generated)
                queue.append(generated)

    systems: set[tuple[tuple[int, ...], ...]] = set()
    for subgroup in subgroups:
        block = frozenset(permutation[point] for permutation in subgroup)
        if len(block) in (1, len(next(iter(group)))):
            continue
        if not all(
            not (block & {permutation[item] for item in block})
            or block == {permutation[item] for item in block}
            for permutation in group
        ):
            continue
        blocks = {
            tuple(sorted(permutation[item] for item in block)) for permutation in group
        }
        systems.add(tuple(sorted(blocks)))
    return tuple(sorted(systems, key=lambda system: (len(system[0]), system)))


def permutation_order(permutation: Permutation) -> int:
    seen: set[int] = set()
    order = 1
    for start in range(len(permutation)):
        if start in seen:
            continue
        current = start
        length = 0
        while current not in seen:
            seen.add(current)
            length += 1
            current = permutation[current]
        order = lcm(order, length)
    return order


def minimal_generating_set(group: frozenset[Permutation]) -> tuple[Permutation, ...]:
    """Exhaustively establish the minimum generator count and a stable representative."""

    elements = tuple(sorted(group))
    if any(len(permutation_closure([element])) == len(group) for element in elements):
        return (next(element for element in elements if len(permutation_closure([element])) == len(group)),)
    for left, right in combinations(elements, 2):
        if len(permutation_closure([left, right])) == len(group):
            return (left, right)
    for candidate in combinations(elements, 3):
        if len(permutation_closure(list(candidate))) == len(group):
            return candidate
    raise ValueError("no generating set of size at most three")


def recover_fiber_preserving_automorphisms(
    obj: IntrinsicObject,
) -> tuple[frozenset[Permutation], frozenset[Permutation]]:
    """Recover every target automorphism preserving the fiber partition setwise."""

    domain = obj.target_graph.copy()
    domain_labels = {vertex: 0 for vertex in obj.target_graph}
    for fiber_id, fiber in enumerate(obj.fibers, start=1):
        for vertex in fiber:
            domain_labels[vertex] = fiber_id
    nx.set_node_attributes(domain, domain_labels, "fiber")

    target_index = {vertex: index for index, vertex in enumerate(obj.target_ids)}
    target_permutations: set[Permutation] = set()
    fiber_permutations: set[Permutation] = set()
    for quotient_mapping in nx.isomorphism.GraphMatcher(
        obj.quotient_graph, obj.quotient_graph
    ).isomorphisms_iter():
        codomain = obj.target_graph.copy()
        codomain_labels = {vertex: 0 for vertex in obj.target_graph}
        for source_fiber, image_fiber in quotient_mapping.items():
            for vertex in obj.fibers[image_fiber]:
                codomain_labels[vertex] = source_fiber + 1
        nx.set_node_attributes(codomain, codomain_labels, "fiber")
        mapping = nx.vf2pp_isomorphism(domain, codomain, node_label="fiber")
        if mapping is None:
            continue
        target_permutations.add(
            tuple(target_index[mapping[vertex]] for vertex in obj.target_ids)
        )
        fiber_permutations.add(
            tuple(quotient_mapping[fiber_id] for fiber_id in range(len(obj.fibers)))
        )

    matcher = nx.isomorphism.GraphMatcher(
        domain,
        domain,
        node_match=lambda left, right: left["fiber"] == right["fiber"],
    )
    kernel_order = sum(1 for _ in matcher.isomorphisms_iter())
    if kernel_order != 1:
        raise ValueError("fiber action has a nontrivial target-automorphism kernel")
    return frozenset(target_permutations), frozenset(fiber_permutations)
