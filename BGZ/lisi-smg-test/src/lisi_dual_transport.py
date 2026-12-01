"""Transport the enriched Lisi embedding through tetrahedral incidence and duality."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from itertools import combinations

import networkx as nx

from .dualization import DualizationResult, IsomorphismCertificate
from .geometry_loader import NormalizedGraph
from .lisi_24cell_embedding import LisiStructure


Permutation = tuple[int, ...]


@dataclass(frozen=True)
class TransportResult:
    """The vertex-to-cell lift, dual fibers, and induced named actions."""

    state_to_tetrahedra: dict[int, tuple[int, ...]]
    state_to_target_vertices: dict[int, tuple[int, ...]]
    residual_tetrahedra: tuple[int, ...]
    residual_target_vertices: tuple[int, ...]
    ambient_action_extensions: dict[str, dict[int, int]]
    target_actions: dict[str, dict[int, int]]
    quotient_graph: nx.Graph
    bridge_edges: dict[tuple[int, int], tuple[int, int]]


def _source_id_graph(source: NormalizedGraph) -> nx.Graph:
    return nx.relabel_nodes(
        source.graph,
        {node: source.internal_to_source[node] for node in source.graph.nodes},
        copy=True,
    )


def find_ambient_extension(
    source: NormalizedGraph, required_mapping: dict[int, int]
) -> dict[int, int]:
    """Find an ambient automorphism with an exact prescribed restriction."""

    graph = _source_id_graph(source)
    domain = graph.copy()
    codomain = graph.copy()
    domain_labels = {vertex: 0 for vertex in graph}
    codomain_labels = {vertex: 0 for vertex in graph}
    for label, (source_vertex, target_vertex) in enumerate(
        sorted(required_mapping.items()), start=1
    ):
        domain_labels[source_vertex] = label
        codomain_labels[target_vertex] = label
    nx.set_node_attributes(domain, domain_labels, "constraint")
    nx.set_node_attributes(codomain, codomain_labels, "constraint")
    extension = nx.vf2pp_isomorphism(domain, codomain, node_label="constraint")
    if extension is None:
        raise ValueError("required labeled action does not extend to the ambient 600-cell")
    if any(extension[source_vertex] != target_vertex for source_vertex, target_vertex in required_mapping.items()):
        raise ValueError("ambient extension violates its prescribed restriction")
    return extension


def pointwise_stabilizer_order(source: NormalizedGraph, vertices: tuple[int, ...]) -> int:
    """Count ambient automorphisms fixing each supplied vertex individually."""

    graph = _source_id_graph(source)
    labels = {vertex: 0 for vertex in graph}
    for label, vertex in enumerate(vertices, start=1):
        labels[vertex] = label
    nx.set_node_attributes(graph, labels, "constraint")
    matcher = nx.isomorphism.GraphMatcher(
        graph,
        graph,
        node_match=lambda left, right: left["constraint"] == right["constraint"],
    )
    return sum(1 for _ in matcher.isomorphisms_iter())


def transport_embedding(
    structure: LisiStructure,
    state_to_source_vertex: dict[int, int],
    source: NormalizedGraph,
    target: NormalizedGraph,
    dual: DualizationResult,
    certificate: IsomorphismCertificate,
) -> TransportResult:
    """Compose state-to-vertex labels with cell incidence and the verified dual witness."""

    tetrahedron_lookup = {
        tetrahedron: tetrahedron_id
        for tetrahedron_id, tetrahedron in enumerate(dual.tetrahedra)
    }
    dual_to_target = certificate.dual_to_reference_source_id
    state_to_tetrahedra = {
        state: tuple(
            tetrahedron_id
            for tetrahedron_id, tetrahedron in enumerate(dual.tetrahedra)
            if source_vertex in tetrahedron
        )
        for state, source_vertex in state_to_source_vertex.items()
    }
    state_to_target = {
        state: tuple(sorted(dual_to_target[tetrahedron_id] for tetrahedron_id in tetrahedra))
        for state, tetrahedra in state_to_tetrahedra.items()
    }
    incident_tetrahedra = set().union(*(set(ids) for ids in state_to_tetrahedra.values()))
    residual_tetrahedra = tuple(sorted(set(range(len(dual.tetrahedra))) - incident_tetrahedra))
    residual_target = tuple(sorted(dual_to_target[index] for index in residual_tetrahedra))

    ambient_extensions: dict[str, dict[int, int]] = {}
    target_actions: dict[str, dict[int, int]] = {}
    named_actions = {**structure.actions, "CPT_antipode": structure.antipodes}
    for name, state_action in named_actions.items():
        required = {
            state_to_source_vertex[state]: state_to_source_vertex[state_action[state]]
            for state in range(24)
        }
        ambient = find_ambient_extension(source, required)
        ambient_extensions[name] = ambient

        tetrahedron_action = {
            tetrahedron_id: tetrahedron_lookup[
                tuple(sorted(ambient[vertex] for vertex in tetrahedron))
            ]
            for tetrahedron_id, tetrahedron in enumerate(dual.tetrahedra)
        }
        target_action = {
            dual_to_target[tetrahedron_id]: dual_to_target[image]
            for tetrahedron_id, image in tetrahedron_action.items()
        }
        if set(target_action) != set(target.source_ids) or set(target_action.values()) != set(target.source_ids):
            raise ValueError(f"{name}: induced target action is not bijective")
        target_edges = target.source_edges()
        mapped_edges = {
            tuple(sorted((target_action[left], target_action[right])))
            for left, right in target_edges
        }
        if mapped_edges != target_edges:
            raise ValueError(f"{name}: induced target action is not a 120-cell automorphism")
        for state in range(24):
            image_state = state_action[state]
            if {target_action[vertex] for vertex in state_to_target[state]} != set(
                state_to_target[image_state]
            ):
                raise ValueError(f"{name}: induced target action does not map fibers correctly")
        target_actions[name] = target_action

    target_graph = _source_id_graph(target)
    quotient = nx.Graph(name="dual-incidence fiber quotient")
    quotient.add_nodes_from(range(24))
    bridges: dict[tuple[int, int], tuple[int, int]] = {}
    for left, right in combinations(range(24), 2):
        cross_edges = sorted(
            tuple(sorted((u, v)))
            for u in state_to_target[left]
            for v in state_to_target[right]
            if target_graph.has_edge(u, v)
        )
        if cross_edges:
            if len(cross_edges) != 1:
                raise ValueError("fiber quotient relation has non-unique bridge edge")
            quotient.add_edge(left, right)
            bridges[(left, right)] = cross_edges[0]
    if set(quotient.edges) != set(structure.polytope_graph.edges):
        raise ValueError("fiber quotient does not reproduce the Lisi weight graph exactly")

    return TransportResult(
        state_to_tetrahedra={state: tuple(ids) for state, ids in state_to_tetrahedra.items()},
        state_to_target_vertices=state_to_target,
        residual_tetrahedra=residual_tetrahedra,
        residual_target_vertices=residual_target,
        ambient_action_extensions=ambient_extensions,
        target_actions=target_actions,
        quotient_graph=quotient,
        bridge_edges=bridges,
    )


def permutation_closure(generators: list[Permutation]) -> set[Permutation]:
    """Return the finite permutation group generated by the supplied permutations."""

    if not generators:
        return set()
    identity = tuple(range(len(generators[0])))
    found = {identity}
    queue = deque([identity])
    while queue:
        current = queue.popleft()
        for generator in generators:
            composed = tuple(generator[current[index]] for index in range(len(current)))
            if composed not in found:
                found.add(composed)
                queue.append(composed)
    return found


def permutation_orbits(group: set[Permutation]) -> tuple[tuple[int, ...], ...]:
    """Compute point orbits of a permutation group."""

    if not group:
        return ()
    remaining = set(range(len(next(iter(group)))))
    orbits: list[tuple[int, ...]] = []
    while remaining:
        seed = min(remaining)
        orbit = tuple(sorted({permutation[seed] for permutation in group}))
        orbits.append(orbit)
        remaining -= set(orbit)
    return tuple(orbits)
