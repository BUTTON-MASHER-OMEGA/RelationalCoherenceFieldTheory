"""Exact projective Lisi weight structure and graph-only embedding tests."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product

import networkx as nx

from .geometry_loader import NormalizedGraph
from .phase3a_geometry import SearchResult


Scalar = Fraction
Vector = tuple[Scalar, Scalar, Scalar, Scalar]
Matrix = tuple[Vector, Vector, Vector, Vector]


IDENTITY: Matrix = (
    (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
)
C_FIRST: Matrix = (
    (Fraction(-1), Fraction(0), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(0), Fraction(-1)),
)
P_FIRST: Matrix = (
    (Fraction(-1), Fraction(0), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(-1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
)
T_FIRST: Matrix = (
    (Fraction(-1), Fraction(0), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(-1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
)
TRIALITY: Matrix = tuple(
    tuple(Fraction(sign, 2) for sign in row)
    for row in (
        (1, -1, 1, 1),
        (1, -1, -1, -1),
        (1, 1, 1, -1),
        (1, 1, -1, 1),
    )
)  # type: ignore[assignment]


@dataclass(frozen=True)
class LisiStructure:
    """The exact 24 projective weights and named permutations."""

    weights: tuple[Vector, ...]
    generations: tuple[tuple[int, ...], ...]
    polytope_graph: nx.Graph
    actions: dict[str, tuple[int, ...]]
    antipodes: tuple[int, ...]
    triality_orbits: tuple[tuple[int, int, int], ...]


def matrix_multiply(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(
            sum((left[row][k] * right[k][column] for k in range(4)), Fraction(0))
            for column in range(4)
        )
        for row in range(4)
    )  # type: ignore[return-value]


def matrix_vector(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(
        sum((matrix[row][column] * vector[column] for column in range(4)), Fraction(0))
        for row in range(4)
    )  # type: ignore[return-value]


def matrix_power(matrix: Matrix, exponent: int) -> Matrix:
    result = IDENTITY
    for _ in range(exponent):
        result = matrix_multiply(result, matrix)
    return result


def dot(left: Vector, right: Vector) -> Scalar:
    return sum((a * b for a, b in zip(left, right, strict=True)), Fraction(0))


def build_lisi_structure() -> LisiStructure:
    """Construct pages 10 and 13 as exact rational weights and permutations."""

    first_generation: list[Vector] = []
    for omega_s_sign, helicity_sign, charge_sign in product((-1, 1), repeat=3):
        omega_s = Fraction(omega_s_sign, 2)
        helicity = Fraction(helicity_sign, 2)
        charge = Fraction(charge_sign, 2)
        omega_t = 4 * omega_s * helicity * charge
        first_generation.append((omega_t, omega_s, helicity, charge))

    weights = tuple(
        matrix_vector(matrix_power(TRIALITY, generation), weight)
        for generation in range(3)
        for weight in first_generation
    )
    if len(set(weights)) != 24:
        raise ValueError("Lisi triality construction does not produce 24 distinct weights")
    weight_to_state = {weight: state for state, weight in enumerate(weights)}

    generations = tuple(
        tuple(range(8 * generation, 8 * (generation + 1))) for generation in range(3)
    )
    action_matrices: dict[str, Matrix] = {"t": TRIALITY}
    triality_inverse = matrix_power(TRIALITY, 2)
    for generation in range(3):
        forward = matrix_power(TRIALITY, generation)
        backward = matrix_power(triality_inverse, generation)
        for name, first_matrix in (
            ("C", C_FIRST),
            ("P", P_FIRST),
            ("T", T_FIRST),
        ):
            action_matrices[f"{name}{generation + 1}"] = matrix_multiply(
                matrix_multiply(forward, first_matrix), backward
            )

    actions: dict[str, tuple[int, ...]] = {}
    for name, matrix in action_matrices.items():
        actions[name] = tuple(weight_to_state[matrix_vector(matrix, weight)] for weight in weights)

    antipodes = tuple(weight_to_state[tuple(-value for value in weight)] for weight in weights)
    triality_orbits = tuple(
        sorted(
            {
                tuple(sorted((state, actions["t"][state], actions["t"][actions["t"][state]])))
                for state in range(24)
            }
        )
    )

    graph = nx.Graph(name="Lisi projective 24-cell weight graph")
    graph.add_nodes_from(range(24))
    graph.add_edges_from(
        (left, right)
        for left, right in combinations(range(24), 2)
        if dot(weights[left], weights[right]) == Fraction(1, 2)
    )
    return LisiStructure(
        weights=weights,
        generations=generations,
        polytope_graph=graph,
        actions=actions,
        antipodes=antipodes,
        triality_orbits=triality_orbits,
    )


def cube_edges(structure: LisiStructure, generation: int) -> set[tuple[int, int]]:
    """Return the three named generator edges of one projective CPT cube."""

    states = set(structure.generations[generation])
    edges: set[tuple[int, int]] = set()
    for action_name in (f"C{generation + 1}", f"P{generation + 1}", f"T{generation + 1}"):
        action = structure.actions[action_name]
        edges.update(tuple(sorted((state, action[state]))) for state in states)
    return edges


def embed_in_recovered_cell(
    structure: LisiStructure,
    source: NormalizedGraph,
    recovered: SearchResult,
    *,
    cell_index: int = 0,
) -> dict[int, int]:
    """Map the Lisi graph into one recovered cell and verify every named relation."""

    target_vertices = recovered.cells[cell_index]
    target_graph = recovered.distance_two_graph.subgraph(target_vertices).copy()
    mapping = nx.vf2pp_isomorphism(structure.polytope_graph, target_graph)
    if mapping is None or len(mapping) != 24:
        raise ValueError("Lisi weight graph does not embed in the recovered 24-cell")

    mapped_edges = {
        tuple(sorted((mapping[left], mapping[right])))
        for left, right in structure.polytope_graph.edges
    }
    if mapped_edges != {tuple(sorted(edge)) for edge in target_graph.edges}:
        raise ValueError("weight adjacency is not preserved exactly")
    if any(
        mapping[structure.antipodes[state]] != recovered.antipodes[mapping[state]]
        for state in range(24)
    ):
        raise ValueError("Lisi antipodes do not map to recovered ambient antipodes")

    for action in structure.actions.values():
        transported = {mapping[state]: mapping[action[state]] for state in range(24)}
        if set(transported) != set(target_graph) or set(transported.values()) != set(target_graph):
            raise ValueError("transported action is not a target permutation")
        if any(
            target_graph.has_edge(left, right)
            != target_graph.has_edge(transported[left], transported[right])
            for left, right in combinations(target_graph.nodes, 2)
        ):
            raise ValueError("transported action is not a target graph automorphism")
    return mapping


def fraction_text(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"
