"""
Variable-adjacency relational state, slot-capacity accounting, persistent elimination
ledger, bijective relabeling, atomic commit validation, and three-valued constructive
O(d) frame-equivalence checker (`lco_p3b_core/state.py`).

Invariants enforced on every construction and atomic commit:
  1. Simple-graph invariant on internal vertices: no self-loops (`u != v`) and at most
     one live internal edge per unordered pair `{u, v}`.
  2. Slot-capacity invariant: every internal vertex `v` carries an integer budget
     `slot_capacity[v] >= internal_degree(v)`, counting each live internal edge once
     at each endpoint (including initial edges).
  3. Constraint-key integrity: `upd.cid == key` whenever an `EdgeRecord` is supplied
     in `transport_updates`.
  4. Creation-slot incident ordering: incident edge lists preserve exact creation order
     with zero sorting on vertex/edge labels, ensuring exact bijective relabeling
     covariance under mapped schedules.
  5. Three-valued constructive O(d) frame equivalence (`certified_equivalent`,
     `certified_inequivalent`, `unresolved_numerical`) using ordered-QR subspace
     projection so near-dependent states never trigger false certified inequivalence.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
import hashlib
from itertools import product as iter_product
import sys
sys.dont_write_bytecode = True
from typing import Any, Hashable, Mapping

import numpy as np

VertexId = Hashable
ConstraintId = Hashable


def normalize_unit_vector(vec: np.ndarray | list[float], norm_eps: float = 1e-12) -> np.ndarray:
    arr = np.asarray(vec, dtype=np.float64)
    if arr.ndim != 1:
        raise ValueError(f"Directional mode must be 1D; got shape {arr.shape}.")
    if not np.all(np.isfinite(arr)):
        raise ValueError("Directional mode contains NaN or Inf.")
    nrm = float(np.linalg.norm(arr))
    if nrm <= norm_eps:
        raise ValueError(f"Directional mode norm {nrm:.3e} <= {norm_eps:.1e} cannot be normalized.")
    out = arr.copy() if abs(nrm - 1.0) <= 4.5e-16 else (arr / nrm)
    out.flags.writeable = False
    return out


def validate_orthogonal_matrix(
    mat: np.ndarray,
    dim: int | None = None,
    ortho_tol: float = 1e-10,
) -> np.ndarray:
    arr = np.asarray(mat, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1]:
        raise ValueError(f"Transport matrix must be square 2D; got shape {arr.shape}.")
    if dim is not None and arr.shape[0] != dim:
        raise ValueError(f"Transport dimension {arr.shape[0]} != expected mode_dim {dim}.")
    if not np.all(np.isfinite(arr)):
        raise ValueError("Transport matrix contains NaN or Inf.")
    err = float(np.max(np.abs(arr.T @ arr - np.eye(arr.shape[0], dtype=np.float64))))
    if err > ortho_tol:
        raise ValueError(f"Matrix violates orthogonality: max |U^T U - I| = {err:.3e} > {ortho_tol:.1e}.")
    out = arr.copy()
    out.flags.writeable = False
    return out


def project_to_orthogonal(mat: np.ndarray) -> np.ndarray:
    """Nearest orthogonal matrix via polar SVD factor (det sign preserved)."""
    u_mat, _, vt_mat = np.linalg.svd(np.asarray(mat, dtype=np.float64))
    out = u_mat @ vt_mat
    out.flags.writeable = False
    return out


@dataclass(frozen=True)
class MemoryRecord:
    """Explicit per-vertex directional historical summary (anchor H_v, weight gamma_v in [0, 1])."""

    anchor: np.ndarray
    gamma: float
    provenance: str = "external_sealed"

    def __init__(
        self,
        anchor: np.ndarray | list[float],
        gamma: float,
        provenance: str = "external_sealed",
        strict_upstream_bounds: bool = True,
        norm_eps: float = 1e-12,
    ):
        unit_h = normalize_unit_vector(anchor, norm_eps=norm_eps)
        g = float(gamma)
        if not np.isfinite(g) or g < 0.0:
            raise ValueError(f"Memory weight gamma must be finite and >= 0; got {g}.")
        if strict_upstream_bounds and g > 1.0 + 1e-12:
            raise ValueError(f"Upstream LCO contract requires gamma in [0, 1]; got {g}.")
        object.__setattr__(self, "anchor", unit_h)
        object.__setattr__(self, "gamma", g)
        object.__setattr__(self, "provenance", str(provenance))


@dataclass(frozen=True)
class EdgeRecord:
    """
    Undirected reciprocal relational edge between distinct vertices `u` and `v`,
    carrying orthogonal transport `u_to_v in O(d)`, consecutive-examination counter
    `consec_exceed`, and optional birth-wedge provenance.
    """

    cid: ConstraintId
    u: VertexId
    v: VertexId
    u_to_v: np.ndarray
    central_sign_bit: int | None = None
    consec_exceed: int = 0
    is_initial: bool = True
    is_external_contact: bool = False
    birth_provenance: dict[str, Any] | None = None

    def __init__(
        self,
        cid: ConstraintId,
        u: VertexId,
        v: VertexId,
        dim: int,
        u_to_v: np.ndarray | None = None,
        sign_bit: int | None = None,
        consec_exceed: int = 0,
        is_initial: bool = True,
        is_external_contact: bool = False,
        birth_provenance: Mapping[str, Any] | None = None,
        ortho_tol: float = 1e-10,
    ):
        if u == v:
            raise ValueError(f"Self-loop edge on vertex {u!r} is not permitted.")
        if int(consec_exceed) < 0:
            raise ValueError(f"consec_exceed must be >= 0; got {consec_exceed}.")
        if sign_bit is not None and u_to_v is not None:
            raise ValueError("Specify either `u_to_v` matrix or `sign_bit`, not both.")
        if sign_bit is not None:
            b = int(sign_bit)
            if b not in (0, 1):
                raise ValueError(f"Binary central-sign bit must be 0 or 1; got {sign_bit}.")
            sgn = 1.0 if b == 0 else -1.0
            mat = sgn * np.eye(dim, dtype=np.float64)
            mat.flags.writeable = False
            detected_bit: int | None = b
        elif u_to_v is not None:
            mat = validate_orthogonal_matrix(u_to_v, dim=dim, ortho_tol=ortho_tol)
            if np.allclose(mat, np.eye(dim), atol=1e-12):
                detected_bit = 0
            elif np.allclose(mat, -np.eye(dim), atol=1e-12):
                detected_bit = 1
            else:
                detected_bit = None
        else:
            mat = np.eye(dim, dtype=np.float64)
            mat.flags.writeable = False
            detected_bit = 0

        prov_copy = dict(birth_provenance) if birth_provenance is not None else None
        object.__setattr__(self, "cid", cid)
        object.__setattr__(self, "u", u)
        object.__setattr__(self, "v", v)
        object.__setattr__(self, "u_to_v", mat)
        object.__setattr__(self, "central_sign_bit", detected_bit)
        object.__setattr__(self, "consec_exceed", int(consec_exceed))
        object.__setattr__(self, "is_initial", bool(is_initial))
        object.__setattr__(self, "is_external_contact", bool(is_external_contact))
        object.__setattr__(self, "birth_provenance", prov_copy)

    @property
    def dim(self) -> int:
        return int(self.u_to_v.shape[0])

    def other_endpoint(self, focal: VertexId) -> VertexId:
        if focal == self.u:
            return self.v
        if focal == self.v:
            return self.u
        raise KeyError(f"Vertex {focal!r} is not an endpoint of edge {self.cid!r}.")

    def transport_into(self, target: VertexId, vec_at_source: np.ndarray) -> np.ndarray:
        if target == self.v:
            if self.central_sign_bit is not None:
                return vec_at_source if self.central_sign_bit == 0 else -vec_at_source
            return self.u_to_v @ vec_at_source
        if target == self.u:
            if self.central_sign_bit is not None:
                return vec_at_source if self.central_sign_bit == 0 else -vec_at_source
            return self.u_to_v.T @ vec_at_source
        raise KeyError(f"Vertex {target!r} is not an endpoint of edge {self.cid!r}.")

    def matrix_into(self, target: VertexId) -> np.ndarray:
        if target == self.v:
            return self.u_to_v
        if target == self.u:
            return self.u_to_v.T
        raise KeyError(f"Vertex {target!r} is not an endpoint of edge {self.cid!r}.")

    def with_transport(self, new_u_to_v: np.ndarray | int) -> "EdgeRecord":
        if isinstance(new_u_to_v, (int, np.integer)):
            return EdgeRecord(
                cid=self.cid,
                u=self.u,
                v=self.v,
                dim=self.dim,
                sign_bit=int(new_u_to_v),
                consec_exceed=self.consec_exceed,
                is_initial=self.is_initial,
                is_external_contact=self.is_external_contact,
                birth_provenance=self.birth_provenance,
            )
        return EdgeRecord(
            cid=self.cid,
            u=self.u,
            v=self.v,
            dim=self.dim,
            u_to_v=np.asarray(new_u_to_v, dtype=np.float64),
            consec_exceed=self.consec_exceed,
            is_initial=self.is_initial,
            is_external_contact=self.is_external_contact,
            birth_provenance=self.birth_provenance,
        )

    def with_consec_exceed(self, new_count: int) -> "EdgeRecord":
        return EdgeRecord(
            cid=self.cid,
            u=self.u,
            v=self.v,
            dim=self.dim,
            u_to_v=self.u_to_v,
            consec_exceed=int(new_count),
            is_initial=self.is_initial,
            is_external_contact=self.is_external_contact,
            birth_provenance=self.birth_provenance,
        )


def compose_wedge_transport(
    edge_u_to_med: EdgeRecord,
    edge_med_to_w: EdgeRecord,
    u: VertexId,
    mediator: VertexId,
    w: VertexId,
) -> np.ndarray:
    """
    Compose local orthogonal transport along the open two-hop wedge `u -> mediator -> w`:
        U_{w <- u}^{init} = U_{w <- mediator}(e_2) @ U_{mediator <- u}(e_1) in O(d).

    Under site-local frame transformations Q_x in O(d):
        U'_{w <- mediator} U'_{mediator <- u}
          = (Q_w U_{w <- m} Q_m^T)(Q_m U_{m <- u} Q_u^T)
          = Q_w U_{w <- u}^{init} Q_u^T,
    establishing exact O(d) gauge covariance of the prospective edge transport.
    """
    if u == w:
        raise ValueError("Open-wedge endpoints u and w must be distinct.")
    u_m_from_u = edge_u_to_med.matrix_into(mediator)
    if edge_u_to_med.other_endpoint(mediator) != u:
        raise ValueError(f"Edge {edge_u_to_med.cid!r} does not connect {u!r} and {mediator!r}.")
    u_w_from_m = edge_med_to_w.matrix_into(w)
    if edge_med_to_w.other_endpoint(w) != mediator:
        raise ValueError(f"Edge {edge_med_to_w.cid!r} does not connect {mediator!r} and {w!r}.")
    raw = u_w_from_m @ u_m_from_u
    return project_to_orthogonal(raw)


class VariableAdjacencyState:
    """
    Geometry-agnostic variable-adjacency relational state on a simple finite internal graph
    with optional external boundary-contact vertices, explicit per-vertex slot capacities,
    creation-ordered incidence lists, and persistent eliminated-pair ledger.
    """

    def __init__(
        self,
        mode_dim: int,
        modes: Mapping[VertexId, np.ndarray | list[float]],
        edges: Mapping[ConstraintId, EdgeRecord] | list[EdgeRecord] = (),
        slot_capacity: Mapping[VertexId, int] | int | None = None,
        memory: Mapping[VertexId, MemoryRecord] | None = None,
        external_vertices: tuple[VertexId, ...] | list[VertexId] = (),
        eliminated_pairs: list[tuple[VertexId, VertexId, dict[str, Any]]] | None = None,
        next_born_seq: int = 0,
        strict_upstream_gamma_bounds: bool = True,
        allow_parallel_for_fixed_reference: bool = False,
        norm_eps: float = 1e-12,
    ):
        if int(mode_dim) < 2:
            raise ValueError(f"mode_dim must be >= 2; got {mode_dim}.")
        self.mode_dim: int = int(mode_dim)
        self.norm_eps: float = float(norm_eps)
        self.strict_upstream_gamma_bounds: bool = bool(strict_upstream_gamma_bounds)
        self.allow_parallel_for_fixed_reference: bool = bool(allow_parallel_for_fixed_reference)

        if len(modes) == 0:
            raise ValueError("VariableAdjacencyState requires at least one vertex.")

        all_verts = tuple(modes.keys())
        ext_tuple = tuple(external_vertices)
        ext_set = frozenset(ext_tuple)
        for ev in ext_tuple:
            if ev not in modes:
                raise ValueError(f"External vertex {ev!r} missing from modes.")

        int_tuple = tuple(v for v in all_verts if v not in ext_set)
        if len(int_tuple) == 0:
            raise ValueError("VariableAdjacencyState requires at least one internal vertex.")

        self._vertices: tuple[VertexId, ...] = all_verts
        self._vertex_set: frozenset[VertexId] = frozenset(all_verts)
        self._internal_vertices: tuple[VertexId, ...] = int_tuple
        self._internal_set: frozenset[VertexId] = frozenset(int_tuple)
        self._external_vertices: tuple[VertexId, ...] = ext_tuple
        self._external_set: frozenset[VertexId] = ext_set

        self._modes: dict[VertexId, np.ndarray] = {}
        for vid in self._vertices:
            vec = normalize_unit_vector(modes[vid], norm_eps=self.norm_eps)
            if vec.shape != (self.mode_dim,):
                raise ValueError(f"Mode at {vid!r} has shape {vec.shape} != {(self.mode_dim,)}.")
            self._modes[vid] = vec

        if isinstance(edges, Mapping):
            e_items: list[EdgeRecord] = []
            for k_cid, e_obj in edges.items():
                if not isinstance(e_obj, EdgeRecord):
                    raise TypeError(f"Edge {k_cid!r} must be an EdgeRecord.")
                if e_obj.cid != k_cid:
                    raise ValueError(f"Edge mapping key {k_cid!r} != EdgeRecord.cid {e_obj.cid!r}.")
                e_items.append(e_obj)
        else:
            e_items = list(edges)

        self._edges: dict[ConstraintId, EdgeRecord] = {}
        self._incident_all: dict[VertexId, list[ConstraintId]] = {v: [] for v in self._vertices}
        self._incident_internal: dict[VertexId, list[ConstraintId]] = {v: [] for v in self._internal_vertices}
        self._pair_to_cid: dict[frozenset[VertexId], ConstraintId] = {}

        for e in e_items:
            if not isinstance(e, EdgeRecord):
                raise TypeError(f"Expected EdgeRecord; got {type(e).__name__}.")
            if e.cid in self._edges:
                raise ValueError(f"Duplicate edge ID {e.cid!r}.")
            if e.u not in self._vertex_set or e.v not in self._vertex_set:
                raise ValueError(f"Edge {e.cid!r} references unknown endpoint(s) ({e.u!r}, {e.v!r}).")
            if e.u_to_v.shape != (self.mode_dim, self.mode_dim):
                raise ValueError(f"Edge {e.cid!r} transport shape {e.u_to_v.shape} != {(self.mode_dim, self.mode_dim)}.")

            both_int = (e.u in self._internal_set) and (e.v in self._internal_set)
            if e.is_external_contact and both_int:
                raise ValueError(f"Edge {e.cid!r} marked external_contact but both endpoints are internal.")
            if (not e.is_external_contact) and (not both_int):
                raise ValueError(f"Edge {e.cid!r} touches external vertex without is_external_contact=True.")

            if not e.is_external_contact:
                pair_key = frozenset((e.u, e.v))
                if (not self.allow_parallel_for_fixed_reference) and (pair_key in self._pair_to_cid):
                    raise ValueError(
                        f"Simple-graph violation: parallel internal edge {e.cid!r} duplicates {self._pair_to_cid[pair_key]!r} on ({e.u!r}, {e.v!r})."
                    )
                self._pair_to_cid[pair_key] = e.cid
                self._incident_internal[e.u].append(e.cid)
                self._incident_internal[e.v].append(e.cid)

            self._edges[e.cid] = e
            self._incident_all[e.u].append(e.cid)
            self._incident_all[e.v].append(e.cid)

        # Slot capacities on internal vertices
        self._slot_capacity: dict[VertexId, int] = {}
        if slot_capacity is None:
            for v in self._internal_vertices:
                self._slot_capacity[v] = max(6, len(self._incident_internal[v]))
        elif isinstance(slot_capacity, (int, np.integer)):
            cap_val = int(slot_capacity)
            for v in self._internal_vertices:
                deg_v = len(self._incident_internal[v])
                if cap_val < deg_v:
                    raise ValueError(
                        f"Uniform slot_capacity {cap_val} < initial internal degree {deg_v} at vertex {v!r}."
                    )
                self._slot_capacity[v] = cap_val
        else:
            for v in self._internal_vertices:
                if v not in slot_capacity:
                    raise KeyError(f"Missing slot_capacity for internal vertex {v!r}.")
                cap_v = int(slot_capacity[v])
                deg_v = len(self._incident_internal[v])
                if cap_v < deg_v:
                    raise ValueError(
                        f"slot_capacity[{v!r}] = {cap_v} < internal degree {deg_v}."
                    )
                self._slot_capacity[v] = cap_v

        # Memory records
        self._memory: dict[VertexId, MemoryRecord] = {}
        if memory is not None:
            for vid, rec in memory.items():
                self.validate_memory_record_for_state(vid, rec)
                if rec is not None:
                    self._memory[vid] = rec

        # Eliminated unordered pairs (ordered insertion log + lookup dict)
        self._eliminated_order: list[tuple[VertexId, VertexId, dict[str, Any]]] = []
        self._eliminated_lookup: dict[frozenset[VertexId], dict[str, Any]] = {}
        if eliminated_pairs is not None:
            for u_el, v_el, meta in eliminated_pairs:
                if u_el not in self._internal_set or v_el not in self._internal_set or u_el == v_el:
                    raise ValueError(f"Invalid eliminated pair ({u_el!r}, {v_el!r}).")
                pk = frozenset((u_el, v_el))
                meta_c = dict(meta)
                self._eliminated_order.append((u_el, v_el, meta_c))
                self._eliminated_lookup[pk] = meta_c

        self._next_born_seq: int = int(next_born_seq)

    def validate_memory_record_for_state(self, vid: VertexId, rec: MemoryRecord | None) -> None:
        if vid not in self._vertex_set:
            raise KeyError(f"Memory update references unknown vertex {vid!r}.")
        if rec is None:
            return
        if not isinstance(rec, MemoryRecord):
            raise TypeError(f"Memory record at {vid!r} must be MemoryRecord or None; got {type(rec).__name__}.")
        if rec.anchor.shape != (self.mode_dim,):
            raise ValueError(f"Memory anchor dim {rec.anchor.shape[0]} != mode_dim {self.mode_dim}.")
        if not np.isfinite(rec.gamma) or rec.gamma < 0.0:
            raise ValueError(f"Memory gamma at {vid!r} must be finite and >= 0; got {rec.gamma}.")
        if self.strict_upstream_gamma_bounds and rec.gamma > 1.0 + 1e-12:
            raise ValueError(f"Memory gamma={rec.gamma} at {vid!r} exceeds [0, 1].")

    # -------------------------------------------------------------------------
    # Read-only accessors (compatible with check_representational_equivalence)
    # -------------------------------------------------------------------------
    @property
    def vertices(self) -> tuple[VertexId, ...]:
        return self._vertices

    @property
    def internal_vertices(self) -> tuple[VertexId, ...]:
        return self._internal_vertices

    @property
    def external_vertices(self) -> tuple[VertexId, ...]:
        return self._external_vertices

    @property
    def constraint_ids(self) -> tuple[ConstraintId, ...]:
        return tuple(self._edges.keys())

    @property
    def internal_edge_ids(self) -> tuple[ConstraintId, ...]:
        return tuple(cid for cid, e in self._edges.items() if not e.is_external_contact)

    @property
    def external_contact_ids(self) -> tuple[ConstraintId, ...]:
        return tuple(cid for cid, e in self._edges.items() if e.is_external_contact)

    @property
    def n_vertices(self) -> int:
        return len(self._vertices)

    @property
    def n_internal_vertices(self) -> int:
        return len(self._internal_vertices)

    @property
    def n_constraints(self) -> int:
        return len(self._edges)

    @property
    def n_internal_edges(self) -> int:
        return sum(1 for e in self._edges.values() if not e.is_external_contact)

    @property
    def next_born_seq(self) -> int:
        return self._next_born_seq

    def has_vertex(self, vid: VertexId) -> bool:
        return vid in self._vertex_set

    def is_internal_vertex(self, vid: VertexId) -> bool:
        return vid in self._internal_set

    def has_constraint(self, cid: ConstraintId) -> bool:
        return cid in self._edges

    def has_live_internal_edge_between(self, u: VertexId, v: VertexId) -> bool:
        return frozenset((u, v)) in self._pair_to_cid

    def live_cid_between(self, u: VertexId, v: VertexId) -> ConstraintId | None:
        return self._pair_to_cid.get(frozenset((u, v)), None)

    def is_pair_eliminated(self, u: VertexId, v: VertexId) -> bool:
        return frozenset((u, v)) in self._eliminated_lookup

    @property
    def n_eliminated_pairs(self) -> int:
        return len(self._eliminated_lookup)

    def eliminated_pairs_log(self) -> list[tuple[VertexId, VertexId, dict[str, Any]]]:
        return [(u, v, dict(m)) for u, v, m in self._eliminated_order]

    def degree(self, vid: VertexId) -> int:
        return len(self._incident_all[vid])

    def internal_degree(self, vid: VertexId) -> int:
        return len(self._incident_internal[vid])

    def slot_capacity(self, vid: VertexId) -> int:
        return self._slot_capacity[vid]

    def spare_slots(self, vid: VertexId) -> int:
        return self._slot_capacity[vid] - len(self._incident_internal[vid])

    def incident_constraint_ids(self, vid: VertexId) -> tuple[ConstraintId, ...]:
        return tuple(self._incident_all[vid])

    def incident_internal_edge_ids(self, vid: VertexId) -> tuple[ConstraintId, ...]:
        return tuple(self._incident_internal[vid])

    def internal_neighbors_in_creation_order(self, vid: VertexId) -> tuple[VertexId, ...]:
        return tuple(self._edges[cid].other_endpoint(vid) for cid in self._incident_internal[vid])

    def common_internal_mediators_in_creation_order(self, u: VertexId, w: VertexId) -> tuple[VertexId, ...]:
        """
        Return `M(u, w) = N_internal(u) cap N_internal(w)` ordered strictly by
        incident creation-slot order at `u` (zero dependence on vertex label names!).
        """
        nbrs_w = frozenset(self._edges[cid].other_endpoint(w) for cid in self._incident_internal[w])
        out: list[VertexId] = []
        for cid_u in self._incident_internal[u]:
            med = self._edges[cid_u].other_endpoint(u)
            if med != w and med in nbrs_w:
                out.append(med)
        return tuple(out)

    def mode(self, vid: VertexId) -> np.ndarray:
        return self._modes[vid]

    def constraint(self, cid: ConstraintId) -> EdgeRecord:
        return self._edges[cid]

    def edge(self, cid: ConstraintId) -> EdgeRecord:
        return self._edges[cid]

    def has_memory(self, vid: VertexId) -> bool:
        return vid in self._memory

    def memory_record(self, vid: VertexId) -> MemoryRecord | None:
        return self._memory.get(vid, None)

    def edge_mismatch(self, cid: ConstraintId) -> float:
        e = self._edges[cid]
        dot = float(np.dot(self._modes[e.v], e.transport_into(e.v, self._modes[e.u])))
        if dot > 1.0 and dot < 1.0 + 1e-12:
            dot = 1.0
        elif dot < -1.0 and dot > -1.0 - 1e-12:
            dot = -1.0
        return 1.0 - dot

    def clone(self) -> "VariableAdjacencyState":
        return VariableAdjacencyState(
            mode_dim=self.mode_dim,
            modes={v: self._modes[v] for v in self._vertices},
            edges=[self._edges[cid] for cid in self._edges],
            slot_capacity=dict(self._slot_capacity),
            memory=dict(self._memory),
            external_vertices=self._external_vertices,
            eliminated_pairs=self.eliminated_pairs_log(),
            next_born_seq=self._next_born_seq,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            allow_parallel_for_fixed_reference=self.allow_parallel_for_fixed_reference,
            norm_eps=self.norm_eps,
        )

    # -------------------------------------------------------------------------
    # Atomic Commit Methods (Refinement, Wedge Birth, Consecutive Elimination)
    # -------------------------------------------------------------------------
    def commit_refinement_atomic(
        self,
        mode_updates: Mapping[VertexId, np.ndarray | list[float]] | None = None,
        transport_updates: Mapping[ConstraintId, np.ndarray | int | EdgeRecord] | None = None,
        memory_updates: Mapping[VertexId, MemoryRecord | None] | None = None,
    ) -> None:
        """
        Validate all mode, transport, and memory writes BEFORE mutating any state field.
        Never alters graph topology or examination counters.
        """
        staged_modes: dict[VertexId, np.ndarray] = {}
        if mode_updates:
            for vid, raw_m in mode_updates.items():
                if vid not in self._vertex_set:
                    raise KeyError(f"Unknown vertex {vid!r} in mode_updates.")
                vec = normalize_unit_vector(raw_m, norm_eps=self.norm_eps)
                if vec.shape != (self.mode_dim,):
                    raise ValueError(f"Mode update at {vid!r} has shape {vec.shape} != {(self.mode_dim,)}.")
                staged_modes[vid] = vec

        staged_edges: dict[ConstraintId, EdgeRecord] = {}
        if transport_updates:
            for cid, upd in transport_updates.items():
                if cid not in self._edges:
                    raise KeyError(f"Unknown edge {cid!r} in transport_updates.")
                old_e = self._edges[cid]
                if isinstance(upd, EdgeRecord):
                    if upd.cid != cid:
                        raise ValueError(
                            f"EdgeRecord.cid {upd.cid!r} does not match transport_updates key {cid!r}."
                        )
                    if (upd.u, upd.v) != (old_e.u, old_e.v):
                        raise ValueError(f"Endpoint mismatch in transport_updates for {cid!r}.")
                    if upd.u_to_v.shape != (self.mode_dim, self.mode_dim):
                        raise ValueError(f"Transport dim mismatch for {cid!r}.")
                    if upd.is_external_contact != old_e.is_external_contact:
                        raise ValueError(f"Cannot alter is_external_contact on {cid!r}.")
                    new_e = upd
                else:
                    new_e = old_e.with_transport(upd)
                staged_edges[cid] = new_e

        staged_mem: dict[VertexId, MemoryRecord | None] = {}
        if memory_updates:
            for vid, mrec in memory_updates.items():
                self.validate_memory_record_for_state(vid, mrec)
                staged_mem[vid] = mrec

        # Commit in-place now that all validations succeeded
        for vid, vec in staged_modes.items():
            self._modes[vid] = vec
        for cid, new_e in staged_edges.items():
            self._edges[cid] = new_e
        for vid, mrec in staged_mem.items():
            if mrec is None:
                self._memory.pop(vid, None)
            else:
                self._memory[vid] = mrec

    def commit_birth_wedge_atomic(
        self,
        u: VertexId,
        mediator: VertexId,
        w: VertexId,
        new_cid: ConstraintId | None = None,
        forbid_rebirth: bool = True,
        cycle: int = 0,
    ) -> EdgeRecord:
        """
        Atomically validate and insert a new internal edge across open two-hop wedge
        `u -> mediator -> w`, reserving 1 capacity slot at `u` and 1 at `w`.
        Raises ValueError/KeyError before mutating state if any invariant fails.
        """
        if u not in self._internal_set or mediator not in self._internal_set or w not in self._internal_set:
            raise KeyError("Wedge birth requires internal vertices (u, mediator, w).")
        if u == w or u == mediator or w == mediator:
            raise ValueError(f"Wedge vertices must be pairwise distinct; got ({u!r}, {mediator!r}, {w!r}).")
        if self.has_live_internal_edge_between(u, w):
            raise ValueError(f"Pair ({u!r}, {w!r}) already has a live internal edge.")
        if forbid_rebirth and self.is_pair_eliminated(u, w):
            raise ValueError(f"Pair ({u!r}, {w!r}) is blocked by persistent eliminated_pairs ledger.")
        if self.spare_slots(u) < 1:
            raise ValueError(f"Endpoint {u!r} has 0 spare slots (deg={self.internal_degree(u)}, cap={self.slot_capacity(u)}).")
        if self.spare_slots(w) < 1:
            raise ValueError(f"Endpoint {w!r} has 0 spare slots (deg={self.internal_degree(w)}, cap={self.slot_capacity(w)}).")

        cid_1 = self.live_cid_between(u, mediator)
        cid_2 = self.live_cid_between(mediator, w)
        if cid_1 is None or cid_2 is None:
            raise ValueError(f"Open wedge ({u!r} -> {mediator!r} -> {w!r}) lacks live mediator edges.")

        e1 = self._edges[cid_1]
        e2 = self._edges[cid_2]
        u_init = compose_wedge_transport(e1, e2, u=u, mediator=mediator, w=w)
        dot = float(np.clip(np.dot(self._modes[w], u_init @ self._modes[u]), -1.0, 1.0))
        ell_prosp = 1.0 - dot

        seq_num = self._next_born_seq
        assigned_cid: ConstraintId = f"eb_{seq_num}" if new_cid is None else new_cid
        if assigned_cid in self._edges:
            raise ValueError(f"Duplicate new edge cid {assigned_cid!r}.")

        prov = {
            "u": u,
            "mediator": mediator,
            "w": w,
            "e1_cid": cid_1,
            "e2_cid": cid_2,
            "cycle": int(cycle),
            "born_seq": int(seq_num),
            "prospective_mismatch": float(ell_prosp),
        }
        born_edge = EdgeRecord(
            cid=assigned_cid,
            u=u,
            v=w,
            dim=self.mode_dim,
            u_to_v=u_init,
            consec_exceed=0,
            is_initial=False,
            is_external_contact=False,
            birth_provenance=prov,
        )

        # Atomic commit: reserve slots by inserting edge in creation order
        self._edges[assigned_cid] = born_edge
        self._pair_to_cid[frozenset((u, w))] = assigned_cid
        self._incident_internal[u].append(assigned_cid)
        self._incident_internal[w].append(assigned_cid)
        self._incident_all[u].append(assigned_cid)
        self._incident_all[w].append(assigned_cid)
        self._next_born_seq = seq_num + 1
        return born_edge

    def commit_examination_atomic(
        self,
        cid: ConstraintId,
        theta_elim: float,
        k_persist: int,
        cycle: int = 0,
    ) -> dict[str, Any]:
        """
        Explicitly examine a single live internal edge `cid`:
          - Unevaluated edges are never touched.
          - If `ell_e > theta_elim`, increment `consec_exceed`; else reset to `0`.
          - If `consec_exceed >= k_persist`, both endpoints verify the edge record,
            delete `cid` atomically, release 1 slot at each endpoint, and append
            `{u, v}` to `eliminated_pairs`.
        """
        if cid not in self._edges:
            raise KeyError(f"Cannot examine absent edge {cid!r}.")
        if int(k_persist) < 1:
            raise ValueError(f"k_persist must be >= 1; got {k_persist}.")
        e = self._edges[cid]
        if e.is_external_contact:
            raise ValueError(f"External contact edge {cid!r} is outside internal elimination.")
        # Bilateral endpoint verification
        if cid not in self._incident_internal[e.u] or cid not in self._incident_internal[e.v]:
            raise RuntimeError(f"Bilateral endpoint verification failed on edge {cid!r}.")

        ell = self.edge_mismatch(cid)
        exceeded = bool(ell > float(theta_elim))
        new_count = (e.consec_exceed + 1) if exceeded else 0
        eliminated = bool(new_count >= int(k_persist))

        if not eliminated:
            self._edges[cid] = e.with_consec_exceed(new_count)
            return {
                "cid": cid,
                "u": e.u,
                "v": e.v,
                "mismatch": ell,
                "exceeded": exceeded,
                "consec_exceed_after": new_count,
                "eliminated": False,
            }

        # Atomic bilateral removal & persistent ledger registration
        del self._edges[cid]
        self._pair_to_cid.pop(frozenset((e.u, e.v)), None)
        self._incident_internal[e.u].remove(cid)
        self._incident_internal[e.v].remove(cid)
        self._incident_all[e.u].remove(cid)
        self._incident_all[e.v].remove(cid)

        meta = {
            "cid": cid,
            "cycle": int(cycle),
            "final_mismatch": float(ell),
            "consec_exceed": int(new_count),
            "was_initial": bool(e.is_initial),
        }
        self._eliminated_order.append((e.u, e.v, meta))
        self._eliminated_lookup[frozenset((e.u, e.v))] = meta
        return {
            "cid": cid,
            "u": e.u,
            "v": e.v,
            "mismatch": ell,
            "exceeded": True,
            "consec_exceed_after": new_count,
            "eliminated": True,
        }

    def attach_external_contacts_atomic(
        self,
        contacts: list[tuple[VertexId, np.ndarray, VertexId, ConstraintId, np.ndarray | None]],
    ) -> "VariableAdjacencyState":
        """
        Return a cloned state with explicit external boundary-driver vertices and
        external contact edges `(ext_vid -> int_vid)` attached without consuming
        internal slot capacity.
        """
        new_modes = {v: self._modes[v] for v in self._vertices}
        new_ext = list(self._external_vertices)
        new_edges = [self._edges[cid] for cid in self._edges]

        for ext_vid, ext_mode, int_vid, c_cid, u_to_v in contacts:
            if ext_vid in new_modes:
                raise ValueError(f"External vertex {ext_vid!r} already exists.")
            if int_vid not in self._internal_set:
                raise KeyError(f"Target internal vertex {int_vid!r} does not exist.")
            new_modes[ext_vid] = normalize_unit_vector(ext_mode, norm_eps=self.norm_eps)
            new_ext.append(ext_vid)
            new_edges.append(
                EdgeRecord(
                    cid=c_cid,
                    u=ext_vid,
                    v=int_vid,
                    dim=self.mode_dim,
                    u_to_v=u_to_v,
                    sign_bit=(0 if u_to_v is None else None),
                    consec_exceed=0,
                    is_initial=False,
                    is_external_contact=True,
                )
            )

        return VariableAdjacencyState(
            mode_dim=self.mode_dim,
            modes=new_modes,
            edges=new_edges,
            slot_capacity=dict(self._slot_capacity),
            memory=dict(self._memory),
            external_vertices=new_ext,
            eliminated_pairs=self.eliminated_pairs_log(),
            next_born_seq=self._next_born_seq,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            allow_parallel_for_fixed_reference=self.allow_parallel_for_fixed_reference,
            norm_eps=self.norm_eps,
        )

    # -------------------------------------------------------------------------
    # Local O(d) Frame Transformation & Bijective Relabeling
    # -------------------------------------------------------------------------
    def apply_local_frame_transformation(
        self,
        vertex_frames: Mapping[VertexId, np.ndarray],
        transform_anchors: bool = True,
    ) -> "VariableAdjacencyState":
        q_map: dict[VertexId, np.ndarray] = {}
        ident = np.eye(self.mode_dim, dtype=np.float64)
        for vid in self._vertices:
            if vid in vertex_frames:
                q_map[vid] = validate_orthogonal_matrix(vertex_frames[vid], dim=self.mode_dim)
            else:
                q_map[vid] = ident

        new_modes = {vid: q_map[vid] @ self._modes[vid] for vid in self._vertices}
        new_edges: list[EdgeRecord] = []
        for cid in self._edges:
            e = self._edges[cid]
            u_to_v_new = project_to_orthogonal(q_map[e.v] @ e.u_to_v @ q_map[e.u].T)
            new_edges.append(
                EdgeRecord(
                    cid=cid,
                    u=e.u,
                    v=e.v,
                    dim=self.mode_dim,
                    u_to_v=u_to_v_new,
                    consec_exceed=e.consec_exceed,
                    is_initial=e.is_initial,
                    is_external_contact=e.is_external_contact,
                    birth_provenance=e.birth_provenance,
                )
            )

        new_mem: dict[VertexId, MemoryRecord] = {}
        for vid, rec in self._memory.items():
            h_new = (q_map[vid] @ rec.anchor) if transform_anchors else rec.anchor
            new_mem[vid] = MemoryRecord(
                anchor=h_new,
                gamma=rec.gamma,
                provenance=rec.provenance,
                strict_upstream_bounds=self.strict_upstream_gamma_bounds,
                norm_eps=self.norm_eps,
            )

        return VariableAdjacencyState(
            mode_dim=self.mode_dim,
            modes=new_modes,
            edges=new_edges,
            slot_capacity=dict(self._slot_capacity),
            memory=new_mem,
            external_vertices=self._external_vertices,
            eliminated_pairs=self.eliminated_pairs_log(),
            next_born_seq=self._next_born_seq,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            allow_parallel_for_fixed_reference=self.allow_parallel_for_fixed_reference,
            norm_eps=self.norm_eps,
        )

    def relabel(
        self,
        vertex_map: Mapping[VertexId, VertexId],
        edge_map: Mapping[ConstraintId, ConstraintId] | None = None,
    ) -> "VariableAdjacencyState":
        """
        Bijective relabeling of vertices and edge IDs, preserving exact insertion/creation
        slot ordering, capacities, memory records, and eliminated-pairs history.
        """
        if set(vertex_map.keys()) != set(self._vertices):
            raise ValueError("vertex_map keys must match state.vertices exactly.")
        mapped_v = [vertex_map[v] for v in self._vertices]
        if len(set(mapped_v)) != len(mapped_v):
            raise ValueError("vertex_map must be a bijection.")

        e_map = dict(edge_map) if edge_map is not None else {cid: cid for cid in self._edges}
        for cid in self._edges:
            if cid not in e_map:
                e_map[cid] = cid
        mapped_cids = [e_map[cid] for cid in self._edges]
        if len(set(mapped_cids)) != len(mapped_cids):
            raise ValueError("edge_map must be injective on live edges.")

        new_modes = {vertex_map[v]: self._modes[v] for v in self._vertices}
        new_ext = [vertex_map[v] for v in self._external_vertices]
        new_cap = {vertex_map[v]: self._slot_capacity[v] for v in self._internal_vertices}
        new_mem = {vertex_map[v]: rec for v, rec in self._memory.items()}

        new_edges: list[EdgeRecord] = []
        for cid in self._edges:
            e = self._edges[cid]
            prov = None
            if e.birth_provenance is not None:
                prov = dict(e.birth_provenance)
                if "u" in prov and prov["u"] in vertex_map:
                    prov["u"] = vertex_map[prov["u"]]
                if "mediator" in prov and prov["mediator"] in vertex_map:
                    prov["mediator"] = vertex_map[prov["mediator"]]
                if "w" in prov and prov["w"] in vertex_map:
                    prov["w"] = vertex_map[prov["w"]]
                if "e1_cid" in prov and prov["e1_cid"] in e_map:
                    prov["e1_cid"] = e_map[prov["e1_cid"]]
                if "e2_cid" in prov and prov["e2_cid"] in e_map:
                    prov["e2_cid"] = e_map[prov["e2_cid"]]
            new_edges.append(
                EdgeRecord(
                    cid=e_map[cid],
                    u=vertex_map[e.u],
                    v=vertex_map[e.v],
                    dim=self.mode_dim,
                    u_to_v=e.u_to_v,
                    consec_exceed=e.consec_exceed,
                    is_initial=e.is_initial,
                    is_external_contact=e.is_external_contact,
                    birth_provenance=prov,
                )
            )

        new_elim: list[tuple[VertexId, VertexId, dict[str, Any]]] = []
        for u_el, v_el, meta in self._eliminated_order:
            meta_m = dict(meta)
            if "cid" in meta_m and meta_m["cid"] in e_map:
                meta_m["cid"] = e_map[meta_m["cid"]]
            new_elim.append((vertex_map[u_el], vertex_map[v_el], meta_m))

        return VariableAdjacencyState(
            mode_dim=self.mode_dim,
            modes=new_modes,
            edges=new_edges,
            slot_capacity=new_cap,
            memory=new_mem,
            external_vertices=new_ext,
            eliminated_pairs=new_elim,
            next_born_seq=self._next_born_seq,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            allow_parallel_for_fixed_reference=self.allow_parallel_for_fixed_reference,
            norm_eps=self.norm_eps,
        )

    def canonical_sha256(self, round_decimals: int | None = None) -> str:
        """Deterministic cryptographic digest of full variable-adjacency state."""
        h = hashlib.sha256()
        meta = (
            f"d={self.mode_dim}|int={[repr(v) for v in self._internal_vertices]}|"
            f"ext={[repr(v) for v in self._external_vertices]}|"
            f"cap={[(repr(v), self._slot_capacity[v]) for v in self._internal_vertices]}|"
            f"seq={self._next_born_seq}|"
            f"elim={[(repr(u), repr(v), m.get('consec_exceed')) for u, v, m in self._eliminated_order]}"
        )
        h.update(meta.encode("utf-8"))
        for vid in self._vertices:
            arr = self._modes[vid] if round_decimals is None else np.round(self._modes[vid], round_decimals)
            h.update(np.ascontiguousarray(arr, dtype="<f8").tobytes())
        for cid in self._edges:
            e = self._edges[cid]
            h.update(f"|e={cid!r}:{e.u!r}->{e.v!r}:ce={e.consec_exceed}:init={int(e.is_initial)}:ext={int(e.is_external_contact)}|".encode("utf-8"))
            mat = e.u_to_v if round_decimals is None else np.round(e.u_to_v, round_decimals)
            h.update(np.ascontiguousarray(mat, dtype="<f8").tobytes())
        for vid in self._vertices:
            rec = self._memory.get(vid, None)
            if rec is None:
                h.update(b"\x00")
            else:
                h.update(b"\x01")
                h.update(np.float64(rec.gamma).tobytes())
                anc = rec.anchor if round_decimals is None else np.round(rec.anchor, round_decimals)
                h.update(np.ascontiguousarray(anc, dtype="<f8").tobytes())
        return h.hexdigest()


# =============================================================================
# THREE-VALUED CONSTRUCTIVE O(d) FRAME-EQUIVALENCE CHECKER
# =============================================================================

@dataclass(frozen=True)
class EquivalenceVerdict:
    equivalent: bool
    certified: bool
    status: str  # 'certified_equivalent' | 'certified_inequivalent' | 'unresolved_numerical'
    reason: str
    max_edge_inner_diff: float = 0.0
    max_gram_diff: float = 0.0
    max_word_trace_diff: float = 0.0
    max_witness_reconstruction_err: float | None = None
    witness_frames: dict[VertexId, np.ndarray] | None = None

    def to_dict(self, include_witness_frames: bool = False) -> dict[str, Any]:
        out: dict[str, Any] = {
            "equivalent": self.equivalent,
            "certified": self.certified,
            "status": self.status,
            "reason": self.reason,
            "max_edge_inner_diff": self.max_edge_inner_diff,
            "max_gram_diff": self.max_gram_diff,
            "max_word_trace_diff": self.max_word_trace_diff,
            "max_witness_reconstruction_err": self.max_witness_reconstruction_err,
        }
        if include_witness_frames:
            out["witness_frames"] = (
                {k: v.copy() for k, v in self.witness_frames.items()}
                if self.witness_frames is not None
                else None
            )
        return out


def _word_trace_max_diff(ha_list: list[np.ndarray], hb_list: list[np.ndarray]) -> float:
    if not ha_list:
        return 0.0
    ops_a = ha_list + [h.T for h in ha_list]
    ops_b = hb_list + [h.T for h in hb_list]
    n_ops = len(ops_a)
    max_tr_diff = 0.0

    for ha, hb in zip(ha_list, hb_list):
        max_tr_diff = max(
            max_tr_diff,
            abs(float(np.trace(ha)) - float(np.trace(hb))),
            abs(float(np.linalg.det(ha)) - float(np.linalg.det(hb))),
        )

    cap2 = min(n_ops, 32)
    for i in range(cap2):
        for j in range(cap2):
            diff = abs(float(np.trace(ops_a[i] @ ops_a[j])) - float(np.trace(ops_b[i] @ ops_b[j])))
            max_tr_diff = max(max_tr_diff, diff)

    cap3 = min(n_ops, 20)
    for i in range(cap3):
        for j in range(cap3):
            ab_ij = ops_a[i] @ ops_a[j]
            bb_ij = ops_b[i] @ ops_b[j]
            for k in range(cap3):
                diff = abs(float(np.trace(ab_ij @ ops_a[k])) - float(np.trace(bb_ij @ ops_b[k])))
                max_tr_diff = max(max_tr_diff, diff)

    return max_tr_diff


def _find_orthogonal_intertwiner_on_complement(
    ha_list: list[np.ndarray],
    hb_list: list[np.ndarray],
    dim_complement: int,
    tol: float = 1e-8,
    check_word_traces: bool = True,
) -> tuple[str, np.ndarray | None, float]:
    m = int(dim_complement)
    if m == 0 or not ha_list:
        return "equivalent_witness_found", np.eye(m, dtype=np.float64), 0.0

    max_tr_diff = _word_trace_max_diff(ha_list, hb_list)
    if check_word_traces and max_tr_diff > max(tol * 10.0, 1e-7):
        return "inequivalent_word_trace", None, max_tr_diff

    rows = [np.kron(np.eye(m), ha.T) - np.kron(hb, np.eye(m)) for ha, hb in zip(ha_list, hb_list)]
    sys_mat = np.vstack(rows)
    _, svals, vt = np.linalg.svd(sys_mat, full_matrices=True)

    min_sv_all = float(svals[-1]) if svals.shape[0] >= m * m else 0.0
    if svals.shape[0] >= m * m and min_sv_all > 1e-5:
        return "inequivalent_empty_intertwiner", None, max_tr_diff

    rank = int(np.sum(svals > 1e-8))
    if rank >= m * m:
        return "unresolved_near_singular_intertwiner", None, max_tr_diff

    null_vecs = vt[rank:]
    null_dim = null_vecs.shape[0]
    basis_mats = [v.reshape(m, m) for v in null_vecs]

    def verify_candidate(cand: np.ndarray) -> np.ndarray | None:
        u_pol, s_pol, vt_pol = np.linalg.svd(cand)
        if np.min(s_pol) < 1e-6:
            return None
        q_cand = u_pol @ vt_pol
        if np.max(np.abs(q_cand.T @ q_cand - np.eye(m))) > tol:
            return None
        for ha, hb in zip(ha_list, hb_list):
            if np.max(np.abs(q_cand @ ha - hb @ q_cand)) > max(tol * 10.0, 1e-8):
                return None
        return q_cand

    for bm in basis_mats:
        qc = verify_candidate(bm)
        if qc is not None:
            return "equivalent_witness_found", qc, max_tr_diff

    if null_dim <= 4:
        for coeffs in iter_product([-1.0, 0.0, 1.0, 2.0], repeat=null_dim):
            if all(c == 0.0 for c in coeffs):
                continue
            comb = sum(c * bm for c, bm in zip(coeffs, basis_mats))
            qc = verify_candidate(comb)
            if qc is not None:
                return "equivalent_witness_found", qc, max_tr_diff

    rng_det = np.random.default_rng(20260303)
    for _ in range(48):
        weights = rng_det.normal(size=null_dim)
        comb = sum(float(w) * bm for w, bm in zip(weights, basis_mats))
        qc = verify_candidate(comb)
        if qc is not None:
            return "equivalent_witness_found", qc, max_tr_diff

    return "unresolved_intertwiner_pencil", None, max_tr_diff


def _ordered_qr_orthonormalize(wb_raw: np.ndarray) -> np.ndarray:
    q_mat, r_mat = np.linalg.qr(wb_raw, mode="reduced")
    diag_r = np.diag(r_mat)
    signs = np.where(diag_r >= 0.0, 1.0, -1.0)
    return q_mat * signs[None, :]


def _solve_root_frame_for_component(
    mat_a: np.ndarray,
    mat_b: np.ndarray,
    hols_a: list[np.ndarray],
    hols_b: list[np.ndarray],
    d: int,
    tol: float,
) -> tuple[str, np.ndarray | None, float]:
    u_a, s_a, vt_a = np.linalg.svd(mat_a, full_matrices=True)

    if not hols_a:
        r_sig = int(np.sum(s_a > 1e-14))
        if r_sig == 0:
            return "equivalent_witness_found", np.eye(d, dtype=np.float64), 0.0
        va_occ = vt_a[:r_sig].T
        wb_raw = (mat_b.T @ u_a[:, :r_sig]) / s_a[:r_sig][None, :]
        vb_occ = _ordered_qr_orthonormalize(wb_raw)
        if r_sig == d:
            return "equivalent_witness_found", vb_occ @ va_occ.T, 0.0
        va_perp = vt_a[r_sig:].T
        u_pb, _, _ = np.linalg.svd(np.eye(d) - vb_occ @ vb_occ.T)
        vb_perp = u_pb[:, : (d - r_sig)]
        return "equivalent_witness_found", (vb_occ @ va_occ.T) + (vb_perp @ va_perp.T), 0.0

    full_tr_diff = _word_trace_max_diff(hols_a, hols_b)
    if full_tr_diff > max(tol * 10.0, 1e-7):
        return "inequivalent_word_trace", None, full_tr_diff

    well_separated = not any(1e-12 < float(sv) < 1e-4 for sv in s_a)
    for cutoff in (1e-6, 1e-9, 1e-12, 1e-14):
        r_dim = int(np.sum(s_a > cutoff))
        if r_dim == 0:
            wa_occ = np.zeros((d, 0))
            wb_occ = np.zeros((d, 0))
            wa_perp = np.eye(d)
            wb_perp = np.eye(d)
        else:
            wa_occ = vt_a[:r_dim].T
            wb_raw = (mat_b.T @ u_a[:, :r_dim]) / s_a[:r_dim][None, :]
            wb_occ = _ordered_qr_orthonormalize(wb_raw)
            if r_dim == d:
                q_cand = wb_occ @ wa_occ.T
                hol_err = max(float(np.max(np.abs(q_cand @ ha - hb @ q_cand))) for ha, hb in zip(hols_a, hols_b))
                vec_err = float(np.max(np.abs(mat_a @ q_cand.T - mat_b)))
                if hol_err <= tol and vec_err <= tol:
                    return "equivalent_witness_found", q_cand, full_tr_diff
                continue
            wa_perp = vt_a[r_dim:].T
            u_pb, _, _ = np.linalg.svd(np.eye(d) - wb_occ @ wb_occ.T)
            wb_perp = u_pb[:, : (d - r_dim)]

        ha_perp = [wa_perp.T @ ha @ wa_perp for ha in hols_a]
        hb_perp = [wb_perp.T @ hb @ wb_perp for hb in hols_b]
        st_comp, x_perp, comp_tr_diff = _find_orthogonal_intertwiner_on_complement(
            ha_perp, hb_perp, dim_complement=(d - r_dim), tol=tol, check_word_traces=well_separated
        )
        max_tr = max(full_tr_diff, comp_tr_diff if well_separated else 0.0)
        if st_comp == "equivalent_witness_found" and x_perp is not None:
            q_cand = (wb_occ @ wa_occ.T) + (wb_perp @ x_perp @ wa_perp.T)
            hol_err = max(float(np.max(np.abs(q_cand @ ha - hb @ q_cand))) for ha, hb in zip(hols_a, hols_b))
            vec_err = float(np.max(np.abs(mat_a @ q_cand.T - mat_b)))
            if hol_err <= tol and vec_err <= tol:
                return "equivalent_witness_found", q_cand, max_tr
        elif well_separated and st_comp.startswith("inequivalent"):
            return st_comp, None, max_tr

    return "unresolved_subspace_conditioning", None, full_tr_diff


def check_representational_equivalence(
    state_a: VariableAdjacencyState,
    state_b: VariableAdjacencyState,
    include_memory: bool = True,
    tol: float = 1e-8,
    return_witness_frames: bool = False,
) -> dict[str, Any]:
    """
    Three-valued constructive test of whether `state_a` and `state_b` lie in the same
    site-local O(d) frame-equivalence class.
    """
    if state_a.mode_dim != state_b.mode_dim:
        return EquivalenceVerdict(False, True, "certified_inequivalent", "mode_dim_mismatch").to_dict(return_witness_frames)
    if state_a.vertices != state_b.vertices:
        return EquivalenceVerdict(False, True, "certified_inequivalent", "vertex_set_mismatch").to_dict(return_witness_frames)
    if state_a.constraint_ids != state_b.constraint_ids:
        return EquivalenceVerdict(False, True, "certified_inequivalent", "constraint_ids_mismatch").to_dict(return_witness_frames)

    d = state_a.mode_dim
    max_edge_inner_diff = 0.0

    for cid in state_a.constraint_ids:
        ca = state_a.constraint(cid)
        cb = state_b.constraint(cid)
        if (ca.u, ca.v) != (cb.u, cb.v):
            return EquivalenceVerdict(False, True, "certified_inequivalent", f"endpoint_mismatch_{cid}").to_dict(return_witness_frames)
        ia = float(np.dot(state_a.mode(ca.v), ca.transport_into(ca.v, state_a.mode(ca.u))))
        ib = float(np.dot(state_b.mode(cb.v), cb.transport_into(cb.v, state_b.mode(cb.u))))
        diff = abs(ia - ib)
        max_edge_inner_diff = max(max_edge_inner_diff, diff)
        if diff > tol:
            return EquivalenceVerdict(
                False, True, "certified_inequivalent", "edge_mismatch_differs", max_edge_inner_diff=max_edge_inner_diff
            ).to_dict(return_witness_frames)

    if include_memory:
        for vid in state_a.vertices:
            ha_m = state_a.has_memory(vid)
            hb_m = state_b.has_memory(vid)
            if ha_m != hb_m:
                return EquivalenceVerdict(False, True, "certified_inequivalent", f"memory_presence_mismatch_{vid}").to_dict(return_witness_frames)
            if ha_m:
                ra = state_a.memory_record(vid)
                rb = state_b.memory_record(vid)
                assert ra is not None and rb is not None
                if abs(ra.gamma - rb.gamma) > tol:
                    return EquivalenceVerdict(False, True, "certified_inequivalent", f"memory_gamma_mismatch_{vid}").to_dict(return_witness_frames)
                da = float(np.dot(state_a.mode(vid), ra.anchor))
                db = float(np.dot(state_b.mode(vid), rb.anchor))
                if abs(da - db) > tol:
                    return EquivalenceVerdict(False, True, "certified_inequivalent", f"memory_alignment_mismatch_{vid}").to_dict(return_witness_frames)

    visited: set[VertexId] = set()
    witness_frames: dict[VertexId, np.ndarray] = {}
    max_gram_diff = 0.0
    max_word_tr_diff = 0.0

    for root in state_a.vertices:
        if root in visited:
            continue

        tree_a: dict[VertexId, np.ndarray] = {root: np.eye(d, dtype=np.float64)}
        tree_b: dict[VertexId, np.ndarray] = {root: np.eye(d, dtype=np.float64)}
        tree_edge_cids: set[ConstraintId] = set()
        comp_verts: list[VertexId] = [root]
        visited.add(root)
        queue: deque[VertexId] = deque([root])

        while queue:
            curr = queue.popleft()
            for cid in state_a.incident_constraint_ids(curr):
                ca = state_a.constraint(cid)
                cb = state_b.constraint(cid)
                nxt = ca.other_endpoint(curr)
                if nxt not in visited:
                    visited.add(nxt)
                    comp_verts.append(nxt)
                    tree_edge_cids.add(cid)
                    tree_a[nxt] = tree_a[curr] @ ca.matrix_into(curr)
                    tree_b[nxt] = tree_b[curr] @ cb.matrix_into(curr)
                    queue.append(nxt)

        vecs_a: list[np.ndarray] = []
        vecs_b: list[np.ndarray] = []
        for v in comp_verts:
            vecs_a.append(tree_a[v] @ state_a.mode(v))
            vecs_b.append(tree_b[v] @ state_b.mode(v))
            if include_memory and state_a.has_memory(v):
                ra = state_a.memory_record(v)
                rb = state_b.memory_record(v)
                assert ra is not None and rb is not None
                vecs_a.append(tree_a[v] @ ra.anchor)
                vecs_b.append(tree_b[v] @ rb.anchor)

        comp_set = set(comp_verts)
        hols_a: list[np.ndarray] = []
        hols_b: list[np.ndarray] = []
        for cid in state_a.constraint_ids:
            if cid in tree_edge_cids:
                continue
            ca = state_a.constraint(cid)
            if ca.u not in comp_set:
                continue
            cb = state_b.constraint(cid)
            hols_a.append(tree_a[ca.v] @ ca.u_to_v @ tree_a[ca.u].T)
            hols_b.append(tree_b[cb.v] @ cb.u_to_v @ tree_b[cb.u].T)

        cur_start = 0
        for _ in range(d if hols_a else 0):
            cur_end = len(vecs_a)
            if cur_end == cur_start or len(vecs_a) >= 64:
                break
            for idx_v in range(cur_start, cur_end):
                va_c = vecs_a[idx_v]
                vb_c = vecs_b[idx_v]
                for ha, hb in zip(hols_a, hols_b):
                    vecs_a.append(ha @ va_c)
                    vecs_b.append(hb @ vb_c)
                    vecs_a.append(ha.T @ va_c)
                    vecs_b.append(hb.T @ vb_c)
                    if len(vecs_a) >= 64:
                        break
                if len(vecs_a) >= 64:
                    break
            cur_start = cur_end

        mat_a = np.stack(vecs_a, axis=0)
        mat_b = np.stack(vecs_b, axis=0)
        g_diff = float(np.max(np.abs(mat_a @ mat_a.T - mat_b @ mat_b.T)))
        max_gram_diff = max(max_gram_diff, g_diff)
        if g_diff > max(tol * 5.0, 1e-8):
            return EquivalenceVerdict(
                False, True, "certified_inequivalent", "pulled_back_gram_mismatch", max_edge_inner_diff, max_gram_diff
            ).to_dict(return_witness_frames)

        st_root, q_root, tr_diff = _solve_root_frame_for_component(mat_a, mat_b, hols_a, hols_b, d, tol)
        max_word_tr_diff = max(max_word_tr_diff, tr_diff)

        if st_root.startswith("inequivalent"):
            return EquivalenceVerdict(
                False, True, "certified_inequivalent", st_root, max_edge_inner_diff, max_gram_diff, max_word_tr_diff
            ).to_dict(return_witness_frames)

        if st_root != "equivalent_witness_found" or q_root is None:
            return EquivalenceVerdict(
                False, False, "unresolved_numerical", st_root, max_edge_inner_diff, max_gram_diff, max_word_tr_diff
            ).to_dict(return_witness_frames)

        for v in comp_verts:
            qv_raw = tree_b[v].T @ q_root @ tree_a[v]
            uq, _, vtq = np.linalg.svd(qv_raw)
            witness_frames[v] = uq @ vtq

    max_rec_err = 0.0
    for v in state_a.vertices:
        qv = witness_frames[v]
        max_rec_err = max(max_rec_err, float(np.max(np.abs(qv.T @ qv - np.eye(d)))))
        max_rec_err = max(max_rec_err, float(np.max(np.abs(qv @ state_a.mode(v) - state_b.mode(v)))))
        if include_memory and state_a.has_memory(v):
            ra = state_a.memory_record(v)
            rb = state_b.memory_record(v)
            assert ra is not None and rb is not None
            max_rec_err = max(max_rec_err, float(np.max(np.abs(qv @ ra.anchor - rb.anchor))))

    for cid in state_a.constraint_ids:
        ca = state_a.constraint(cid)
        cb = state_b.constraint(cid)
        u_pred = witness_frames[ca.v] @ ca.u_to_v @ witness_frames[ca.u].T
        max_rec_err = max(max_rec_err, float(np.max(np.abs(u_pred - cb.u_to_v))))

    if max_rec_err > tol:
        return EquivalenceVerdict(
            False,
            False,
            "unresolved_numerical",
            "witness_reconstruction_exceeded_tol",
            max_edge_inner_diff,
            max_gram_diff,
            max_word_tr_diff,
            max_rec_err,
        ).to_dict(return_witness_frames)

    return EquivalenceVerdict(
        True,
        True,
        "certified_equivalent",
        "constructive_local_frame_witness_verified",
        max_edge_inner_diff,
        max_gram_diff,
        max_word_tr_diff,
        max_rec_err,
        witness_frames=witness_frames,
    ).to_dict(return_witness_frames)
