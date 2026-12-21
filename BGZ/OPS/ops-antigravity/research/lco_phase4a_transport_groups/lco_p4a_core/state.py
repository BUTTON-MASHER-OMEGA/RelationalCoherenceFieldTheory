"""
Unit-quaternion relational state on a fixed finite graph with reciprocal directed
left-multiplication transports, local S^3 gauge transformations, bijective relabeling,
and atomic rollback-safe commit validation (`lco_p4a_core/state.py`).

STRICT NON-TELEOLOGY BOUNDARY:
  - Imports ONLY elementary quaternion arithmetic (`ExactQuat`, `q_conj`, `q_dot`,
    `q_inv`, `q_mul`, `q_normalize`).
  - Contains zero group tables, closure evaluators, polytope names, or target constants.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import sys
sys.dont_write_bytecode = True
from typing import Any, Hashable, Mapping

import numpy as np

from .quat_algebra import ExactQuat, q_conj, q_dot, q_inv, q_mul, q_normalize

VertexId = Hashable
ConstraintId = Hashable


@dataclass(frozen=True)
class QuatMemoryRecord:
    """Per-site unit-quaternion directional memory anchor H_v in S^3 and weight gamma_v in [0, 1]."""

    anchor: np.ndarray
    gamma: float
    provenance: str = "external_sealed"

    def __init__(
        self,
        anchor: np.ndarray | list[float],
        gamma: float,
        provenance: str = "external_sealed",
        norm_eps: float = 1e-12,
    ):
        unit_h = q_normalize(anchor, norm_eps=norm_eps)
        g = float(gamma)
        if not np.isfinite(g) or g < 0.0 or g > 1.0 + 1e-12:
            raise ValueError(f"Memory weight gamma must lie in [0, 1]; got {gamma}.")
        object.__setattr__(self, "anchor", unit_h)
        object.__setattr__(self, "gamma", g)
        object.__setattr__(self, "provenance", str(provenance))


@dataclass(frozen=True)
class QuatEdgeRecord:
    """
    Undirected reciprocal quaternion transport edge between distinct sites `u` and `v`:
      - `u_to_v` stores `U(v <- u) in S^3` acting on `m_u` by left multiplication.
      - `U(u <- v) = U(v <- u)^{-1} = conj(u_to_v)`.
      - Optional `exact_u_to_v` preserves exact symbolic algebraic representation when in
        an exact algebraic frame (cleared automatically under continuous frame rotations).
    """

    cid: ConstraintId
    u: VertexId
    v: VertexId
    u_to_v: np.ndarray
    exact_u_to_v: ExactQuat | None = None
    is_external_contact: bool = False

    def __init__(
        self,
        cid: ConstraintId,
        u: VertexId,
        v: VertexId,
        u_to_v: np.ndarray | list[float] | ExactQuat | None = None,
        exact_u_to_v: ExactQuat | None = None,
        is_external_contact: bool = False,
        norm_eps: float = 1e-12,
    ):
        if u == v:
            raise ValueError(f"Self-loop edge on vertex {u!r} is not permitted.")
        if isinstance(u_to_v, ExactQuat):
            ex_q: ExactQuat | None = u_to_v
            fl_q = u_to_v.to_numpy()
        elif u_to_v is None:
            ex_q = exact_u_to_v if exact_u_to_v is not None else ExactQuat.identity()
            fl_q = ex_q.to_numpy()
        else:
            ex_q = exact_u_to_v
            fl_q = q_normalize(u_to_v, norm_eps=norm_eps)
            if ex_q is not None and float(np.linalg.norm(ex_q.to_numpy() - fl_q)) > 1e-10:
                raise ValueError(f"exact_u_to_v disagrees with float u_to_v on edge {cid!r}.")

        object.__setattr__(self, "cid", cid)
        object.__setattr__(self, "u", u)
        object.__setattr__(self, "v", v)
        object.__setattr__(self, "u_to_v", fl_q)
        object.__setattr__(self, "exact_u_to_v", ex_q)
        object.__setattr__(self, "is_external_contact", bool(is_external_contact))

    def other_endpoint(self, focal: VertexId) -> VertexId:
        if focal == self.u:
            return self.v
        if focal == self.v:
            return self.u
        raise KeyError(f"Vertex {focal!r} is not an endpoint of edge {self.cid!r}.")

    def quat_into(self, target: VertexId) -> np.ndarray:
        """Return directed transport `U(target <- source)` in S^3."""
        if target == self.v:
            return self.u_to_v
        if target == self.u:
            return q_conj(self.u_to_v)
        raise KeyError(f"Vertex {target!r} is not an endpoint of edge {self.cid!r}.")

    def exact_quat_into(self, target: VertexId) -> ExactQuat | None:
        if self.exact_u_to_v is None:
            return None
        if target == self.v:
            return self.exact_u_to_v
        if target == self.u:
            return self.exact_u_to_v.conj()
        raise KeyError(f"Vertex {target!r} is not an endpoint of edge {self.cid!r}.")

    def transport_mode_into(self, target: VertexId, mode_at_source: np.ndarray) -> np.ndarray:
        """Left-multiply `mode_at_source` by `U(target <- source)`."""
        return q_mul(self.quat_into(target), mode_at_source)

    def with_directed_transport(
        self,
        target: VertexId,
        new_quat_into_target: np.ndarray,
        new_exact_into_target: ExactQuat | None = None,
    ) -> "QuatEdgeRecord":
        if target == self.v:
            fl = q_normalize(new_quat_into_target)
            ex = new_exact_into_target
        elif target == self.u:
            fl = q_conj(q_normalize(new_quat_into_target))
            ex = new_exact_into_target.conj() if new_exact_into_target is not None else None
        else:
            raise KeyError(f"Vertex {target!r} is not an endpoint of edge {self.cid!r}.")
        return QuatEdgeRecord(
            cid=self.cid,
            u=self.u,
            v=self.v,
            u_to_v=fl,
            exact_u_to_v=ex,
            is_external_contact=self.is_external_contact,
        )


class QuatRelationalState:
    """
    Fixed-graph quaternion relational state distinguishing internal carrier vertices
    from optional external boundary-contact vertices.
    """

    def __init__(
        self,
        modes: Mapping[VertexId, np.ndarray | list[float]],
        edges: list[QuatEdgeRecord] | tuple[QuatEdgeRecord, ...] | Mapping[ConstraintId, QuatEdgeRecord],
        memory: Mapping[VertexId, QuatMemoryRecord] | None = None,
        external_vertices: tuple[VertexId, ...] | list[VertexId] = (),
        external_frames: Mapping[VertexId, np.ndarray] | None = None,
        norm_eps: float = 1e-12,
    ):
        if len(modes) == 0:
            raise ValueError("QuatRelationalState requires at least one vertex.")
        self.norm_eps: float = float(norm_eps)

        all_v = tuple(modes.keys())
        ext_v = tuple(external_vertices)
        ext_set = frozenset(ext_v)
        for ev in ext_v:
            if ev not in modes:
                raise ValueError(f"External vertex {ev!r} missing from modes.")
        int_v = tuple(v for v in all_v if v not in ext_set)
        if len(int_v) == 0:
            raise ValueError("QuatRelationalState requires at least one internal vertex.")

        self._vertices: tuple[VertexId, ...] = all_v
        self._vertex_set: frozenset[VertexId] = frozenset(all_v)
        self._internal_vertices: tuple[VertexId, ...] = int_v
        self._internal_set: frozenset[VertexId] = frozenset(int_v)
        self._external_vertices: tuple[VertexId, ...] = ext_v
        self._external_set: frozenset[VertexId] = ext_set

        self._modes: dict[VertexId, np.ndarray] = {
            v: q_normalize(modes[v], norm_eps=self.norm_eps) for v in all_v
        }

        if isinstance(edges, Mapping):
            e_list = []
            for k_cid, e_obj in edges.items():
                if not isinstance(e_obj, QuatEdgeRecord):
                    raise TypeError(f"Edge {k_cid!r} must be QuatEdgeRecord.")
                if e_obj.cid != k_cid:
                    raise ValueError(f"Edge key {k_cid!r} != QuatEdgeRecord.cid {e_obj.cid!r}.")
                e_list.append(e_obj)
        else:
            e_list = list(edges)

        self._edges: dict[ConstraintId, QuatEdgeRecord] = {}
        self._incident_all: dict[VertexId, list[ConstraintId]] = {v: [] for v in all_v}
        self._incident_internal: dict[VertexId, list[ConstraintId]] = {v: [] for v in int_v}
        self._pair_to_cid: dict[frozenset[VertexId], ConstraintId] = {}

        for e in e_list:
            if not isinstance(e, QuatEdgeRecord):
                raise TypeError(f"Expected QuatEdgeRecord; got {type(e).__name__}.")
            if e.cid in self._edges:
                raise ValueError(f"Duplicate edge cid {e.cid!r}.")
            if e.u not in self._vertex_set or e.v not in self._vertex_set:
                raise ValueError(f"Edge {e.cid!r} references unknown endpoint(s) ({e.u!r}, {e.v!r}).")
            both_int = (e.u in self._internal_set) and (e.v in self._internal_set)
            if e.is_external_contact and both_int:
                raise ValueError(f"Edge {e.cid!r} marked external_contact on two internal vertices.")
            if (not e.is_external_contact) and (not both_int):
                raise ValueError(f"Edge {e.cid!r} touches external vertex without is_external_contact=True.")

            if not e.is_external_contact:
                pk = frozenset((e.u, e.v))
                if pk in self._pair_to_cid:
                    raise ValueError(f"Duplicate internal edge on pair ({e.u!r}, {e.v!r}).")
                self._pair_to_cid[pk] = e.cid
                self._incident_internal[e.u].append(e.cid)
                self._incident_internal[e.v].append(e.cid)

            self._edges[e.cid] = e
            self._incident_all[e.u].append(e.cid)
            self._incident_all[e.v].append(e.cid)

        self._memory: dict[VertexId, QuatMemoryRecord] = {}
        if memory is not None:
            for vid, rec in memory.items():
                if vid not in self._vertex_set:
                    raise KeyError(f"Memory references unknown vertex {vid!r}.")
                if rec is not None:
                    if not isinstance(rec, QuatMemoryRecord):
                        raise TypeError(f"Expected QuatMemoryRecord at {vid!r}.")
                    self._memory[vid] = rec

        # Track cumulative local frame g_x on external contact sites so external drive
        # references transform covariantly: D'_x(theta) = g_x exp(theta j) g_x^{-1}.
        id_q = q_normalize([1.0, 0.0, 0.0, 0.0])
        self._external_frames: dict[VertexId, np.ndarray] = {
            ev: (q_normalize(external_frames[ev]) if (external_frames and ev in external_frames) else id_q)
            for ev in ext_v
        }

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
    def edge_ids(self) -> tuple[ConstraintId, ...]:
        return tuple(self._edges.keys())

    @property
    def internal_edge_ids(self) -> tuple[ConstraintId, ...]:
        return tuple(cid for cid, e in self._edges.items() if not e.is_external_contact)

    @property
    def external_contact_ids(self) -> tuple[ConstraintId, ...]:
        return tuple(cid for cid, e in self._edges.items() if e.is_external_contact)

    def mode(self, vid: VertexId) -> np.ndarray:
        return self._modes[vid]

    def edge(self, cid: ConstraintId) -> QuatEdgeRecord:
        return self._edges[cid]

    def has_memory(self, vid: VertexId) -> bool:
        return vid in self._memory

    def memory_record(self, vid: VertexId) -> QuatMemoryRecord | None:
        return self._memory.get(vid, None)

    def external_frame(self, ext_vid: VertexId) -> np.ndarray:
        return self._external_frames[ext_vid]

    def incident_edge_ids(self, vid: VertexId) -> tuple[ConstraintId, ...]:
        return tuple(self._incident_all[vid])

    def incident_internal_edge_ids(self, vid: VertexId) -> tuple[ConstraintId, ...]:
        return tuple(self._incident_internal[vid])

    def internal_cid_between(self, u: VertexId, v: VertexId) -> ConstraintId | None:
        return self._pair_to_cid.get(frozenset((u, v)), None)

    def common_internal_neighbors(self, u: VertexId, w: VertexId) -> tuple[VertexId, ...]:
        """Return common internal neighbors in incident creation order at `u` (zero label sorting)."""
        nbrs_w = frozenset(self._edges[c].other_endpoint(w) for c in self._incident_internal[w])
        out: list[VertexId] = []
        for c in self._incident_internal[u]:
            med = self._edges[c].other_endpoint(u)
            if med != w and med in nbrs_w:
                out.append(med)
        return tuple(out)

    def edge_mismatch(self, cid: ConstraintId) -> float:
        """1 - Re(conj(m_v) * U(v <- u) * m_u) == 1 - <m_v, U(v <- u) m_u>_{R^4}."""
        e = self._edges[cid]
        transported_u = q_mul(e.u_to_v, self._modes[e.u])
        return 1.0 - q_dot(self._modes[e.v], transported_u)

    def clone(self) -> "QuatRelationalState":
        return QuatRelationalState(
            modes={v: self._modes[v] for v in self._vertices},
            edges=[self._edges[cid] for cid in self._edges],
            memory=dict(self._memory),
            external_vertices=self._external_vertices,
            external_frames=dict(self._external_frames),
            norm_eps=self.norm_eps,
        )

    def commit_update_atomic(
        self,
        mode_updates: Mapping[VertexId, np.ndarray | list[float]] | None = None,
        transport_updates: Mapping[ConstraintId, QuatEdgeRecord] | None = None,
        memory_updates: Mapping[VertexId, QuatMemoryRecord | None] | None = None,
    ) -> None:
        """Validate all proposed writes BEFORE mutating state (atomic rollback safety)."""
        staged_m: dict[VertexId, np.ndarray] = {}
        if mode_updates:
            for vid, raw_q in mode_updates.items():
                if vid not in self._vertex_set:
                    raise KeyError(f"Unknown vertex {vid!r} in mode_updates.")
                staged_m[vid] = q_normalize(raw_q, norm_eps=self.norm_eps)

        staged_e: dict[ConstraintId, QuatEdgeRecord] = {}
        if transport_updates:
            for cid, upd in transport_updates.items():
                if cid not in self._edges:
                    raise KeyError(f"Unknown edge {cid!r} in transport_updates.")
                if not isinstance(upd, QuatEdgeRecord):
                    raise TypeError(f"Transport update for {cid!r} must be QuatEdgeRecord.")
                if upd.cid != cid:
                    raise ValueError(f"QuatEdgeRecord.cid {upd.cid!r} != key {cid!r}.")
                old_e = self._edges[cid]
                if (upd.u, upd.v) != (old_e.u, old_e.v):
                    raise ValueError(f"Endpoint mismatch on transport update for {cid!r}.")
                if old_e.is_external_contact or upd.is_external_contact:
                    raise ValueError(f"External contact edge {cid!r} cannot undergo LCO transport edits.")
                staged_e[cid] = upd

        staged_mem: dict[VertexId, QuatMemoryRecord | None] = {}
        if memory_updates:
            for vid, rec in memory_updates.items():
                if vid not in self._vertex_set:
                    raise KeyError(f"Unknown vertex {vid!r} in memory_updates.")
                if rec is not None and not isinstance(rec, QuatMemoryRecord):
                    raise TypeError(f"Expected QuatMemoryRecord or None at {vid!r}.")
                staged_mem[vid] = rec

        for vid, qv in staged_m.items():
            self._modes[vid] = qv
        for cid, ev in staged_e.items():
            self._edges[cid] = ev
        for vid, rec in staged_mem.items():
            if rec is None:
                self._memory.pop(vid, None)
            else:
                self._memory[vid] = rec

    def attach_external_contacts(
        self,
        contacts: list[tuple[VertexId, VertexId, ConstraintId]],
    ) -> "QuatRelationalState":
        """
        Attach external boundary contact sites `(ext_vid -> target_internal_vid, cid)`
        outside the internal loop graph with identity transport `U(target <- ext) = 1`
        and initial aligned mode `m_ext(0) = m_target(0)`.
        """
        new_modes = {v: self._modes[v] for v in self._vertices}
        new_ext = list(self._external_vertices)
        new_edges = [self._edges[c] for c in self._edges]
        new_ext_frames = dict(self._external_frames)
        id_q = q_normalize([1.0, 0.0, 0.0, 0.0])

        for ext_vid, int_vid, c_cid in contacts:
            if ext_vid in new_modes:
                raise ValueError(f"External vertex {ext_vid!r} already exists.")
            if int_vid not in self._internal_set:
                raise KeyError(f"Target internal vertex {int_vid!r} does not exist.")
            new_modes[ext_vid] = self._modes[int_vid].copy()
            new_ext.append(ext_vid)
            new_ext_frames[ext_vid] = id_q
            new_edges.append(
                QuatEdgeRecord(
                    cid=c_cid,
                    u=ext_vid,
                    v=int_vid,
                    u_to_v=ExactQuat.identity(),
                    is_external_contact=True,
                )
            )
        return QuatRelationalState(
            modes=new_modes,
            edges=new_edges,
            memory=dict(self._memory),
            external_vertices=new_ext,
            external_frames=new_ext_frames,
            norm_eps=self.norm_eps,
        )

    def apply_local_frame_transformation(
        self,
        vertex_frames: Mapping[VertexId, np.ndarray | list[float]],
        transform_anchors: bool = True,
    ) -> "QuatRelationalState":
        """
        Apply site-local unit quaternion gauge transformations `g_v in S^3`:
            m_v -> g_v m_v,   H_v -> g_v H_v,   U(v <- u) -> g_v U(v <- u) g_u^{-1}.
        """
        id_q = q_normalize([1.0, 0.0, 0.0, 0.0])
        g_map: dict[VertexId, np.ndarray] = {
            v: (q_normalize(vertex_frames[v]) if v in vertex_frames else id_q)
            for v in self._vertices
        }
        new_modes = {v: q_mul(g_map[v], self._modes[v]) for v in self._vertices}
        new_edges: list[QuatEdgeRecord] = []
        for cid in self._edges:
            e = self._edges[cid]
            u_new = q_mul(q_mul(g_map[e.v], e.u_to_v), q_inv(g_map[e.u]))
            new_edges.append(
                QuatEdgeRecord(
                    cid=cid,
                    u=e.u,
                    v=e.v,
                    u_to_v=u_new,
                    exact_u_to_v=None,  # Continuous frames move into general S^3 float64
                    is_external_contact=e.is_external_contact,
                )
            )
        new_mem: dict[VertexId, QuatMemoryRecord] = {}
        for vid, rec in self._memory.items():
            h_new = q_mul(g_map[vid], rec.anchor) if transform_anchors else rec.anchor
            new_mem[vid] = QuatMemoryRecord(anchor=h_new, gamma=rec.gamma, provenance=rec.provenance)

        new_ext_f = {ev: q_mul(g_map[ev], self._external_frames[ev]) for ev in self._external_vertices}
        return QuatRelationalState(
            modes=new_modes,
            edges=new_edges,
            memory=new_mem,
            external_vertices=self._external_vertices,
            external_frames=new_ext_f,
            norm_eps=self.norm_eps,
        )

    def relabel(
        self,
        vertex_map: Mapping[VertexId, VertexId],
        edge_map: Mapping[ConstraintId, ConstraintId] | None = None,
    ) -> "QuatRelationalState":
        if set(vertex_map.keys()) != set(self._vertices):
            raise ValueError("vertex_map keys must match state.vertices.")
        if len(set(vertex_map.values())) != len(self._vertices):
            raise ValueError("vertex_map must be a bijection.")
        emap = {c: (edge_map[c] if (edge_map and c in edge_map) else c) for c in self._edges}
        if len(set(emap.values())) != len(self._edges):
            raise ValueError("edge_map must be injective.")

        new_modes = {vertex_map[v]: self._modes[v] for v in self._vertices}
        new_ext = [vertex_map[v] for v in self._external_vertices]
        new_mem = {vertex_map[v]: rec for v, rec in self._memory.items()}
        new_ext_f = {vertex_map[ev]: self._external_frames[ev] for ev in self._external_vertices}
        new_edges = [
            QuatEdgeRecord(
                cid=emap[c],
                u=vertex_map[self._edges[c].u],
                v=vertex_map[self._edges[c].v],
                u_to_v=self._edges[c].u_to_v,
                exact_u_to_v=self._edges[c].exact_u_to_v,
                is_external_contact=self._edges[c].is_external_contact,
            )
            for c in self._edges
        ]
        return QuatRelationalState(
            modes=new_modes,
            edges=new_edges,
            memory=new_mem,
            external_vertices=new_ext,
            external_frames=new_ext_f,
            norm_eps=self.norm_eps,
        )

    def canonical_sha256(self, round_decimals: int | None = None) -> str:
        h = hashlib.sha256()
        meta = f"int={[repr(v) for v in self._internal_vertices]}|ext={[repr(v) for v in self._external_vertices]}"
        h.update(meta.encode("utf-8"))
        for v in self._vertices:
            arr = self._modes[v] if round_decimals is None else np.round(self._modes[v], round_decimals)
            h.update(np.ascontiguousarray(arr, dtype="<f8").tobytes())
        for cid in self._edges:
            e = self._edges[cid]
            h.update(f"|e={cid!r}:{e.u!r}->{e.v!r}:ext={int(e.is_external_contact)}|".encode("utf-8"))
            arr_e = e.u_to_v if round_decimals is None else np.round(e.u_to_v, round_decimals)
            h.update(np.ascontiguousarray(arr_e, dtype="<f8").tobytes())
        for v in self._vertices:
            rec = self._memory.get(v, None)
            if rec is None:
                h.update(b"\x00")
            else:
                h.update(b"\x01")
                h.update(np.float64(rec.gamma).tobytes())
                anc = rec.anchor if round_decimals is None else np.round(rec.anchor, round_decimals)
                h.update(np.ascontiguousarray(anc, dtype="<f8").tobytes())
        return h.hexdigest()
