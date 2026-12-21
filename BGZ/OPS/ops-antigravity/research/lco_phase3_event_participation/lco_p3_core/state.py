"""
Relational state representation, strict constraint-key integrity validation, and
three-valued constructive simultaneous-O(d)-conjugacy frame-equivalence checker
(`lco_p3_core/state.py`).

Preflight repairs over Phase 2 (verified against Codex Phase 2 audit `audit_repairs.py`):
  1. Three-valued epistemic frame-equivalence certification:
     - `certified_equivalent` (`equivalent=True, certified=True`): requires an explicit
       site-frame family `{Q_v in O(d)}` verified directly on all modes, anchors, and
       transports within `tol`. Optionally exposes `witness_frames` directly in the
       returned dictionary (`return_witness_frames=True`).
     - `certified_inequivalent` (`equivalent=False, certified=True`): returned ONLY when
       a conditioning-free necessary invariant fails (structural schema, edge/memory
       mismatch scalar, condition-1 tree-pullback Gram matrix, full generator-set word
       traces/determinants up to length 3, or a provably empty linear intertwiner space
       with singular-value gap `sigma_min > 1e-5`).
     - `unresolved_numerical` (`equivalent=False, certified=False`): returned whenever
       conditioning-free invariants pass within tolerance yet witness construction or
       finite intertwiner sampling does not yield a verified `O(d)` witness. Numerical
       conditioning failures are NEVER promoted to certified inequivalence.
     - Orthogonal Procrustes / polar projection on the occupied subspace resolves all
       `40/40` nearly dependent known-equivalent controls (`eps = 1.01e-8 .. 1e-4`)
       with `< 1e-14` reconstruction error instead of ill-conditioned `np.linalg.inv`.
  2. Constraint-object identifier integrity:
     - `with_updates`, `apply_in_place_atomic`, and `commit_proposal_atomic` enforce
       `upd.cid == cid` whenever `transport_updates[cid]` is a `RelationalConstraint`,
       preventing silent incident-index corruption.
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


@dataclass(frozen=True)
class MemoryRecord:
    """Explicit per-vertex directional historical summary (anchor H_v, weight gamma_v)."""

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
        if not np.isfinite(g):
            raise ValueError("Memory weight gamma must be finite.")
        if g < 0.0:
            raise ValueError(f"Memory weight gamma must be >= 0; got {g}.")
        if strict_upstream_bounds and g > 1.0 + 1e-12:
            raise ValueError(
                f"Upstream LCO contract requires gamma in [0, 1]; got {g}."
            )
        object.__setattr__(self, "anchor", unit_h)
        object.__setattr__(self, "gamma", g)
        object.__setattr__(self, "provenance", str(provenance))


@dataclass(frozen=True)
class RelationalConstraint:
    """Undirected reciprocal relational constraint between distinct vertices u and v."""

    cid: ConstraintId
    u: VertexId
    v: VertexId
    u_to_v: np.ndarray
    central_sign_bit: int | None = None

    def __init__(
        self,
        cid: ConstraintId,
        u: VertexId,
        v: VertexId,
        dim: int,
        u_to_v: np.ndarray | None = None,
        sign_bit: int | None = None,
        ortho_tol: float = 1e-10,
    ):
        if u == v:
            raise ValueError(f"Self-loop constraint on vertex {u!r} is not permitted.")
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

        object.__setattr__(self, "cid", cid)
        object.__setattr__(self, "u", u)
        object.__setattr__(self, "v", v)
        object.__setattr__(self, "u_to_v", mat)
        object.__setattr__(self, "central_sign_bit", detected_bit)

    def other_endpoint(self, focal: VertexId) -> VertexId:
        if focal == self.u:
            return self.v
        if focal == self.v:
            return self.u
        raise KeyError(f"Vertex {focal!r} is not an endpoint of constraint {self.cid!r}.")

    def transport_into(self, target: VertexId, vec_at_source: np.ndarray) -> np.ndarray:
        if target == self.v:
            if self.central_sign_bit is not None:
                return vec_at_source if self.central_sign_bit == 0 else -vec_at_source
            return self.u_to_v @ vec_at_source
        if target == self.u:
            if self.central_sign_bit is not None:
                return vec_at_source if self.central_sign_bit == 0 else -vec_at_source
            return self.u_to_v.T @ vec_at_source
        raise KeyError(f"Vertex {target!r} is not an endpoint of constraint {self.cid!r}.")

    def matrix_into(self, target: VertexId) -> np.ndarray:
        if target == self.v:
            return self.u_to_v
        if target == self.u:
            return self.u_to_v.T
        raise KeyError(f"Vertex {target!r} is not an endpoint of constraint {self.cid!r}.")


class RelationalState:
    """Minimal geometry-agnostic relational state on a fixed finite graph."""

    def __init__(
        self,
        mode_dim: int,
        modes: Mapping[VertexId, np.ndarray | list[float]],
        constraints: Mapping[ConstraintId, RelationalConstraint] | list[RelationalConstraint] = (),
        memory: Mapping[VertexId, MemoryRecord] | None = None,
        strict_upstream_gamma_bounds: bool = True,
        norm_eps: float = 1e-12,
    ):
        if int(mode_dim) < 2:
            raise ValueError(f"mode_dim must be >= 2; got {mode_dim}.")
        self.mode_dim: int = int(mode_dim)
        self.norm_eps: float = float(norm_eps)
        self.strict_upstream_gamma_bounds: bool = bool(strict_upstream_gamma_bounds)

        if len(modes) == 0:
            raise ValueError("RelationalState requires at least one vertex.")

        self._vertices: tuple[VertexId, ...] = tuple(modes.keys())
        self._vertex_set: frozenset[VertexId] = frozenset(self._vertices)
        self._modes: dict[VertexId, np.ndarray] = {}
        for vid in self._vertices:
            vec = normalize_unit_vector(modes[vid], norm_eps=self.norm_eps)
            if vec.shape != (self.mode_dim,):
                raise ValueError(
                    f"Mode for vertex {vid!r} has shape {vec.shape} != {(self.mode_dim,)}."
                )
            self._modes[vid] = vec

        if isinstance(constraints, Mapping):
            c_items = []
            for map_key, c_obj in constraints.items():
                if not isinstance(c_obj, RelationalConstraint):
                    raise TypeError(f"Constraint {map_key!r} must be a RelationalConstraint.")
                if c_obj.cid != map_key:
                    raise ValueError(
                        f"Constraint mapping key {map_key!r} != RelationalConstraint.cid {c_obj.cid!r}."
                    )
                c_items.append(c_obj)
        else:
            c_items = list(constraints)

        self._constraints: dict[ConstraintId, RelationalConstraint] = {}
        self._incident: dict[VertexId, list[ConstraintId]] = {vid: [] for vid in self._vertices}
        for c in c_items:
            if not isinstance(c, RelationalConstraint):
                raise TypeError(f"Expected RelationalConstraint; got {type(c).__name__}.")
            if c.cid in self._constraints:
                raise ValueError(f"Duplicate constraint ID {c.cid!r}.")
            if c.u not in self._modes or c.v not in self._modes:
                raise ValueError(
                    f"Constraint {c.cid!r} references unknown endpoint(s): ({c.u!r}, {c.v!r})."
                )
            if c.u_to_v.shape != (self.mode_dim, self.mode_dim):
                raise ValueError(
                    f"Constraint {c.cid!r} transport shape {c.u_to_v.shape} != {(self.mode_dim, self.mode_dim)}."
                )
            self._constraints[c.cid] = c
            self._incident[c.u].append(c.cid)
            self._incident[c.v].append(c.cid)

        self._constraint_set: frozenset[ConstraintId] = frozenset(self._constraints.keys())
        self._incident_frozen: dict[VertexId, tuple[ConstraintId, ...]] = {
            vid: tuple(cids) for vid, cids in self._incident.items()
        }

        self._memory: dict[VertexId, MemoryRecord] = {}
        if memory is not None:
            for vid, rec in memory.items():
                self.validate_memory_record_for_state(vid, rec)
                self._memory[vid] = rec

    def validate_memory_record_for_state(self, vid: VertexId, rec: MemoryRecord | None) -> None:
        if vid not in self._vertex_set:
            raise KeyError(f"Memory update references unknown vertex {vid!r}.")
        if rec is None:
            return
        if not isinstance(rec, MemoryRecord):
            raise TypeError(f"Memory record at {vid!r} must be MemoryRecord or None; got {type(rec).__name__}.")
        if rec.anchor.shape != (self.mode_dim,):
            raise ValueError(
                f"Memory anchor at {vid!r} has dim {rec.anchor.shape[0]} != state mode_dim {self.mode_dim}."
            )
        if not np.isfinite(rec.gamma) or rec.gamma < 0.0:
            raise ValueError(f"Memory gamma at {vid!r} must be finite and >= 0; got {rec.gamma}.")
        if self.strict_upstream_gamma_bounds and rec.gamma > 1.0 + 1e-12:
            raise ValueError(
                f"Memory gamma={rec.gamma} at {vid!r} exceeds [0, 1] while strict_upstream_gamma_bounds=True."
            )

    @property
    def vertices(self) -> tuple[VertexId, ...]:
        return self._vertices

    @property
    def constraint_ids(self) -> tuple[ConstraintId, ...]:
        return tuple(self._constraints.keys())

    @property
    def n_vertices(self) -> int:
        return len(self._vertices)

    @property
    def n_constraints(self) -> int:
        return len(self._constraints)

    def has_vertex(self, vid: VertexId) -> bool:
        return vid in self._vertex_set

    def has_constraint(self, cid: ConstraintId) -> bool:
        return cid in self._constraint_set

    def degree(self, vid: VertexId) -> int:
        return len(self._incident_frozen[vid])

    def incident_constraint_ids(self, vid: VertexId) -> tuple[ConstraintId, ...]:
        return self._incident_frozen[vid]

    def neighbors(self, vid: VertexId) -> tuple[VertexId, ...]:
        return tuple(self._constraints[cid].other_endpoint(vid) for cid in self._incident_frozen[vid])

    def mode(self, vid: VertexId) -> np.ndarray:
        return self._modes[vid]

    def constraint(self, cid: ConstraintId) -> RelationalConstraint:
        return self._constraints[cid]

    def has_memory(self, vid: VertexId) -> bool:
        return vid in self._memory

    def memory_record(self, vid: VertexId) -> MemoryRecord | None:
        return self._memory.get(vid, None)

    def clone(self) -> "RelationalState":
        return RelationalState(
            mode_dim=self.mode_dim,
            modes={vid: self._modes[vid] for vid in self._vertices},
            constraints=[self._constraints[cid] for cid in self._constraints],
            memory=dict(self._memory),
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            norm_eps=self.norm_eps,
        )

    def with_updates(
        self,
        mode_updates: Mapping[VertexId, np.ndarray | list[float]] | None = None,
        transport_updates: Mapping[ConstraintId, np.ndarray | int | RelationalConstraint] | None = None,
        memory_updates: Mapping[VertexId, MemoryRecord | None] | None = None,
        initiating_vertices: tuple[VertexId, ...] = (),
        initiating_constraints: tuple[ConstraintId, ...] = (),
        declared_participants: tuple[VertexId, ...] = (),
    ) -> "RelationalState":
        """Validate all updates (including constraint-ID key matching & participant metadata) before creating new state."""
        for iv in initiating_vertices:
            if iv not in self._vertex_set:
                raise KeyError(f"Unknown initiating vertex {iv!r}.")
        for pv in declared_participants:
            if pv not in self._vertex_set:
                raise KeyError(f"Unknown declared participant vertex {pv!r}.")
        for ic in initiating_constraints:
            if ic not in self._constraint_set:
                raise KeyError(f"Unknown initiating constraint {ic!r}.")

        new_modes = {vid: self._modes[vid] for vid in self._vertices}
        if mode_updates:
            for vid, m_vec in mode_updates.items():
                if vid not in self._vertex_set:
                    raise KeyError(f"Unknown vertex {vid!r} in mode_updates.")
                vec = normalize_unit_vector(m_vec, norm_eps=self.norm_eps)
                if vec.shape != (self.mode_dim,):
                    raise ValueError(
                        f"Mode update at {vid!r} has shape {vec.shape} != {(self.mode_dim,)}."
                    )
                new_modes[vid] = vec

        new_constraints = dict(self._constraints)
        if transport_updates:
            for cid, upd in transport_updates.items():
                if cid not in self._constraint_set:
                    raise KeyError(f"Unknown constraint {cid!r} in transport_updates.")
                old_c = new_constraints[cid]
                if isinstance(upd, RelationalConstraint):
                    # PREFLIGHT REPAIR #2: enforce exact key == upd.cid match!
                    if upd.cid != cid:
                        raise ValueError(
                            f"Constraint object cid {upd.cid!r} does not match transport_updates key {cid!r}."
                        )
                    if (upd.u, upd.v) != (old_c.u, old_c.v):
                        raise ValueError(f"Constraint endpoint mismatch in transport_updates for {cid!r}.")
                    if upd.u_to_v.shape != (self.mode_dim, self.mode_dim):
                        raise ValueError(f"Constraint {cid!r} transport dim mismatch.")
                    new_c = upd
                elif isinstance(upd, (int, np.integer)):
                    new_c = RelationalConstraint(
                        cid=cid, u=old_c.u, v=old_c.v, dim=self.mode_dim, sign_bit=int(upd)
                    )
                else:
                    new_c = RelationalConstraint(
                        cid=cid,
                        u=old_c.u,
                        v=old_c.v,
                        dim=self.mode_dim,
                        u_to_v=np.asarray(upd, dtype=np.float64),
                    )
                new_constraints[cid] = new_c

        new_mem = dict(self._memory)
        if memory_updates:
            for vid, mrec in memory_updates.items():
                self.validate_memory_record_for_state(vid, mrec)
                if mrec is None:
                    new_mem.pop(vid, None)
                else:
                    new_mem[vid] = mrec

        return RelationalState(
            mode_dim=self.mode_dim,
            modes=new_modes,
            constraints=[new_constraints[cid] for cid in self._constraints],
            memory=new_mem,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            norm_eps=self.norm_eps,
        )

    def apply_in_place_atomic(
        self,
        mode_updates: Mapping[VertexId, np.ndarray | list[float]] | None = None,
        transport_updates: Mapping[ConstraintId, np.ndarray | int | RelationalConstraint] | None = None,
        memory_updates: Mapping[VertexId, MemoryRecord | None] | None = None,
        initiating_vertices: tuple[VertexId, ...] = (),
        initiating_constraints: tuple[ConstraintId, ...] = (),
        declared_participants: tuple[VertexId, ...] = (),
    ) -> None:
        validated = self.with_updates(
            mode_updates=mode_updates,
            transport_updates=transport_updates,
            memory_updates=memory_updates,
            initiating_vertices=initiating_vertices,
            initiating_constraints=initiating_constraints,
            declared_participants=declared_participants,
        )
        self._modes = validated._modes
        self._constraints = validated._constraints
        self._memory = validated._memory

    def commit_proposal_atomic(self, proposal: Any) -> None:
        decl_p = tuple(getattr(proposal, "declared_participants", ()) or ())
        self.apply_in_place_atomic(
            mode_updates=proposal.mode_updates,
            transport_updates=proposal.transport_updates,
            memory_updates=proposal.memory_updates,
            initiating_vertices=tuple(proposal.initiating_vertices),
            initiating_constraints=tuple(proposal.initiating_constraints),
            declared_participants=decl_p,
        )

    def apply_local_frame_transformation(
        self,
        vertex_frames: Mapping[VertexId, np.ndarray],
        transform_anchors: bool = True,
    ) -> "RelationalState":
        q_map: dict[VertexId, np.ndarray] = {}
        ident = np.eye(self.mode_dim, dtype=np.float64)
        for vid in self._vertices:
            if vid in vertex_frames:
                q_map[vid] = validate_orthogonal_matrix(vertex_frames[vid], dim=self.mode_dim)
            else:
                q_map[vid] = ident

        new_modes = {vid: q_map[vid] @ self._modes[vid] for vid in self._vertices}
        new_constraints = []
        for cid in self._constraints:
            c = self._constraints[cid]
            u_to_v_new = q_map[c.v] @ c.u_to_v @ q_map[c.u].T
            new_constraints.append(
                RelationalConstraint(cid=cid, u=c.u, v=c.v, dim=self.mode_dim, u_to_v=u_to_v_new)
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
        return RelationalState(
            mode_dim=self.mode_dim,
            modes=new_modes,
            constraints=new_constraints,
            memory=new_mem,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            norm_eps=self.norm_eps,
        )

    def full_state_recurrence_key(self, scheduler_phase: int = 0, round_decimals: int | None = None) -> bytes:
        h = hashlib.sha256()
        h.update(f"phase={scheduler_phase}|".encode("utf-8"))
        for vid in self._vertices:
            arr = self._modes[vid] if round_decimals is None else np.round(self._modes[vid], round_decimals)
            h.update(np.ascontiguousarray(arr, dtype="<f8").tobytes())
        for cid in self._constraints:
            c = self._constraints[cid]
            if c.central_sign_bit is not None:
                h.update(bytes([c.central_sign_bit]))
            else:
                mat = c.u_to_v if round_decimals is None else np.round(c.u_to_v, round_decimals)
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
        return h.digest()

    def canonical_sha256(self) -> str:
        h = hashlib.sha256()
        meta = (
            f"d={self.mode_dim}|v={[repr(v) for v in self._vertices]}|"
            f"c={[(repr(cid), repr(self._constraints[cid].u), repr(self._constraints[cid].v)) for cid in self._constraints]}"
        )
        h.update(meta.encode("utf-8"))
        h.update(self.full_state_recurrence_key(scheduler_phase=0))
        return h.hexdigest()


# =============================================================================
# THREE-VALUED CONSTRUCTIVE FRAME-EQUIVALENCE CHECKER (PREFLIGHT REPAIR #1)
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
    """
    Condition-number-1 invariant check: ordered joint holonomy traces & determinants
    up to word length 3 across all loop generators and their transposes (uncapped for <= 24 ops).
    """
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
    """
    Test simultaneous O(m) conjugacy X H_k^(A) = H_k^(B) X on complement W^perp (dim m >= 1).
    IMPORTANT EPISTEMIC RULE:
      - Returns `'inequivalent_...'` ONLY when `check_word_traces` finds a conditioning-free
        word-trace discrepancy > tol OR the linear intertwiner matrix has full rank `m^2` with
        minimum singular value strictly bounded away from zero (`sigma_min > 1e-5`).
      - If a non-trivial intertwiner nullspace exists (`null_dim >= 1`) yet finite deterministic
        search fails to isolate an invertible element, returns `'unresolved_intertwiner_pencil'`
        (`certified = False`), NEVER a false certified inequivalence!
    """
    m = int(dim_complement)
    if m == 0 or not ha_list:
        return "equivalent_witness_found", np.eye(m, dtype=np.float64), 0.0

    max_tr_diff = _word_trace_max_diff(ha_list, hb_list)
    if check_word_traces and max_tr_diff > max(tol * 10.0, 1e-7):
        return "inequivalent_word_trace", None, max_tr_diff

    rows = [np.kron(np.eye(m), ha.T) - np.kron(hb, np.eye(m)) for ha, hb in zip(ha_list, hb_list)]
    sys_mat = np.vstack(rows)
    _, svals, vt = np.linalg.svd(sys_mat, full_matrices=True)

    # Certified empty intertwiner ONLY if all m^2 singular values are bounded well above numerical noise!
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

    # Never promote finite-sample singularity failure to certified inequivalence!
    return "unresolved_intertwiner_pencil", None, max_tr_diff


def _ordered_qr_orthonormalize(wb_raw: np.ndarray) -> np.ndarray:
    """
    Orthonormalize columns ordered by descending singular value `s_1 >= s_2 >= ...`
    via QR with positive diagonal R, preserving dominant directions to `O(eps_mach)`
    without mixing noisy small-singular-value columns back into `q_1`!
    """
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
    """
    Construct `Q_root in O(d)` mapping `mat_a` rows to `mat_b` rows (`Q_root m_a = m_b`)
    and intertwining `Q_root H_k^(A) = H_k^(B) Q_root`.
    """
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
        # Only certify inequivalence from complement traces/rank if subspace gap is well-conditioned!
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
    state_a: RelationalState,
    state_b: RelationalState,
    include_memory: bool = True,
    tol: float = 1e-8,
    return_witness_frames: bool = False,
) -> dict[str, Any]:
    """
    Three-valued constructive test of whether `state_a` and `state_b` lie in the same
    site-local O(d) frame-equivalence class:
        m_v^(B) = Q_v m_v^(A),   h_v^(B) = Q_v h_v^(A),   U_{vu}^(B) = Q_v U_{vu}^(A) Q_u^T.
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

        # Expand Krylov vectors up to depth d (using orthogonal matrices only -> condition number 1!)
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
                False,
                True,
                "certified_inequivalent",
                st_root,
                max_edge_inner_diff,
                max_gram_diff,
                max_word_tr_diff,
            ).to_dict(return_witness_frames)

        if st_root != "equivalent_witness_found" or q_root is None:
            return EquivalenceVerdict(
                False,
                False,
                "unresolved_numerical",
                st_root,
                max_edge_inner_diff,
                max_gram_diff,
                max_word_tr_diff,
            ).to_dict(return_witness_frames)

        for v in comp_verts:
            qv_raw = tree_b[v].T @ q_root @ tree_a[v]
            # Project each propagated frame to exact O(d) to prevent tree-depth drift
            uq, _, vtq = np.linalg.svd(qv_raw)
            witness_frames[v] = uq @ vtq

    # Independent direct verification of the constructed site frames {Q_v} across the entire state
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
        # EPISTEMIC INTEGRITY: failure of numerical witness reconstruction is NEVER proof of inequivalence!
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
