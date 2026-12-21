"""
Repaired geometry-agnostic relational state and constructive local-frame equivalence
certifier (`lco_p2_core/state.py`).

Preflight repairs over Phase 1 (`state.py`):
  1. Constructive simultaneous O(d) conjugacy equivalence checker (`check_representational_equivalence`):
     - Closes pulled-back vectors under the full holonomy word algebra (Krylov closure) so
       all vector-reachable subspaces fix Q|_W uniquely.
     - Checks ordered multi-loop word traces up to length 3 (catching Codex's 3-parallel-edge
       counterexample `tr(H_1 H_2): 1 - sqrt(3) != 1 + sqrt(3)` and triple-product chiralities).
     - Solves the simultaneous linear intertwiner system `X H_k^(A) - H_k^(B) X = 0` on W^perp,
       extracting an orthogonal complement witness X in O(d_perp) via exact basis/polar/signed
       combinations when `dim ker <= 4` (or `d_perp <= 4`), and verifies the assembled site-by-site
       witness frames `{Q_v in O(d)}` directly against EVERY vertex mode, memory anchor, and
       constraint transport matrix!
     - Never issues an uncertified `equivalent=True`: if an unobserved complement has high-dimensional
       ambiguous commutant where an explicit witness `Q` is not constructively extracted, returns
       `status="unsupported_ambiguous_complement", equivalent=False, certified=False`.
  2. Atomic proposal commitment (`commit_proposal_atomic`) validates initiating metadata,
     mode vectors, transport matrices, and memory gamma/dimension compatibility against the
     target state's contract *before* mutating any field.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from itertools import product as iter_product
import json
import sys
sys.dont_write_bytecode = True
from typing import Any, Hashable, Mapping

import numpy as np

VertexId = Hashable
ConstraintId = Hashable


def normalize_unit_vector(vec: np.ndarray, norm_eps: float = 1e-12) -> np.ndarray:
    """Return an immutable float64 unit-norm 1D vector, raising ValueError if invalid."""
    arr = np.asarray(vec, dtype=np.float64)
    if arr.ndim != 1 or arr.size < 2:
        raise ValueError(f"Mode vector must be 1D with dim >= 2; got shape {arr.shape}.")
    if not np.all(np.isfinite(arr)):
        raise ValueError("Non-finite entries encountered in directional vector.")
    nrm = float(np.linalg.norm(arr))
    if nrm <= norm_eps:
        raise ValueError(f"Cannot normalize near-zero vector (norm={nrm:.3e} <= {norm_eps:.3e}).")
    out = arr.copy() if abs(nrm - 1.0) <= 4.5e-16 else (arr / nrm)
    out.flags.writeable = False
    return out


def validate_orthogonal_matrix(
    mat: np.ndarray,
    dim: int,
    ortho_tol: float = 1e-10,
) -> np.ndarray:
    """Validate that `mat` is a finite `dim x dim` orthogonal matrix (`U^T U = I`)."""
    arr = np.array(mat, dtype=np.float64, copy=True)
    if arr.shape != (dim, dim):
        raise ValueError(f"Transport matrix must have shape {(dim, dim)}; got {arr.shape}.")
    if not np.all(np.isfinite(arr)):
        raise ValueError("Transport matrix contains non-finite entries.")
    err = float(np.max(np.abs(arr.T @ arr - np.eye(dim))))
    if err > ortho_tol:
        raise ValueError(f"Transport matrix violates orthogonality: max|U^T U - I| = {err:.3e}.")
    arr.flags.writeable = False
    return arr


@dataclass(frozen=True)
class MemoryRecord:
    """Explicit local memory anchor H_v (||H_v||=1) and external weight gamma_v >= 0."""

    anchor: np.ndarray
    gamma: float
    provenance: str = "external"

    def __init__(
        self,
        anchor: np.ndarray,
        gamma: float,
        provenance: str = "external",
        strict_upstream_bounds: bool = True,
        norm_eps: float = 1e-12,
    ):
        h = normalize_unit_vector(anchor, norm_eps=norm_eps)
        g = float(gamma)
        if not np.isfinite(g) or g < 0.0:
            raise ValueError(f"Memory weight gamma must be finite and >= 0; got {gamma}.")
        if strict_upstream_bounds and g > 1.0 + 1e-12:
            raise ValueError(
                f"Upstream LCO contract bounds gamma in [0, 1]; got {g}."
            )
        object.__setattr__(self, "anchor", h)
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
        modes: Mapping[VertexId, np.ndarray],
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

        c_items = (
            list(constraints.values())
            if isinstance(constraints, Mapping)
            else list(constraints)
        )
        self._constraints: dict[ConstraintId, RelationalConstraint] = {}
        self._incident: dict[VertexId, list[ConstraintId]] = {vid: [] for vid in self._vertices}
        for c in c_items:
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
        """Validate vertex existence, MemoryRecord type, anchor dimension, and gamma contract."""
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
            constraints=list(self._constraints.values()),
            memory=dict(self._memory),
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            norm_eps=self.norm_eps,
        )

    def with_updates(
        self,
        mode_updates: Mapping[VertexId, np.ndarray] | None = None,
        transport_updates: Mapping[ConstraintId, np.ndarray | int | RelationalConstraint] | None = None,
        memory_updates: Mapping[VertexId, MemoryRecord | None] | None = None,
        initiating_vertices: tuple[VertexId, ...] = (),
        initiating_constraints: tuple[ConstraintId, ...] = (),
    ) -> "RelationalState":
        """Validate all updates (including initiating metadata!) and return a new RelationalState."""
        for iv in initiating_vertices:
            if iv not in self._vertex_set:
                raise KeyError(f"Unknown initiating vertex {iv!r}.")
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
        mode_updates: Mapping[VertexId, np.ndarray] | None = None,
        transport_updates: Mapping[ConstraintId, np.ndarray | int | RelationalConstraint] | None = None,
        memory_updates: Mapping[VertexId, MemoryRecord | None] | None = None,
        initiating_vertices: tuple[VertexId, ...] = (),
        initiating_constraints: tuple[ConstraintId, ...] = (),
    ) -> None:
        validated = self.with_updates(
            mode_updates=mode_updates,
            transport_updates=transport_updates,
            memory_updates=memory_updates,
            initiating_vertices=initiating_vertices,
            initiating_constraints=initiating_constraints,
        )
        self._modes = validated._modes
        self._constraints = validated._constraints
        self._memory = validated._memory

    def commit_proposal_atomic(self, proposal: Any) -> None:
        """Atomically validate and commit a `ProposedEvent` object (including initiating metadata)."""
        self.apply_in_place_atomic(
            mode_updates=proposal.mode_updates,
            transport_updates=proposal.transport_updates,
            memory_updates=proposal.memory_updates,
            initiating_vertices=tuple(proposal.initiating_vertices),
            initiating_constraints=tuple(proposal.initiating_constraints),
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

    def relabel(
        self,
        vertex_map: Mapping[VertexId, VertexId],
        constraint_map: Mapping[ConstraintId, ConstraintId] | None = None,
        vertex_order: list[VertexId] | None = None,
        constraint_order: list[ConstraintId] | None = None,
    ) -> "RelationalState":
        if set(vertex_map.keys()) != self._vertex_set:
            raise ValueError("vertex_map keys must match current vertex set.")
        mapped_v = [vertex_map[v] for v in self._vertices]
        if len(set(mapped_v)) != len(self._vertices):
            raise ValueError("vertex_map must be bijective.")

        cmap = {cid: cid for cid in self._constraints} if constraint_map is None else dict(constraint_map)
        if set(cmap.keys()) != self._constraint_set:
            raise ValueError("constraint_map keys must match current constraint IDs.")
        if len(set(cmap.values())) != len(self._constraints):
            raise ValueError("constraint_map must be bijective.")

        inv_v = {vertex_map[v]: v for v in self._vertices}
        v_seq = list(vertex_order) if vertex_order is not None else mapped_v
        if set(v_seq) != set(mapped_v):
            raise ValueError("vertex_order must be a permutation of mapped vertices.")

        new_modes = {nv: self._modes[inv_v[nv]] for nv in v_seq}
        new_c_by_id: dict[ConstraintId, RelationalConstraint] = {}
        for cid, c in self._constraints.items():
            ncid = cmap[cid]
            new_c_by_id[ncid] = RelationalConstraint(
                cid=ncid, u=vertex_map[c.u], v=vertex_map[c.v], dim=self.mode_dim, u_to_v=c.u_to_v
            )
        c_seq = list(constraint_order) if constraint_order is not None else [cmap[cid] for cid in self._constraints]
        new_mem = {vertex_map[vid]: rec for vid, rec in self._memory.items()}
        return RelationalState(
            mode_dim=self.mode_dim,
            modes=new_modes,
            constraints=[new_c_by_id[ncid] for ncid in c_seq],
            memory=new_mem,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            norm_eps=self.norm_eps,
        )

    def full_state_recurrence_key(self, scheduler_phase: int = 0, round_decimals: int | None = None) -> bytes:
        """
        Exact byte key of complete dynamical state `(modes, transports, memory anchors/gammas, scheduler_phase)`
        for recurrence certification (Section 11). If `round_decimals` is None, uses exact IEEE-754 float64 bytes.
        """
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
        meta = {
            "mode_dim": self.mode_dim,
            "vertices": [repr(v) for v in self._vertices],
            "constraints": [
                (repr(cid), repr(self._constraints[cid].u), repr(self._constraints[cid].v))
                for cid in self._constraints
            ],
            "memory_keys": [
                (repr(vid), self._memory[vid].gamma, self._memory[vid].provenance)
                for vid in self._vertices
                if vid in self._memory
            ],
        }
        h.update(json.dumps(meta, sort_keys=False).encode("utf-8"))
        for vid in self._vertices:
            h.update(np.ascontiguousarray(self._modes[vid], dtype="<f8").tobytes())
        for cid in self._constraints:
            h.update(np.ascontiguousarray(self._constraints[cid].u_to_v, dtype="<f8").tobytes())
        for vid in self._vertices:
            if vid in self._memory:
                h.update(np.ascontiguousarray(self._memory[vid].anchor, dtype="<f8").tobytes())
        return h.hexdigest()


# =============================================================================
# CONSTRUCTIVE SIMULTANEOUS-CONJUGACY EQUIVALENCE CERTIFIER (PREFLIGHT FIX #1)
# =============================================================================

@dataclass(frozen=True)
class EquivalenceVerdict:
    equivalent: bool
    certified: bool
    status: str
    reason: str
    max_edge_inner_diff: float = 0.0
    max_gram_diff: float = 0.0
    max_word_trace_diff: float = 0.0
    max_witness_reconstruction_err: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "equivalent": self.equivalent,
            "certified": self.certified,
            "status": self.status,
            "reason": self.reason,
            "max_edge_inner_diff": self.max_edge_inner_diff,
            "max_gram_diff": self.max_gram_diff,
            "max_word_trace_diff": self.max_word_trace_diff,
            "max_witness_reconstruction_err": self.max_witness_reconstruction_err,
        }


def _find_orthogonal_intertwiner_on_complement(
    ha_list: list[np.ndarray],
    hb_list: list[np.ndarray],
    dim_complement: int,
    tol: float = 1e-8,
) -> tuple[str, np.ndarray | None, float]:
    """
    Given reduced orthogonal loop holonomies {H_k^(A)}, {H_k^(B)} in O(m) on the unobserved
    complement W^perp (dim m >= 1), test whether there exists X in O(m) such that:
        X H_k^(A) = H_k^(B) X   for all k.

    Returns `(status, X_witness_or_None, max_word_trace_diff)` where `status` is one of:
      - `'equivalent_witness_found'` (with explicit verified X in O(m)),
      - `'inequivalent_word_trace'` (proven inequivalent via joint word trace!),
      - `'inequivalent_empty_intertwiner'` (proven inequivalent: linear intertwiner space has no O(m)),
      - `'unsupported_ambiguous_complement'` (high-nullity non-abelian commutant not constructively resolved).
    """
    m = int(dim_complement)
    if not ha_list:
        return "equivalent_witness_found", np.eye(m, dtype=np.float64), 0.0

    # 1. Necessary invariant check: ordered joint holonomy word traces up to word length 3
    #    (Includes individual traces, pairwise products tr(H_i H_j) & tr(H_i H_j^T), and triple products!)
    ops_a = ha_list + [h.T for h in ha_list]
    ops_b = hb_list + [h.T for h in hb_list]
    n_ops = len(ops_a)
    max_tr_diff = 0.0

    # Length 1
    for i in range(len(ha_list)):
        diff = abs(float(np.trace(ha_list[i])) - float(np.trace(hb_list[i])))
        det_d = abs(float(np.linalg.det(ha_list[i])) - float(np.linalg.det(hb_list[i])))
        max_tr_diff = max(max_tr_diff, diff, det_d)
    # Length 2 (all pairs)
    cap_ops = min(n_ops, 12)
    for i in range(cap_ops):
        for j in range(cap_ops):
            diff = abs(float(np.trace(ops_a[i] @ ops_a[j])) - float(np.trace(ops_b[i] @ ops_b[j])))
            max_tr_diff = max(max_tr_diff, diff)
    # Length 3 (capped to first 8 generators so cost <= 512 tiny m x m products)
    cap3 = min(n_ops, 8)
    for i in range(cap3):
        for j in range(cap3):
            ab_ij = ops_a[i] @ ops_a[j]
            bb_ij = ops_b[i] @ ops_b[j]
            for k in range(cap3):
                diff = abs(float(np.trace(ab_ij @ ops_a[k])) - float(np.trace(bb_ij @ ops_b[k])))
                max_tr_diff = max(max_tr_diff, diff)

    if max_tr_diff > 1e-6:
        return "inequivalent_word_trace", None, max_tr_diff

    # 2. Construct linear intertwiner equations: X H_k^(A) - H_k^(B) X = 0 for all k
    #    In column-major / row-major vec(X): (I_m kron H_k^(B)) vec(X) - (H_k^(A)^T kron I_m) vec(X) = 0?
    #    Let's verify index-by-index: (X A)_{ij} = sum_l X_{il} A_{lj}; (B X)_{ij} = sum_l B_{il} X_{lj}.
    rows = []
    for ha, hb in zip(ha_list, hb_list):
        # kron(I_m, ha.T) @ x_flat == vec_rowmajor(X @ ha); kron(hb, I_m) @ x_flat == vec_rowmajor(hb @ X)
        blk = np.kron(np.eye(m), ha.T) - np.kron(hb, np.eye(m))
        rows.append(blk)
    sys_mat = np.vstack(rows)  # (K * m^2, m^2)
    _, svals, vt = np.linalg.svd(sys_mat, full_matrices=True)
    null_mask = svals <= 1e-8
    # Note: vt has shape (m^2, m^2), while svals has length min(rows, m^2)
    rank = int(np.sum(svals > 1e-8))
    null_vecs = vt[rank:]  # (null_dim, m^2)
    null_dim = null_vecs.shape[0]

    if null_dim == 0:
        return "inequivalent_empty_intertwiner", None, max_tr_diff

    basis_mats = [v.reshape(m, m) for v in null_vecs]

    def verify_candidate(cand: np.ndarray) -> np.ndarray | None:
        u_pol, s_pol, vt_pol = np.linalg.svd(cand)
        if np.min(s_pol) < 1e-5:
            return None
        # Note: if cand is already proportional to orthogonal, u_pol @ vt_pol is in O(m);
        # check whether u_pol @ vt_pol ITSELF lies in the intertwiner space!
        q_cand = u_pol @ vt_pol
        if np.max(np.abs(q_cand.T @ q_cand - np.eye(m))) > tol:
            return None
        for ha, hb in zip(ha_list, hb_list):
            if np.max(np.abs(q_cand @ ha - hb @ q_cand)) > tol:
                return None
        return q_cand

    # If m == 1: basis_mats[0] is 1x1 nonzero -> X = [[+1]] or [[-1]] both commute with 1x1 scalars!
    if m == 1:
        for sgn in (1.0, -1.0):
            qc = verify_candidate(np.array([[sgn]]))
            if qc is not None:
                return "equivalent_witness_found", qc, max_tr_diff
        return "inequivalent_empty_intertwiner", None, max_tr_diff

    # If null_dim == 1: any X in O(m) in span(B_0) must equal +- sqrt(m) * B_0 / ||B_0||_F!
    if null_dim == 1:
        b0 = basis_mats[0]
        scale = np.sqrt(m) / max(1e-15, float(np.linalg.norm(b0, "fro")))
        cand = b0 * scale
        if np.max(np.abs(cand.T @ cand - np.eye(m))) <= 1e-6:
            qc = verify_candidate(cand)
            if qc is not None:
                return "equivalent_witness_found", qc, max_tr_diff
        return "inequivalent_empty_intertwiner", None, max_tr_diff

    # General real algebra fact: for two orthogonal representations of ANY group on R^m,
    # if the intertwining space Hom_G(R^m_A, R^m_B) contains an invertible matrix, then its
    # polar factor Q = X (X^T X)^{-1/2} IS AUTOMATICALLY AN ORTHOGONAL INTERTWINER in O(m)!!
    # WHY? Because H_B X = X H_A and H_A, H_B in O(m) => X^T H_B = H_A X^T =>
    # (X^T X) H_A = X^T H_B X = H_A (X^T X), so H_A commutes with (X^T X)^{-1/2}, hence
    # H_B Q = H_B X (X^T X)^{-1/2} = X H_A (X^T X)^{-1/2} = X (X^T X)^{-1/2} H_A = Q H_A!!
    # AND in any subspace of R^{m x m}, either ALL combinations are singular (det == 0 identically)
    # or generic linear combinations are non-singular!
    # Let's test deterministic basis elements + grid / seeded generic combinations and verify!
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

    rng_det = np.random.default_rng(20260203)
    max_min_sv = 0.0
    for _ in range(32):
        weights = rng_det.normal(size=null_dim)
        comb = sum(float(w) * bm for w, bm in zip(weights, basis_mats))
        svs = np.linalg.svd(comb, compute_uv=False)
        max_min_sv = max(max_min_sv, float(np.min(svs)))
        qc = verify_candidate(comb)
        if qc is not None:
            return "equivalent_witness_found", qc, max_tr_diff

    if max_min_sv <= 1e-7:
        # Every linear combination in Hom_G is singular (e.g., inequivalent subrepresentations!)
        return "inequivalent_empty_intertwiner", None, max_tr_diff

    return "unsupported_ambiguous_complement", None, max_tr_diff


def check_representational_equivalence(
    state_a: RelationalState,
    state_b: RelationalState,
    include_memory: bool = True,
    tol: float = 1e-9,
) -> dict[str, Any]:
    """
    Constructive simultaneous local-frame equivalence certifier.

    Returns a dictionary (with `.equivalent`, `.certified`, `.status`, `.reason`) such that
    `equivalent == True` ONLY when explicit site orthogonal matrices `{Q_v in O(d)}` are
    constructed and verified to map `(m_a, H_a, U_a)` onto `(m_b, H_b, U_b)` within `tol`.
    """
    if state_a.mode_dim != state_b.mode_dim:
        return EquivalenceVerdict(False, True, "inequivalent", "mode_dim_mismatch").to_dict()
    if set(state_a.vertices) != set(state_b.vertices):
        return EquivalenceVerdict(False, True, "inequivalent", "vertex_set_mismatch").to_dict()
    if set(state_a.constraint_ids) != set(state_b.constraint_ids):
        return EquivalenceVerdict(False, True, "inequivalent", "constraint_set_mismatch").to_dict()

    d = state_a.mode_dim
    max_edge_inner_diff = 0.0
    for cid in state_a.constraint_ids:
        ca = state_a.constraint(cid)
        cb = state_b.constraint(cid)
        if (ca.u, ca.v) != (cb.u, cb.v):
            return EquivalenceVerdict(False, True, "inequivalent", f"endpoint_mismatch_on_{cid!r}").to_dict()
        ip_a = float(np.dot(state_a.mode(ca.v), ca.transport_into(ca.v, state_a.mode(ca.u))))
        ip_b = float(np.dot(state_b.mode(cb.v), cb.transport_into(cb.v, state_b.mode(cb.u))))
        max_edge_inner_diff = max(max_edge_inner_diff, abs(ip_a - ip_b))

    visited: set[VertexId] = set()
    witness_frames: dict[VertexId, np.ndarray] = {}
    max_gram_diff = 0.0
    max_word_tr_diff = 0.0

    for root in state_a.vertices:
        if root in visited:
            continue
        tree_a: dict[VertexId, np.ndarray] = {root: np.eye(d)}  # T_{root <- v}
        tree_b: dict[VertexId, np.ndarray] = {root: np.eye(d)}
        tree_cids: set[ConstraintId] = set()
        queue = [root]
        visited.add(root)
        comp_verts: list[VertexId] = []

        while queue:
            curr = queue.pop(0)
            comp_verts.append(curr)
            for cid in state_a.incident_constraint_ids(curr):
                ca = state_a.constraint(cid)
                cb = state_b.constraint(cid)
                nbr = ca.other_endpoint(curr)
                if nbr not in visited:
                    visited.add(nbr)
                    tree_cids.add(cid)
                    tree_a[nbr] = tree_a[curr] @ ca.matrix_into(curr)
                    tree_b[nbr] = tree_b[curr] @ cb.matrix_into(curr)
                    queue.append(nbr)

        vecs_a: list[np.ndarray] = []
        vecs_b: list[np.ndarray] = []
        for v in comp_verts:
            vecs_a.append(tree_a[v] @ state_a.mode(v))
            vecs_b.append(tree_b[v] @ state_b.mode(v))
            if include_memory:
                ma = state_a.memory_record(v)
                mb = state_b.memory_record(v)
                if (ma is None) != (mb is None):
                    return EquivalenceVerdict(
                        False, True, "inequivalent", f"memory_presence_mismatch_at_{v!r}", max_edge_inner_diff
                    ).to_dict()
                if ma is not None and mb is not None:
                    if abs(ma.gamma - mb.gamma) > tol:
                        return EquivalenceVerdict(
                            False, True, "inequivalent", f"memory_gamma_mismatch_at_{v!r}", max_edge_inner_diff
                        ).to_dict()
                    vecs_a.append(tree_a[v] @ ma.anchor)
                    vecs_b.append(tree_b[v] @ mb.anchor)

        # Collect ALL non-tree fundamental cycle holonomies (including parallel edges!)
        # Note: iterate over unique non-tree constraint IDs touching this component!
        comp_vert_set = set(comp_verts)
        comp_nontree_cids = [
            cid for cid in state_a.constraint_ids
            if cid not in tree_cids and state_a.constraint(cid).u in comp_vert_set
        ]
        hols_a: list[np.ndarray] = []
        hols_b: list[np.ndarray] = []
        for cid in comp_nontree_cids:
            ca = state_a.constraint(cid)
            cb = state_b.constraint(cid)
            hols_a.append(tree_a[ca.v] @ ca.u_to_v @ tree_a[ca.u].T)
            hols_b.append(tree_b[cb.v] @ cb.u_to_v @ tree_b[cb.u].T)

        # Krylov closure of pulled-back vectors under {H_k, H_k^T} so W is holonomy-invariant!
        basis_a: list[np.ndarray] = []
        basis_b: list[np.ndarray] = []

        def try_extend_basis(va_cand: np.ndarray, vb_cand: np.ndarray) -> bool:
            if not basis_a:
                if np.linalg.norm(va_cand) > 1e-9:
                    basis_a.append(va_cand)
                    basis_b.append(vb_cand)
                    return True
                return False
            q_a, _ = np.linalg.qr(np.column_stack(basis_a))
            resid = va_cand - q_a @ (q_a.T @ va_cand)
            if float(np.linalg.norm(resid)) > 1e-8 and len(basis_a) < d:
                basis_a.append(va_cand)
                basis_b.append(vb_cand)
                return True
            return False

        for va, vb in zip(vecs_a, vecs_b):
            try_extend_basis(va, vb)

        idx_scan = 0
        while idx_scan < len(basis_a) and len(basis_a) < d:
            va_cur = basis_a[idx_scan]
            vb_cur = basis_b[idx_scan]
            idx_scan += 1
            for ha, hb in zip(hols_a, hols_b):
                vecs_a.append(ha @ va_cur)
                vecs_b.append(hb @ vb_cur)
                try_extend_basis(ha @ va_cur, hb @ vb_cur)
                vecs_a.append(ha.T @ va_cur)
                vecs_b.append(hb.T @ vb_cur)
                try_extend_basis(ha.T @ va_cur, hb.T @ vb_cur)

        mat_a = np.stack(vecs_a, axis=0)
        mat_b = np.stack(vecs_b, axis=0)
        g_diff = float(np.max(np.abs(mat_a @ mat_a.T - mat_b @ mat_b.T)))
        max_gram_diff = max(max_gram_diff, g_diff)
        if g_diff > tol:
            return EquivalenceVerdict(
                False, True, "inequivalent", "pulled_back_gram_mismatch", max_edge_inner_diff, max_gram_diff
            ).to_dict()

        r_dim = len(basis_a)
        if r_dim == d:
            # Q_root is uniquely determined on all of R^d by Q_root @ B_A = B_B!
            b_mat_a = np.column_stack(basis_a)
            b_mat_b = np.column_stack(basis_b)
            q_root = b_mat_b @ np.linalg.inv(b_mat_a)
        else:
            # Orthonormal bases of W_A, W_B and their complements W_A^perp, W_B^perp
            if r_dim > 0:
                u_wa, _ = np.linalg.qr(np.column_stack(basis_a), mode="complete")
                # Build matching orthonormal basis on W_B via Gram-Schmidt with IDENTICAL R factor!
                b_mat_a = np.column_stack(basis_a)
                b_mat_b = np.column_stack(basis_b)
                q_red_a, r_fac_a = np.linalg.qr(b_mat_a, mode="reduced")
                q_red_b = b_mat_b @ np.linalg.inv(r_fac_a)
                # Complete q_red_b to an orthonormal basis of R^d
                u_wb_full, _ = np.linalg.qr(
                    np.hstack([q_red_b, np.eye(d)]), mode="reduced"
                )
                # Extract d - r_dim columns orthogonal to q_red_b
                perp_proj_b = np.eye(d) - q_red_b @ q_red_b.T
                u_perp_b, s_pb, _ = np.linalg.svd(perp_proj_b)
                wa_basis = q_red_a
                wb_basis = q_red_b
                wa_perp = u_wa[:, r_dim:]
                wb_perp = u_perp_b[:, : (d - r_dim)]
            else:
                wa_basis = np.zeros((d, 0))
                wb_basis = np.zeros((d, 0))
                wa_perp = np.eye(d)
                wb_perp = np.eye(d)

            ha_perp = [wa_perp.T @ ha @ wa_perp for ha in hols_a]
            hb_perp = [wb_perp.T @ hb @ wb_perp for hb in hols_b]
            st_comp, x_perp, tr_diff = _find_orthogonal_intertwiner_on_complement(
                ha_perp, hb_perp, dim_complement=(d - r_dim), tol=tol
            )
            max_word_tr_diff = max(max_word_tr_diff, tr_diff)

            if st_comp.startswith("inequivalent"):
                return EquivalenceVerdict(
                    False,
                    True,
                    "inequivalent",
                    f"complement_{st_comp}",
                    max_edge_inner_diff,
                    max_gram_diff,
                    max_word_tr_diff,
                ).to_dict()
            if st_comp != "equivalent_witness_found" or x_perp is None:
                return EquivalenceVerdict(
                    False,
                    False,
                    st_comp,
                    "ambiguous_unobserved_complement_not_certified",
                    max_edge_inner_diff,
                    max_gram_diff,
                    max_word_tr_diff,
                ).to_dict()

            q_root = (wb_basis @ wa_basis.T) + (wb_perp @ x_perp @ wa_perp.T)

        # Propagate Q_root to every vertex v in this component:
        # Since pulled-back mode is T_{root <- v} m_a[v] and Q_root (T_{root <- v} m_a[v]) = T'__{root <- v} m_b[v],
        # we have m_b[v] = (T_b[v]^T Q_root T_a[v]) m_a[v], i.e. Q_v = T_b[v]^T Q_root T_a[v]!
        for v in comp_verts:
            witness_frames[v] = tree_b[v].T @ q_root @ tree_a[v]

    # Final independent direct verification of the constructed site frames {Q_v} across the entire state!
    max_rec_err = 0.0
    for v in state_a.vertices:
        qv = witness_frames[v]
        max_rec_err = max(max_rec_err, float(np.max(np.abs(qv.T @ qv - np.eye(d)))))
        max_rec_err = max(max_rec_err, float(np.max(np.abs(qv @ state_a.mode(v) - state_b.mode(v)))))
        if include_memory and state_a.has_memory(v):
            ha_anc = state_a.memory_record(v).anchor
            hb_anc = state_b.memory_record(v).anchor
            max_rec_err = max(max_rec_err, float(np.max(np.abs(qv @ ha_anc - hb_anc))))

    for cid in state_a.constraint_ids:
        ca = state_a.constraint(cid)
        cb = state_b.constraint(cid)
        qu = witness_frames[ca.u]
        qv = witness_frames[ca.v]
        max_rec_err = max(max_rec_err, float(np.max(np.abs(qv @ ca.u_to_v @ qu.T - cb.u_to_v))))

    if max_rec_err > tol:
        return EquivalenceVerdict(
            False,
            True,
            "inequivalent",
            "constructed_frame_witness_failed_global_verification",
            max_edge_inner_diff,
            max_gram_diff,
            max_word_tr_diff,
            max_rec_err,
        ).to_dict()

    return EquivalenceVerdict(
        True,
        True,
        "certified_equivalent",
        "constructive_local_frame_witness_verified",
        max_edge_inner_diff,
        max_gram_diff,
        max_word_tr_diff,
        max_rec_err,
    ).to_dict()
