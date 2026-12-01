"""
Standalone geometry-agnostic relational state representation (Section 5.1).

Represents finite relational neighborhoods with arbitrary vertex IDs, variable degrees
(including isolated degree-0 nodes), unit-norm directional modes in R^d (computational
frame coordinates only), reciprocal orthogonal transports U_{vu} = U_{uv}^T in O(d)
(including fast binary central-sign specialization U_{vu} = (-1)^{a_e} I_d), and optional
explicit vertex memory anchors H_v with external weight gamma_v.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import sys
sys.dont_write_bytecode = True
from typing import Any, Hashable, Mapping

import numpy as np

VertexId = Hashable
ConstraintId = Hashable


def normalize_unit_vector(vec: np.ndarray, norm_eps: float = 1e-12) -> np.ndarray:
    """Return a float64 unit-norm 1D vector, raising ValueError if degenerate."""
    arr = np.asarray(vec, dtype=np.float64).reshape(-1)
    if arr.ndim != 1 or arr.size < 2:
        raise ValueError(f"Mode vector must be 1D with dim >= 2; got shape {arr.shape}.")
    if not np.all(np.isfinite(arr)):
        raise ValueError("Non-finite entries encountered in directional vector.")
    nrm = float(np.linalg.norm(arr))
    if nrm <= norm_eps:
        raise ValueError(f"Cannot normalize near-zero vector (norm={nrm:.3e} <= {norm_eps:.3e}).")
    # Preserve exact bit-identity if vector is already normalized within 2 ULPs
    out = arr.copy() if abs(nrm - 1.0) <= 4.5e-16 else (arr / nrm)
    out.flags.writeable = False
    return out


def validate_orthogonal_matrix(
    mat: np.ndarray,
    dim: int,
    ortho_tol: float = 1e-10,
) -> np.ndarray:
    """Validate that mat is a finite d x d orthogonal matrix (U^T U = I_d)."""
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
                f"Upstream LCO contract bounds gamma in [0, 1]; got {g}. "
                "Pass strict_upstream_bounds=False only for explicit coarse-graining surrogates."
            )
        object.__setattr__(self, "anchor", h)
        object.__setattr__(self, "gamma", g)
        object.__setattr__(self, "provenance", str(provenance))


@dataclass(frozen=True)
class RelationalConstraint:
    """
    Undirected reciprocal relational constraint between distinct vertices u and v.

    Convention:
      - `u` and `v` store the declared endpoint ordering of constraint `cid`.
      - `u_to_v` stores the orthogonal map U_{vu} transporting `m_u` into `v`'s frame:
            r_{v <- u} = U_{vu} m_u,   ell_{vu} = 1 - <m_v, U_{vu} m_u>.
      - Reciprocity implies U_{uv} = U_{vu}^T, so:
            <m_u, U_{uv} m_v> = <m_u, U_{vu}^T m_v> = <U_{vu} m_u, m_v> = <m_v, U_{vu} m_u>.
      - When the transport is a central sign U_{vu} = (-1)^a I_d (a in {0, 1}),
        `central_sign_bit` records `a` (`0` for +I, `1` for -I), else `None`.
    """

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
        """Transport a vector from the opposite endpoint's frame into `target`'s frame."""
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
        """Return U_{target <- other}."""
        if target == self.v:
            return self.u_to_v
        if target == self.u:
            return self.u_to_v.T
        raise KeyError(f"Vertex {target!r} is not an endpoint of constraint {self.cid!r}.")


class RelationalState:
    """
    Minimal geometry-agnostic relational state for LCO evaluation.

    Contains ZERO spatial coordinates, polytopes, simplex tables, or global metrics.
    """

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
        self._modes: dict[VertexId, np.ndarray] = {}
        for vid in self._vertices:
            vec = normalize_unit_vector(modes[vid], norm_eps=self.norm_eps)
            if vec.shape[0] != self.mode_dim:
                raise ValueError(
                    f"Mode for vertex {vid!r} has dim {vec.shape[0]} != mode_dim {self.mode_dim}."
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

        self._incident_frozen: dict[VertexId, tuple[ConstraintId, ...]] = {
            vid: tuple(cids) for vid, cids in self._incident.items()
        }

        self._memory: dict[VertexId, MemoryRecord] = {}
        if memory is not None:
            for vid, rec in memory.items():
                if vid not in self._modes:
                    raise ValueError(f"MemoryRecord provided for unknown vertex {vid!r}.")
                if rec.anchor.shape[0] != self.mode_dim:
                    raise ValueError(
                        f"Memory anchor at {vid!r} has dim {rec.anchor.shape[0]} != {self.mode_dim}."
                    )
                if self.strict_upstream_gamma_bounds and rec.gamma > 1.0 + 1e-12:
                    raise ValueError(
                        f"Memory gamma={rec.gamma} at {vid!r} exceeds [0,1] while strict_upstream_gamma_bounds=True."
                    )
                self._memory[vid] = rec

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
            modes={vid: self._modes[vid].copy() for vid in self._vertices},
            constraints=list(self._constraints.values()),
            memory=dict(self._memory),
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            norm_eps=self.norm_eps,
        )

    def with_updates(
        self,
        mode_updates: Mapping[VertexId, np.ndarray] | None = None,
        transport_updates: Mapping[ConstraintId, np.ndarray | int] | None = None,
        memory_updates: Mapping[VertexId, MemoryRecord | None] | None = None,
    ) -> "RelationalState":
        """Return a new RelationalState applying the specified updates atomically."""
        new_modes = {vid: self._modes[vid] for vid in self._vertices}
        if mode_updates:
            for vid, m_vec in mode_updates.items():
                if vid not in new_modes:
                    raise KeyError(f"Unknown vertex {vid!r} in mode_updates.")
                new_modes[vid] = normalize_unit_vector(m_vec, norm_eps=self.norm_eps)

        new_constraints = dict(self._constraints)
        if transport_updates:
            for cid, upd in transport_updates.items():
                if cid not in new_constraints:
                    raise KeyError(f"Unknown constraint {cid!r} in transport_updates.")
                old_c = new_constraints[cid]
                if isinstance(upd, RelationalConstraint):
                    if (upd.u, upd.v) != (old_c.u, old_c.v):
                        raise ValueError(f"Constraint endpoint mismatch in transport_updates for {cid!r}.")
                    new_c = upd
                elif isinstance(upd, (int, np.integer)):
                    new_c = RelationalConstraint(
                        cid=cid,
                        u=old_c.u,
                        v=old_c.v,
                        dim=self.mode_dim,
                        sign_bit=int(upd),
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
                if vid not in new_modes:
                    raise KeyError(f"Unknown vertex {vid!r} in memory_updates.")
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
        transport_updates: Mapping[ConstraintId, np.ndarray | int] | None = None,
        memory_updates: Mapping[VertexId, MemoryRecord | None] | None = None,
    ) -> None:
        """
        Validate all updates on temporary structures first; commit in-place only if
        every update is admissible (guaranteeing zero partial mutation on failure).
        """
        validated = self.with_updates(
            mode_updates=mode_updates,
            transport_updates=transport_updates,
            memory_updates=memory_updates,
        )
        self._modes = validated._modes
        self._constraints = validated._constraints
        self._memory = validated._memory

    def apply_local_frame_transformation(
        self,
        vertex_frames: Mapping[VertexId, np.ndarray],
        transform_anchors: bool = True,
    ) -> "RelationalState":
        """
        Apply local orthogonal frame changes Q_v in O(d) to selected vertices:
            m'_v = Q_v m_v,
            H'_v = Q_v H_v   (if transform_anchors=True),
            U'_{vu} = Q_v U_{vu} Q_u^T.
        """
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
        """Return an isomorphic copy under arbitrary bijective vertex/constraint relabeling & reordering."""
        if set(vertex_map.keys()) != set(self._vertices):
            raise ValueError("vertex_map keys must match current vertex set.")
        mapped_v = [vertex_map[v] for v in self._vertices]
        if len(set(mapped_v)) != len(self._vertices):
            raise ValueError("vertex_map must be bijective.")

        cmap = {cid: cid for cid in self._constraints} if constraint_map is None else dict(constraint_map)
        if set(cmap.keys()) != set(self._constraints.keys()):
            raise ValueError("constraint_map keys must match current constraint IDs.")
        if len(set(cmap.values())) != len(self._constraints):
            raise ValueError("constraint_map must be bijective.")

        inv_v = {vertex_map[v]: v for v in self._vertices}
        v_seq = list(vertex_order) if vertex_order is not None else mapped_v
        if set(v_seq) != set(mapped_v):
            raise ValueError("vertex_order must be a permutation of mapped vertices.")

        new_modes = {nv: self._modes[inv_v[nv]].copy() for nv in v_seq}
        new_c_by_id: dict[ConstraintId, RelationalConstraint] = {}
        for cid, c in self._constraints.items():
            ncid = cmap[cid]
            new_c_by_id[ncid] = RelationalConstraint(
                cid=ncid,
                u=vertex_map[c.u],
                v=vertex_map[c.v],
                dim=self.mode_dim,
                u_to_v=c.u_to_v,
            )
        c_seq = list(constraint_order) if constraint_order is not None else [cmap[cid] for cid in self._constraints]
        new_mem = {
            vertex_map[vid]: rec for vid, rec in self._memory.items()
        }
        return RelationalState(
            mode_dim=self.mode_dim,
            modes=new_modes,
            constraints=[new_c_by_id[ncid] for ncid in c_seq],
            memory=new_mem,
            strict_upstream_gamma_bounds=self.strict_upstream_gamma_bounds,
            norm_eps=self.norm_eps,
        )

    def canonical_sha256(self) -> str:
        """Deterministic SHA-256 digest of the complete state (for non-mutation & replay checks)."""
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


def check_representational_equivalence(
    state_a: RelationalState,
    state_b: RelationalState,
    include_memory: bool = True,
    tol: float = 1e-10,
) -> dict[str, Any]:
    """
    Test whether two states on the same labeled graph are representationally equivalent
    under a local orthogonal frame transformation {Q_v in O(d)}_{v in V}:
      m_b[v] = Q_v m_a[v],  U_b[vu] = Q_v U_a[vu] Q_u^T,  H_b[v] = Q_v H_a[v].

    Wait: notice that a single unit vector pair (m_a[v], m_b[v]) determines Q_v only up to
    Stab_{O(d)}(m_a[v]) ~= O(d-1), whereas U_b[vu] = Q_v U_a[vu] Q_u^T propagates Q_u -> Q_v
    uniquely along every connected component!
      Specifically, if U_b[vu] = Q_v U_a[vu] Q_u^T and U_a, U_b in O(d), then:
        Q_v = U_b[vu] Q_u U_a[vu]^T  is ONLY constrained on subspaces spanned by transported
        modes unless transport holonomies themselves match!
      More directly: two states (m, U, H) and (m', U', H') are related by SOME local O(d)
      gauge transformation {Q_v in O(d)} on each connected component iff:
        1. All inner products between vectors transported along tree paths from a root r
           to every vertex (and around every fundamental cycle!) have identical Gram matrices!
        Let's construct the exact invariant test via spanning-tree gauge fixing!
    """
    if state_a.mode_dim != state_b.mode_dim:
        return {"equivalent": False, "reason": "mode_dim_mismatch"}
    if set(state_a.vertices) != set(state_b.vertices):
        return {"equivalent": False, "reason": "vertex_set_mismatch"}
    if set(state_a.constraint_ids) != set(state_b.constraint_ids):
        return {"equivalent": False, "reason": "constraint_set_mismatch"}

    d = state_a.mode_dim
    visited: set[VertexId] = set()
    max_edge_inner_diff = 0.0
    max_gram_diff = 0.0
    max_holonomy_diff = 0.0

    for cid in state_a.constraint_ids:
        ca = state_a.constraint(cid)
        cb = state_b.constraint(cid)
        if (ca.u, ca.v) != (cb.u, cb.v):
            return {"equivalent": False, "reason": f"endpoint_mismatch_on_{cid!r}"}
        ip_a = float(np.dot(state_a.mode(ca.v), ca.transport_into(ca.v, state_a.mode(ca.u))))
        ip_b = float(np.dot(state_b.mode(cb.v), cb.transport_into(cb.v, state_b.mode(cb.u))))
        max_edge_inner_diff = max(max_edge_inner_diff, abs(ip_a - ip_b))

    # Trivialize both states along the same spanning forest into component root frames.
    # In root r's frame, gauge transformations act ONLY by a single Q_r in O(d) per component!
    # Two finite vector/operator families {v_k}, {H_l} in R^d are related by a single Q_r in O(d)
    # (which also conjugates every fundamental-cycle holonomy C'_e = Q_r C_e Q_r^T)!
    # In particular, all pairwise inner products (Gram matrix of pulled-back modes, anchors,
    # and cycle-transported vectors) must be identical!
    for root in state_a.vertices:
        if root in visited:
            continue
        # BFS spanning tree
        tree_a: dict[VertexId, np.ndarray] = {root: np.eye(d)}  # T_{root <- v}
        tree_b: dict[VertexId, np.ndarray] = {root: np.eye(d)}
        tree_cids: set[ConstraintId] = set()
        queue = [root]
        visited.add(root)
        comp_verts = []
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
                    # U_{curr <- nbr} maps nbr frame to curr frame; T_{root <- curr} maps curr to root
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
                    return {"equivalent": False, "reason": f"memory_presence_mismatch_at_{v!r}"}
                if ma is not None and mb is not None:
                    if abs(ma.gamma - mb.gamma) > tol:
                        return {"equivalent": False, "reason": f"memory_gamma_mismatch_at_{v!r}"}
                    vecs_a.append(tree_a[v] @ ma.anchor)
                    vecs_b.append(tree_b[v] @ mb.anchor)

        # Check non-tree cycle holonomies in root frame: C_e = T_{root<-v} U_{vu} T_{root<-u}^T
        # Under Q_root in O(d), C'_e = Q_root C_e Q_root^T. Include C_e applied to basis/pulled vectors
        # and verify orthogonal conjugacy via Procrustes / SVD when vectors span or via Gram matrix!
        base_vecs_a = list(vecs_a)
        base_vecs_b = list(vecs_b)
        hols_a: list[np.ndarray] = []
        hols_b: list[np.ndarray] = []
        for v in comp_verts:
            for cid in state_a.incident_constraint_ids(v):
                if cid in tree_cids:
                    continue
                ca = state_a.constraint(cid)
                if ca.u != v:
                    continue
                cb = state_b.constraint(cid)
                ca_hol = tree_a[ca.v] @ ca.u_to_v @ tree_a[ca.u].T
                cb_hol = tree_b[cb.v] @ cb.u_to_v @ tree_b[cb.u].T
                hols_a.append(ca_hol)
                hols_b.append(cb_hol)
                for va, vb in zip(base_vecs_a, base_vecs_b):
                    vecs_a.append(ca_hol @ va)
                    vecs_b.append(cb_hol @ vb)

        mat_a = np.stack(vecs_a, axis=0)  # (M, d)
        mat_b = np.stack(vecs_b, axis=0)  # (M, d)
        gram_a = mat_a @ mat_a.T
        gram_b = mat_b @ mat_b.T
        g_diff = float(np.max(np.abs(gram_a - gram_b)))
        max_gram_diff = max(max_gram_diff, g_diff)
        if g_diff > tol:
            return {
                "equivalent": False,
                "reason": "pulled_back_gram_mismatch",
                "max_edge_inner_diff": max_edge_inner_diff,
                "max_gram_diff": max_gram_diff,
            }

        # Check cycle holonomy invariants (trace, determinant, and complex eigenvalue magnitudes/real parts)
        for ha, hb in zip(hols_a, hols_b):
            det_diff = abs(float(np.linalg.det(ha)) - float(np.linalg.det(hb)))
            tr_diff = abs(float(np.trace(ha)) - float(np.trace(hb)))
            eva = sorted((round(float(z.real), 10), round(float(abs(z.imag)), 10)) for z in np.linalg.eigvals(ha))
            evb = sorted((round(float(z.real), 10), round(float(abs(z.imag)), 10)) for z in np.linalg.eigvals(hb))
            spec_diff = max(
                max(abs(a0 - b0), abs(a1 - b1)) for (a0, a1), (b0, b1) in zip(eva, evb)
            )
            h_diff = max(det_diff, tr_diff, spec_diff)
            max_holonomy_diff = max(max_holonomy_diff, h_diff)
            if h_diff > 1e-7:
                return {
                    "equivalent": False,
                    "reason": "cycle_holonomy_spectrum_mismatch",
                    "max_edge_inner_diff": max_edge_inner_diff,
                    "max_gram_diff": max_gram_diff,
                    "max_holonomy_diff": max_holonomy_diff,
                }

    return {
        "equivalent": True,
        "reason": "local_frame_gauge_equivalent",
        "max_edge_inner_diff": max_edge_inner_diff,
        "max_gram_diff": max_gram_diff,
        "max_holonomy_diff": max_holonomy_diff,
    }
