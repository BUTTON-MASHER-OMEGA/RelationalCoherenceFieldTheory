"""
Event-anatomy, neighborhood, and frozen-proposal evaluator (`lco_p3_core/evaluator.py`).

Exposes complete per-vertex local score breakdown vectors (`VertexScoreDeltaRecord`),
explicit participation sets (`initiating_vertices`, `declared_participants`,
`natural_participants`, `affected_neighborhood_vertices`, `score_changed_vertices`),
read/write footprints, single-counted `B/R/Delta L`, and full pre-commit validation
including `RelationalConstraint.cid == key` verification.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
import sys
sys.dont_write_bytecode = True
from typing import Any, Mapping

import numpy as np

from .state import (
    ConstraintId,
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
    VertexId,
    check_representational_equivalence,
    normalize_unit_vector,
)


class MismatchPrimitive(ABC):
    @property
    @abstractmethod
    def name(self) -> str:
        pass

    @abstractmethod
    def directional_mismatch(self, vec_a: np.ndarray, vec_b: np.ndarray) -> float:
        pass

    def evaluate_constraint(
        self,
        constraint: RelationalConstraint,
        mode_u: np.ndarray,
        mode_v: np.ndarray,
    ) -> float:
        transported_u = constraint.transport_into(constraint.v, mode_u)
        return self.directional_mismatch(mode_v, transported_u)


class DotProductMismatch(MismatchPrimitive):
    """Canonical upstream LCO mismatch: ell(a, b) = 1 - a . b."""

    @property
    def name(self) -> str:
        return "dot_product_affine_1_minus_cos"

    def directional_mismatch(self, vec_a: np.ndarray, vec_b: np.ndarray) -> float:
        dot = float(np.dot(vec_a, vec_b))
        if dot > 1.0 and dot < 1.0 + 1e-12:
            dot = 1.0
        elif dot < -1.0 and dot > -1.0 - 1e-12:
            dot = -1.0
        return 1.0 - dot


def evaluate_memory_mismatch(
    mode_v: np.ndarray,
    memory_rec: MemoryRecord | None,
    mismatch_primitive: MismatchPrimitive | None = None,
) -> tuple[float, float]:
    if memory_rec is None:
        return 0.0, 0.0
    prim = mismatch_primitive if mismatch_primitive is not None else DotProductMismatch()
    raw = prim.directional_mismatch(mode_v, memory_rec.anchor)
    return float(memory_rec.gamma * raw), float(raw)


def classify_transition_category(B: float, R: float, tol: float = 1e-10) -> str:
    if B <= tol and R <= tol:
        return "neutral"
    if R <= tol:
        return "pure_resolution"
    if B <= tol:
        return "generation_without_benefit"
    if abs(B - R) <= tol:
        return "balanced_redistribution"
    return "net_resolution" if B > R else "generation_with_benefit"


@dataclass(frozen=True)
class NeighborhoodEvaluation:
    vertex: VertexId
    constraint_ids: tuple[ConstraintId, ...]
    neighbors: tuple[VertexId, ...]
    individual_mismatches: dict[ConstraintId, float]

    constraint_count: int
    has_resolved_relations: bool
    total_relational_mismatch: float
    transported_resultant: np.ndarray
    resultant_norm: float
    analytical_resultant_mismatch: float

    mean_relational_mismatch: float
    relational_dispersion: float
    relational_concentration: float
    pure_relational_score: float

    has_explicit_memory: bool
    gamma: float
    raw_anchor_mismatch: float
    memory_mismatch: float
    total_mismatch_with_memory: float

    combined_term_count: int
    combined_mean_mismatch: float
    combined_dispersion: float
    phase_b1_lco_score: float


class NeighborhoodEvaluator:
    def __init__(self, mismatch_primitive: MismatchPrimitive | None = None):
        self.mismatch_primitive: MismatchPrimitive = (
            mismatch_primitive if mismatch_primitive is not None else DotProductMismatch()
        )

    def evaluate_vertex(
        self,
        state: RelationalState,
        vid: VertexId,
        mode_override: np.ndarray | None = None,
        neighbor_mode_overrides: Mapping[VertexId, np.ndarray] | None = None,
        transport_overrides: Mapping[ConstraintId, RelationalConstraint] | None = None,
        memory_override: MemoryRecord | None = None,
        ignore_state_memory: bool = False,
    ) -> NeighborhoodEvaluation:
        m_v = (
            normalize_unit_vector(mode_override, norm_eps=state.norm_eps)
            if mode_override is not None
            else state.mode(vid)
        )
        cids = state.incident_constraint_ids(vid)
        k = len(cids)
        d = state.mode_dim

        indiv: dict[ConstraintId, float] = {}
        nbrs: list[VertexId] = []
        r_vec = np.zeros(d, dtype=np.float64)
        ell_list = np.empty(k, dtype=np.float64)

        for idx, cid in enumerate(cids):
            c = transport_overrides[cid] if (transport_overrides and cid in transport_overrides) else state.constraint(cid)
            u_other = c.other_endpoint(vid)
            nbrs.append(u_other)
            m_u = (
                normalize_unit_vector(neighbor_mode_overrides[u_other], norm_eps=state.norm_eps)
                if (neighbor_mode_overrides and u_other in neighbor_mode_overrides)
                else state.mode(u_other)
            )
            transported_u = c.transport_into(vid, m_u)
            r_vec += transported_u
            ell_e = self.mismatch_primitive.directional_mismatch(m_v, transported_u)
            indiv[cid] = ell_e
            ell_list[idx] = ell_e

        r_norm = float(np.linalg.norm(r_vec))
        r_vec_ro = r_vec.copy()
        r_vec_ro.flags.writeable = False

        total_rel = float(np.sum(ell_list)) if k > 0 else 0.0
        analytic_rel = float(k - float(np.dot(m_v, r_vec))) if k > 0 else 0.0

        if k > 0:
            mean_rel = total_rel / k
            diff_rel = ell_list - mean_rel
            disp_rel = float(np.mean(diff_rel * diff_rel))
            conc_rel = r_norm / k
        else:
            mean_rel = 0.0
            disp_rel = 0.0
            conc_rel = 0.0

        pure_rel_score = mean_rel + disp_rel

        if ignore_state_memory:
            mem_rec = None
        elif memory_override is not None:
            mem_rec = memory_override
        else:
            mem_rec = state.memory_record(vid)

        has_mem = mem_rec is not None
        gamma = float(mem_rec.gamma) if mem_rec is not None else 0.0
        ell_mem, raw_mem = evaluate_memory_mismatch(m_v, mem_rec, self.mismatch_primitive)

        comb_terms = np.empty(k + 1, dtype=np.float64)
        if k > 0:
            comb_terms[:k] = ell_list
        comb_terms[k] = ell_mem
        comb_mean = float(np.mean(comb_terms))
        diff_comb = comb_terms - comb_mean
        comb_disp = float(np.mean(diff_comb * diff_comb))
        b1_score = comb_mean + comb_disp

        return NeighborhoodEvaluation(
            vertex=vid,
            constraint_ids=cids,
            neighbors=tuple(nbrs),
            individual_mismatches=indiv,
            constraint_count=k,
            has_resolved_relations=(k > 0),
            total_relational_mismatch=total_rel,
            transported_resultant=r_vec_ro,
            resultant_norm=r_norm,
            analytical_resultant_mismatch=analytic_rel,
            mean_relational_mismatch=mean_rel,
            relational_dispersion=disp_rel,
            relational_concentration=conc_rel,
            pure_relational_score=pure_rel_score,
            has_explicit_memory=has_mem,
            gamma=gamma,
            raw_anchor_mismatch=raw_mem,
            memory_mismatch=ell_mem,
            total_mismatch_with_memory=total_rel + ell_mem,
            combined_term_count=k + 1,
            combined_mean_mismatch=comb_mean,
            combined_dispersion=comb_disp,
            phase_b1_lco_score=b1_score,
        )


@dataclass(frozen=True)
class ProposedEvent:
    """
    Frozen candidate relational event with explicit initiating and declared participant metadata.
    """

    event_family: str
    initiating_vertices: tuple[VertexId, ...] = ()
    initiating_constraints: tuple[ConstraintId, ...] = ()
    declared_participants: tuple[VertexId, ...] = ()
    mode_updates: Mapping[VertexId, np.ndarray | list[float]] = None  # type: ignore[assignment]
    transport_updates: Mapping[ConstraintId, np.ndarray | int | RelationalConstraint] = None  # type: ignore[assignment]
    memory_updates: Mapping[VertexId, MemoryRecord | None] = None  # type: ignore[assignment]
    label: str = ""

    def __post_init__(self) -> None:
        object.__setattr__(self, "initiating_vertices", tuple(self.initiating_vertices or ()))
        object.__setattr__(self, "initiating_constraints", tuple(self.initiating_constraints or ()))
        object.__setattr__(self, "declared_participants", tuple(self.declared_participants or ()))
        object.__setattr__(self, "mode_updates", dict(self.mode_updates or {}))
        object.__setattr__(self, "transport_updates", dict(self.transport_updates or {}))
        object.__setattr__(self, "memory_updates", dict(self.memory_updates or {}))


@dataclass(frozen=True)
class ConstraintDeltaRecord:
    cid: ConstraintId
    u: VertexId
    v: VertexId
    before_mismatch: float
    after_mismatch: float
    delta_mismatch: float


@dataclass(frozen=True)
class VertexScoreDeltaRecord:
    """Complete per-vertex breakdown of relational, memory, dispersion, and combined deltas."""

    vertex: VertexId
    degree: int
    rel_mean_before: float
    rel_mean_after: float
    rel_mean_delta: float
    rel_disp_before: float
    rel_disp_after: float
    rel_disp_delta: float
    pure_rel_score_before: float
    pure_rel_score_after: float
    pure_rel_score_delta: float
    memory_before: float
    memory_after: float
    memory_delta: float
    comb_mean_before: float
    comb_mean_after: float
    comb_mean_delta: float
    comb_disp_before: float
    comb_disp_after: float
    comb_disp_delta: float
    b1_score_before: float
    b1_score_after: float
    b1_score_delta: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "vertex": self.vertex,
            "degree": self.degree,
            "rel_mean_before": self.rel_mean_before,
            "rel_mean_after": self.rel_mean_after,
            "rel_mean_delta": self.rel_mean_delta,
            "rel_disp_before": self.rel_disp_before,
            "rel_disp_after": self.rel_disp_after,
            "rel_disp_delta": self.rel_disp_delta,
            "pure_rel_score_before": self.pure_rel_score_before,
            "pure_rel_score_after": self.pure_rel_score_after,
            "pure_rel_score_delta": self.pure_rel_score_delta,
            "memory_before": self.memory_before,
            "memory_after": self.memory_after,
            "memory_delta": self.memory_delta,
            "comb_mean_before": self.comb_mean_before,
            "comb_mean_after": self.comb_mean_after,
            "comb_mean_delta": self.comb_mean_delta,
            "comb_disp_before": self.comb_disp_before,
            "comb_disp_after": self.comb_disp_after,
            "comb_disp_delta": self.comb_disp_delta,
            "b1_score_before": self.b1_score_before,
            "b1_score_after": self.b1_score_after,
            "b1_score_delta": self.b1_score_delta,
        }


@dataclass(frozen=True)
class ProposedEventEvaluation:
    proposal: ProposedEvent
    admissible: bool
    inadmissibility_reason: str | None

    # Participation & footprint sets (Section 4)
    initiating_vertices: tuple[VertexId, ...]
    initiating_constraints: tuple[ConstraintId, ...]
    declared_participants: tuple[VertexId, ...]
    natural_participants: tuple[VertexId, ...]
    has_non_natural_initiator_metadata: bool
    has_non_natural_participant_metadata: bool

    write_vertices: tuple[VertexId, ...]
    write_constraints: tuple[ConstraintId, ...]
    memory_write_vertices: tuple[VertexId, ...]
    affected_constraints: tuple[ConstraintId, ...]
    affected_neighborhood_vertices: tuple[VertexId, ...]
    score_changed_vertices: tuple[VertexId, ...]

    constraint_read_vertices: tuple[VertexId, ...]
    constraint_read_constraints: tuple[ConstraintId, ...]
    score_read_vertices: tuple[VertexId, ...]
    score_read_constraints: tuple[ConstraintId, ...]

    # Single-counted relational accounting
    constraint_deltas: dict[ConstraintId, ConstraintDeltaRecord]
    affected_constraint_count: int
    resolved_benefit_B: float
    resolved_generated_R: float
    net_resolved_mismatch_delta_L: float
    transition_category: str
    resolved_relational_before_total: float
    resolved_relational_after_total: float

    # Explicit memory accounting
    affected_memory_before_total: float
    affected_memory_after_total: float
    memory_benefit_B_mem: float
    memory_generated_R_mem: float
    net_memory_delta_L_mem: float
    affected_total_with_memory_before: float
    affected_total_with_memory_after: float
    net_total_with_memory_delta: float

    neighborhoods_before: dict[VertexId, NeighborhoodEvaluation]
    neighborhoods_after: dict[VertexId, NeighborhoodEvaluation]
    vertex_score_deltas: dict[VertexId, VertexScoreDeltaRecord]

    # Pre-aggregated reference totals
    initiating_phase_b1_score_before: float
    initiating_phase_b1_score_after: float
    initiating_phase_b1_score_delta: float
    affected_phase_b1_score_before: float
    affected_phase_b1_score_after: float
    affected_phase_b1_score_delta: float
    initiating_combined_mean_before: float
    initiating_combined_mean_after: float
    initiating_combined_mean_delta: float
    initiating_pure_rel_score_before: float
    initiating_pure_rel_score_after: float
    initiating_pure_rel_score_delta: float
    affected_pure_rel_score_before: float
    affected_pure_rel_score_after: float
    affected_pure_rel_score_delta: float

    preserves_all_constraint_mismatches: bool
    is_local_frame_gauge_equivalence: bool
    frame_equivalence_status: str


class ProposedEventEvaluator:
    def __init__(
        self,
        mismatch_primitive: MismatchPrimitive | None = None,
        check_gauge_equivalence: bool = False,
        verify_no_mutation_hash: bool = False,
        require_natural_participation: bool = False,
        participant_scope_only: bool = False,
    ):
        self.mismatch_primitive: MismatchPrimitive = (
            mismatch_primitive if mismatch_primitive is not None else DotProductMismatch()
        )
        self.neighborhood_evaluator = NeighborhoodEvaluator(self.mismatch_primitive)
        self.check_gauge_equivalence = bool(check_gauge_equivalence)
        self.verify_no_mutation_hash = bool(verify_no_mutation_hash)
        self.require_natural_participation = bool(require_natural_participation)
        self.participant_scope_only = bool(participant_scope_only)

    def _invalid(self, proposal: ProposedEvent, reason: str) -> ProposedEventEvaluation:
        return ProposedEventEvaluation(
            proposal=proposal,
            admissible=False,
            inadmissibility_reason=reason,
            initiating_vertices=(),
            initiating_constraints=(),
            declared_participants=(),
            natural_participants=(),
            has_non_natural_initiator_metadata=False,
            has_non_natural_participant_metadata=False,
            write_vertices=(),
            write_constraints=(),
            memory_write_vertices=(),
            affected_constraints=(),
            affected_neighborhood_vertices=(),
            score_changed_vertices=(),
            constraint_read_vertices=(),
            constraint_read_constraints=(),
            score_read_vertices=(),
            score_read_constraints=(),
            constraint_deltas={},
            affected_constraint_count=0,
            resolved_benefit_B=0.0,
            resolved_generated_R=0.0,
            net_resolved_mismatch_delta_L=0.0,
            transition_category="inadmissible",
            resolved_relational_before_total=0.0,
            resolved_relational_after_total=0.0,
            affected_memory_before_total=0.0,
            affected_memory_after_total=0.0,
            memory_benefit_B_mem=0.0,
            memory_generated_R_mem=0.0,
            net_memory_delta_L_mem=0.0,
            affected_total_with_memory_before=0.0,
            affected_total_with_memory_after=0.0,
            net_total_with_memory_delta=0.0,
            neighborhoods_before={},
            neighborhoods_after={},
            vertex_score_deltas={},
            initiating_phase_b1_score_before=0.0,
            initiating_phase_b1_score_after=0.0,
            initiating_phase_b1_score_delta=0.0,
            affected_phase_b1_score_before=0.0,
            affected_phase_b1_score_after=0.0,
            affected_phase_b1_score_delta=0.0,
            initiating_combined_mean_before=0.0,
            initiating_combined_mean_after=0.0,
            initiating_combined_mean_delta=0.0,
            initiating_pure_rel_score_before=0.0,
            initiating_pure_rel_score_after=0.0,
            initiating_pure_rel_score_delta=0.0,
            affected_pure_rel_score_before=0.0,
            affected_pure_rel_score_after=0.0,
            affected_pure_rel_score_delta=0.0,
            preserves_all_constraint_mismatches=False,
            is_local_frame_gauge_equivalence=False,
            frame_equivalence_status="inadmissible",
        )

    def evaluate(
        self,
        state: RelationalState,
        proposal: ProposedEvent,
        ignore_state_memory: bool = False,
    ) -> ProposedEventEvaluation:
        pre_hash = state.canonical_sha256() if self.verify_no_mutation_hash else None
        v_order = {vid: i for i, vid in enumerate(state.vertices)}
        c_order = {cid: i for i, cid in enumerate(state.constraint_ids)}

        # 1. Validate all metadata IDs before any indexing
        for iv in proposal.initiating_vertices:
            if not state.has_vertex(iv):
                return self._invalid(proposal, f"Unknown initiating vertex {iv!r}.")
        for pv in proposal.declared_participants:
            if not state.has_vertex(pv):
                return self._invalid(proposal, f"Unknown declared participant vertex {pv!r}.")
        for ic in proposal.initiating_constraints:
            if not state.has_constraint(ic):
                return self._invalid(proposal, f"Unknown initiating constraint {ic!r}.")

        # 2. Validate mode updates
        norm_modes_override: dict[VertexId, np.ndarray] = {}
        for vid, raw_vec in proposal.mode_updates.items():
            if not state.has_vertex(vid):
                return self._invalid(proposal, f"Unknown vertex {vid!r} in mode_updates.")
            try:
                u_vec = normalize_unit_vector(raw_vec, norm_eps=state.norm_eps)
            except Exception as exc:
                return self._invalid(proposal, f"Invalid mode at {vid!r}: {exc}")
            if u_vec.shape != (state.mode_dim,):
                return self._invalid(proposal, f"Mode dim mismatch at {vid!r}: {u_vec.shape} != {(state.mode_dim,)}.")
            norm_modes_override[vid] = u_vec

        # 3. Validate transport updates (including exact `upd.cid == cid` integrity check!)
        new_constraints_override: dict[ConstraintId, RelationalConstraint] = {}
        for cid, raw_t in proposal.transport_updates.items():
            if not state.has_constraint(cid):
                return self._invalid(proposal, f"Unknown constraint {cid!r} in transport_updates.")
            old_c = state.constraint(cid)
            try:
                if isinstance(raw_t, RelationalConstraint):
                    if raw_t.cid != cid:
                        return self._invalid(
                            proposal,
                            f"Constraint object cid {raw_t.cid!r} != mapping key {cid!r}.",
                        )
                    if (raw_t.u, raw_t.v) != (old_c.u, old_c.v):
                        return self._invalid(proposal, f"Endpoint mismatch on constraint {cid!r}.")
                    if raw_t.u_to_v.shape != (state.mode_dim, state.mode_dim):
                        return self._invalid(proposal, f"Transport dim mismatch on constraint {cid!r}.")
                    new_c = raw_t
                elif isinstance(raw_t, (int, np.integer)):
                    new_c = RelationalConstraint(cid=cid, u=old_c.u, v=old_c.v, dim=state.mode_dim, sign_bit=int(raw_t))
                else:
                    new_c = RelationalConstraint(
                        cid=cid, u=old_c.u, v=old_c.v, dim=state.mode_dim, u_to_v=np.asarray(raw_t, dtype=np.float64)
                    )
            except Exception as exc:
                return self._invalid(proposal, f"Invalid transport at {cid!r}: {exc}")
            new_constraints_override[cid] = new_c

        # 4. Validate memory updates
        mem_override_map: dict[VertexId, MemoryRecord | None] = {}
        for vid, mrec in proposal.memory_updates.items():
            try:
                state.validate_memory_record_for_state(vid, mrec)
            except Exception as exc:
                return self._invalid(proposal, f"Invalid memory update at {vid!r}: {exc}")
            mem_override_map[vid] = mrec

        write_verts = tuple(sorted(norm_modes_override.keys(), key=lambda x: v_order[x]))
        write_cids = tuple(sorted(new_constraints_override.keys(), key=lambda x: c_order[x]))
        mem_write_verts = tuple(sorted(mem_override_map.keys(), key=lambda x: v_order[x]))

        # Canonical natural participants derived strictly from proposed writes
        nat_set: set[VertexId] = set(write_verts) | set(mem_write_verts)
        for cid in write_cids:
            c = state.constraint(cid)
            nat_set.add(c.u)
            nat_set.add(c.v)
        natural_participants = tuple(sorted(nat_set, key=lambda x: v_order[x]))

        if proposal.initiating_vertices:
            init_verts = tuple(sorted(set(proposal.initiating_vertices), key=lambda x: v_order[x]))
        else:
            init_verts = natural_participants

        if proposal.declared_participants:
            decl_parts = tuple(sorted(set(proposal.declared_participants), key=lambda x: v_order[x]))
        else:
            decl_parts = natural_participants

        init_cids = (
            tuple(sorted(set(proposal.initiating_constraints), key=lambda x: c_order[x]))
            if proposal.initiating_constraints
            else write_cids
        )

        non_nat_init = (set(init_verts) != set(natural_participants))
        non_nat_part = (set(decl_parts) != set(natural_participants))
        if self.require_natural_participation and (
            not set(natural_participants).issubset(set(init_verts))
            or not set(natural_participants).issubset(set(decl_parts))
        ):
            return self._invalid(
                proposal,
                f"Natural participants {natural_participants} omitted from initiating/declared participant metadata.",
            )

        aff_cids_set: set[ConstraintId] = set(write_cids)
        for vid in write_verts:
            aff_cids_set.update(state.incident_constraint_ids(vid))
        aff_cids = tuple(sorted(aff_cids_set, key=lambda x: c_order[x]))

        aff_verts_set: set[VertexId] = set(write_verts) | set(mem_write_verts)
        for cid in aff_cids:
            c = state.constraint(cid)
            aff_verts_set.add(c.u)
            aff_verts_set.add(c.v)
        aff_verts = tuple(sorted(aff_verts_set, key=lambda x: v_order[x]))

        c_read_verts_set: set[VertexId] = set()
        for cid in aff_cids:
            c = state.constraint(cid)
            c_read_verts_set.add(c.u)
            c_read_verts_set.add(c.v)
        c_read_verts = tuple(sorted(c_read_verts_set, key=lambda x: v_order[x]))

        if self.participant_scope_only:
            eval_verts_set = set(natural_participants) | set(init_verts) | set(decl_parts)
        else:
            eval_verts_set = set(aff_verts) | set(init_verts) | set(decl_parts)
        eval_verts = tuple(sorted(eval_verts_set, key=lambda x: v_order[x]))

        s_read_cids_set: set[ConstraintId] = set()
        for vid in eval_verts:
            s_read_cids_set.update(state.incident_constraint_ids(vid))
        s_read_cids = tuple(sorted(s_read_cids_set, key=lambda x: c_order[x]))

        s_read_verts_set: set[VertexId] = set(eval_verts)
        for cid in s_read_cids:
            c = state.constraint(cid)
            s_read_verts_set.add(c.u)
            s_read_verts_set.add(c.v)
        s_read_verts = tuple(sorted(s_read_verts_set, key=lambda x: v_order[x]))

        c_deltas: dict[ConstraintId, ConstraintDeltaRecord] = {}
        b_sum = 0.0
        r_sum = 0.0
        bef_tot = 0.0
        aft_tot = 0.0
        max_abs_c_delta = 0.0

        for cid in aff_cids:
            c_bef = state.constraint(cid)
            c_aft = new_constraints_override.get(cid, c_bef)
            mu_bef = state.mode(c_bef.u)
            mv_bef = state.mode(c_bef.v)
            mu_aft = norm_modes_override.get(c_aft.u, mu_bef)
            mv_aft = norm_modes_override.get(c_aft.v, mv_bef)

            ell_bef = self.mismatch_primitive.evaluate_constraint(c_bef, mu_bef, mv_bef)
            ell_aft = self.mismatch_primitive.evaluate_constraint(c_aft, mu_aft, mv_aft)
            d_ell = ell_aft - ell_bef
            bef_tot += ell_bef
            aft_tot += ell_aft
            if d_ell < 0.0:
                b_sum += -d_ell
            elif d_ell > 0.0:
                r_sum += d_ell
            max_abs_c_delta = max(max_abs_c_delta, abs(d_ell))
            c_deltas[cid] = ConstraintDeltaRecord(cid, c_bef.u, c_bef.v, ell_bef, ell_aft, d_ell)

        delta_l = r_sum - b_sum
        cat = classify_transition_category(b_sum, r_sum)

        nbr_bef: dict[VertexId, NeighborhoodEvaluation] = {}
        nbr_aft: dict[VertexId, NeighborhoodEvaluation] = {}
        v_deltas: dict[VertexId, VertexScoreDeltaRecord] = {}
        score_changed_list: list[VertexId] = []

        for vid in eval_verts:
            nb0 = self.neighborhood_evaluator.evaluate_vertex(
                state, vid, ignore_state_memory=ignore_state_memory
            )
            use_mem_override = None
            ignore_mem_after = ignore_state_memory
            if not ignore_state_memory and vid in mem_override_map:
                if mem_override_map[vid] is None:
                    ignore_mem_after = True
                else:
                    use_mem_override = mem_override_map[vid]
            nb1 = self.neighborhood_evaluator.evaluate_vertex(
                state,
                vid,
                mode_override=norm_modes_override.get(vid, None),
                neighbor_mode_overrides=norm_modes_override,
                transport_overrides=new_constraints_override,
                memory_override=use_mem_override,
                ignore_state_memory=ignore_mem_after,
            )
            nbr_bef[vid] = nb0
            nbr_aft[vid] = nb1

            rec_v = VertexScoreDeltaRecord(
                vertex=vid,
                degree=nb0.constraint_count,
                rel_mean_before=nb0.mean_relational_mismatch,
                rel_mean_after=nb1.mean_relational_mismatch,
                rel_mean_delta=nb1.mean_relational_mismatch - nb0.mean_relational_mismatch,
                rel_disp_before=nb0.relational_dispersion,
                rel_disp_after=nb1.relational_dispersion,
                rel_disp_delta=nb1.relational_dispersion - nb0.relational_dispersion,
                pure_rel_score_before=nb0.pure_relational_score,
                pure_rel_score_after=nb1.pure_relational_score,
                pure_rel_score_delta=nb1.pure_relational_score - nb0.pure_relational_score,
                memory_before=nb0.memory_mismatch,
                memory_after=nb1.memory_mismatch,
                memory_delta=nb1.memory_mismatch - nb0.memory_mismatch,
                comb_mean_before=nb0.combined_mean_mismatch,
                comb_mean_after=nb1.combined_mean_mismatch,
                comb_mean_delta=nb1.combined_mean_mismatch - nb0.combined_mean_mismatch,
                comb_disp_before=nb0.combined_dispersion,
                comb_disp_after=nb1.combined_dispersion,
                comb_disp_delta=nb1.combined_dispersion - nb0.combined_dispersion,
                b1_score_before=nb0.phase_b1_lco_score,
                b1_score_after=nb1.phase_b1_lco_score,
                b1_score_delta=nb1.phase_b1_lco_score - nb0.phase_b1_lco_score,
            )
            v_deltas[vid] = rec_v
            if (
                abs(rec_v.b1_score_delta) > 1e-15
                or abs(rec_v.pure_rel_score_delta) > 1e-15
                or abs(rec_v.memory_delta) > 1e-15
            ):
                score_changed_list.append(vid)

        scored_aff = [v for v in aff_verts if v in nbr_bef]
        mem_bef_tot = sum(nbr_bef[vid].memory_mismatch for vid in scored_aff)
        mem_aft_tot = sum(nbr_aft[vid].memory_mismatch for vid in scored_aff)
        b_mem = sum(max(0.0, -(nbr_aft[v].memory_mismatch - nbr_bef[v].memory_mismatch)) for v in scored_aff)
        r_mem = sum(max(0.0, nbr_aft[v].memory_mismatch - nbr_bef[v].memory_mismatch) for v in scored_aff)
        delta_l_mem = r_mem - b_mem

        tot_with_mem_bef = bef_tot + mem_bef_tot
        tot_with_mem_aft = aft_tot + mem_aft_tot

        init_b1_bef = sum(nbr_bef[v].phase_b1_lco_score for v in init_verts)
        init_b1_aft = sum(nbr_aft[v].phase_b1_lco_score for v in init_verts)
        aff_b1_bef = sum(nbr_bef[v].phase_b1_lco_score for v in scored_aff)
        aff_b1_aft = sum(nbr_aft[v].phase_b1_lco_score for v in scored_aff)

        init_cmean_bef = sum(nbr_bef[v].combined_mean_mismatch for v in init_verts)
        init_cmean_aft = sum(nbr_aft[v].combined_mean_mismatch for v in init_verts)

        init_pr_bef = sum(nbr_bef[v].pure_relational_score for v in init_verts)
        init_pr_aft = sum(nbr_aft[v].pure_relational_score for v in init_verts)
        aff_pr_bef = sum(nbr_bef[v].pure_relational_score for v in scored_aff)
        aff_pr_aft = sum(nbr_aft[v].pure_relational_score for v in scored_aff)

        preserves_constraints = max_abs_c_delta <= 1e-11
        is_gauge_equiv = False
        eq_status = "not_checked"
        if self.check_gauge_equivalence:
            if preserves_constraints and (write_verts or write_cids or mem_write_verts):
                hyp_state = state.with_updates(
                    mode_updates=norm_modes_override,
                    transport_updates=new_constraints_override,
                    memory_updates=mem_override_map,
                )
                eq_res = check_representational_equivalence(
                    state, hyp_state, include_memory=(not ignore_state_memory), tol=1e-9
                )
                is_gauge_equiv = bool(eq_res["equivalent"])
                eq_status = str(eq_res["status"])
            elif not (write_verts or write_cids or mem_write_verts):
                is_gauge_equiv = True
                eq_status = "identity_noop"
            else:
                eq_status = "constraint_mismatch_changed"

        if pre_hash is not None and state.canonical_sha256() != pre_hash:
            raise RuntimeError("State was mutated during frozen proposal evaluation!")

        return ProposedEventEvaluation(
            proposal=proposal,
            admissible=True,
            inadmissibility_reason=None,
            initiating_vertices=init_verts,
            initiating_constraints=init_cids,
            declared_participants=decl_parts,
            natural_participants=natural_participants,
            has_non_natural_initiator_metadata=non_nat_init,
            has_non_natural_participant_metadata=non_nat_part,
            write_vertices=write_verts,
            write_constraints=write_cids,
            memory_write_vertices=mem_write_verts,
            affected_constraints=aff_cids,
            affected_neighborhood_vertices=aff_verts,
            score_changed_vertices=tuple(score_changed_list),
            constraint_read_vertices=c_read_verts,
            constraint_read_constraints=aff_cids,
            score_read_vertices=s_read_verts,
            score_read_constraints=s_read_cids,
            constraint_deltas=c_deltas,
            affected_constraint_count=len(aff_cids),
            resolved_benefit_B=b_sum,
            resolved_generated_R=r_sum,
            net_resolved_mismatch_delta_L=delta_l,
            transition_category=cat,
            resolved_relational_before_total=bef_tot,
            resolved_relational_after_total=aft_tot,
            affected_memory_before_total=mem_bef_tot,
            affected_memory_after_total=mem_aft_tot,
            memory_benefit_B_mem=b_mem,
            memory_generated_R_mem=r_mem,
            net_memory_delta_L_mem=delta_l_mem,
            affected_total_with_memory_before=tot_with_mem_bef,
            affected_total_with_memory_after=tot_with_mem_aft,
            net_total_with_memory_delta=tot_with_mem_aft - tot_with_mem_bef,
            neighborhoods_before=nbr_bef,
            neighborhoods_after=nbr_aft,
            vertex_score_deltas=v_deltas,
            initiating_phase_b1_score_before=init_b1_bef,
            initiating_phase_b1_score_after=init_b1_aft,
            initiating_phase_b1_score_delta=init_b1_aft - init_b1_bef,
            affected_phase_b1_score_before=aff_b1_bef,
            affected_phase_b1_score_after=aff_b1_aft,
            affected_phase_b1_score_delta=aff_b1_aft - aff_b1_bef,
            initiating_combined_mean_before=init_cmean_bef,
            initiating_combined_mean_after=init_cmean_aft,
            initiating_combined_mean_delta=init_cmean_aft - init_cmean_bef,
            initiating_pure_rel_score_before=init_pr_bef,
            initiating_pure_rel_score_after=init_pr_aft,
            initiating_pure_rel_score_delta=init_pr_aft - init_pr_bef,
            affected_pure_rel_score_before=aff_pr_bef,
            affected_pure_rel_score_after=aff_pr_aft,
            affected_pure_rel_score_delta=aff_pr_aft - aff_pr_bef,
            preserves_all_constraint_mismatches=preserves_constraints,
            is_local_frame_gauge_equivalence=is_gauge_equiv,
            frame_equivalence_status=eq_status,
        )
