"""
Repaired neighborhood, frozen-proposal, and path evaluators (`lco_p2_core/evaluator.py`).

Preflight repairs over Phase 1:
  1. Full input validation inside `ProposedEventEvaluator.evaluate()` covering:
     - `initiating_vertices` and `initiating_constraints` existence (no uncaught `KeyError`),
     - `MemoryRecord` type, anchor dimensionality, finite norm, and `strict_upstream_gamma_bounds`
       compatibility against target `RelationalState` (so `admissible == True` guarantees 100%
       committability!).
  2. Unambiguous separation of pure relational mismatch totals (`resolved_relational_before_total`,
     `resolved_relational_after_total`) from memory-inclusive totals (`affected_memory_before_total`,
     `affected_memory_after_total`, `affected_total_with_memory_before`, `affected_total_with_memory_after`).
  3. Explicit relational vs. memory-inclusive path accounting in `evaluate_refinement_sequence`.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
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
    """Exact six-way relational mismatch transition taxonomy matching Codex audit."""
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

    def to_dict(self) -> dict[str, Any]:
        return {
            "vertex": self.vertex,
            "constraint_ids": list(self.constraint_ids),
            "neighbors": list(self.neighbors),
            "individual_mismatches": {str(k): v for k, v in self.individual_mismatches.items()},
            "constraint_count": self.constraint_count,
            "has_resolved_relations": self.has_resolved_relations,
            "total_relational_mismatch": self.total_relational_mismatch,
            "transported_resultant": self.transported_resultant.tolist(),
            "resultant_norm": self.resultant_norm,
            "analytical_resultant_mismatch": self.analytical_resultant_mismatch,
            "mean_relational_mismatch": self.mean_relational_mismatch,
            "relational_dispersion": self.relational_dispersion,
            "relational_concentration": self.relational_concentration,
            "pure_relational_score": self.pure_relational_score,
            "has_explicit_memory": self.has_explicit_memory,
            "gamma": self.gamma,
            "raw_anchor_mismatch": self.raw_anchor_mismatch,
            "memory_mismatch": self.memory_mismatch,
            "total_mismatch_with_memory": self.total_mismatch_with_memory,
            "combined_term_count": self.combined_term_count,
            "combined_mean_mismatch": self.combined_mean_mismatch,
            "combined_dispersion": self.combined_dispersion,
            "phase_b1_lco_score": self.phase_b1_lco_score,
        }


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
        neighbor_mode_overrides: dict[VertexId, np.ndarray] | None = None,
        transport_overrides: dict[ConstraintId, RelationalConstraint] | None = None,
        memory_override: MemoryRecord | None = None,
        ignore_state_memory: bool = False,
    ) -> NeighborhoodEvaluation:
        m_v = state.mode(vid) if mode_override is None else mode_override
        cids = state.incident_constraint_ids(vid)
        k = len(cids)
        nbrs: list[VertexId] = []
        indiv: dict[ConstraintId, float] = {}
        ell_list = np.empty(k, dtype=np.float64)
        r_vec = np.zeros(state.mode_dim, dtype=np.float64)

        for idx, cid in enumerate(cids):
            c = (
                transport_overrides[cid]
                if (transport_overrides is not None and cid in transport_overrides)
                else state.constraint(cid)
            )
            u = c.other_endpoint(vid)
            nbrs.append(u)
            m_u = (
                neighbor_mode_overrides[u]
                if (neighbor_mode_overrides is not None and u in neighbor_mode_overrides)
                else state.mode(u)
            )
            r_vu = c.transport_into(vid, m_u)
            r_vec += r_vu
            ell = self.mismatch_primitive.directional_mismatch(m_v, r_vu)
            indiv[cid] = ell
            ell_list[idx] = ell

        r_vec_ro = r_vec.copy()
        r_vec_ro.flags.writeable = False
        r_norm = float(np.linalg.norm(r_vec_ro))
        total_rel = float(np.sum(ell_list)) if k > 0 else 0.0
        analytic_rel = float(k - np.dot(m_v, r_vec_ro))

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
    event_family: str
    initiating_vertices: tuple[VertexId, ...] = ()
    initiating_constraints: tuple[ConstraintId, ...] = ()
    mode_updates: Mapping[VertexId, np.ndarray] = field(default_factory=dict)
    transport_updates: Mapping[ConstraintId, np.ndarray | int | RelationalConstraint] = field(default_factory=dict)
    memory_updates: Mapping[VertexId, MemoryRecord | None] = field(default_factory=dict)
    label: str = ""
    metadata: Mapping[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class ConstraintDeltaRecord:
    cid: ConstraintId
    u: VertexId
    v: VertexId
    mismatch_before: float
    mismatch_after: float
    delta_mismatch: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "cid": self.cid,
            "u": self.u,
            "v": self.v,
            "mismatch_before": self.mismatch_before,
            "mismatch_after": self.mismatch_after,
            "delta_mismatch": self.delta_mismatch,
        }


@dataclass(frozen=True)
class ProposedEventEvaluation:
    proposal: ProposedEvent
    admissible: bool
    inadmissibility_reason: str | None

    initiating_vertices: tuple[VertexId, ...]
    initiating_constraints: tuple[ConstraintId, ...]
    write_vertices: tuple[VertexId, ...]
    write_constraints: tuple[ConstraintId, ...]
    affected_constraints: tuple[ConstraintId, ...]
    affected_neighborhood_vertices: tuple[VertexId, ...]
    constraint_read_vertices: tuple[VertexId, ...]
    constraint_read_constraints: tuple[ConstraintId, ...]
    score_read_vertices: tuple[VertexId, ...]
    score_read_constraints: tuple[ConstraintId, ...]

    # Single-counted resolved relational constraint diagnostics (Section 4)
    constraint_deltas: dict[ConstraintId, ConstraintDeltaRecord]
    affected_constraint_count: int
    resolved_benefit_B: float
    resolved_generated_R: float
    net_resolved_mismatch_delta_L: float   # R - B
    transition_category: str
    resolved_relational_before_total: float
    resolved_relational_after_total: float

    # Explicit memory accounting on affected vertices (unambiguous separate & combined totals!)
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

    # Vertex-level score sums (initiating vs complete affected)
    initiating_vertex_rel_sum_delta: float
    affected_vertex_rel_sum_delta: float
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

    def to_dict(self) -> dict[str, Any]:
        return {
            "event_family": self.proposal.event_family,
            "label": self.proposal.label,
            "admissible": self.admissible,
            "inadmissibility_reason": self.inadmissibility_reason,
            "initiating_vertices": list(self.initiating_vertices),
            "initiating_constraints": list(self.initiating_constraints),
            "write_vertices": list(self.write_vertices),
            "write_constraints": list(self.write_constraints),
            "affected_constraints": list(self.affected_constraints),
            "affected_neighborhood_vertices": list(self.affected_neighborhood_vertices),
            "constraint_read_vertices": list(self.constraint_read_vertices),
            "constraint_read_constraints": list(self.constraint_read_constraints),
            "score_read_vertices": list(self.score_read_vertices),
            "score_read_constraints": list(self.score_read_constraints),
            "affected_constraint_count": self.affected_constraint_count,
            "resolved_benefit_B": self.resolved_benefit_B,
            "resolved_generated_R": self.resolved_generated_R,
            "net_resolved_mismatch_delta_L": self.net_resolved_mismatch_delta_L,
            "transition_category": self.transition_category,
            "resolved_relational_before_total": self.resolved_relational_before_total,
            "resolved_relational_after_total": self.resolved_relational_after_total,
            "affected_memory_before_total": self.affected_memory_before_total,
            "affected_memory_after_total": self.affected_memory_after_total,
            "memory_benefit_B_mem": self.memory_benefit_B_mem,
            "memory_generated_R_mem": self.memory_generated_R_mem,
            "net_memory_delta_L_mem": self.net_memory_delta_L_mem,
            "affected_total_with_memory_before": self.affected_total_with_memory_before,
            "affected_total_with_memory_after": self.affected_total_with_memory_after,
            "net_total_with_memory_delta": self.net_total_with_memory_delta,
            "initiating_vertex_rel_sum_delta": self.initiating_vertex_rel_sum_delta,
            "affected_vertex_rel_sum_delta": self.affected_vertex_rel_sum_delta,
            "initiating_phase_b1_score_before": self.initiating_phase_b1_score_before,
            "initiating_phase_b1_score_after": self.initiating_phase_b1_score_after,
            "initiating_phase_b1_score_delta": self.initiating_phase_b1_score_delta,
            "affected_phase_b1_score_before": self.affected_phase_b1_score_before,
            "affected_phase_b1_score_after": self.affected_phase_b1_score_after,
            "affected_phase_b1_score_delta": self.affected_phase_b1_score_delta,
            "initiating_combined_mean_before": self.initiating_combined_mean_before,
            "initiating_combined_mean_after": self.initiating_combined_mean_after,
            "initiating_combined_mean_delta": self.initiating_combined_mean_delta,
            "initiating_pure_rel_score_before": self.initiating_pure_rel_score_before,
            "initiating_pure_rel_score_after": self.initiating_pure_rel_score_after,
            "initiating_pure_rel_score_delta": self.initiating_pure_rel_score_delta,
            "affected_pure_rel_score_before": self.affected_pure_rel_score_before,
            "affected_pure_rel_score_after": self.affected_pure_rel_score_after,
            "affected_pure_rel_score_delta": self.affected_pure_rel_score_delta,
            "preserves_all_constraint_mismatches": self.preserves_all_constraint_mismatches,
            "is_local_frame_gauge_equivalence": self.is_local_frame_gauge_equivalence,
            "frame_equivalence_status": self.frame_equivalence_status,
            "constraint_deltas": {
                str(cid): rec.to_dict() for cid, rec in self.constraint_deltas.items()
            },
        }


class ProposedEventEvaluator:
    """Evaluates a ProposedEvent on a frozen RelationalState with full input validation."""

    def __init__(
        self,
        mismatch_primitive: MismatchPrimitive | None = None,
        check_gauge_equivalence: bool = False,
        verify_no_mutation_hash: bool = False,
    ):
        self.mismatch_primitive: MismatchPrimitive = (
            mismatch_primitive if mismatch_primitive is not None else DotProductMismatch()
        )
        self.neighborhood_evaluator = NeighborhoodEvaluator(self.mismatch_primitive)
        self.check_gauge_equivalence = bool(check_gauge_equivalence)
        self.verify_no_mutation_hash = bool(verify_no_mutation_hash)

    def evaluate(
        self,
        state: RelationalState,
        proposal: ProposedEvent,
        ignore_state_memory: bool = False,
    ) -> ProposedEventEvaluation:
        pre_hash = state.canonical_sha256() if self.verify_no_mutation_hash else None

        v_order = {vid: i for i, vid in enumerate(state.vertices)}
        c_order = {cid: i for i, cid in enumerate(state.constraint_ids)}

        norm_modes_override: dict[VertexId, np.ndarray] = {}
        new_constraints_override: dict[ConstraintId, RelationalConstraint] = {}
        mem_override_map: dict[VertexId, MemoryRecord | None] = {}

        try:
            # 1. Validate initiating metadata inside the admissibility guard!
            for iv in proposal.initiating_vertices:
                if iv not in v_order:
                    raise KeyError(f"Unknown initiating vertex {iv!r}.")
            for ic in proposal.initiating_constraints:
                if ic not in c_order:
                    raise KeyError(f"Unknown initiating constraint {ic!r}.")

            # 2. Validate mode updates
            for vid, raw_m in proposal.mode_updates.items():
                if vid not in v_order:
                    raise KeyError(f"Unknown vertex {vid!r} in mode_updates.")
                vec = normalize_unit_vector(raw_m, norm_eps=state.norm_eps)
                if vec.shape != (state.mode_dim,):
                    raise ValueError(
                        f"Mode dimension mismatch at {vid!r}: got {vec.shape[0]} != {state.mode_dim}."
                    )
                norm_modes_override[vid] = vec

            # 3. Validate transport updates
            for cid, raw_t in proposal.transport_updates.items():
                if cid not in c_order:
                    raise KeyError(f"Unknown constraint {cid!r} in transport_updates.")
                old_c = state.constraint(cid)
                if isinstance(raw_t, RelationalConstraint):
                    if (raw_t.u, raw_t.v) != (old_c.u, old_c.v):
                        raise ValueError(f"Constraint endpoint mismatch in transport_updates for {cid!r}.")
                    if raw_t.u_to_v.shape != (state.mode_dim, state.mode_dim):
                        raise ValueError(f"Constraint {cid!r} transport dim mismatch.")
                    new_constraints_override[cid] = raw_t
                elif isinstance(raw_t, (int, np.integer)):
                    new_constraints_override[cid] = RelationalConstraint(
                        cid=cid, u=old_c.u, v=old_c.v, dim=state.mode_dim, sign_bit=int(raw_t)
                    )
                else:
                    new_constraints_override[cid] = RelationalConstraint(
                        cid=cid,
                        u=old_c.u,
                        v=old_c.v,
                        dim=state.mode_dim,
                        u_to_v=np.asarray(raw_t, dtype=np.float64),
                    )

            # 4. Validate memory updates against state's full contract (type, dim, gamma bounds)!
            for vid, mrec in proposal.memory_updates.items():
                state.validate_memory_record_for_state(vid, mrec)
                mem_override_map[vid] = mrec

        except (ValueError, KeyError, TypeError) as exc:
            if pre_hash is not None and state.canonical_sha256() != pre_hash:
                raise RuntimeError("State mutated during failed admissibility check!")
            return self._inadmissible_result(proposal, str(exc))

        write_verts = tuple(sorted(norm_modes_override.keys(), key=lambda x: v_order[x]))
        write_cids = tuple(sorted(new_constraints_override.keys(), key=lambda x: c_order[x]))
        mem_write_verts = tuple(sorted(mem_override_map.keys(), key=lambda x: v_order[x]))

        if proposal.initiating_vertices or proposal.initiating_constraints:
            init_cids_set = set(proposal.initiating_constraints)
            init_verts_set = set(proposal.initiating_vertices)
            for cid in init_cids_set:
                c = state.constraint(cid)
                init_verts_set.add(c.u)
                init_verts_set.add(c.v)
        else:
            init_cids_set = set(write_cids)
            init_verts_set = set(write_verts) | set(mem_write_verts)
            for cid in write_cids:
                c = state.constraint(cid)
                init_verts_set.add(c.u)
                init_verts_set.add(c.v)

        init_verts = tuple(sorted(init_verts_set, key=lambda x: v_order[x]))
        init_cids = tuple(sorted(init_cids_set, key=lambda x: c_order[x]))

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

        c_read_cids = aff_cids
        c_read_verts_set: set[VertexId] = set(write_verts)
        for cid in c_read_cids:
            c = state.constraint(cid)
            c_read_verts_set.add(c.u)
            c_read_verts_set.add(c.v)
        c_read_verts = tuple(sorted(c_read_verts_set, key=lambda x: v_order[x]))

        eval_verts_set = set(aff_verts) | set(init_verts)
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
        for vid in eval_verts:
            nbr_bef[vid] = self.neighborhood_evaluator.evaluate_vertex(
                state, vid, ignore_state_memory=ignore_state_memory
            )
            use_mem_override = None
            ignore_mem_after = ignore_state_memory
            if not ignore_state_memory and vid in mem_override_map:
                if mem_override_map[vid] is None:
                    ignore_mem_after = True
                else:
                    use_mem_override = mem_override_map[vid]
            nbr_aft[vid] = self.neighborhood_evaluator.evaluate_vertex(
                state,
                vid,
                mode_override=norm_modes_override.get(vid, None),
                neighbor_mode_overrides=norm_modes_override,
                transport_overrides=new_constraints_override,
                memory_override=use_mem_override,
                ignore_state_memory=ignore_mem_after,
            )

        mem_bef_tot = sum(nbr_bef[vid].memory_mismatch for vid in aff_verts)
        mem_aft_tot = sum(nbr_aft[vid].memory_mismatch for vid in aff_verts)
        b_mem = 0.0
        r_mem = 0.0
        for vid in aff_verts:
            dm = nbr_aft[vid].memory_mismatch - nbr_bef[vid].memory_mismatch
            if dm < 0.0:
                b_mem += -dm
            elif dm > 0.0:
                r_mem += dm
        delta_l_mem = r_mem - b_mem

        tot_with_mem_bef = bef_tot + mem_bef_tot
        tot_with_mem_aft = aft_tot + mem_aft_tot

        init_rel_sum_delta = sum(
            nbr_aft[v].total_relational_mismatch - nbr_bef[v].total_relational_mismatch for v in init_verts
        )
        aff_rel_sum_delta = sum(
            nbr_aft[v].total_relational_mismatch - nbr_bef[v].total_relational_mismatch for v in aff_verts
        )

        init_b1_bef = sum(nbr_bef[v].phase_b1_lco_score for v in init_verts)
        init_b1_aft = sum(nbr_aft[v].phase_b1_lco_score for v in init_verts)
        aff_b1_bef = sum(nbr_bef[v].phase_b1_lco_score for v in aff_verts)
        aff_b1_aft = sum(nbr_aft[v].phase_b1_lco_score for v in aff_verts)

        init_cmean_bef = sum(nbr_bef[v].combined_mean_mismatch for v in init_verts)
        init_cmean_aft = sum(nbr_aft[v].combined_mean_mismatch for v in init_verts)

        init_pr_bef = sum(nbr_bef[v].pure_relational_score for v in init_verts)
        init_pr_aft = sum(nbr_aft[v].pure_relational_score for v in init_verts)
        aff_pr_bef = sum(nbr_bef[v].pure_relational_score for v in aff_verts)
        aff_pr_aft = sum(nbr_aft[v].pure_relational_score for v in aff_verts)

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
            write_vertices=write_verts,
            write_constraints=write_cids,
            affected_constraints=aff_cids,
            affected_neighborhood_vertices=aff_verts,
            constraint_read_vertices=c_read_verts,
            constraint_read_constraints=c_read_cids,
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
            net_total_with_memory_delta=delta_l + delta_l_mem,
            neighborhoods_before=nbr_bef,
            neighborhoods_after=nbr_aft,
            initiating_vertex_rel_sum_delta=init_rel_sum_delta,
            affected_vertex_rel_sum_delta=aff_rel_sum_delta,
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

    @staticmethod
    def _inadmissible_result(proposal: ProposedEvent, reason: str) -> ProposedEventEvaluation:
        return ProposedEventEvaluation(
            proposal=proposal,
            admissible=False,
            inadmissibility_reason=reason,
            initiating_vertices=(),
            initiating_constraints=(),
            write_vertices=(),
            write_constraints=(),
            affected_constraints=(),
            affected_neighborhood_vertices=(),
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
            initiating_vertex_rel_sum_delta=0.0,
            affected_vertex_rel_sum_delta=0.0,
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


@dataclass(frozen=True)
class PathRefinementEvaluation:
    """Explicitly separates relational path accounting from memory-inclusive path accounting."""

    n_steps: int
    cumulative_relational_B: float
    cumulative_relational_R: float
    cumulative_relational_delta_L: float
    peak_relational_mismatch_excursion: float
    endpoint_relational_B: float
    endpoint_relational_R: float
    endpoint_relational_delta_L: float

    cumulative_memory_B: float
    cumulative_memory_R: float
    cumulative_memory_delta: float
    cumulative_total_with_memory_delta: float
    peak_total_with_memory_excursion: float
    step_records: list[dict[str, Any]]


def evaluate_refinement_sequence(
    initial_state: RelationalState,
    steps: list[ProposedEvent],
    evaluator: ProposedEventEvaluator | None = None,
    ignore_state_memory: bool = False,
) -> PathRefinementEvaluation:
    ev = evaluator if evaluator is not None else ProposedEventEvaluator()
    cur = initial_state.clone()
    prim = ev.mismatch_primitive

    def graph_totals(st: RelationalState) -> tuple[float, float]:
        rel = sum(
            prim.evaluate_constraint(st.constraint(cid), st.mode(st.constraint(cid).u), st.mode(st.constraint(cid).v))
            for cid in st.constraint_ids
        )
        mem = 0.0 if ignore_state_memory else sum(
            evaluate_memory_mismatch(st.mode(v), st.memory_record(v), prim)[0] for v in st.vertices
        )
        return rel, mem

    init_rel, init_mem = graph_totals(cur)
    init_comb = init_rel + init_mem
    peak_rel_exc = 0.0
    peak_comb_exc = 0.0
    cum_b = 0.0
    cum_r = 0.0
    cum_bm = 0.0
    cum_rm = 0.0
    recs: list[dict[str, Any]] = []

    for idx, prop in enumerate(steps):
        res = ev.evaluate(cur, prop, ignore_state_memory=ignore_state_memory)
        if not res.admissible:
            raise ValueError(f"Step {idx} inadmissible: {res.inadmissibility_reason}")
        cur.commit_proposal_atomic(prop)
        now_rel, now_mem = graph_totals(cur)
        cum_b += res.resolved_benefit_B
        cum_r += res.resolved_generated_R
        cum_bm += res.memory_benefit_B_mem
        cum_rm += res.memory_generated_R_mem
        peak_rel_exc = max(peak_rel_exc, now_rel - init_rel)
        peak_comb_exc = max(peak_comb_exc, (now_rel + now_mem) - init_comb)
        recs.append({
            "step_index": idx,
            "label": prop.label,
            "relational_B": res.resolved_benefit_B,
            "relational_R": res.resolved_generated_R,
            "relational_delta_L": res.net_resolved_mismatch_delta_L,
            "memory_delta": res.net_memory_delta_L_mem,
            "graph_relational_total_after": now_rel,
            "graph_memory_total_after": now_mem,
        })

    all_m = {v: cur.mode(v) for v in cur.vertices if not np.allclose(cur.mode(v), initial_state.mode(v), atol=1e-15)}
    all_t = {
        cid: cur.constraint(cid).u_to_v
        for cid in cur.constraint_ids
        if not np.allclose(cur.constraint(cid).u_to_v, initial_state.constraint(cid).u_to_v, atol=1e-15)
    }
    end_res = ev.evaluate(
        initial_state,
        ProposedEvent("COORDINATED_JOINT", mode_updates=all_m, transport_updates=all_t, label="endpoint"),
        ignore_state_memory=ignore_state_memory,
    )

    return PathRefinementEvaluation(
        n_steps=len(steps),
        cumulative_relational_B=cum_b,
        cumulative_relational_R=cum_r,
        cumulative_relational_delta_L=cum_r - cum_b,
        peak_relational_mismatch_excursion=peak_rel_exc,
        endpoint_relational_B=end_res.resolved_benefit_B,
        endpoint_relational_R=end_res.resolved_generated_R,
        endpoint_relational_delta_L=end_res.net_resolved_mismatch_delta_L,
        cumulative_memory_B=cum_bm,
        cumulative_memory_R=cum_rm,
        cumulative_memory_delta=cum_rm - cum_bm,
        cumulative_total_with_memory_delta=(cum_r - cum_b) + (cum_rm - cum_bm),
        peak_total_with_memory_excursion=peak_comb_exc,
        step_records=recs,
    )
