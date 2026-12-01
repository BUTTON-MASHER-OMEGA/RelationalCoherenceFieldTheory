"""
Frozen proposed-event evaluator and resolved constraint resistance diagnostics (Sections 5.4 & 6).

Evaluates arbitrary local proposals without mutating the underlying RelationalState:
  - Single directional-mode changes
  - Single transport changes
  - Coordinated directional-mode changes
  - Coordinated transport and mode changes (including local frame gauge checks)

Explicitly distinguishes:
  1. Single-counted resolved relational constraint resistance:
         Delta ell_e = ell_e^{after} - ell_e^{before}
         B = sum_e max(0, -Delta ell_e)
         R = sum_e max(0,  Delta ell_e)
         Delta L = R - B
  2. Shared-constraint vertex-neighborhood accounting (initiating region vs. complete
     affected neighborhood-score region V_aff, where shared edges enter both endpoints).
  3. Path-dependent accumulated work along multi-step refinement sequences vs. endpoint deltas.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import sys
sys.dont_write_bytecode = True
from typing import Any, Mapping

import numpy as np

from .mismatch import DotProductMismatch, MismatchPrimitive
from .neighborhood import NeighborhoodEvaluation, NeighborhoodEvaluator
from .state import (
    ConstraintId,
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
    VertexId,
    check_representational_equivalence,
    normalize_unit_vector,
)


@dataclass(frozen=True)
class ProposedEvent:
    """
    Immutable specification of a candidate local relational transition.
    """

    event_family: str  # e.g., 'SINGLE_MODE', 'SINGLE_TRANSPORT', 'COORDINATED_MODES', 'COORDINATED_JOINT'
    initiating_vertices: tuple[VertexId, ...] = ()
    initiating_constraints: tuple[ConstraintId, ...] = ()
    mode_updates: Mapping[VertexId, np.ndarray] = field(default_factory=dict)
    transport_updates: Mapping[ConstraintId, np.ndarray | int] = field(default_factory=dict)
    memory_updates: Mapping[VertexId, MemoryRecord | None] = field(default_factory=dict)
    label: str = ""
    metadata: Mapping[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class ConstraintDeltaRecord:
    """Before/after mismatch record for a single resolved relational constraint."""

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
    """Complete frozen evaluation of a ProposedEvent."""

    proposal: ProposedEvent
    admissible: bool
    inadmissibility_reason: str | None

    # Scope & dependency sets (Section 5.4)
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

    # Single-counted resolved constraint accounting (Section 6)
    constraint_deltas: dict[ConstraintId, ConstraintDeltaRecord]
    affected_constraint_count: int
    resolved_benefit_B: float
    resolved_resistance_R: float
    net_resolved_mismatch_delta_L: float   # R - B
    resolved_before_total: float
    resolved_after_total: float

    # Explicit memory accounting on written/initiating vertices
    memory_benefit_B_mem: float
    memory_resistance_R_mem: float
    net_memory_delta_L_mem: float
    net_total_with_memory_delta: float     # Delta L + Delta L_mem

    # Vertex-based neighborhood evaluations (before & after) on V_aff U V_init
    neighborhoods_before: dict[VertexId, NeighborhoodEvaluation]
    neighborhoods_after: dict[VertexId, NeighborhoodEvaluation]

    # Shared-constraint vertex-summed accounting (kept explicitly separate!)
    initiating_vertex_rel_sum_delta: float
    affected_vertex_rel_sum_delta: float   # Equals 2 * Delta L when both endpoints of every e in E_aff lie in V_aff!
    initiating_phase_b1_score_before: float
    initiating_phase_b1_score_after: float
    initiating_phase_b1_score_delta: float
    affected_phase_b1_score_before: float
    affected_phase_b1_score_after: float
    affected_phase_b1_score_delta: float
    initiating_pure_rel_score_before: float
    initiating_pure_rel_score_after: float
    initiating_pure_rel_score_delta: float
    affected_pure_rel_score_before: float
    affected_pure_rel_score_after: float
    affected_pure_rel_score_delta: float

    # Coherence-preserving & local-frame equivalence diagnostics
    preserves_all_constraint_mismatches: bool
    is_local_frame_gauge_equivalence: bool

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
            "resolved_resistance_R": self.resolved_resistance_R,
            "net_resolved_mismatch_delta_L": self.net_resolved_mismatch_delta_L,
            "resolved_before_total": self.resolved_before_total,
            "resolved_after_total": self.resolved_after_total,
            "memory_benefit_B_mem": self.memory_benefit_B_mem,
            "memory_resistance_R_mem": self.memory_resistance_R_mem,
            "net_memory_delta_L_mem": self.net_memory_delta_L_mem,
            "net_total_with_memory_delta": self.net_total_with_memory_delta,
            "initiating_vertex_rel_sum_delta": self.initiating_vertex_rel_sum_delta,
            "affected_vertex_rel_sum_delta": self.affected_vertex_rel_sum_delta,
            "initiating_phase_b1_score_before": self.initiating_phase_b1_score_before,
            "initiating_phase_b1_score_after": self.initiating_phase_b1_score_after,
            "initiating_phase_b1_score_delta": self.initiating_phase_b1_score_delta,
            "affected_phase_b1_score_before": self.affected_phase_b1_score_before,
            "affected_phase_b1_score_after": self.affected_phase_b1_score_after,
            "affected_phase_b1_score_delta": self.affected_phase_b1_score_delta,
            "initiating_pure_rel_score_before": self.initiating_pure_rel_score_before,
            "initiating_pure_rel_score_after": self.initiating_pure_rel_score_after,
            "initiating_pure_rel_score_delta": self.initiating_pure_rel_score_delta,
            "affected_pure_rel_score_before": self.affected_pure_rel_score_before,
            "affected_pure_rel_score_after": self.affected_pure_rel_score_after,
            "affected_pure_rel_score_delta": self.affected_pure_rel_score_delta,
            "preserves_all_constraint_mismatches": self.preserves_all_constraint_mismatches,
            "is_local_frame_gauge_equivalence": self.is_local_frame_gauge_equivalence,
            "constraint_deltas": {
                str(cid): rec.to_dict() for cid, rec in self.constraint_deltas.items()
            },
        }


class ProposedEventEvaluator:
    """
    Evaluates a ProposedEvent on a frozen RelationalState without mutating it.
    """

    def __init__(
        self,
        mismatch_primitive: MismatchPrimitive | None = None,
        check_gauge_equivalence: bool = True,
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

        # Validate admissibility of proposed vectors & transports without mutating `state`
        norm_modes_override: dict[VertexId, np.ndarray] = {}
        new_constraints_override: dict[ConstraintId, RelationalConstraint] = {}
        mem_override_map: dict[VertexId, MemoryRecord | None] = {}

        try:
            for vid, raw_m in proposal.mode_updates.items():
                if vid not in v_order:
                    raise KeyError(f"Unknown vertex {vid!r} in mode_updates.")
                vec = normalize_unit_vector(raw_m, norm_eps=state.norm_eps)
                if vec.shape[0] != state.mode_dim:
                    raise ValueError(f"Mode dimension mismatch at {vid!r}.")
                norm_modes_override[vid] = vec

            for cid, raw_t in proposal.transport_updates.items():
                if cid not in c_order:
                    raise KeyError(f"Unknown constraint {cid!r} in transport_updates.")
                old_c = state.constraint(cid)
                if isinstance(raw_t, (int, np.integer)):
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

            for vid, mrec in proposal.memory_updates.items():
                if vid not in v_order:
                    raise KeyError(f"Unknown vertex {vid!r} in memory_updates.")
                mem_override_map[vid] = mrec
        except (ValueError, KeyError) as exc:
            if pre_hash is not None and state.canonical_sha256() != pre_hash:
                raise RuntimeError("State mutated during failed admissibility check!")
            return self._inadmissible_result(state, proposal, str(exc))

        write_verts = tuple(sorted(norm_modes_override.keys(), key=lambda x: v_order[x]))
        write_cids = tuple(sorted(new_constraints_override.keys(), key=lambda x: c_order[x]))
        mem_write_verts = tuple(sorted(mem_override_map.keys(), key=lambda x: v_order[x]))

        # Initiating neighborhood defaults cleanly to write set + endpoints of written constraints if omitted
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

        # Complete affected relational constraint set E_aff (each counted ONCE!)
        aff_cids_set: set[ConstraintId] = set(write_cids)
        for vid in write_verts:
            aff_cids_set.update(state.incident_constraint_ids(vid))
        aff_cids = tuple(sorted(aff_cids_set, key=lambda x: c_order[x]))

        # Complete affected neighborhood-score vertex set V_aff:
        # every vertex whose mode or memory changed, OR incident to any affected constraint!
        aff_verts_set: set[VertexId] = set(write_verts) | set(mem_write_verts)
        for cid in aff_cids:
            c = state.constraint(cid)
            aff_verts_set.add(c.u)
            aff_verts_set.add(c.v)
        aff_verts = tuple(sorted(aff_verts_set, key=lambda x: v_order[x]))

        # Minimal read sets:
        # 1. Constraint-level read set (sufficient for all Delta ell_e, B, R, Delta L)
        c_read_cids = aff_cids
        c_read_verts_set: set[VertexId] = set(write_verts)
        for cid in c_read_cids:
            c = state.constraint(cid)
            c_read_verts_set.add(c.u)
            c_read_verts_set.add(c.v)
        c_read_verts = tuple(sorted(c_read_verts_set, key=lambda x: v_order[x]))

        # 2. Score-level read set (sufficient for all NeighborhoodEvaluations on V_aff U V_init)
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

        # Evaluate single-counted constraint deltas on E_aff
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
            c_deltas[cid] = ConstraintDeltaRecord(
                cid=cid,
                u=c_bef.u,
                v=c_bef.v,
                mismatch_before=ell_bef,
                mismatch_after=ell_aft,
                delta_mismatch=d_ell,
            )

        delta_l = r_sum - b_sum

        # Evaluate neighborhoods before and after on eval_verts = V_aff U V_init
        nbr_bef: dict[VertexId, NeighborhoodEvaluation] = {}
        nbr_aft: dict[VertexId, NeighborhoodEvaluation] = {}
        for vid in eval_verts:
            nbr_bef[vid] = self.neighborhood_evaluator.evaluate_vertex(
                state,
                vid,
                ignore_state_memory=ignore_state_memory,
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

        # Memory deltas across affected vertices
        b_mem = 0.0
        r_mem = 0.0
        for vid in aff_verts:
            dm = nbr_aft[vid].memory_mismatch - nbr_bef[vid].memory_mismatch
            if dm < 0.0:
                b_mem += -dm
            elif dm > 0.0:
                r_mem += dm
        delta_l_mem = r_mem - b_mem

        # Vertex-summed accounting (explicitly separating initiating vs complete affected sets)
        init_rel_sum_delta = sum(
            nbr_aft[v].total_relational_mismatch - nbr_bef[v].total_relational_mismatch
            for v in init_verts
        )
        aff_rel_sum_delta = sum(
            nbr_aft[v].total_relational_mismatch - nbr_bef[v].total_relational_mismatch
            for v in aff_verts
        )

        init_b1_bef = sum(nbr_bef[v].phase_b1_lco_score for v in init_verts)
        init_b1_aft = sum(nbr_aft[v].phase_b1_lco_score for v in init_verts)
        aff_b1_bef = sum(nbr_bef[v].phase_b1_lco_score for v in aff_verts)
        aff_b1_aft = sum(nbr_aft[v].phase_b1_lco_score for v in aff_verts)

        init_pr_bef = sum(nbr_bef[v].pure_relational_score for v in init_verts)
        init_pr_aft = sum(nbr_aft[v].pure_relational_score for v in init_verts)
        aff_pr_bef = sum(nbr_bef[v].pure_relational_score for v in aff_verts)
        aff_pr_aft = sum(nbr_aft[v].pure_relational_score for v in aff_verts)

        preserves_constraints = max_abs_c_delta <= 1e-11
        is_gauge_equiv = False
        if preserves_constraints and self.check_gauge_equivalence and (write_verts or write_cids):
            hyp_state = state.with_updates(
                mode_updates=norm_modes_override,
                transport_updates=new_constraints_override,
                memory_updates=mem_override_map,
            )
            eq_res = check_representational_equivalence(
                state,
                hyp_state,
                include_memory=(not ignore_state_memory),
                tol=1e-9,
            )
            is_gauge_equiv = bool(eq_res["equivalent"])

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
            resolved_resistance_R=r_sum,
            net_resolved_mismatch_delta_L=delta_l,
            resolved_before_total=bef_tot,
            resolved_after_total=aft_tot,
            memory_benefit_B_mem=b_mem,
            memory_resistance_R_mem=r_mem,
            net_memory_delta_L_mem=delta_l_mem,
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
            initiating_pure_rel_score_before=init_pr_bef,
            initiating_pure_rel_score_after=init_pr_aft,
            initiating_pure_rel_score_delta=init_pr_aft - init_pr_bef,
            affected_pure_rel_score_before=aff_pr_bef,
            affected_pure_rel_score_after=aff_pr_aft,
            affected_pure_rel_score_delta=aff_pr_aft - aff_pr_bef,
            preserves_all_constraint_mismatches=preserves_constraints,
            is_local_frame_gauge_equivalence=is_gauge_equiv,
        )

    def _inadmissible_result(
        self,
        state: RelationalState,
        proposal: ProposedEvent,
        reason: str,
    ) -> ProposedEventEvaluation:
        return ProposedEventEvaluation(
            proposal=proposal,
            admissible=False,
            inadmissibility_reason=reason,
            initiating_vertices=tuple(proposal.initiating_vertices),
            initiating_constraints=tuple(proposal.initiating_constraints),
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
            resolved_resistance_R=0.0,
            net_resolved_mismatch_delta_L=0.0,
            resolved_before_total=0.0,
            resolved_after_total=0.0,
            memory_benefit_B_mem=0.0,
            memory_resistance_R_mem=0.0,
            net_memory_delta_L_mem=0.0,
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
            initiating_pure_rel_score_before=0.0,
            initiating_pure_rel_score_after=0.0,
            initiating_pure_rel_score_delta=0.0,
            affected_pure_rel_score_before=0.0,
            affected_pure_rel_score_after=0.0,
            affected_pure_rel_score_delta=0.0,
            preserves_all_constraint_mismatches=False,
            is_local_frame_gauge_equivalence=False,
        )


@dataclass(frozen=True)
class PathRefinementEvaluation:
    """
    Separates path-accumulated refinement burden from endpoint-only mismatch differences
    along an explicitly declared sequence of intermediate steps (Section 6).
    """

    n_steps: int
    cumulative_benefit_B: float
    cumulative_resistance_R: float
    cumulative_net_delta_L: float
    peak_intermediate_mismatch_excursion: float
    endpoint_benefit_B: float
    endpoint_resistance_R: float
    endpoint_net_delta_L: float
    path_excess_resistance_over_endpoint: float
    step_records: list[dict[str, Any]]


def evaluate_refinement_sequence(
    initial_state: RelationalState,
    steps: list[ProposedEvent],
    evaluator: ProposedEventEvaluator | None = None,
    ignore_state_memory: bool = False,
) -> PathRefinementEvaluation:
    """
    Execute an explicitly declared sequence of intermediate updates on a disposable copy,
    comparing cumulative step-by-step (B, R, peak barrier) against direct initial -> final
    endpoint evaluation.
    """
    ev = evaluator if evaluator is not None else ProposedEventEvaluator()
    cur = initial_state.clone()

    # Initial total mismatch across entire graph for barrier excursion tracking
    prim = ev.mismatch_primitive
    init_total = sum(
        prim.evaluate_constraint(cur.constraint(cid), cur.mode(cur.constraint(cid).u), cur.mode(cur.constraint(cid).v))
        for cid in cur.constraint_ids
    )
    running_total = init_total
    peak_excursion = 0.0
    cum_b = 0.0
    cum_r = 0.0
    step_recs: list[dict[str, Any]] = []

    for idx, prop in enumerate(steps):
        res = ev.evaluate(cur, prop, ignore_state_memory=ignore_state_memory)
        if not res.admissible:
            raise ValueError(f"Step {idx} in refinement sequence is inadmissible: {res.inadmissibility_reason}")
        cum_b += res.resolved_benefit_B
        cum_r += res.resolved_resistance_R
        running_total += res.net_resolved_mismatch_delta_L
        peak_excursion = max(peak_excursion, running_total - init_total)
        step_recs.append({
            "step_index": idx,
            "label": prop.label,
            "B": res.resolved_benefit_B,
            "R": res.resolved_resistance_R,
            "delta_L": res.net_resolved_mismatch_delta_L,
            "total_mismatch_after": running_total,
        })
        cur.apply_in_place_atomic(
            mode_updates=prop.mode_updates,
            transport_updates=prop.transport_updates,
            memory_updates=prop.memory_updates,
        )

    # Compare against direct initial -> final composite transition
    all_mode_diffs = {
        v: cur.mode(v)
        for v in cur.vertices
        if not np.allclose(cur.mode(v), initial_state.mode(v), atol=1e-15)
    }
    all_trans_diffs = {
        cid: cur.constraint(cid).u_to_v
        for cid in cur.constraint_ids
        if not np.allclose(cur.constraint(cid).u_to_v, initial_state.constraint(cid).u_to_v, atol=1e-15)
    }
    direct_prop = ProposedEvent(
        event_family="COORDINATED_JOINT",
        mode_updates=all_mode_diffs,
        transport_updates=all_trans_diffs,
        label="endpoint_composite",
    )
    end_res = ev.evaluate(initial_state, direct_prop, ignore_state_memory=ignore_state_memory)

    return PathRefinementEvaluation(
        n_steps=len(steps),
        cumulative_benefit_B=cum_b,
        cumulative_resistance_R=cum_r,
        cumulative_net_delta_L=cum_r - cum_b,
        peak_intermediate_mismatch_excursion=peak_excursion,
        endpoint_benefit_B=end_res.resolved_benefit_B,
        endpoint_resistance_R=end_res.resolved_resistance_R,
        endpoint_net_delta_L=end_res.net_resolved_mismatch_delta_L,
        path_excess_resistance_over_endpoint=cum_r - end_res.resolved_resistance_R,
        step_records=step_recs,
    )
