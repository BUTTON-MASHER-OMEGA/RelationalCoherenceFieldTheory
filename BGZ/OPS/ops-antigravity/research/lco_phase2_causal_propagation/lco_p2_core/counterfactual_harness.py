"""
Matched counterfactual fork harness, seed-footprint distance metrics, local covariant
proposal generators, and non-collapsed secondary-generation classifiers (Sections 4, 5, 6, 7).
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .evaluator import (
    DotProductMismatch,
    ProposedEvent,
    ProposedEventEvaluation,
    ProposedEventEvaluator,
    evaluate_memory_mismatch,
)
from .profiles import (
    DEFAULT_STRICT_TOL,
    AcceptanceDecision,
    AcceptanceProfile,
    AtomicEventCommitter,
)
from .state import ConstraintId, RelationalState, VertexId


def compute_seed_footprint_distances(
    state: RelationalState,
    seed_affected_constraints: tuple[ConstraintId, ...],
    seed_write_vertices: tuple[VertexId, ...] = (),
) -> tuple[dict[VertexId, int], dict[ConstraintId, int]]:
    """
    Compute graph shortest-path distances of all vertices and constraints from the
    original seed footprint:
      - Seed vertex footprint V_0 = endpoints(E_seed) U V_write(seed) has vertex distance 0.
      - Constraints in E_seed have edge distance 0.
      - Constraints outside E_seed have edge distance `1 + min(d_V(u), d_V(v))` so that
        previously unaffected constraints incident to V_0 have edge distance 1, next shell 2, etc.
    """
    seed_cset = set(seed_affected_constraints)
    v_dist: dict[VertexId, int] = {}
    q: deque[VertexId] = deque()

    for vid in seed_write_vertices:
        if vid not in v_dist:
            v_dist[vid] = 0
            q.append(vid)
    for cid in seed_affected_constraints:
        c = state.constraint(cid)
        for ep in (c.u, c.v):
            if ep not in v_dist:
                v_dist[ep] = 0
                q.append(ep)

    while q:
        cur = q.popleft()
        d_cur = v_dist[cur]
        for nb in state.neighbors(cur):
            if nb not in v_dist:
                v_dist[nb] = d_cur + 1
                q.append(nb)

    # Disconnected components get distance -1
    for vid in state.vertices:
        if vid not in v_dist:
            v_dist[vid] = -1

    e_dist: dict[ConstraintId, int] = {}
    for cid in state.constraint_ids:
        if cid in seed_cset:
            e_dist[cid] = 0
        else:
            c = state.constraint(cid)
            du, dv = v_dist[c.u], v_dist[c.v]
            if du < 0 and dv < 0:
                e_dist[cid] = -1
            elif du < 0:
                e_dist[cid] = 1 + dv
            elif dv < 0:
                e_dist[cid] = 1 + du
            else:
                e_dist[cid] = 1 + min(du, dv)

    return v_dist, e_dist


@dataclass(frozen=True)
class OpportunityInstruction:
    """
    State-independent exogenous proposal opportunity instruction so Branch C and Branch S
    receive strictly matched local opportunity schedules.
    """

    op_id: str
    kind: str  # 'NEIGHBOR_MIX', 'RESULTANT_MIX', 'TRANSPORT_FLIP', 'CONCRETE_MODE'
    target_vertex: VertexId | None = None
    target_constraint: ConstraintId | None = None
    alpha: float = 1.0
    concrete_vector: np.ndarray | None = None


def instantiate_instruction(
    state: RelationalState,
    instr: OpportunityInstruction,
    ignore_state_memory: bool = False,
) -> ProposedEvent | None:
    """Instantiate a local frame-covariant `ProposedEvent` from `instr` on `state`."""
    if instr.kind == "TRANSPORT_FLIP":
        assert instr.target_constraint is not None
        c = state.constraint(instr.target_constraint)
        upd: int | np.ndarray = (1 - c.central_sign_bit) if c.central_sign_bit is not None else (-c.u_to_v)
        return ProposedEvent(
            event_family="SINGLE_TRANSPORT",
            initiating_vertices=(c.u, c.v),
            initiating_constraints=(instr.target_constraint,),
            transport_updates={instr.target_constraint: upd},
            label=instr.op_id,
            metadata={"instruction_kind": instr.kind},
        )

    if instr.kind == "NEIGHBOR_MIX":
        assert instr.target_vertex is not None and instr.target_constraint is not None
        v = instr.target_vertex
        c = state.constraint(instr.target_constraint)
        u = c.other_endpoint(v)
        trans_u = c.transport_into(v, state.mode(u))
        raw = (1.0 - instr.alpha) * state.mode(v) + instr.alpha * trans_u
        nrm = float(np.linalg.norm(raw))
        if nrm <= state.norm_eps:
            return None
        return ProposedEvent(
            event_family="SINGLE_MODE",
            initiating_vertices=(v,),
            mode_updates={v: raw / nrm},
            label=instr.op_id,
            metadata={"instruction_kind": instr.kind, "neighbor": u, "cid": instr.target_constraint, "alpha": instr.alpha},
        )

    if instr.kind == "RESULTANT_MIX":
        assert instr.target_vertex is not None
        v = instr.target_vertex
        r_vec = np.zeros(state.mode_dim, dtype=np.float64)
        for cid in state.incident_constraint_ids(v):
            c = state.constraint(cid)
            u = c.other_endpoint(v)
            r_vec += c.transport_into(v, state.mode(u))
        if not ignore_state_memory and state.has_memory(v):
            mrec = state.memory_record(v)
            r_vec = r_vec + mrec.gamma * mrec.anchor
        rnrm = float(np.linalg.norm(r_vec))
        if rnrm <= state.norm_eps:
            return None
        w_hat = r_vec / rnrm
        raw = (1.0 - instr.alpha) * state.mode(v) + instr.alpha * w_hat
        nrm = float(np.linalg.norm(raw))
        if nrm <= state.norm_eps:
            return None
        return ProposedEvent(
            event_family="SINGLE_MODE",
            initiating_vertices=(v,),
            mode_updates={v: raw / nrm},
            label=instr.op_id,
            metadata={"instruction_kind": instr.kind, "alpha": instr.alpha},
        )

    if instr.kind == "CONCRETE_MODE":
        assert instr.target_vertex is not None and instr.concrete_vector is not None
        return ProposedEvent(
            event_family="SINGLE_MODE",
            initiating_vertices=(instr.target_vertex,),
            mode_updates={instr.target_vertex: instr.concrete_vector},
            label=instr.op_id,
            metadata={"instruction_kind": instr.kind},
        )

    raise ValueError(f"Unknown OpportunityInstruction kind {instr.kind!r}.")


def build_standard_covariant_schedule(
    state: RelationalState,
    active_vertices: list[VertexId] | None = None,
    alphas: tuple[float, ...] = (0.5, 1.0),
    include_resultant: bool = False,
    include_transport_flips: bool = True,
) -> list[OpportunityInstruction]:
    """Build deterministic exogenous local schedule over `active_vertices`."""
    verts = list(state.vertices) if active_vertices is None else list(active_vertices)
    v_set = set(verts)
    ops: list[OpportunityInstruction] = []

    if include_resultant:
        for v in verts:
            for a in alphas:
                ops.append(
                    OpportunityInstruction(
                        op_id=f"res_{v}_a{a:g}",
                        kind="RESULTANT_MIX",
                        target_vertex=v,
                        alpha=float(a),
                    )
                )

    for v in verts:
        for cid in state.incident_constraint_ids(v):
            for a in alphas:
                ops.append(
                    OpportunityInstruction(
                        op_id=f"nmix_{v}_{cid}_a{a:g}",
                        kind="NEIGHBOR_MIX",
                        target_vertex=v,
                        target_constraint=cid,
                        alpha=float(a),
                    )
                )

    if include_transport_flips:
        for cid in state.constraint_ids:
            c = state.constraint(cid)
            if c.u in v_set and c.v in v_set:
                ops.append(
                    OpportunityInstruction(
                        op_id=f"flip_{cid}",
                        kind="TRANSPORT_FLIP",
                        target_constraint=cid,
                    )
                )
    return ops


def classify_counterfactual_pair(
    ev_c: ProposedEventEvaluation | None,
    dec_c: AcceptanceDecision | None,
    ev_s: ProposedEventEvaluation | None,
    dec_s: AcceptanceDecision | None,
    seed_affected_set: set[ConstraintId],
    tol: float = DEFAULT_STRICT_TOL,
) -> dict[str, Any]:
    """
    Non-collapsed classification of a single opportunity evaluated in Branch C vs Branch S
    (Section 6).
    """
    acc_c = bool(dec_c is not None and dec_c.accepted)
    acc_s = bool(dec_s is not None and dec_s.accepted)

    outside_R_c = 0.0
    outside_B_c = 0.0
    outside_inc_cids: list[ConstraintId] = []
    if ev_c is not None and ev_c.admissible:
        for cid, rec in ev_c.constraint_deltas.items():
            if cid not in seed_affected_set:
                if rec.delta_mismatch > tol:
                    outside_R_c += rec.delta_mismatch
                    outside_inc_cids.append(cid)
                elif rec.delta_mismatch < -tol:
                    outside_B_c += -rec.delta_mismatch

    if acc_c and acc_s:
        assert ev_c is not None and ev_s is not None
        same_deltas = (
            set(ev_c.constraint_deltas.keys()) == set(ev_s.constraint_deltas.keys())
            and all(
                abs(ev_c.constraint_deltas[k].delta_mismatch - ev_s.constraint_deltas[k].delta_mismatch) <= tol
                for k in ev_c.constraint_deltas
            )
        )
        cls = "both_admissible_same_outcome" if same_deltas else "both_admissible_different_outcome"
        sub = cls
    elif (not acc_c) and acc_s:
        cls = "suppressed_by_seed"
        sub = cls
    elif acc_c and (not acc_s):
        assert ev_c is not None
        if ev_c.resolved_generated_R <= tol:
            cls = "newly_admissible_pure_resolution"
            sub = cls
        elif len(outside_inc_cids) == 0:
            cls = "newly_admissible_redistribution_within_seed"
            sub = (
                "within_seed_net_amplifying"
                if ev_c.net_resolved_mismatch_delta_L > tol
                else "within_seed_redistribution"
            )
        else:
            cls = "newly_admissible_secondary_generation_outside_seed"
            sub = (
                "secondary_outside_seed_net_amplifying"
                if ev_c.net_resolved_mismatch_delta_L > tol
                else "secondary_outside_seed_net_resolving_or_balanced"
            )
    else:
        cls = "both_inadmissible"
        sub = cls

    return {
        "primary_class": cls,
        "subclass": sub,
        "accepted_in_C": acc_c,
        "accepted_in_S": acc_s,
        "outside_seed_generated_R_in_C": outside_R_c,
        "outside_seed_resolved_B_in_C": outside_B_c,
        "outside_seed_increased_constraints_in_C": list(outside_inc_cids),
        "satisfies_section6_primary_target_witness": (
            cls == "newly_admissible_secondary_generation_outside_seed"
        ),
    }


def graph_total_mismatch(state: RelationalState, ignore_memory: bool = True) -> tuple[float, float]:
    prim = DotProductMismatch()
    rel = sum(
        prim.evaluate_constraint(state.constraint(cid), state.mode(state.constraint(cid).u), state.mode(state.constraint(cid).v))
        for cid in state.constraint_ids
    )
    mem = 0.0 if ignore_memory else sum(
        evaluate_memory_mismatch(state.mode(v), state.memory_record(v), prim)[0]
        for v in state.vertices
    )
    return float(rel), float(mem)


def run_matched_counterfactual_branches(
    pre_seed_state: RelationalState,
    seed_proposal: ProposedEvent,
    opportunity_schedule: list[OpportunityInstruction],
    profile_name: str = "P1_initiating_B1",
    n_periods: int = 4,
    ignore_state_memory: bool = True,
    adaptive_anchor_eta: float = 0.0,
    tol: float = DEFAULT_STRICT_TOL,
    record_full_traces: bool = True,
) -> dict[str, Any]:
    """
    Fork `pre_seed_state` into:
      - Branch C: Evaluate and commit `seed_proposal` (verifying it is admissible!).
      - Branch S: Skip `seed_proposal` (keeping exact `pre_seed_state`).
    Then deliver the exact same `opportunity_schedule` for `n_periods` to both branches,
    additionally running a concrete-write cross-check at every step where Branch C accepts!
    """
    pev = ProposedEventEvaluator()
    prof = AcceptanceProfile(profile_name, tol=tol)
    committer = AtomicEventCommitter(pev, prof, adaptive_anchor_eta=adaptive_anchor_eta)

    state_c = pre_seed_state.clone()
    state_s = pre_seed_state.clone()

    ev_seed, dec_seed, seed_committed = committer.evaluate_and_maybe_commit(
        state_c, seed_proposal, ignore_state_memory=ignore_state_memory
    )
    seed_cset = set(ev_seed.affected_constraints)
    v_dist, e_dist = compute_seed_footprint_distances(
        pre_seed_state, ev_seed.affected_constraints, ev_seed.write_vertices
    )

    init_rel_pre, init_mem_pre = graph_total_mismatch(pre_seed_state, ignore_memory=ignore_state_memory)
    init_rel_c, init_mem_c = graph_total_mismatch(state_c, ignore_memory=ignore_state_memory)

    traces_c: list[dict[str, Any]] = []
    traces_s: list[dict[str, Any]] = []
    step_comparisons: list[dict[str, Any]] = []

    cum_b_c = ev_seed.resolved_benefit_B if seed_committed else 0.0
    cum_r_c = ev_seed.resolved_generated_R if seed_committed else 0.0
    cum_b_s = 0.0
    cum_r_s = 0.0

    ever_affected_outside_seed_c: set[ConstraintId] = set()
    ever_generated_outside_seed_c: set[ConstraintId] = set()
    max_e_dist_generated_c = 0

    total_ops = n_periods * len(opportunity_schedule)
    for step_idx in range(total_ops):
        instr = opportunity_schedule[step_idx % len(opportunity_schedule)]

        prop_c = instantiate_instruction(state_c, instr, ignore_state_memory=ignore_state_memory)
        prop_s = instantiate_instruction(state_s, instr, ignore_state_memory=ignore_state_memory)

        # Evaluate frozen BEFORE committing on either branch so concrete-write cross-check is exact!
        ev_c = pev.evaluate(state_c, prop_c, ignore_state_memory=ignore_state_memory) if prop_c is not None else None
        dec_c = prof.decide(ev_c) if ev_c is not None else None

        ev_s = pev.evaluate(state_s, prop_s, ignore_state_memory=ignore_state_memory) if prop_s is not None else None
        dec_s = prof.decide(ev_s) if ev_s is not None else None

        # Concrete-write control: if prop_c exists, evaluate that EXACT concrete write on current `state_s`
        # AND on `pre_seed_state`!
        concrete_c_on_cur_s_acc = None
        concrete_c_on_pre_seed_acc = None
        if prop_c is not None:
            ev_cc_s = pev.evaluate(state_s, prop_c, ignore_state_memory=ignore_state_memory)
            concrete_c_on_cur_s_acc = prof.decide(ev_cc_s).accepted
            ev_cc_0 = pev.evaluate(pre_seed_state, prop_c, ignore_state_memory=ignore_state_memory)
            concrete_c_on_pre_seed_acc = prof.decide(ev_cc_0).accepted

        pair_cls = classify_counterfactual_pair(ev_c, dec_c, ev_s, dec_s, seed_cset, tol=tol)

        # Commit accepted updates independently on Branch C and Branch S
        comm_c = False
        if prop_c is not None and dec_c is not None and dec_c.accepted:
            _, _, comm_c = committer.evaluate_and_maybe_commit(
                state_c, prop_c, ignore_state_memory=ignore_state_memory
            )
            if comm_c and ev_c is not None:
                cum_b_c += ev_c.resolved_benefit_B
                cum_r_c += ev_c.resolved_generated_R
                for cid, rec in ev_c.constraint_deltas.items():
                    if cid not in seed_cset and abs(rec.delta_mismatch) > tol:
                        ever_affected_outside_seed_c.add(cid)
                        if rec.delta_mismatch > tol:
                            ever_generated_outside_seed_c.add(cid)
                            max_e_dist_generated_c = max(max_e_dist_generated_c, e_dist[cid])

        comm_s = False
        if prop_s is not None and dec_s is not None and dec_s.accepted:
            _, _, comm_s = committer.evaluate_and_maybe_commit(
                state_s, prop_s, ignore_state_memory=ignore_state_memory
            )
            if comm_s and ev_s is not None:
                cum_b_s += ev_s.resolved_benefit_B
                cum_r_s += ev_s.resolved_generated_R

        if record_full_traces:
            def pack_ev(ev_obj: ProposedEventEvaluation | None, dec_obj: AcceptanceDecision | None, comm: bool) -> dict[str, Any]:
                if ev_obj is None or dec_obj is None:
                    return {"instantiated": False, "accepted": False, "committed": False}
                max_v_d = max((v_dist[v] for v in ev_obj.write_vertices), default=0)
                max_e_d = max((e_dist[c] for c in ev_obj.affected_constraints), default=0)
                return {
                    "instantiated": True,
                    "label": ev_obj.proposal.label,
                    "initiating_vertices": list(ev_obj.initiating_vertices),
                    "read_vertices": list(ev_obj.score_read_vertices),
                    "write_vertices": list(ev_obj.write_vertices),
                    "write_constraints": list(ev_obj.write_constraints),
                    "affected_constraints": list(ev_obj.affected_constraints),
                    "score_delta": dec_obj.scalar_delta,
                    "accepted": dec_obj.accepted,
                    "committed": comm,
                    "reason": dec_obj.reason,
                    "B": ev_obj.resolved_benefit_B,
                    "R": ev_obj.resolved_generated_R,
                    "delta_L": ev_obj.net_resolved_mismatch_delta_L,
                    "memory_delta": ev_obj.net_memory_delta_L_mem,
                    "max_write_vertex_distance_from_seed": max_v_d,
                    "max_affected_edge_distance_from_seed": max_e_d,
                    "constraint_deltas": {
                        str(k): {
                            "delta": r.delta_mismatch,
                            "edge_distance_from_seed": e_dist[k],
                        }
                        for k, r in ev_obj.constraint_deltas.items()
                        if abs(r.delta_mismatch) > 1e-13
                    },
                }

            traces_c.append({"step": step_idx, "op_id": instr.op_id, **pack_ev(ev_c, dec_c, comm_c)})
            traces_s.append({"step": step_idx, "op_id": instr.op_id, **pack_ev(ev_s, dec_s, comm_s)})

        if comm_c or comm_s:
            step_comparisons.append({
                "step": step_idx,
                "op_id": instr.op_id,
                **pair_cls,
                "concrete_c_accepted_on_current_S": concrete_c_on_cur_s_acc,
                "concrete_c_accepted_on_pre_seed": concrete_c_on_pre_seed_acc,
                "C_delta_L": ev_c.net_resolved_mismatch_delta_L if ev_c is not None else 0.0,
                "S_delta_L": ev_s.net_resolved_mismatch_delta_L if ev_s is not None else 0.0,
            })

    final_rel_c, final_mem_c = graph_total_mismatch(state_c, ignore_memory=ignore_state_memory)
    final_rel_s, final_mem_s = graph_total_mismatch(state_s, ignore_memory=ignore_state_memory)

    return {
        "profile": profile_name,
        "seed_event": {
            "label": seed_proposal.label,
            "committed_in_C": seed_committed,
            "reason": dec_seed.reason,
            "score_delta": dec_seed.scalar_delta,
            "B": ev_seed.resolved_benefit_B,
            "R": ev_seed.resolved_generated_R,
            "delta_L": ev_seed.net_resolved_mismatch_delta_L,
            "affected_constraints": list(ev_seed.affected_constraints),
        },
        "summary": {
            "pre_seed_relational_L": init_rel_pre,
            "post_seed_relational_L_in_C": init_rel_c,
            "final_relational_L_C": final_rel_c,
            "final_relational_L_S": final_rel_s,
            "final_memory_L_C": final_mem_c,
            "final_memory_L_S": final_mem_s,
            "cumulative_B_C": cum_b_c,
            "cumulative_R_C": cum_r_c,
            "cumulative_B_S": cum_b_s,
            "cumulative_R_S": cum_r_s,
            "accepted_post_seed_count_C": sum(1 for x in step_comparisons if x["accepted_in_C"]),
            "accepted_post_seed_count_S": sum(1 for x in step_comparisons if x["accepted_in_S"]),
            "outside_seed_ever_affected_count_C": len(ever_affected_outside_seed_c),
            "outside_seed_ever_mismatch_increased_count_C": len(ever_generated_outside_seed_c),
            "max_edge_distance_with_generated_mismatch_C": max_e_dist_generated_c,
            "active_step_comparisons": step_comparisons,
        },
        "traces_C": traces_c,
        "traces_S": traces_s,
        "final_state_C": state_c,
        "final_state_S": state_s,
        "vertex_distances": {str(k): v for k, v in v_dist.items()},
        "edge_distances": {str(k): v for k, v in e_dist.items()},
    }
