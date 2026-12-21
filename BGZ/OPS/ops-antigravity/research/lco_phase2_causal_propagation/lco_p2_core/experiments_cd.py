"""
Experiments C and D (+ Section 12) — Causal Continuation Depth, Intermediate
Counterfactual Skip Forks, Receiving-Neighborhood Structure, and Collective
Orientation Diagnostics (Sections 7, 8, & 12).
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any, Sequence

import numpy as np

from .counterfactual_harness import (
    OpportunityInstruction,
    classify_counterfactual_pair,
    compute_seed_footprint_distances,
    graph_total_mismatch,
    instantiate_instruction,
)
from .evaluator import (
    DotProductMismatch,
    NeighborhoodEvaluator,
    ProposedEvent,
    ProposedEventEvaluator,
)
from .experiments_ab import (
    build_minimal_5node_redistributive_witness,
    build_minimal_net_amplifying_domino_witness,
)
from .preflight_reproduction import build_w1_to_w5_witnesses
from .profiles import DEFAULT_STRICT_TOL, AcceptanceProfile
from .state import (
    RelationalConstraint,
    RelationalState,
    check_representational_equivalence,
)


_PRIM = DotProductMismatch()
_NEV = NeighborhoodEvaluator(_PRIM)


def _edge_ell(st: RelationalState, cid: Any) -> float:
    c = st.constraint(cid)
    return _PRIM.evaluate_constraint(c, st.mode(c.u), st.mode(c.v))


def _mean_graph_dispersion(st: RelationalState, ignore_memory: bool = True) -> float:
    vals = []
    for v in st.vertices:
        nb = _NEV.evaluate_vertex(st, v, ignore_state_memory=ignore_memory)
        vals.append(nb.combined_dispersion if not ignore_memory else nb.relational_dispersion)
    return float(np.mean(vals)) if vals else 0.0


# =============================================================================
# SECTION 7 — EXPERIMENT C: CAUSAL CONTINUATION & INTERMEDIATE SKIP FORKS
# =============================================================================

OUTCOME_CLASSES_SECTION7: tuple[str, ...] = (
    "immediate_absorption",
    "local_redistribution",
    "secondary_generation_followed_by_termination",
    "multi_hop_secondary_generation",
    "recurrence",
    "unresolved_continuation_within_budget",
)


def run_continuation_with_tracking(
    pre_seed_state: RelationalState,
    seed_proposal: ProposedEvent,
    schedule: Sequence[OpportunityInstruction],
    profile_name: str = "P1_initiating_B1",
    n_periods: int = 2,
    ignore_state_memory: bool = True,
    force_skip_accepted_indices_in_c: set[int] | None = None,
    force_block_op_ids_in_c: set[str] | None = None,
) -> dict[str, Any]:
    """
    Runs matched `Branch C` vs `Branch S` continuation while tracking:
      - Causal event depth (accepted post-seed events in C),
      - Maximum vertex & edge distance reached from seed footprint,
      - Newly affected relations & newly generated mismatch outside seed,
      - Previously generated mismatch subsequently resolved (exact per-edge excess tracking!),
      - Full-state recurrence key (`full_state_recurrence_key` + scheduler period boundary),
      - Stationarity at final pass (`accepted_in_last_period == 0`),
      - Exact classification into Section 7's 6 outcome classes.
    Supports both `force_skip_accepted_indices_in_c` and `force_block_op_ids_in_c`
    to execute mandatory intermediate counterfactual skip forks across all periods!
    """
    pev = ProposedEventEvaluator()
    prof = AcceptanceProfile(profile_name, tol=DEFAULT_STRICT_TOL)
    skip_c_indices = set(force_skip_accepted_indices_in_c or ())
    block_c_ops = set(force_block_op_ids_in_c or ())

    ev_seed = pev.evaluate(pre_seed_state, seed_proposal, ignore_state_memory=ignore_state_memory)
    dec_seed = prof.decide(ev_seed)
    if not dec_seed.accepted:
        raise ValueError(f"Seed proposal {seed_proposal.label} not accepted under {profile_name}")

    seed_cset = set(ev_seed.affected_constraints)
    v_dist, e_dist = compute_seed_footprint_distances(
        pre_seed_state, ev_seed.affected_constraints, ev_seed.write_vertices
    )

    st_c = pre_seed_state.with_updates(
        mode_updates=seed_proposal.mode_updates,
        transport_updates=seed_proposal.transport_updates,
    )
    st_s = pre_seed_state.clone()

    pre_seed_ell = {cid: _edge_ell(pre_seed_state, cid) for cid in pre_seed_state.constraint_ids}
    excess_above_pre_seed = {
        cid: max(0.0, _edge_ell(st_c, cid) - pre_seed_ell[cid])
        for cid in st_c.constraint_ids
    }

    seen_constraints_c = set(seed_cset)
    ever_secondary_generated_outside_seed = False
    secondary_generation_hop_depths: list[int] = []
    max_v_dist_affected = 0
    max_e_dist_secondary_gen = 0

    cum_B_c = ev_seed.resolved_benefit_B
    cum_R_c = ev_seed.resolved_generated_R
    cum_newly_generated_outside_seed = 0.0
    cum_prev_generated_subsequently_resolved = 0.0

    cum_B_s = 0.0
    cum_R_s = 0.0

    accepted_events_c: list[dict[str, Any]] = []
    accepted_count_c = 0
    would_accept_counter_c = 0
    accepted_in_period_c: list[int] = []

    visited_period_states_c: set[bytes] = {st_c.full_state_recurrence_key(scheduler_phase=0)}
    exact_recurrence_detected = False

    for p_idx in range(n_periods):
        acc_this_period = 0
        for s_idx, instr in enumerate(schedule):
            prop_c = instantiate_instruction(st_c, instr, ignore_state_memory=ignore_state_memory)
            prop_s = instantiate_instruction(st_s, instr, ignore_state_memory=ignore_state_memory)

            ev_c = pev.evaluate(st_c, prop_c, ignore_state_memory=ignore_state_memory) if prop_c else None
            ev_s = pev.evaluate(st_s, prop_s, ignore_state_memory=ignore_state_memory) if prop_s else None
            dec_c = prof.decide(ev_c) if ev_c else None
            dec_s = prof.decide(ev_s) if ev_s else None

            cls_info = classify_counterfactual_pair(ev_c, dec_c, ev_s, dec_s, seed_cset)

            if dec_s is not None and dec_s.accepted and prop_s is not None and ev_s is not None:
                st_s = st_s.with_updates(
                    mode_updates=prop_s.mode_updates,
                    transport_updates=prop_s.transport_updates,
                )
                cum_B_s += ev_s.resolved_benefit_B
                cum_R_s += ev_s.resolved_generated_R

            if dec_c is not None and dec_c.accepted and prop_c is not None and ev_c is not None:
                if instr.op_id in block_c_ops:
                    continue
                would_accept_counter_c += 1
                if would_accept_counter_c in skip_c_indices:
                    continue

                accepted_count_c += 1
                acc_this_period += 1

                newly_aff = [cid for cid in ev_c.affected_constraints if cid not in seen_constraints_c]
                seen_constraints_c.update(ev_c.affected_constraints)

                outside_gen = 0.0
                outside_gen_edges: list[Any] = []
                prev_gen_resolved_this_step = 0.0

                for cid, rec in ev_c.constraint_deltas.items():
                    d_ell = rec.delta_mismatch
                    if cid not in seed_cset and d_ell > DEFAULT_STRICT_TOL:
                        outside_gen += d_ell
                        outside_gen_edges.append(cid)
                        ed = e_dist.get(cid, -1)
                        if ed > max_e_dist_secondary_gen:
                            max_e_dist_secondary_gen = ed
                    if d_ell < -DEFAULT_STRICT_TOL and excess_above_pre_seed[cid] > DEFAULT_STRICT_TOL:
                        resolved_from_prev_gen = min(excess_above_pre_seed[cid], -d_ell)
                        prev_gen_resolved_this_step += resolved_from_prev_gen

                st_c = st_c.with_updates(
                    mode_updates=prop_c.mode_updates,
                    transport_updates=prop_c.transport_updates,
                )
                for cid in ev_c.affected_constraints:
                    excess_above_pre_seed[cid] = max(0.0, _edge_ell(st_c, cid) - pre_seed_ell[cid])

                cum_B_c += ev_c.resolved_benefit_B
                cum_R_c += ev_c.resolved_generated_R
                cum_newly_generated_outside_seed += outside_gen
                cum_prev_generated_subsequently_resolved += prev_gen_resolved_this_step

                step_max_v_dist = max((v_dist.get(v, 0) for v in ev_c.affected_neighborhood_vertices), default=0)
                if step_max_v_dist > max_v_dist_affected:
                    max_v_dist_affected = step_max_v_dist

                is_true_secondary_gen = bool(
                    (not (dec_s is not None and dec_s.accepted)) and len(outside_gen_edges) > 0
                )
                if is_true_secondary_gen:
                    ever_secondary_generated_outside_seed = True
                    max_edge_d = max((e_dist.get(cid, 0) for cid in outside_gen_edges), default=0)
                    secondary_generation_hop_depths.append(max_edge_d)

                rel_L_after, mem_L_after = graph_total_mismatch(st_c, ignore_memory=ignore_state_memory)
                mean_disp = _mean_graph_dispersion(st_c, ignore_memory=ignore_state_memory)

                accepted_events_c.append({
                    "causal_event_depth": accepted_count_c,
                    "period": p_idx,
                    "schedule_slot": s_idx,
                    "op_id": instr.op_id,
                    "target_vertex": instr.target_vertex,
                    "counterfactual_class_vs_current_S": cls_info["primary_class"],
                    "accepted_in_parallel_S": bool(dec_s is not None and dec_s.accepted),
                    "B": ev_c.resolved_benefit_B,
                    "R": ev_c.resolved_generated_R,
                    "delta_L": ev_c.net_resolved_mismatch_delta_L,
                    "newly_affected_constraints": newly_aff,
                    "outside_seed_generated_R": outside_gen,
                    "outside_seed_generated_edges": outside_gen_edges,
                    "previously_generated_mismatch_resolved": prev_gen_resolved_this_step,
                    "max_vertex_distance_step": step_max_v_dist,
                    "max_edge_distance_secondary_gen_so_far": max_e_dist_secondary_gen,
                    "cumulative_B": cum_B_c,
                    "cumulative_R": cum_R_c,
                    "total_relational_L_after": rel_L_after,
                    "mean_vertex_dispersion_after": mean_disp,
                    "total_memory_after": mem_L_after,
                })

        accepted_in_period_c.append(acc_this_period)
        state_key = st_c.full_state_recurrence_key(scheduler_phase=0)
        if acc_this_period > 0 and state_key in visited_period_states_c:
            exact_recurrence_detected = True
        visited_period_states_c.add(state_key)

    terminated_within_budget = (len(accepted_in_period_c) > 0 and accepted_in_period_c[-1] == 0)

    distinct_sec_hops = sorted(set(secondary_generation_hop_depths))
    if exact_recurrence_detected:
        outcome_class = "recurrence"
    elif not terminated_within_budget:
        outcome_class = "unresolved_continuation_within_budget"
    elif accepted_count_c == 0:
        outcome_class = "immediate_absorption"
    elif not ever_secondary_generated_outside_seed:
        outcome_class = "local_redistribution"
    elif max(distinct_sec_hops, default=0) >= 2 and len(secondary_generation_hop_depths) >= 2:
        outcome_class = "multi_hop_secondary_generation"
    else:
        outcome_class = "secondary_generation_followed_by_termination"

    pre_L, _ = graph_total_mismatch(pre_seed_state, ignore_memory=ignore_state_memory)
    fin_L_c, _ = graph_total_mismatch(st_c, ignore_memory=ignore_state_memory)
    fin_L_s, _ = graph_total_mismatch(st_s, ignore_memory=ignore_state_memory)

    return {
        "outcome_class": outcome_class,
        "terminated_within_budget": terminated_within_budget,
        "exact_recurrence_detected": exact_recurrence_detected,
        "accepted_post_seed_events_C": accepted_count_c,
        "accepted_per_period_C": accepted_in_period_c,
        "max_vertex_distance_reached_C": max_v_dist_affected,
        "max_edge_distance_secondary_generation_C": max_e_dist_secondary_gen,
        "distinct_secondary_generation_edge_hops": distinct_sec_hops,
        "pre_seed_L": pre_L,
        "post_seed_L_C": pre_L + ev_seed.net_resolved_mismatch_delta_L,
        "final_L_C": fin_L_c,
        "final_L_S": fin_L_s,
        "cumulative_B_C": cum_B_c,
        "cumulative_R_C": cum_R_c,
        "cumulative_B_S": cum_B_s,
        "cumulative_R_S": cum_R_s,
        "cumulative_outside_seed_generated_R_C": cum_newly_generated_outside_seed,
        "cumulative_previously_generated_subsequently_resolved_C": cum_prev_generated_subsequently_resolved,
        "standing_excess_mismatch_above_pre_seed_C": float(sum(excess_above_pre_seed.values())),
        "accepted_event_trace_C": accepted_events_c,
    }


def _build_c0a_immediate_resistance_fixture(alphas: tuple[float, ...] = (0.50, 1.0)):
    east = np.array([1.0, 0.0])
    west = np.array([-1.0, 0.0])
    north = np.array([0.0, 1.0])

    modes = {"hub": east.copy(), "u1": east.copy(), "u2": east.copy(), "u3": west.copy()}
    clique_nodes = ["u1", "c1", "c2", "c3", "c4", "c5", "c6", "c7"]
    for cn in clique_nodes[1:]:
        modes[cn] = east.copy()

    cs = [
        RelationalConstraint("e_h_u1", "hub", "u1", 2, sign_bit=0),
        RelationalConstraint("e_h_u2", "hub", "u2", 2, sign_bit=0),
        RelationalConstraint("e_h_u3", "hub", "u3", 2, sign_bit=0),
    ]
    for i in range(len(clique_nodes)):
        for j in range(i + 1, len(clique_nodes)):
            u, v = clique_nodes[i], clique_nodes[j]
            cs.append(RelationalConstraint(f"e_clq_{u}_{v}", u, v, 2, sign_bit=0))

    st = RelationalState(2, modes, cs)
    seed = ProposedEvent("SINGLE_MODE", initiating_vertices=("hub",), mode_updates={"hub": north}, label="C0a_seed")
    sched: list[OpportunityInstruction] = []
    for v in clique_nodes:
        for cid in st.incident_constraint_ids(v):
            for a in alphas:
                sched.append(OpportunityInstruction(f"nmix_{v}_{cid}_{a:g}", "NEIGHBOR_MIX", v, cid, a))
    return st, seed, sched


def _build_c1_bw1_attenuating_chain(tail_hops: int = 4):
    east = np.array([1.0, 0.0])
    west = np.array([-1.0, 0.0])
    north = np.array([0.0, 1.0])

    modes = {"hub": east.copy(), "u1": east.copy(), "u2": east.copy(), "u3": west.copy()}
    cs = [
        RelationalConstraint("e_h_u1", "hub", "u1", 2, sign_bit=0),
        RelationalConstraint("e_h_u2", "hub", "u2", 2, sign_bit=0),
        RelationalConstraint("e_h_u3", "hub", "u3", 2, sign_bit=0),
    ]
    chain_nodes = ["u1"] + [f"out_{k}" for k in range(1, tail_hops + 1)]
    for k in range(1, tail_hops + 1):
        modes[f"out_{k}"] = east.copy()
        cs.append(RelationalConstraint(f"e_tail_{k}", chain_nodes[k - 1], chain_nodes[k], 2, sign_bit=0))

    st = RelationalState(2, modes, cs)
    seed = ProposedEvent("SINGLE_MODE", initiating_vertices=("hub",), mode_updates={"hub": north}, label="C1_seed_hub_north")

    sched = [
        OpportunityInstruction("hop1_u1_from_hub", "NEIGHBOR_MIX", "u1", "e_h_u1", 0.5),
    ] + [
        OpportunityInstruction(f"hop{k+1}_{chain_nodes[k]}_from_prev", "NEIGHBOR_MIX", chain_nodes[k], f"e_tail_{k}", 0.5)
        for k in range(1, tail_hops)
    ] + [
        # Include terminal leaf snap opportunity so final sweep can also resolve tail end if admissible
        OpportunityInstruction(f"leaf_out_{tail_hops}_from_prev", "NEIGHBOR_MIX", f"out_{tail_hops}", f"e_tail_{tail_hops}", 1.0)
    ]
    return st, seed, sched


def _build_c3_w3_extended_chain(outer_hops: int = 3):
    st_w3, seed_w3, _ = build_w1_to_w5_witnesses()["W3"]
    modes = {v: st_w3.mode(v) for v in st_w3.vertices}
    cs = [st_w3.constraint(cid) for cid in st_w3.constraint_ids]

    mu0 = st_w3.mode("u")
    prev = "u"
    for k in range(1, outer_hops + 1):
        wid = f"w_{k}"
        modes[wid] = mu0.copy()
        cs.append(RelationalConstraint(f"e_outer_{k}", prev, wid, st_w3.mode_dim, sign_bit=0))
        prev = wid

    st_ext = RelationalState(st_w3.mode_dim, modes, cs)
    sched = (
        [OpportunityInstruction(f"nmix_u_e_uv_{a:g}", "NEIGHBOR_MIX", "u", "e_uv", a) for a in (0.25, 0.5, 1.0)]
        + [OpportunityInstruction(f"nmix_v_e_uv_{a:g}", "NEIGHBOR_MIX", "v", "e_uv", a) for a in (0.25, 0.5, 1.0)]
        + [OpportunityInstruction("nmix_u_eu0_0.5", "NEIGHBOR_MIX", "u", "eu_0", 0.5)]
        + [OpportunityInstruction("nmix_v_ev0_0.5", "NEIGHBOR_MIX", "v", "ev_0", 0.5)]
        + [
            OpportunityInstruction(f"nmix_w{k}_from_prev_0.5", "NEIGHBOR_MIX", f"w_{k}", f"e_outer_{k}", 0.5)
            for k in range(1, outer_hops + 1)
        ]
    )
    return st_ext, seed_w3, sched


def run_experiment_c_causal_continuation() -> dict[str, Any]:
    """
    Section 7 — Experiment C: Causal Continuation Depth, Attenuation vs Net-Amplifying
    Multi-Hop Cascades, Subsequent Resolution of Generated Mismatch, and Intermediate
    Counterfactual Skip Forks.
    """
    # 1a. Discrete-step immediate resistance (`alphas = (0.50, 1.0)`) -> `immediate_absorption` (`0` events)
    st_c0a, seed_c0a, sched_c0a_disc = _build_c0a_immediate_resistance_fixture(alphas=(0.50, 1.0))
    res_c0a_disc = run_continuation_with_tracking(st_c0a, seed_c0a, sched_c0a_disc, n_periods=2)

    # 1b. Small-step continuous regime on same K_6 clique (`alphas = (0.10, 0.25, 0.50, 1.0)`) -> O(1/K) micro-tilt
    _, _, sched_c0a_cont = _build_c0a_immediate_resistance_fixture(alphas=(0.10, 0.25, 0.50, 1.0))
    res_c0a_cont = run_continuation_with_tracking(st_c0a, seed_c0a, sched_c0a_cont, n_periods=2)

    # 1c. Local redistribution / resolution without outside-seed mismatch generation (`W3` step-1 full copy)
    st_w3_0, seed_w3_0, _ = build_w1_to_w5_witnesses()["W3"]
    res_c0c_local = run_continuation_with_tracking(
        st_w3_0,
        seed_w3_0,
        [OpportunityInstruction("w3_u_snap_e_uv", "NEIGHBOR_MIX", "u", "e_uv", 1.0)],
        n_periods=2,
    )

    # 2. Single-hop secondary generation followed by termination (`BW1`, 5 nodes)
    st_bw1, seed_bw1, _, instr_bw1 = build_minimal_5node_redistributive_witness()
    res_c0b_single = run_continuation_with_tracking(st_bw1, seed_bw1, [instr_bw1], n_periods=2)

    # 3. Multi-hop attenuating chain (`BW1` + 4-hop tail, run to convergence `n_periods=180`)
    st_c1, seed_c1, sched_c1 = _build_c1_bw1_attenuating_chain(tail_hops=4)
    sched_c1_hops_only = sched_c1[:-1]
    res_c1_full = run_continuation_with_tracking(st_c1, seed_c1, sched_c1, n_periods=180)

    c1_base_1pass = run_continuation_with_tracking(st_c1, seed_c1, sched_c1_hops_only, n_periods=1)
    c1_skip_forks: dict[str, Any] = {}
    for k_skip in (1, 2, 3, 4):
        fork_res = run_continuation_with_tracking(
            st_c1, seed_c1, sched_c1_hops_only, n_periods=1, force_skip_accepted_indices_in_c={k_skip}
        )
        c1_skip_forks[f"skip_accepted_event_{k_skip}"] = {
            "accepted_post_seed_events_C": fork_res["accepted_post_seed_events_C"],
            "max_edge_distance_secondary_generation_C": fork_res["max_edge_distance_secondary_generation_C"],
            "accepted_ops": [e["op_id"] for e in fork_res["accepted_event_trace_C"]],
        }

    # 4. 4-Stage Net-Amplifying Domino Cascade (`BW3`, `n_stages=4`) + Permanent Stage-Skip Forks!
    st_c2, seed_c2, sched_c2 = build_minimal_net_amplifying_domino_witness(n_stages=4)
    res_c2_domino = run_continuation_with_tracking(st_c2, seed_c2, sched_c2, n_periods=2)

    c2_skip_forks: dict[str, Any] = {}
    for k_skip in (1, 2, 3, 4):
        blocked_op = sched_c2[k_skip - 1].op_id
        fork_res = run_continuation_with_tracking(
            st_c2, seed_c2, sched_c2, n_periods=2, force_block_op_ids_in_c={blocked_op}
        )
        c2_skip_forks[f"skip_stage_{k_skip}"] = {
            "blocked_op_id": blocked_op,
            "accepted_post_seed_events_C": fork_res["accepted_post_seed_events_C"],
            "max_edge_distance_secondary_generation_C": fork_res["max_edge_distance_secondary_generation_C"],
            "final_L_C": fork_res["final_L_C"],
            "accepted_ops": [e["op_id"] for e in fork_res["accepted_event_trace_C"]],
        }

    # 5. W3 extended with 3-hop outer aligned chain (`n_periods=4`, bounded-budget continuation)
    st_c3, seed_c3, sched_c3 = _build_c3_w3_extended_chain(outer_hops=3)
    res_c3_w3_ext = run_continuation_with_tracking(st_c3, seed_c3, sched_c3, n_periods=4)

    return {
        "C0a_immediate_resistance": res_c0a_disc,
        "C0a_small_step_continuous_micro_tilt": res_c0a_cont,
        "C0c_local_redistribution_without_outside_gen": res_c0c_local,
        "C0b_single_hop_secondary_then_termination": res_c0b_single,
        "C1_BW1_attenuating_chain": res_c1_full,
        "C1_1pass_baseline_for_skip_forks": {
            "accepted_post_seed_events_C": c1_base_1pass["accepted_post_seed_events_C"],
            "max_edge_distance_secondary_generation_C": c1_base_1pass["max_edge_distance_secondary_generation_C"],
            "accepted_ops": [e["op_id"] for e in c1_base_1pass["accepted_event_trace_C"]],
        },
        "C1_intermediate_skip_forks": c1_skip_forks,
        "C2_BW3_domino_4stage": res_c2_domino,
        "C2_intermediate_skip_forks": c2_skip_forks,
        "C3_W3_extended_3hop_chain": res_c3_w3_ext,
    }


# =============================================================================
# SECTIONS 8 & 12 — EXPERIMENT D: RECEIVING STRUCTURE & COLLECTIVE ORIENTATION
# =============================================================================

def compute_collective_orientation_diagnostics(
    initial_state: RelationalState,
    final_state: RelationalState,
    receiving_vertices: Sequence[str],
    boundary_constraints: Sequence[str],
    internal_constraints: Sequence[str],
) -> dict[str, Any]:
    M0 = np.vstack([initial_state.mode(v) for v in receiving_vertices])
    M1 = np.vstack([final_state.mode(v) for v in receiving_vertices])
    n_recv, dim = M0.shape

    int_before = float(np.mean([_edge_ell(initial_state, cid) for cid in internal_constraints]))
    int_after = float(np.mean([_edge_ell(final_state, cid) for cid in internal_constraints]))
    bnd_before = float(sum(_edge_ell(initial_state, cid) for cid in boundary_constraints))
    bnd_after = float(sum(_edge_ell(final_state, cid) for cid in boundary_constraints))

    transports_unchanged = all(
        np.allclose(initial_state.constraint(cid).u_to_v, final_state.constraint(cid).u_to_v)
        for cid in internal_constraints
    )

    r0 = np.mean(M0, axis=0)
    r1 = np.mean(M1, axis=0)
    conc0 = float(np.linalg.norm(r0))
    conc1 = float(np.linalg.norm(r1))
    if conc0 > 1e-12 and conc1 > 1e-12:
        cos_ang = float(np.clip(np.dot(r0 / conc0, r1 / conc1), -1.0, 1.0))
        mean_rot_deg = float(math.degrees(math.acos(cos_ang)))
    else:
        mean_rot_deg = 0.0

    u_svd, _, vt_svd = np.linalg.svd(M1.T @ M0, full_matrices=True)
    Q_recv = u_svd @ vt_svd

    raw_sq = float(np.sum((M1 - M0) ** 2))
    resid_sq = float(np.sum((M1 - (M0 @ Q_recv.T)) ** 2))
    raw_rms = math.sqrt(raw_sq / n_recv)
    resid_rms = math.sqrt(resid_sq / n_recv)
    rigid_fraction = float(1.0 - (resid_sq / raw_sq)) if raw_sq > 1e-16 else 0.0

    return {
        "internal_mean_mismatch_before": int_before,
        "internal_mean_mismatch_after": int_after,
        "internal_mean_mismatch_delta": int_after - int_before,
        "initial_directional_concentration": conc0,
        "final_directional_concentration": conc1,
        "internal_transports_unchanged": transports_unchanged,
        "boundary_total_mismatch_before": bnd_before,
        "boundary_total_mismatch_after": bnd_after,
        "boundary_total_mismatch_delta": bnd_after - bnd_before,
        "mean_resultant_rotation_deg": mean_rot_deg,
        "procrustes_Q_minus_I_frobenius": float(np.linalg.norm(Q_recv - np.eye(dim), ord="fro")),
        "raw_vertex_displacement_rms": raw_rms,
        "residual_internal_deformation_rms": resid_rms,
        "rigid_collective_reorientation_fraction": rigid_fraction,
    }


def _generate_receiving_modes_r4(spread_kind: str) -> dict[str, np.ndarray]:
    recv_ids = [f"r_{i}" for i in range(8)]
    if spread_kind == "perfect":
        theta = 0.0
    elif spread_kind == "tight":
        theta = math.radians(7.5)
    elif spread_kind == "loose":
        theta = math.radians(38.0)
    else:
        raise ValueError(f"Unknown spread_kind: {spread_kind}")

    modes: dict[str, np.ndarray] = {}
    for i, rid in enumerate(recv_ids):
        phi = 2.0 * math.pi * i / 8.0
        v = np.array([
            math.cos(theta),
            0.0,
            math.sin(theta) * math.cos(phi),
            math.sin(theta) * math.sin(phi),
        ], dtype=np.float64)
        modes[rid] = v / np.linalg.norm(v)
    return modes


def build_receiving_neighborhood_fixture(
    topology: str,
    spread_kind: str,
    interface_contacts: int = 1,
):
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])

    recv_modes = _generate_receiving_modes_r4(spread_kind)
    modes: dict[str, np.ndarray] = {"s_0": e0.copy(), **recv_modes}
    cs: list[RelationalConstraint] = []

    boundary_cids: list[str] = []
    for k in range(interface_contacts):
        cid = f"e_bnd_s0_r{k}"
        cs.append(RelationalConstraint(cid, "s_0", f"r_{k}", 4, sign_bit=0))
        boundary_cids.append(cid)

    for i in range(4 - interface_contacts):
        pid = f"s0_pad_{i}"
        modes[pid] = e0.copy()
        cs.append(RelationalConstraint(f"e_s0_pad_{i}", "s_0", pid, 4, sign_bit=0))

    for j in range(2):
        nid = f"s0_neg_{j}"
        modes[nid] = -e0.copy()
        cs.append(RelationalConstraint(f"e_s0_neg_{j}", "s_0", nid, 4, sign_bit=0))

    modes["s0_guide"] = e1.copy()
    cs.append(RelationalConstraint("e_s0_guide", "s_0", "s0_guide", 4, sign_bit=0))

    internal_cids: list[str] = []
    if topology == "sparse_C8":
        for i in range(8):
            j = (i + 1) % 8
            cid = f"e_int_{i}_{j}"
            cs.append(RelationalConstraint(cid, f"r_{i}", f"r_{j}", 4, sign_bit=0))
            internal_cids.append(cid)
    elif topology == "dense_K8":
        for i in range(8):
            for j in range(i + 1, 8):
                cid = f"e_int_{i}_{j}"
                cs.append(RelationalConstraint(cid, f"r_{i}", f"r_{j}", 4, sign_bit=0))
                internal_cids.append(cid)
    else:
        raise ValueError(f"Unknown topology: {topology}")

    st = RelationalState(4, modes, cs)
    seed = ProposedEvent(
        "SINGLE_MODE",
        initiating_vertices=("s_0",),
        mode_updates={"s_0": e1.copy()},
        label=f"D_seed_{topology}_{spread_kind}_c{interface_contacts}",
    )

    recv_ids = [f"r_{i}" for i in range(8)]
    bnd_set = set(boundary_cids)
    int_set = set(internal_cids)
    sched: list[OpportunityInstruction] = []
    for v in recv_ids:
        inc_bnd = [cid for cid in st.incident_constraint_ids(v) if cid in bnd_set]
        inc_int = [cid for cid in st.incident_constraint_ids(v) if cid in int_set]
        for cid in inc_bnd + inc_int:
            for a in (0.10, 0.25, 0.50, 1.0):
                sched.append(OpportunityInstruction(f"nmix_{v}_{cid}_{a:g}", "NEIGHBOR_MIX", v, cid, a))
        for a in (0.25, 0.50, 1.0):
            sched.append(OpportunityInstruction(f"rmix_{v}_{a:g}", "RESULTANT_MIX", v, None, a))

    return st, seed, sched, recv_ids, boundary_cids, internal_cids


def run_experiment_d_receiving_structure() -> dict[str, Any]:
    pev = ProposedEventEvaluator()
    p1 = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)

    cases = [
        ("D1_sparse_loose_c1", "sparse_C8", "loose", 1),
        ("D2_sparse_tight_c1", "sparse_C8", "tight", 1),
        ("D3_dense_loose_c1", "dense_K8", "loose", 1),
        ("D4_dense_tight_c1", "dense_K8", "tight", 1),
        ("D1_sparse_loose_c2", "sparse_C8", "loose", 2),
        ("D2_sparse_tight_c2", "sparse_C8", "tight", 2),
        ("D3_dense_loose_c2", "dense_K8", "loose", 2),
        ("D4_dense_tight_c2", "dense_K8", "tight", 2),
        ("D2_sparse_tight_c4", "sparse_C8", "tight", 4),
        ("D4_dense_tight_c4", "dense_K8", "tight", 4),
        ("CTRL_sparse_perfect_c1", "sparse_C8", "perfect", 1),
        ("CTRL_dense_perfect_c1", "dense_K8", "perfect", 1),
        ("CTRL_sparse_perfect_c4", "sparse_C8", "perfect", 4),
        ("CTRL_dense_perfect_c4", "dense_K8", "perfect", 4),
    ]

    results: dict[str, Any] = {}
    for label, topo, spread, contacts in cases:
        st0, seed, sched, recv_ids, bnd_cids, int_cids = build_receiving_neighborhood_fixture(
            topo, spread, contacts
        )
        ev_seed = pev.evaluate(st0, seed, ignore_state_memory=True)
        assert p1.decide(ev_seed).accepted and ev_seed.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL

        st_c = st0.with_updates(mode_updates=seed.mode_updates)
        st_s = st0.clone()

        v_dist, _ = compute_seed_footprint_distances(st0, ev_seed.affected_constraints, ev_seed.write_vertices)
        int_set = set(int_cids)

        moved_recv_c: set[str] = set()
        moved_recv_s: set[str] = set()
        internal_gen_R_c = 0.0
        internal_gen_R_s = 0.0
        seed_enabled_events_count = 0
        accepted_c = 0
        accepted_s = 0

        for _ in range(3):
            for instr in sched:
                pc = instantiate_instruction(st_c, instr, ignore_state_memory=True)
                ps = instantiate_instruction(st_s, instr, ignore_state_memory=True)
                evc = pev.evaluate(st_c, pc, ignore_state_memory=True) if pc else None
                evs = pev.evaluate(st_s, ps, ignore_state_memory=True) if ps else None
                dc = p1.decide(evc) if evc else None
                ds = p1.decide(evs) if evs else None

                if dc and dc.accepted and pc and evc:
                    accepted_c += 1
                    moved_recv_c.update(pc.mode_updates.keys())
                    for cid, rec in evc.constraint_deltas.items():
                        if cid in int_set and rec.delta_mismatch > DEFAULT_STRICT_TOL:
                            internal_gen_R_c += rec.delta_mismatch
                    if not (ds and ds.accepted):
                        seed_enabled_events_count += 1
                    st_c = st_c.with_updates(mode_updates=pc.mode_updates)

                if ds and ds.accepted and ps and evs:
                    accepted_s += 1
                    moved_recv_s.update(ps.mode_updates.keys())
                    for cid, rec in evs.constraint_deltas.items():
                        if cid in int_set and rec.delta_mismatch > DEFAULT_STRICT_TOL:
                            internal_gen_R_s += rec.delta_mismatch
                    st_s = st_s.with_updates(mode_updates=ps.mode_updates)

        diverged_recv_vertices = [
            v for v in recv_ids if float(np.linalg.norm(st_c.mode(v) - st_s.mode(v))) > 1e-3
        ]
        max_penetration_dist = max((v_dist[v] for v in diverged_recv_vertices), default=0)

        orient_c = compute_collective_orientation_diagnostics(st0, st_c, recv_ids, bnd_cids, int_cids)
        orient_s = compute_collective_orientation_diagnostics(st0, st_s, recv_ids, bnd_cids, int_cids)

        results[label] = {
            "topology": topo,
            "spread_kind": spread,
            "interface_contacts": contacts,
            "n_internal_edges": len(int_cids),
            "seed_delta_L": ev_seed.net_resolved_mismatch_delta_L,
            "accepted_events_C": accepted_c,
            "accepted_events_S": accepted_s,
            "seed_enabled_events_C_not_S": seed_enabled_events_count,
            "moved_receiving_vertices_C": len(moved_recv_c),
            "moved_receiving_vertices_S": len(moved_recv_s),
            "seed_diverged_receiving_vertices_count": len(diverged_recv_vertices),
            "max_seed_divergence_vertex_distance": max_penetration_dist,
            "internal_generated_R_C": internal_gen_R_c,
            "internal_generated_R_S": internal_gen_R_s,
            "net_seed_induced_internal_generated_R": internal_gen_R_c - internal_gen_R_s,
            "orientation_C": orient_c,
            "orientation_S": orient_s,
            "counterfactual_mean_rotation_excess_deg": (
                orient_c["mean_resultant_rotation_deg"] - orient_s["mean_resultant_rotation_deg"]
            ),
        }

    st_ref, _, _, recv_ids_ref, bnd_ref, int_ref = build_receiving_neighborhood_fixture("dense_K8", "tight", 2)
    ang_g = math.radians(33.0)
    Q_g = np.eye(4)
    Q_g[0, 0] = math.cos(ang_g)
    Q_g[0, 1] = -math.sin(ang_g)
    Q_g[1, 0] = math.sin(ang_g)
    Q_g[1, 1] = math.cos(ang_g)

    local_frames = {v: (Q_g if v in recv_ids_ref else np.eye(4)) for v in st_ref.vertices}
    st_pure_gauge = st_ref.apply_local_frame_transformation(local_frames)
    eq_pure_gauge = check_representational_equivalence(st_ref, st_pure_gauge)

    st_phys_tilt = st_ref.with_updates(mode_updates={v: Q_g @ st_ref.mode(v) for v in recv_ids_ref})
    eq_phys_tilt = check_representational_equivalence(st_ref, st_phys_tilt)
    orient_phys_tilt = compute_collective_orientation_diagnostics(st_ref, st_phys_tilt, recv_ids_ref, bnd_ref, int_ref)

    L_ref, _ = graph_total_mismatch(st_ref)
    L_gauge, _ = graph_total_mismatch(st_pure_gauge)
    L_phys, _ = graph_total_mismatch(st_phys_tilt)

    return {
        "cases": results,
        "section12_gauge_vs_physical_reorientation_control": {
            "pure_gauge_equivalence_true": eq_pure_gauge["equivalent"],
            "pure_gauge_L_delta": L_gauge - L_ref,
            "physical_collective_tilt_equivalence_false": (not eq_phys_tilt["equivalent"]),
            "physical_collective_tilt_L_delta": L_phys - L_ref,
            "physical_collective_tilt_diagnostics": orient_phys_tilt,
        },
    }
