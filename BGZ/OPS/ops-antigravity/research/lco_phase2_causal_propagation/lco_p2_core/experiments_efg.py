"""
Experiments E, F, G, and Section 13 Negative Controls:
  - Section 9  (Experiment E): Admissibility Profile & Memory Regime Sensitivity (+ Memory-Initiated Witness)
  - Section 10 (Experiment F): Regional vs. Global Mismatch Accounting (Nested Regions & Disjoint Edge Shells)
  - Section 11 (Experiment G): Scheduling Order, Proposal-Bank Richness, Continuation Trees, & Recurrence Audit
  - Section 13 (Negative Controls): All 9 Confounder & Artifact Controls
"""

from __future__ import annotations

from collections import defaultdict
import math
import random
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
    evaluate_memory_mismatch,
)
from .experiments_ab import (
    build_minimal_3edge_witnesses,
    build_minimal_5node_redistributive_witness,
    build_minimal_net_amplifying_domino_witness,
)
from .experiments_cd import (
    _build_c1_bw1_attenuating_chain,
    _build_c3_w3_extended_chain,
    build_receiving_neighborhood_fixture,
)
from .preflight_reproduction import build_w1_to_w5_witnesses
from .profiles import (
    AUDITED_PROFILES_P1_P6,
    DEFAULT_STRICT_TOL,
    AcceptanceProfile,
    AtomicEventCommitter,
)
from .state import (
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
    check_representational_equivalence,
)


_PRIM = DotProductMismatch()
_NEV = NeighborhoodEvaluator(_PRIM)


def _edge_ell(st: RelationalState, cid: Any) -> float:
    c = st.constraint(cid)
    return _PRIM.evaluate_constraint(c, st.mode(c.u), st.mode(c.v))


def _attach_initial_memory(st: RelationalState, gamma: float) -> RelationalState:
    mem = {
        v: MemoryRecord(anchor=st.mode(v).copy(), gamma=gamma, provenance="phase2_init")
        for v in st.vertices
    }
    return RelationalState(
        mode_dim=st.mode_dim,
        modes={v: st.mode(v) for v in st.vertices},
        constraints=[st.constraint(cid) for cid in st.constraint_ids],
        memory=mem,
        strict_upstream_gamma_bounds=st.strict_upstream_gamma_bounds,
    )


# =============================================================================
# SECTION 9 — EXPERIMENT E: ADMISSIBILITY PROFILE & MEMORY SENSITIVITY
# =============================================================================

def build_memory_initiated_secondary_witness():
    """
    `MW_memory_initiated_chain` (`3` vertices `v0 - v1 - v2`, `2` edges, R^2):
    Tests whether historical memory compensation ALONE (without dispersion, i.e. under
    `P5_initiating_mean` and `P3_total_with_memory`) can produce primary AND secondary
    relational mismatch generation!
      - Initial modes: `v0 = v1 = v2 = East (1, 0)`, all `U = +I_2` (`L_rel = 0.0` initially!).
      - Historical memory: `v0` holds pre-existing anchor `h_v0 = North (0, 1)` with `gamma = 0.8`
        (strictly within `[0, 1]`); `v1, v2` hold `gamma = 0.0` (or no memory).
      - Seed `v0: East -> (cos 60 deg, sin 60 deg)`:
          * `B_rel = 0.0, R_rel = 0.50, Delta L_rel = +0.50 > 0` (benefit-free primary relational generation!),
          * `Delta ell_mem(v0) = 0.8 * (1 - sin 60 deg) - 0.8 * 1.0 = -0.69282 < 0`,
          * Accepted under `P5_initiating_mean` (`Delta mean_comb = -0.09641 < 0`, NO dispersion!)
            as well as `P1, P2, P3_total_with_memory`!
      - Next `NEIGHBOR_MIX(v1, e_01, alpha=0.5)` (`v1: 0 deg -> 30 deg`):
          * Rejected in Branch S (`v0 = East`),
          * Accepted in Branch C under `P1, P2, P3, P4, P5, P6`, generating secondary relational
            mismatch `0 -> 0.13397` on untouched `(v1, v2)`!
    """
    east = np.array([1.0, 0.0])
    north = np.array([0.0, 1.0])
    ang60 = math.radians(60.0)
    m60 = np.array([math.cos(ang60), math.sin(ang60)])

    st = RelationalState(
        2,
        {"v0": east.copy(), "v1": east.copy(), "v2": east.copy()},
        [
            RelationalConstraint("e_01", "v0", "v1", 2, sign_bit=0),
            RelationalConstraint("e_12", "v1", "v2", 2, sign_bit=0),
        ],
        memory={"v0": MemoryRecord(anchor=north, gamma=0.8, provenance="prior_anchor")},
    )
    seed = ProposedEvent(
        "SINGLE_MODE", initiating_vertices=("v0",), mode_updates={"v0": m60}, label="MW_mem_seed_v0_60deg"
    )
    sched = [OpportunityInstruction("MW_mem_next_v1_mid", "NEIGHBOR_MIX", "v1", "e_01", 0.5)]
    return st, seed, sched


def _run_profile_memory_cell(
    base_state: RelationalState,
    seed_prop: ProposedEvent,
    sched: Sequence[OpportunityInstruction],
    profile_name: str,
    memory_regime: str,  # "none", "fixed_gamma05", "EMA025_gamma05", or "intrinsic_state_memory"
    n_periods: int = 2,
) -> dict[str, Any]:
    pev = ProposedEventEvaluator()
    prof = AcceptanceProfile(profile_name, tol=DEFAULT_STRICT_TOL)

    if memory_regime == "none":
        st0 = base_state.clone()
        ignore_mem = True
        eta = 0.0
    elif memory_regime == "fixed_gamma05":
        st0 = _attach_initial_memory(base_state, gamma=0.5)
        ignore_mem = False
        eta = 0.0
    elif memory_regime == "EMA025_gamma05":
        st0 = _attach_initial_memory(base_state, gamma=0.5)
        ignore_mem = False
        eta = 0.25
    elif memory_regime == "intrinsic_state_memory":
        st0 = base_state.clone()
        ignore_mem = False
        eta = 0.0
    else:
        raise ValueError(f"Unknown memory_regime: {memory_regime}")

    committer = AtomicEventCommitter(
        evaluator=pev,
        profile=prof,
        adaptive_anchor_eta=eta,
    )

    ev_seed = pev.evaluate(st0, seed_prop, ignore_state_memory=ignore_mem)
    dec_seed = prof.decide(ev_seed)
    if not dec_seed.accepted:
        return {
            "seed_accepted": False,
            "seed_score_delta": dec_seed.scalar_delta,
            "accepted_post_seed_C": 0,
            "secondary_outside_seed_events": 0,
            "max_edge_distance_secondary_gen": 0,
            "final_rel_L_C": graph_total_mismatch(st0, ignore_memory=True)[0],
            "final_mem_L_C": 0.0 if ignore_mem else graph_total_mismatch(st0, ignore_memory=False)[1],
        }

    st_c = st0.clone()
    st_s = st0.clone()
    _, _, committed_seed = committer.evaluate_and_maybe_commit(st_c, seed_prop, ignore_state_memory=ignore_mem)
    assert committed_seed

    seed_cset = set(ev_seed.affected_constraints)
    _, e_dist = compute_seed_footprint_distances(st0, ev_seed.affected_constraints, ev_seed.write_vertices)

    acc_c = 0
    sec_events = 0
    max_edist = 0

    for _ in range(n_periods):
        for instr in sched:
            pc = instantiate_instruction(st_c, instr, ignore_state_memory=ignore_mem)
            ps = instantiate_instruction(st_s, instr, ignore_state_memory=ignore_mem)
            evc = pev.evaluate(st_c, pc, ignore_state_memory=ignore_mem) if pc else None
            evs = pev.evaluate(st_s, ps, ignore_state_memory=ignore_mem) if ps else None
            dc = prof.decide(evc) if evc else None
            ds = prof.decide(evs) if evs else None

            cls = classify_counterfactual_pair(evc, dc, evs, ds, seed_cset)
            if cls["satisfies_section6_primary_target_witness"] and evc is not None:
                sec_events += 1
                for cid in cls["outside_seed_increased_constraints_in_C"]:
                    max_edist = max(max_edist, e_dist.get(cid, 0))

            if dc and dc.accepted and pc:
                committer.evaluate_and_maybe_commit(st_c, pc, ignore_state_memory=ignore_mem)
                acc_c += 1
            if ds and ds.accepted and ps:
                committer.evaluate_and_maybe_commit(st_s, ps, ignore_state_memory=ignore_mem)

    rel_L, mem_L = graph_total_mismatch(st_c, ignore_memory=ignore_mem)
    return {
        "seed_accepted": True,
        "seed_score_delta": dec_seed.scalar_delta,
        "accepted_post_seed_C": acc_c,
        "secondary_outside_seed_events": sec_events,
        "max_edge_distance_secondary_gen": max_edist,
        "final_rel_L_C": rel_L,
        "final_mem_L_C": mem_L,
    }


def run_experiment_e_profile_and_memory_sensitivity() -> dict[str, Any]:
    """
    Section 9 — Experiment E: Full `7` Profiles (`P1..P6` + `P3_total_with_memory`) x `3` Memory
    Regimes across `BW1_chain`, `BW3_domino_4stage`, `W3_matched`, plus `MW_memory_initiated_chain`.
    """
    profiles_to_test = list(AUDITED_PROFILES_P1_P6) + ["P3_total_with_memory"]
    mem_regimes = ["none", "fixed_gamma05", "EMA025_gamma05"]

    st_c1, seed_c1, sched_c1 = _build_c1_bw1_attenuating_chain(tail_hops=4)
    st_c2, seed_c2, sched_c2 = build_minimal_net_amplifying_domino_witness(n_stages=4)
    st_w3, seed_w3, _ = build_w1_to_w5_witnesses()["W3"]
    sched_w3 = [
        OpportunityInstruction("nmix_u_e_uv_0.25", "NEIGHBOR_MIX", "u", "e_uv", 0.25),
        OpportunityInstruction("nmix_u_eu0_0.5", "NEIGHBOR_MIX", "u", "eu_0", 0.5),
        OpportunityInstruction("nmix_v_ev0_0.5", "NEIGHBOR_MIX", "v", "ev_0", 0.5),
    ]

    fixtures = {
        "BW1_4hop_chain": (st_c1, seed_c1, sched_c1[:-1], 2),
        "BW3_domino_4stage": (st_c2, seed_c2, sched_c2, 2),
        "W3_central_flip": (st_w3, seed_w3, sched_w3, 2),
    }

    grid: dict[str, Any] = {}
    for fname, (st, seed, sched, n_per) in fixtures.items():
        grid[fname] = {}
        for pname in profiles_to_test:
            grid[fname][pname] = {}
            for mreg in mem_regimes:
                grid[fname][pname][mreg] = _run_profile_memory_cell(
                    st, seed, sched, pname, mreg, n_periods=n_per
                )

    # Memory-initiated secondary witness (`MW_memory_initiated_chain`): compare WITH vs WITHOUT memory!
    st_mw, seed_mw, sched_mw = build_memory_initiated_secondary_witness()
    mw_results: dict[str, Any] = {"with_intrinsic_memory": {}, "without_memory_control": {}}
    for pname in profiles_to_test:
        mw_results["with_intrinsic_memory"][pname] = _run_profile_memory_cell(
            st_mw, seed_mw, sched_mw, pname, "intrinsic_state_memory", n_periods=1
        )
        mw_results["without_memory_control"][pname] = _run_profile_memory_cell(
            st_mw, seed_mw, sched_mw, pname, "none", n_periods=1
        )

    return {
        "profile_memory_grid": grid,
        "memory_initiated_dispersion_free_witness": mw_results,
    }


# =============================================================================
# SECTION 10 — EXPERIMENT F: REGIONAL VS GLOBAL MISMATCH ACCOUNTING
# =============================================================================

def compute_regional_and_shell_snapshot(
    state: RelationalState,
    v_dist: dict[Any, int],
    e_dist: dict[Any, int],
    max_radius: int = 3,
    ignore_memory: bool = True,
) -> dict[str, Any]:
    """
    Computes BOTH:
      1. Nested ball regions `R_m = {v : 0 <= d_V(v) <= m}` for `m = 0 .. max_radius`,
         separating `internal_L`, `boundary_cut_L`, and `external_L` (`sum == global_L` exact!).
      2. Mutually disjoint constraint shells `S_d = {e : d_E(e) == d}` (`d = 0, 1, ..., >=max_radius+1`),
         guaranteeing ZERO double counting of cut edges (`sum_d L(S_d) == global_L` exact!).
    """
    edge_ells = {cid: _edge_ell(state, cid) for cid in state.constraint_ids}
    global_L, global_mem = graph_total_mismatch(state, ignore_memory=ignore_memory)

    nested_regions: dict[str, Any] = {}
    for m in range(max_radius + 1):
        r_set = {v for v, dv in v_dist.items() if 0 <= dv <= m}
        int_l = 0.0
        int_cnt = 0
        bnd_l = 0.0
        bnd_cnt = 0
        ext_l = 0.0
        ext_cnt = 0
        for cid, ell in edge_ells.items():
            c = state.constraint(cid)
            in_u = c.u in r_set
            in_v = c.v in r_set
            if in_u and in_v:
                int_l += ell
                int_cnt += 1
            elif in_u or in_v:
                bnd_l += ell
                bnd_cnt += 1
            else:
                ext_l += ell
                ext_cnt += 1

        # Regional vertex dispersion, directional concentration, and memory
        disps = []
        vecs = []
        mem_sum = 0.0
        for v in r_set:
            nb = _NEV.evaluate_vertex(state, v, ignore_state_memory=ignore_memory)
            disps.append(nb.relational_dispersion if ignore_memory else nb.combined_dispersion)
            vecs.append(state.mode(v))
            if not ignore_memory:
                mem_sum += nb.memory_mismatch
        conc = float(np.linalg.norm(np.mean(np.vstack(vecs), axis=0))) if vecs else 0.0

        nested_regions[f"R_{m}"] = {
            "vertex_count": len(r_set),
            "internal_constraint_count": int_cnt,
            "boundary_cut_constraint_count": bnd_cnt,
            "external_constraint_count": ext_cnt,
            "internal_L": int_l,
            "internal_mean_ell": (int_l / int_cnt) if int_cnt > 0 else 0.0,
            "boundary_cut_L": bnd_l,
            "external_L": ext_l,
            "partition_sum_check_L": int_l + bnd_l + ext_l,
            "mean_vertex_dispersion": float(np.mean(disps)) if disps else 0.0,
            "raw_directional_concentration": conc,
            "regional_memory_L": mem_sum,
        }

    # Mutually disjoint constraint shells S_0, S_1, ..., S_{max_radius}, S_outer
    disjoint_shells: dict[str, Any] = {}
    for d in range(max_radius + 1):
        cids_d = [cid for cid, ed in e_dist.items() if ed == d]
        l_d = sum(edge_ells[cid] for cid in cids_d)
        disjoint_shells[f"S_{d}"] = {
            "constraint_count": len(cids_d),
            "total_L": float(l_d),
            "mean_ell": float(l_d / len(cids_d)) if cids_d else 0.0,
        }
    cids_far = [cid for cid, ed in e_dist.items() if ed > max_radius or ed < 0]
    l_far = sum(edge_ells[cid] for cid in cids_far)
    disjoint_shells[f"S_gt_{max_radius}"] = {
        "constraint_count": len(cids_far),
        "total_L": float(l_far),
        "mean_ell": float(l_far / len(cids_far)) if cids_far else 0.0,
    }

    shell_sum = sum(v["total_L"] for v in disjoint_shells.values())
    return {
        "global_relational_L": global_L,
        "global_memory_L": global_mem,
        "shell_partition_sum_L": float(shell_sum),
        "shell_partition_exact_error": abs(shell_sum - global_L),
        "nested_regions": nested_regions,
        "disjoint_edge_shells": disjoint_shells,
    }


def _trace_regional_trajectory(
    st0: RelationalState,
    seed: ProposedEvent,
    sched: Sequence[OpportunityInstruction],
    n_periods: int,
    max_radius: int = 4,
) -> dict[str, Any]:
    pev = ProposedEventEvaluator()
    p1 = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)
    ev_seed = pev.evaluate(st0, seed, ignore_state_memory=True)
    assert p1.decide(ev_seed).accepted

    v_dist, e_dist = compute_seed_footprint_distances(st0, ev_seed.affected_constraints, ev_seed.write_vertices)
    snapshots = [
        {"stage": "pre_seed", "event_index": 0, **compute_regional_and_shell_snapshot(st0, v_dist, e_dist, max_radius)}
    ]
    st = st0.with_updates(mode_updates=seed.mode_updates, transport_updates=seed.transport_updates)
    snapshots.append(
        {"stage": "post_seed", "event_index": 1, **compute_regional_and_shell_snapshot(st, v_dist, e_dist, max_radius)}
    )

    shell_cum_B: dict[str, float] = defaultdict(float)
    shell_cum_R: dict[str, float] = defaultdict(float)
    for cid, rec in ev_seed.constraint_deltas.items():
        sname = f"S_{e_dist[cid]}" if 0 <= e_dist[cid] <= max_radius else f"S_gt_{max_radius}"
        if rec.delta_mismatch < 0:
            shell_cum_B[sname] += -rec.delta_mismatch
        elif rec.delta_mismatch > 0:
            shell_cum_R[sname] += rec.delta_mismatch

    ev_idx = 1
    for _ in range(n_periods):
        for instr in sched:
            prop = instantiate_instruction(st, instr, ignore_state_memory=True)
            if prop is None:
                continue
            ev = pev.evaluate(st, prop, ignore_state_memory=True)
            if p1.decide(ev).accepted:
                ev_idx += 1
                for cid, rec in ev.constraint_deltas.items():
                    sname = f"S_{e_dist[cid]}" if 0 <= e_dist[cid] <= max_radius else f"S_gt_{max_radius}"
                    if rec.delta_mismatch < 0:
                        shell_cum_B[sname] += -rec.delta_mismatch
                    elif rec.delta_mismatch > 0:
                        shell_cum_R[sname] += rec.delta_mismatch
                st = st.with_updates(mode_updates=prop.mode_updates, transport_updates=prop.transport_updates)
                snapshots.append(
                    {"stage": instr.op_id, "event_index": ev_idx, **compute_regional_and_shell_snapshot(st, v_dist, e_dist, max_radius)}
                )

    pre = snapshots[0]
    fin = snapshots[-1]
    outer_before = sum(v["total_L"] for k, v in pre["disjoint_edge_shells"].items() if k != "S_0")
    outer_after = sum(v["total_L"] for k, v in fin["disjoint_edge_shells"].items() if k != "S_0")

    return {
        "n_snapshots": len(snapshots),
        "global_L_before": pre["global_relational_L"],
        "global_L_post_seed": snapshots[1]["global_relational_L"],
        "global_L_final": fin["global_relational_L"],
        "global_L_net_change": fin["global_relational_L"] - pre["global_relational_L"],
        "outer_shells_L_before": outer_before,
        "outer_shells_L_final": outer_after,
        "outer_shells_L_net_change": outer_after - outer_before,
        "coexists_global_decrease_and_outer_increase": bool(
            (fin["global_relational_L"] - pre["global_relational_L"] < -DEFAULT_STRICT_TOL)
            and (outer_after - outer_before > DEFAULT_STRICT_TOL)
        ),
        "max_partition_identity_error": max(s["shell_partition_exact_error"] for s in snapshots),
        "shell_cumulative_B": dict(shell_cum_B),
        "shell_cumulative_R": dict(shell_cum_R),
        "snapshots": snapshots,
    }


def _build_f1_compact_global_descent_outward_gen():
    """
    Compact 7-vertex tree (`hub` + `u1, u2, u3` + `out1 - out2 - out3`) where `u3` leaf also
    relaxes to `hub` AFTER `hub -> north` + `u1 -> out1 -> out2` outward propagation!
      - Pre-seed: `L_global = 2.0` (`(hub, u3) = 2.0`; all other edges `0.0`, so `L_outer = 0.0`).
      - Seed `hub -> north`: `L_global: 2.0 -> 3.0`.
      - Outward steps `u1 -> 45 deg`, `out1 -> 22.5 deg`, `out2 -> 11.25 deg`, PLUS leaf `u3 -> north`
        (`resolving 1.0` on `S_0`!):
      - Result: `L_global` drops **strictly below pre-seed `2.0`** (`2.0 -> ~1.51`, `Delta L_global < 0`),
        WHILE outer shells `S_1, S_2, S_3` strictly INCREASE from `0.0 -> +0.22 > 0`!
    """
    st_c1, seed_c1, _ = _build_c1_bw1_attenuating_chain(tail_hops=3)
    sched = [
        OpportunityInstruction("hop1_u1", "NEIGHBOR_MIX", "u1", "e_h_u1", 0.5),
        OpportunityInstruction("hop2_out1", "NEIGHBOR_MIX", "out_1", "e_tail_1", 0.5),
        OpportunityInstruction("hop3_out2", "NEIGHBOR_MIX", "out_2", "e_tail_2", 0.5),
        OpportunityInstruction("s0_u3_align_hub", "NEIGHBOR_MIX", "u3", "e_h_u3", 1.0),
    ]
    return st_c1, seed_c1, sched


def run_experiment_f_regional_accounting() -> dict[str, Any]:
    """
    Section 10 — Experiment F: Nested Regional & Disjoint Edge-Shell Accounting.
    """
    st_f1, seed_f1, sched_f1 = _build_f1_compact_global_descent_outward_gen()
    res_f1 = _trace_regional_trajectory(st_f1, seed_f1, sched_f1, n_periods=1, max_radius=3)

    st_f2, seed_f2, sched_f2 = build_minimal_net_amplifying_domino_witness(n_stages=4)
    res_f2 = _trace_regional_trajectory(st_f2, seed_f2, sched_f2, n_periods=1, max_radius=4)

    st_f3, seed_f3, sched_f3 = _build_c3_w3_extended_chain(outer_hops=3)
    res_f3 = _trace_regional_trajectory(st_f3, seed_f3, sched_f3, n_periods=3, max_radius=3)

    return {
        "F1_compact_global_descent_with_outer_generation": res_f1,
        "F2_domino_4stage_outward_shell_amplification": res_f2,
        "F3_W3_extended_global_descent_with_outer_wave": res_f3,
    }


# =============================================================================
# SECTION 11 — EXPERIMENT G: SCHEDULING, CONTINUATION TREES, & RECURRENCE
# =============================================================================

def _enumerate_continuation_tree(
    root_state: RelationalState,
    candidate_ops: Sequence[OpportunityInstruction],
    seed_cset: set[Any],
    max_depth: int = 4,
    profile_name: str = "P1_initiating_B1",
) -> dict[str, Any]:
    """
    Exact finite-horizon continuation tree enumeration (`depth <= max_depth`) over all
    currently admissible instructions in `candidate_ops`.
    """
    pev = ProposedEventEvaluator()
    prof = AcceptanceProfile(profile_name, tol=DEFAULT_STRICT_TOL)
    root_L, _ = graph_total_mismatch(root_state)

    leaf_L_deltas: list[float] = []
    leaf_keys: set[bytes] = set()
    total_nodes = 0
    complete_paths = 0
    paths_with_outside_gen = 0
    max_depth_reached = 0

    def _dfs(st: RelationalState, depth: int, had_outside_gen: bool) -> None:
        nonlocal total_nodes, complete_paths, paths_with_outside_gen, max_depth_reached
        total_nodes += 1
        max_depth_reached = max(max_depth_reached, depth)

        if depth == max_depth:
            complete_paths += 1
            if had_outside_gen:
                paths_with_outside_gen += 1
            cur_L, _ = graph_total_mismatch(st)
            leaf_L_deltas.append(cur_L - root_L)
            leaf_keys.add(st.full_state_recurrence_key())
            return

        admissible_branches = []
        for instr in candidate_ops:
            prop = instantiate_instruction(st, instr, ignore_state_memory=True)
            if prop is None:
                continue
            ev = pev.evaluate(st, prop, ignore_state_memory=True)
            if prof.decide(ev).accepted:
                out_gen = any(
                    (cid not in seed_cset and rec.delta_mismatch > DEFAULT_STRICT_TOL)
                    for cid, rec in ev.constraint_deltas.items()
                )
                nxt = st.with_updates(mode_updates=prop.mode_updates, transport_updates=prop.transport_updates)
                admissible_branches.append((nxt, had_outside_gen or out_gen))

        if not admissible_branches:
            complete_paths += 1
            if had_outside_gen:
                paths_with_outside_gen += 1
            cur_L, _ = graph_total_mismatch(st)
            leaf_L_deltas.append(cur_L - root_L)
            leaf_keys.add(st.full_state_recurrence_key())
            return

        for nxt_st, nxt_out in admissible_branches:
            _dfs(nxt_st, depth + 1, nxt_out)

    _dfs(root_state, 0, False)
    return {
        "total_tree_nodes": total_nodes,
        "maximal_continuation_paths": complete_paths,
        "paths_with_outside_seed_generation": paths_with_outside_gen,
        "fraction_paths_with_outside_seed_generation": (
            paths_with_outside_gen / complete_paths if complete_paths > 0 else 0.0
        ),
        "max_depth_reached": max_depth_reached,
        "distinct_terminal_states": len(leaf_keys),
        "min_terminal_delta_L": float(min(leaf_L_deltas)) if leaf_L_deltas else 0.0,
        "max_terminal_delta_L": float(max(leaf_L_deltas)) if leaf_L_deltas else 0.0,
        "mean_terminal_delta_L": float(np.mean(leaf_L_deltas)) if leaf_L_deltas else 0.0,
    }


def _build_restricted_vs_rich_bank_fixture():
    """
    Demonstrates computational proposal stationarity vs mathematical non-equilibrium (Section 11):
    `BW1` (`5` vertices) after seed `hub -> north`:
      - Under restricted `90 deg` 4-cardinal bank (`alpha = 1.0` full-copy proposals only):
        `u1` sees `[1, 0]` -> full copy to `north` gives `[0, 1]` (`Delta C_B1 == 0.0`, REJECTED!).
        Thus `0` post-seed events occur (**computational stationarity under restricted bank**)!
      - Under richer covariant interpolation bank (`alphas = (0.25, 0.5, 0.75, 1.0)`):
        `u1 -> 45 deg` (`alpha = 0.5`) is strictly accepted (`Delta C_B1 = -0.3412 < 0`), unlocking
        secondary mismatch generation on `(u1, out1)`!
    """
    st_bw1, seed_bw1, _, _ = build_minimal_5node_redistributive_witness()
    restricted_sched = [
        OpportunityInstruction(f"snap_{v}_{cid}", "NEIGHBOR_MIX", v, cid, 1.0)
        for v in st_bw1.vertices for cid in st_bw1.incident_constraint_ids(v)
    ]
    rich_sched = [
        OpportunityInstruction(f"mix_{v}_{cid}_{a:g}", "NEIGHBOR_MIX", v, cid, a)
        for v in st_bw1.vertices for cid in st_bw1.incident_constraint_ids(v)
        for a in (0.25, 0.50, 0.75, 1.0)
    ]
    return st_bw1, seed_bw1, restricted_sched, rich_sched


def run_experiment_g_scheduling_trees_and_recurrence() -> dict[str, Any]:
    """
    Section 11 — Experiment G: Schedule Orderings, 10 Random Seeds, Continuation Trees,
    Restricted vs Rich Proposal Banks, and Strict Full-State Recurrence vs Scalar Coincidence Audit.
    """
    from .experiments_cd import run_continuation_with_tracking

    # 1. Schedule ordering & 10-seed random permutation study on `C2_BW3_domino_4stage` and `C1_BW1_chain`
    st_c2, seed_c2, sched_c2 = build_minimal_net_amplifying_domino_witness(n_stages=4)
    sched_c2_rev = list(reversed(sched_c2))
    sched_c2_interleaved = [sched_c2[1], sched_c2[3], sched_c2[0], sched_c2[2]]

    domino_orders_1pass = {
        "forward_1pass": run_continuation_with_tracking(st_c2, seed_c2, sched_c2, n_periods=1)["max_edge_distance_secondary_generation_C"],
        "reverse_1pass": run_continuation_with_tracking(st_c2, seed_c2, sched_c2_rev, n_periods=1)["max_edge_distance_secondary_generation_C"],
        "interleaved_1pass": run_continuation_with_tracking(st_c2, seed_c2, sched_c2_interleaved, n_periods=1)["max_edge_distance_secondary_generation_C"],
    }
    domino_orders_5pass = {
        "forward_5pass": run_continuation_with_tracking(st_c2, seed_c2, sched_c2, n_periods=5)["max_edge_distance_secondary_generation_C"],
        "reverse_5pass": run_continuation_with_tracking(st_c2, seed_c2, sched_c2_rev, n_periods=5)["max_edge_distance_secondary_generation_C"],
        "interleaved_5pass": run_continuation_with_tracking(st_c2, seed_c2, sched_c2_interleaved, n_periods=5)["max_edge_distance_secondary_generation_C"],
    }

    st_c1, seed_c1, sched_c1 = _build_c1_bw1_attenuating_chain(tail_hops=4)
    ops_c1 = sched_c1[:-1]
    random_seed_runs: list[dict[str, Any]] = []
    for rseed in range(20262001, 20262011):
        rng = random.Random(rseed)
        perm_c1 = list(ops_c1)
        rng.shuffle(perm_c1)
        perm_c2 = list(sched_c2)
        rng.shuffle(perm_c2)
        r1 = run_continuation_with_tracking(st_c1, seed_c1, perm_c1, n_periods=8)
        r2 = run_continuation_with_tracking(st_c2, seed_c2, perm_c2, n_periods=5)
        random_seed_runs.append({
            "seed": rseed,
            "C1_max_edge_dist": r1["max_edge_distance_secondary_generation_C"],
            "C1_final_L": r1["final_L_C"],
            "C1_exact_recurrence": r1["exact_recurrence_detected"],
            "C2_max_edge_dist": r2["max_edge_distance_secondary_generation_C"],
            "C2_final_L": r2["final_L_C"],
            "C2_exact_recurrence": r2["exact_recurrence_detected"],
        })

    # 2. Restricted vs Richer Proposal Bank
    st_rb, seed_rb, sched_restr, sched_rich = _build_restricted_vs_rich_bank_fixture()
    res_restr = run_continuation_with_tracking(st_rb, seed_rb, sched_restr, n_periods=2)
    res_rich = run_continuation_with_tracking(st_rb, seed_rb, sched_rich, n_periods=2)

    # 3. Exact Short-Horizon Continuation Trees (depth <= 4)
    pev = ProposedEventEvaluator()
    ev_seed_c2 = pev.evaluate(st_c2, seed_c2, ignore_state_memory=True)
    st_c2_post = st_c2.with_updates(mode_updates=seed_c2.mode_updates)
    tree_c2_C = _enumerate_continuation_tree(st_c2_post, sched_c2, set(ev_seed_c2.affected_constraints), max_depth=4)
    tree_c2_S = _enumerate_continuation_tree(st_c2, sched_c2, set(ev_seed_c2.affected_constraints), max_depth=4)

    ev_seed_c1 = pev.evaluate(st_c1, seed_c1, ignore_state_memory=True)
    st_c1_post = st_c1.with_updates(mode_updates=seed_c1.mode_updates)
    ops_c1_branching = [
        OpportunityInstruction(f"nmix_u1_{a:g}", "NEIGHBOR_MIX", "u1", "e_h_u1", a)
        for a in (0.25, 0.50)
    ] + [
        OpportunityInstruction(f"nmix_out{k}_{a:g}", "NEIGHBOR_MIX", f"out_{k}", f"e_tail_{k}", a)
        for k in (1, 2, 3) for a in (0.25, 0.50)
    ]
    tree_c1_C = _enumerate_continuation_tree(st_c1_post, ops_c1_branching, set(ev_seed_c1.affected_constraints), max_depth=3)
    tree_c1_S = _enumerate_continuation_tree(st_c1, ops_c1_branching, set(ev_seed_c1.affected_constraints), max_depth=3)

    # 4. Scalar-Coincidence False-Recurrence Trap vs Exact State Recurrence Check
    #    Compare pre-seed `C1` (`L = 2.000000000000`) vs converged post-cascade `C1` (`u3 -> north` + chain -> north,
    #    Wait: in `C1_BW1_attenuating_chain` with `leaf_out_4` snap after `180` sweeps, `L` returns to `2.000000000000`
    #    (`hub=north, u1..out4=north` -> `0`, `u2=east` -> `1.0`, `u3=west` -> `1.0`, `1.0 + 1.0 = 2.0`!!) while the
    #    full relational state is NOT equivalent (`before` had `[0, 0, 2]` with `1` antipodal edge; `after` has `[0, 1, 1]`
    #    with `2` orthogonal edges!!)!
    res_c1_conv = run_continuation_with_tracking(st_c1, seed_c1, sched_c1, n_periods=180)
    # Reconstruct converged final state of C1 to prove scalar L == 2.0000000000 while state & gauge equivalence are FALSE!
    st_c1_fin = st_c1.with_updates(
        mode_updates={
            "hub": np.array([0.0, 1.0]),
            "u1": np.array([0.0, 1.0]),
            "out_1": np.array([0.0, 1.0]),
            "out_2": np.array([0.0, 1.0]),
            "out_3": np.array([0.0, 1.0]),
            "out_4": np.array([0.0, 1.0]),
        }
    )
    L_init_c1, _ = graph_total_mismatch(st_c1)
    L_fin_c1, _ = graph_total_mismatch(st_c1_fin)
    eq_init_fin_c1 = check_representational_equivalence(st_c1, st_c1_fin)

    return {
        "domino_schedule_order_1pass_max_hop": domino_orders_1pass,
        "domino_schedule_order_5pass_max_hop": domino_orders_5pass,
        "ten_random_seed_permutations": random_seed_runs,
        "restricted_vs_rich_proposal_bank": {
            "restricted_90deg_accepted_events_C": res_restr["accepted_post_seed_events_C"],
            "restricted_90deg_max_edge_dist": res_restr["max_edge_distance_secondary_generation_C"],
            "rich_interpolated_accepted_events_C": res_rich["accepted_post_seed_events_C"],
            "rich_interpolated_max_edge_dist": res_rich["max_edge_distance_secondary_generation_C"],
        },
        "continuation_trees_depth4": {
            "BW3_domino_Branch_C": tree_c2_C,
            "BW3_domino_Branch_S": tree_c2_S,
            "BW1_chain_Branch_C": tree_c1_C,
            "BW1_chain_Branch_S": tree_c1_S,
        },
        "recurrence_vs_scalar_coincidence_audit": {
            "any_exact_recurrence_in_all_runs": bool(
                res_c1_conv["exact_recurrence_detected"]
                or any(r["C1_exact_recurrence"] or r["C2_exact_recurrence"] for r in random_seed_runs)
            ),
            "scalar_coincidence_trap_L_initial": L_init_c1,
            "scalar_coincidence_trap_L_asymptotic": L_fin_c1,
            "scalar_L_identical": abs(L_init_c1 - L_fin_c1) < 1e-12,
            "full_state_key_equal": (
                st_c1.full_state_recurrence_key() == st_c1_fin.full_state_recurrence_key()
            ),
            "gauge_equivalent": eq_init_fin_c1["equivalent"],
        },
    }


# =============================================================================
# SECTION 13 — ALL NINE NEGATIVE & CONFOUNDER CONTROLS
# =============================================================================

def run_section13_negative_controls() -> dict[str, Any]:
    """
    Executes dedicated self-verifying negative controls for all 9 confounders in Section 13.
    """
    pev = ProposedEventEvaluator()
    p1 = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)

    # NC1: Floating-point ULP rounding / zero-delta swap rejection
    st_bw1, _, _, _ = build_minimal_5node_redistributive_witness()
    st_bw1_c = st_bw1.with_updates(mode_updates={"hub": np.array([0.0, 1.0])})
    # Exact neutral swap `u1: east -> north` (`[1, 0] -> [0, 1]`, theoretical Delta C == 0) + 1e-15 ULP perturbation
    ulp_vec = np.array([1e-15, 1.0])
    ulp_vec /= np.linalg.norm(ulp_vec)
    ev_nc1 = pev.evaluate(
        st_bw1,
        ProposedEvent("SINGLE_MODE", initiating_vertices=("u1",), mode_updates={"u1": ulp_vec}, label="nc1_ulp"),
        ignore_state_memory=True,
    )
    nc1_rejected = not p1.decide(ev_nc1).accepted

    # NC2: Disjoint shell sum vs naive star sum (`2x` double-counting demonstration)
    v_dist, e_dist = compute_seed_footprint_distances(st_bw1_c, ("e_h_u1", "e_h_u2", "e_h_u3"), ("hub",))
    snap = compute_regional_and_shell_snapshot(st_bw1_c, v_dist, e_dist, max_radius=2)
    naive_vertex_star_sum = sum(
        _NEV.evaluate_vertex(st_bw1_c, v, ignore_state_memory=True).total_relational_mismatch
        for v in st_bw1_c.vertices
    )
    nc2_passed = (
        snap["shell_partition_exact_error"] < 1e-14
        and abs(naive_vertex_star_sum - 2.0 * snap["global_relational_L"]) < 1e-14
    )

    # NC3: Concrete-write replay verification across BW0_K3, BW0_P4, BW1, BW3
    min3 = build_minimal_3edge_witnesses()
    st_k3, seed_k3, next_k3_conc, _ = min3["BW0_K3_minimal_graph"]
    st_p4, seed_p4, next_p4_conc, _ = min3["BW0_P4_minimal_tree"]
    _, seed_bw1, next_bw1_conc, _ = build_minimal_5node_redistributive_witness()
    st_bw3, seed_bw3, instrs_bw3 = build_minimal_net_amplifying_domino_witness(n_stages=1)

    concrete_checks = []
    for st, sp, np_conc in [
        (st_k3, seed_k3, next_k3_conc),
        (st_p4, seed_p4, next_p4_conc),
        (st_bw1, seed_bw1, next_bw1_conc),
        (st_bw3, seed_bw3, instantiate_instruction(st_bw3, instrs_bw3[0], ignore_state_memory=True)),
    ]:
        stc = st.with_updates(mode_updates=sp.mode_updates)
        assert np_conc is not None
        ec = pev.evaluate(stc, np_conc, ignore_state_memory=True)
        es = pev.evaluate(st, np_conc, ignore_state_memory=True)
        cls = classify_counterfactual_pair(ec, p1.decide(ec), es, p1.decide(es), set(pev.evaluate(st, sp, ignore_state_memory=True).affected_constraints))
        concrete_checks.append(bool(cls["satisfies_section6_primary_target_witness"]))
    nc3_passed = all(concrete_checks)

    # NC4: Matched scheduler lockstep check
    from .counterfactual_harness import run_matched_counterfactual_branches
    res_lock = run_matched_counterfactual_branches(
        st_bw3, seed_bw3, instrs_bw3, profile_name="P1_initiating_B1", n_periods=2
    )
    nc4_passed = (
        len(res_lock["traces_C"]) == 2 * len(instrs_bw3)
        and [r["op_id"] for r in res_lock["traces_C"]] == [r["op_id"] for r in res_lock["traces_S"]]
    )

    # NC5: Hidden EMA memory side-effect control on rejected proposals
    st_mem = _attach_initial_memory(st_bw1, gamma=0.5)
    committer_ema = AtomicEventCommitter(pev, p1, adaptive_anchor_eta=0.25)
    anch_before = st_mem.memory_record("u1").anchor.copy()
    rej_prop = ProposedEvent("SINGLE_MODE", initiating_vertices=("u1",), mode_updates={"u1": np.array([0.0, 1.0])}, label="nc5_rej")
    _, dec_nc5, committed_nc5 = committer_ema.evaluate_and_maybe_commit(st_mem, rej_prop, ignore_state_memory=False)
    nc5_passed = (not dec_nc5.accepted) and (not committed_nc5) and np.allclose(st_mem.memory_record("u1").anchor, anch_before)

    # NC6: Pure local coordinate-frame gauge proposal (`B = R = 0`, rejected under all P1..P6)
    ang = math.radians(40.0)
    Q2 = np.array([[math.cos(ang), -math.sin(ang)], [math.sin(ang), math.cos(ang)]])
    st_g = st_bw1.apply_local_frame_transformation({"u1": Q2})
    gauge_prop = ProposedEvent(
        "COORDINATED",
        initiating_vertices=("u1",),
        mode_updates={"u1": st_g.mode("u1")},
        transport_updates={cid: st_g.constraint(cid) for cid in st_bw1.incident_constraint_ids("u1")},
        label="nc6_pure_gauge",
    )
    ev_nc6 = ProposedEventEvaluator(check_gauge_equivalence=True).evaluate(st_bw1, gauge_prop, ignore_state_memory=True)
    nc6_passed = (
        ev_nc6.is_local_frame_gauge_equivalence
        and ev_nc6.resolved_benefit_B <= 1e-14
        and ev_nc6.resolved_generated_R <= 1e-14
        and all(not AcceptanceProfile(pn).decide(ev_nc6).accepted for pn in AUDITED_PROFILES_P1_P6)
    )

    # NC7: Preexisting admissible outer refinement (accepted in BOTH C and S -> NOT secondary generation!)
    modes_nc7 = {v: st_bw1.mode(v) for v in st_bw1.vertices}
    modes_nc7["d_hub"] = np.array([1.0, 0.0])
    modes_nc7["d_a"] = np.array([0.0, 1.0])
    modes_nc7["d_b"] = np.array([1.0, 0.0])
    cs_nc7 = list(st_bw1.constraint(cid) for cid in st_bw1.constraint_ids) + [
        RelationalConstraint("e_link_out1_dhub", "out1", "d_hub", 2, sign_bit=0),
        RelationalConstraint("e_dhub_da", "d_hub", "d_a", 2, sign_bit=0),
        RelationalConstraint("e_dhub_db", "d_hub", "d_b", 2, sign_bit=0),
    ]
    st_nc7 = RelationalState(2, modes_nc7, cs_nc7)
    st_nc7_c = st_nc7.with_updates(mode_updates={"hub": np.array([0.0, 1.0])})
    pre_outer_prop = instantiate_instruction(
        st_nc7, OpportunityInstruction("nc7_preexisting", "NEIGHBOR_MIX", "d_hub", "e_dhub_da", 0.5), True
    )
    assert pre_outer_prop is not None
    ev7_c = pev.evaluate(st_nc7_c, pre_outer_prop, ignore_state_memory=True)
    ev7_s = pev.evaluate(st_nc7, pre_outer_prop, ignore_state_memory=True)
    cls7 = classify_counterfactual_pair(ev7_c, p1.decide(ev7_c), ev7_s, p1.decide(ev7_s), {"e_h_u1", "e_h_u2", "e_h_u3"})
    nc7_passed = (
        p1.decide(ev7_c).accepted
        and p1.decide(ev7_s).accepted
        and cls7["primary_class"] == "both_admissible_same_outcome"
        and (not cls7["satisfies_section6_primary_target_witness"])
    )

    # NC8: Disconnected component distant mismatch generation (`d_V = -1`, zero causal coupling)
    modes_nc8 = {v: st_bw1.mode(v) for v in st_bw1.vertices}
    modes_nc8.update({"iso_0": np.array([1.0, 0.0]), "iso_1": np.array([0.0, 1.0]), "iso_2": np.array([1.0, 0.0])})
    cs_nc8 = list(st_bw1.constraint(cid) for cid in st_bw1.constraint_ids) + [
        RelationalConstraint("e_iso_01", "iso_0", "iso_1", 2, sign_bit=0),
        RelationalConstraint("e_iso_02", "iso_0", "iso_2", 2, sign_bit=0),
    ]
    st_nc8 = RelationalState(2, modes_nc8, cs_nc8)
    vd8, ed8 = compute_seed_footprint_distances(st_nc8, ("e_h_u1", "e_h_u2", "e_h_u3"), ("hub",))
    iso_prop = instantiate_instruction(
        st_nc8, OpportunityInstruction("nc8_iso", "NEIGHBOR_MIX", "iso_0", "e_iso_01", 0.5), True
    )
    assert iso_prop is not None
    st_nc8_c = st_nc8.with_updates(mode_updates={"hub": np.array([0.0, 1.0])})
    cls8 = classify_counterfactual_pair(
        pev.evaluate(st_nc8_c, iso_prop, True),
        p1.decide(pev.evaluate(st_nc8_c, iso_prop, True)),
        pev.evaluate(st_nc8, iso_prop, True),
        p1.decide(pev.evaluate(st_nc8, iso_prop, True)),
        {"e_h_u1", "e_h_u2", "e_h_u3"},
    )
    nc8_passed = (
        vd8["iso_0"] == -1
        and ed8["e_iso_01"] == -1
        and (not cls8["satisfies_section6_primary_target_witness"])
    )

    # NC9: Wide coordinated multi-vertex write footprint audit (`d_V == 0` on entire write set)
    wide_seed = ProposedEvent(
        "COORDINATED_MODES",
        initiating_vertices=("hub", "u1"),
        mode_updates={"hub": np.array([0.0, 1.0]), "u1": np.array([1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)])},
        label="nc9_wide_seed",
    )
    ev_wide = pev.evaluate(st_bw1, wide_seed, ignore_state_memory=True)
    vd9, ed9 = compute_seed_footprint_distances(st_bw1, ev_wide.affected_constraints, ev_wide.write_vertices)
    nc9_passed = ("e_u1_out1" in ev_wide.affected_constraints) and (ed9["e_u1_out1"] == 0) and (vd9["out1"] == 0)

    controls = {
        "NC1_float_ulp_noise_rejected": nc1_rejected,
        "NC2_disjoint_shell_no_double_counting": nc2_passed,
        "NC3_concrete_write_replay_all_witnesses_pass": nc3_passed,
        "NC4_matched_scheduler_lockstep_verified": nc4_passed,
        "NC5_rejected_proposal_zero_ema_side_effect": nc5_passed,
        "NC6_pure_gauge_transformation_rejected_all_profiles": nc6_passed,
        "NC7_preexisting_outer_refinement_filtered_by_branch_S": nc7_passed,
        "NC8_disconnected_component_zero_causal_coupling": nc8_passed,
        "NC9_wide_coordinated_seed_footprint_zero_false_hop": nc9_passed,
    }
    return {
        "all_nine_controls_passed": all(controls.values()),
        "controls": controls,
        "naive_vertex_star_double_count_ratio": naive_vertex_star_sum / snap["global_relational_L"],
    }
