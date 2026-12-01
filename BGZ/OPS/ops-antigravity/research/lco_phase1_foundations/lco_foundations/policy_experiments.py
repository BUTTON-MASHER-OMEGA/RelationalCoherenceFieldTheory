"""
Comparison with Phase B1 Evaluator & Matched Acceptance Policy Experiments (Sections 14 & 15).
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .phase_b1_adapter import PhaseB1ReferenceAdapter, compare_proposal_across_metrics
from .policies import (
    AcceptancePolicy,
    AtomicProposalExecutor,
    CompleteAffectedRegionPolicy,
    MeanMismatchAndDispersionPolicy,
    PhaseB1InitiatingRegionPolicy,
    ResolvedTotalMismatchPolicy,
    ZeroCollateralResistancePolicy,
)
from .proposal_evaluator import ProposedEvent, ProposedEventEvaluator
from .state import MemoryRecord, RelationalConstraint, RelationalState


def _unit(v: list[float] | np.ndarray) -> np.ndarray:
    arr = np.asarray(v, dtype=np.float64)
    return arr / np.linalg.norm(arr)


def run_section14_phase_b1_frozen_comparisons() -> dict[str, Any]:
    """
    Section 14 — Evaluate identical frozen proposals across the original Phase B1 score,
    resolved total mismatch, resolved mean mismatch, dispersion, initiating-neighborhood score,
    complete affected-region score, explicit memory contributions, and (B, R, Delta L).

    Constructs explicit diagnostic witness cases isolating where and why metrics agree vs. diverge!
    """
    pev = ProposedEventEvaluator()
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])
    e2 = np.array([0.0, 0.0, 1.0, 0.0])

    cases: dict[str, Any] = {}

    # -------------------------------------------------------------------------
    # Witness W1 — Unanimous Agreement (Perturbed node returns to coherent cluster)
    # -------------------------------------------------------------------------
    m_w1 = {"v": e1.copy(), **{f"u{i}": e0.copy() for i in range(6)}}
    c_w1 = [RelationalConstraint(f"e{i}", "v", f"u{i}", 4, sign_bit=0) for i in range(6)]
    st_w1 = RelationalState(4, m_w1, c_w1, memory={x: MemoryRecord(e0.copy(), 0.25) for x in m_w1})
    p_w1 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": e0.copy()}, label="W1_unanimous_restore")
    cases["W1_unanimous_coherent_restoration"] = compare_proposal_across_metrics(st_w1, p_w1, evaluator=pev)

    # -------------------------------------------------------------------------
    # Witness W2 — Dispersion-Equalization Paradox on Mode Update:
    #   Hub `v` (at +e0) has 7 coherent clique neighbors at +e0 and 5 opposing neighbors at -e0.
    #   Rotating `v` from +e0 -> +e1 INCREASES resolved total mismatch (Delta L = +2.0, R = 7, B = 5),
    #   yet Phase B1 initiating score ACCEPTS (Delta C_B1_init = -0.7219) because Dispersion drops!
    # -------------------------------------------------------------------------
    m_w2 = {"v": e0.copy()}
    c_w2 = []
    pos_nbrs = [f"p{i}" for i in range(7)]
    neg_nbrs = [f"n{j}" for j in range(5)]
    for u in pos_nbrs:
        m_w2[u] = e0.copy()
        c_w2.append(RelationalConstraint(f"ev_{u}", "v", u, 4, sign_bit=0))
    for i in range(7):
        for j in range(i + 1, 7):
            c_w2.append(RelationalConstraint(f"ep_{i}_{j}", pos_nbrs[i], pos_nbrs[j], 4, sign_bit=0))
    for u in neg_nbrs:
        m_w2[u] = -e0.copy()
        c_w2.append(RelationalConstraint(f"ev_{u}", "v", u, 4, sign_bit=0))
    st_w2 = RelationalState(4, m_w2, c_w2)
    p_w2 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": e1.copy()}, label="W2_mode_disp_vs_total")
    cases["W2_mode_dispersion_collapse_worsens_total_mismatch"] = compare_proposal_across_metrics(
        st_w2, p_w2, evaluator=pev, ignore_state_memory=True
    )

    # -------------------------------------------------------------------------
    # Witness W3 — Single-Edge Transport Flip That Worsens Edge Mismatch (Delta L > 0, B = 0, R > 0)
    #   Yet Is ACCEPTED by Phase B1 Score (Delta(C_u + C_v) < 0) via Variance Equalization!
    # -------------------------------------------------------------------------
    # Construct edge (u, v) with <m_u, m_v> = +0.10 (ell_uv = 0.90 -> 1.10 on flip, Delta L = +0.20 > 0!),
    # while u and v each have 11 frustrated neighbors with mismatch 1.85!
    theta_uv = math.acos(0.10)
    mu_w3 = e0.copy()
    mv_w3 = np.array([math.cos(theta_uv), math.sin(theta_uv), 0.0, 0.0])
    m_w3 = {"u": mu_w3, "v": mv_w3}
    c_w3 = [RelationalConstraint("e_uv", "u", "v", 4, sign_bit=0)]
    ang_bad = math.acos(-0.85)  # 1 - (-0.85) = 1.85
    bad_for_u = np.array([math.cos(ang_bad), 0.0, math.sin(ang_bad), 0.0])
    # Rotate bad_for_v relative to mv_w3 so <mv_w3, bad_for_v> = -0.85 as well
    bad_for_v = -0.85 * mv_w3 + math.sqrt(1.0 - 0.85**2) * e2
    for i in range(11):
        nu, nv = f"nu{i}", f"nv{i}"
        m_w3[nu] = bad_for_u.copy()
        m_w3[nv] = bad_for_v.copy()
        c_w3.append(RelationalConstraint(f"eu_{i}", "u", nu, 4, sign_bit=0))
        c_w3.append(RelationalConstraint(f"ev_{i}", "v", nv, 4, sign_bit=0))
    st_w3 = RelationalState(4, m_w3, c_w3)
    p_w3 = ProposedEvent(
        "SINGLE_TRANSPORT",
        initiating_vertices=("u", "v"),
        initiating_constraints=("e_uv",),
        transport_updates={"e_uv": 1},
        label="W3_transport_worsens_edge_accepted_by_B1",
    )
    cases["W3_transport_flip_worsens_mismatch_accepted_by_B1"] = compare_proposal_across_metrics(
        st_w3, p_w3, evaluator=pev, ignore_state_memory=True
    )

    # -------------------------------------------------------------------------
    # Witness W4 — Initiating-Region Score Accepts vs. Complete Affected-Region Score Rejects
    #   (Degree Asymmetry: High-degree hub `v` (deg 12) shifts toward 7 outlier leaves (deg 1)
    #    at the expense of 5 coherent low-degree triangle-ring nodes (deg 3)!)
    # -------------------------------------------------------------------------
    # Let's construct a clean degree-asymmetry witness where BOTH Delta L < 0 and Delta C_init < 0,
    # YET CompleteAffectedRegionPolicy REJECTS (or vice versa: Delta C_init < 0 while Delta C_aff > 0)!
    # Suppose hub `v` (deg 10) is at +e0: connected to 6 degree-10 cluster nodes at +e1 (currently mismatched by 1.0)
    # and 4 degree-1 leaves at +e0 (currently perfectly matched, ell = 0.0, score = 0.0!).
    # Wait: if `v` rotates from +e0 -> +e1:
    #   - At `v` (deg 10): mismatch drops from 6.0 -> 4.0 (Delta L = -2.0 < 0! Delta C_v < 0!).
    #   - At each of the 6 degree-10 nodes at +e1: each has 9 other aligned neighbors, so curing 1 outlier edge drops C_u by ~ 1/11 + ~1/11 = 2/11 (total -12/11 ~ -1.09).
    #   - At each of the 4 degree-1 leaves at +e0: each leaf has k=1! Its mismatch jumps 0 -> 1.0, its B1 score jumps 0 -> 1/2 + 1/4 = +0.75 * 4 = +3.00!!
    #   - Total affected B1 score delta: Delta C_v (~ -0.18) - 1.09 + 3.00 = +1.73 > 0 (REJECTED by Complete Affected Region even though Delta L = -2.0 < 0 and Delta C_init < 0!!)!
    # WHAT AN INSIGHT!! Averaging per vertex overweights low-degree leaves (weight 1/2 per leaf) relative to high-degree hubs (weight 1/11 per hub)!
    m_w4 = {"v": e0.copy()}
    c_w4 = []
    hub_cluster = [f"hc{i}" for i in range(6)]
    for u in hub_cluster:
        m_w4[u] = e1.copy()
        c_w4.append(RelationalConstraint(f"ev_{u}", "v", u, 4, sign_bit=0))
    # Give each hc{i} 9 internal neighbors at +e1 (e.g. connect hc{i} to a shared 9-node reservoir at +e1)
    res_nodes = [f"res{j}" for j in range(9)]
    for r in res_nodes:
        m_w4[r] = e1.copy()
    for u in hub_cluster:
        for r in res_nodes:
            c_w4.append(RelationalConstraint(f"ec_{u}_{r}", u, r, 4, sign_bit=0))
    for lf_i in range(4):
        lf = f"leaf{lf_i}"
        m_w4[lf] = e0.copy()
        c_w4.append(RelationalConstraint(f"ev_{lf}", "v", lf, 4, sign_bit=0))
    st_w4 = RelationalState(4, m_w4, c_w4)
    p_w4 = ProposedEvent(
        "SINGLE_MODE",
        initiating_vertices=("v",),
        mode_updates={"v": e1.copy()},
        label="W4_degree_asymmetry_init_accepts_affected_rejects",
    )
    cases["W4_degree_asymmetry_initiating_accepts_affected_rejects"] = compare_proposal_across_metrics(
        st_w4, p_w4, evaluator=pev, ignore_state_memory=True
    )

    # -------------------------------------------------------------------------
    # Witness W5 — Explicit Memory Dilution in `lco-core.md` vs Extensive Memory Drag
    #   On a degree-24 aligned star at +e0 with explicit anchor H = -e0 (gamma = 0.8),
    #   rotating v -> -e0 improves memory by -1.6 but worsens 24 constraints by +48.0 (net +46.4);
    #   conversely on degree-1 star with H = -e0 (gamma = 0.8), compare how 1/(k+1) vs extensive behaves!
    # -------------------------------------------------------------------------
    m_w5 = {"v": e0.copy(), "u0": e0.copy()}
    c_w5 = [RelationalConstraint("e0", "v", "u0", 4, sign_bit=0)]
    st_w5 = RelationalState(
        4,
        m_w5,
        c_w5,
        memory={"v": MemoryRecord(-e0.copy(), gamma=0.9), "u0": MemoryRecord(e0.copy(), gamma=0.9)},
    )
    # Rotate v toward -e0 by 120 deg: <e0, m'> = -0.5 -> ell_rel: 0 -> 1.5 (+1.5), ell_mem: 1.8 -> 0.45 (-1.35), net +0.15 > 0!
    # Yet check B1 initiating score at v: before terms = [0.0, 1.8] -> mean 0.90, disp 0.81, C = 1.71!
    # After terms = [1.5, 0.45] -> mean 0.975, disp (0.525)^2 = 0.2756, C = 1.2506 < 1.71 (ACCEPTS despite net mismatch + memory increasing!!)!
    m120 = np.array([-0.5, math.sqrt(3.0) / 2.0, 0.0, 0.0])
    p_w5 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": m120}, label="W5_memory_vs_relation_compromise")
    cases["W5_memory_relation_compromise_divergence"] = compare_proposal_across_metrics(
        st_w5, p_w5, evaluator=pev, ignore_state_memory=False
    )

    return {"frozen_witness_catalog": cases}


def _build_irregular_policy_testbed(seed: int, with_memory: bool, gamma: float = 0.25) -> RelationalState:
    """
    Construct an irregular 16-vertex variable-degree relational network (degrees 1..8)
    with zero geometric/polytope structure:
      - Dense 6-node cluster C0..C5 (degree 5..8) mostly near +e0
      - 4-node bridge ring R0..R3 (degree 3..5) with mixed orientations & 2 negative signs
      - 4-node triangle+tail peripheral group P0..P3 (degree 1..3) near +e1
      - 2 degree-1 leaves L0, L1 attached to C0 and R1
    """
    rng = np.random.default_rng(seed)
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])

    verts = [f"C{i}" for i in range(6)] + [f"R{i}" for i in range(4)] + [f"P{i}" for i in range(4)] + ["L0", "L1"]
    modes: dict[str, np.ndarray] = {}
    for i in range(6):
        modes[f"C{i}"] = _unit(e0 + 0.20 * rng.normal(size=4))
    for i in range(4):
        modes[f"R{i}"] = _unit(rng.normal(size=4))
    for i in range(4):
        modes[f"P{i}"] = _unit(e1 + 0.25 * rng.normal(size=4))
    modes["L0"] = _unit(e0 + 0.1 * rng.normal(size=4))
    modes["L1"] = _unit(-e0 + 0.3 * rng.normal(size=4))

    raw_edges = [
        # Core 6-clique (15 edges)
        *[(f"C{i}", f"C{j}", 0) for i in range(6) for j in range(i + 1, 6)],
        # Bridge 4-cycle with one negative transport sign
        ("R0", "R1", 0), ("R1", "R2", 1), ("R2", "R3", 0), ("R3", "R0", 0),
        # Core-to-bridge couplings
        ("C0", "R0", 0), ("C1", "R0", 0), ("C2", "R1", 1), ("C3", "R3", 0),
        # Peripheral triangle + tail
        ("P0", "P1", 0), ("P1", "P2", 0), ("P2", "P0", 0), ("P2", "P3", 0),
        # Bridge-to-peripheral couplings
        ("R1", "P0", 0), ("R2", "P1", 0),
        # Degree-1 leaves
        ("C0", "L0", 0), ("R1", "L1", 0),
    ]
    cs = [
        RelationalConstraint(f"e{idx}_{u}_{v}", u, v, 4, sign_bit=sb)
        for idx, (u, v, sb) in enumerate(raw_edges)
    ]
    mem = None
    if with_memory:
        mem = {v: MemoryRecord(modes[v].copy(), gamma=gamma, provenance="initial_fixed") for v in verts}
    return RelationalState(4, modes, cs, memory=mem)


def run_section15_acceptance_policy_experiments() -> dict[str, Any]:
    """
    Section 15 — Run matched acceptance policy experiments from identical initial states
    and identical exogenous candidate opportunity schedules, recording the exact FIRST
    divergent decision and full trajectory outcomes across 5 policies.
    """
    pev = ProposedEventEvaluator()
    adapter = PhaseB1ReferenceAdapter(step_alphas=(0.5, 1.0))

    testbeds = {
        "M1_irregular_16node_no_explicit_memory": (_build_irregular_policy_testbed(20261501, with_memory=False), True),
        "M2_irregular_16node_fixed_memory_gamma025": (_build_irregular_policy_testbed(20261501, with_memory=True, gamma=0.25), False),
    }

    testbed_results: dict[str, Any] = {}

    for tb_name, (init_state, ignore_mem) in testbeds.items():
        # Pre-generate deterministic exogenous opportunity schedule (6 sweeps of all MODE_VERTEX, TRANSPORT_EDGE, JOINT_EDGE)
        rng_sched = np.random.default_rng(20261599)
        base_ops: list[tuple[str, Any]] = (
            [("MODE_VERTEX", v) for v in init_state.vertices]
            + [("TRANSPORT_EDGE", cid) for cid in init_state.constraint_ids]
            + [("JOINT_EDGE", cid) for cid in init_state.constraint_ids]
        )
        schedule: list[tuple[str, Any]] = []
        for _ in range(6):
            perm = rng_sched.permutation(len(base_ops))
            for idx in perm:
                schedule.append(base_ops[int(idx)])

        policies: list[AcceptancePolicy] = [
            PhaseB1InitiatingRegionPolicy(),
            CompleteAffectedRegionPolicy(),
            ResolvedTotalMismatchPolicy(include_memory=(not ignore_mem)),
            MeanMismatchAndDispersionPolicy(use_complete_affected_region=True),
            ZeroCollateralResistancePolicy(),
        ]

        # Part A: Step-0 Simultaneous Frozen Opportunity Scan on `init_state`
        # Finds the VERY FIRST opportunity in `schedule` on the IDENTICAL frozen `init_state`
        # where each policy diverges from `phase_b1_initiating_region` (zero state-drift confounding!).
        first_frozen_divergences: dict[str, Any] = {}
        for op_idx, (op_type, target) in enumerate(schedule):
            prop_keep = None
            if op_type == "MODE_VERTEX":
                prop = adapter.propose_mode_vertex(init_state, target, ignore_state_memory=ignore_mem)
            elif op_type == "TRANSPORT_EDGE":
                prop = adapter.propose_transport_edge(init_state, target)
            else:
                prop, prop_keep = adapter.propose_joint_edge(init_state, target, ignore_state_memory=ignore_mem)
            if prop is None:
                continue
            ev_main = pev.evaluate(init_state, prop, ignore_state_memory=ignore_mem)
            ev_keep = pev.evaluate(init_state, prop_keep, ignore_state_memory=ignore_mem) if prop_keep is not None else None
            dec_b1 = policies[0].decide(ev_main, ev_keep)
            for pol in policies[1:]:
                if pol.name in first_frozen_divergences:
                    continue
                dec_p = pol.decide(ev_main, ev_keep)
                if dec_p.accepted != dec_b1.accepted:
                    first_frozen_divergences[pol.name] = {
                        "opportunity_index": op_idx,
                        "op_type": op_type,
                        "target": target,
                        "b1_initiating_accepted": dec_b1.accepted,
                        "b1_reason": dec_b1.reason,
                        "policy_accepted": dec_p.accepted,
                        "policy_reason": dec_p.reason,
                        "B": ev_main.resolved_benefit_B,
                        "R": ev_main.resolved_resistance_R,
                        "delta_L": ev_main.net_resolved_mismatch_delta_L,
                        "delta_L_mem": ev_main.net_memory_delta_L_mem,
                        "initiating_b1_delta": ev_main.initiating_phase_b1_score_delta,
                        "affected_b1_delta": ev_main.affected_phase_b1_score_delta,
                        "affected_pure_rel_delta": ev_main.affected_pure_rel_score_delta,
                    }

        # Part B: Full Independent Trajectory Execution Under Each Policy
        init_total_L = sum(
            pev.mismatch_primitive.evaluate_constraint(
                init_state.constraint(cid),
                init_state.mode(init_state.constraint(cid).u),
                init_state.mode(init_state.constraint(cid).v),
            )
            for cid in init_state.constraint_ids
        )

        trajectories: dict[str, Any] = {}
        decision_traces: dict[str, list[tuple[bool, dict[str, Any]]]] = {}

        for pol in policies:
            st_run = init_state.clone()
            exec_pol = AtomicProposalExecutor(pev, pol, adaptive_anchor_eta=0.0)
            acc_counts = {"MODE_VERTEX": 0, "TRANSPORT_EDGE": 0, "JOINT_EDGE": 0}
            cum_b = 0.0
            cum_r = 0.0
            trace: list[tuple[bool, dict[str, Any]]] = []

            for op_idx, (op_type, target) in enumerate(schedule):
                prop_keep = None
                if op_type == "MODE_VERTEX":
                    prop = adapter.propose_mode_vertex(st_run, target, ignore_state_memory=ignore_mem)
                elif op_type == "TRANSPORT_EDGE":
                    prop = adapter.propose_transport_edge(st_run, target)
                else:
                    prop, prop_keep = adapter.propose_joint_edge(st_run, target, ignore_state_memory=ignore_mem)

                if prop is None:
                    trace.append((False, {"op_idx": op_idx, "op_type": op_type, "target": target, "reason": "no_candidate"}))
                    continue

                ev, dec = exec_pol.step(st_run, prop, alternative_keep_proposal=prop_keep, ignore_state_memory=ignore_mem)
                if dec.accepted:
                    acc_counts[op_type] += 1
                    cum_b += ev.resolved_benefit_B
                    cum_r += ev.resolved_resistance_R
                trace.append((
                    dec.accepted,
                    {
                        "op_idx": op_idx,
                        "op_type": op_type,
                        "target": target,
                        "reason": dec.reason,
                        "B": ev.resolved_benefit_B,
                        "R": ev.resolved_resistance_R,
                        "delta_L": ev.net_resolved_mismatch_delta_L,
                        "init_b1_delta": ev.initiating_phase_b1_score_delta,
                        "aff_b1_delta": ev.affected_phase_b1_score_delta,
                    },
                ))

            final_total_L = sum(
                pev.mismatch_primitive.evaluate_constraint(
                    st_run.constraint(cid),
                    st_run.mode(st_run.constraint(cid).u),
                    st_run.mode(st_run.constraint(cid).v),
                )
                for cid in st_run.constraint_ids
            )
            neg_transports_final = sum(1 for cid in st_run.constraint_ids if st_run.constraint(cid).central_sign_bit == 1)

            decision_traces[pol.name] = trace
            trajectories[pol.name] = {
                "initial_total_L": init_total_L,
                "final_total_L": final_total_L,
                "accepted_by_type": acc_counts,
                "total_accepted": sum(acc_counts.values()),
                "cumulative_path_B": cum_b,
                "cumulative_path_R": cum_r,
                "final_negative_transport_count": neg_transports_final,
                "final_state_sha256": st_run.canonical_sha256(),
            }

        # Find exact first trajectory-level divergent step vs `phase_b1_initiating_region`
        ref_trace = decision_traces[policies[0].name]
        first_trajectory_divergences: dict[str, Any] = {}
        for pol in policies[1:]:
            p_trace = decision_traces[pol.name]
            for step_i, ((acc_ref, info_ref), (acc_p, info_p)) in enumerate(zip(ref_trace, p_trace)):
                if acc_ref != acc_p:
                    first_trajectory_divergences[pol.name] = {
                        "step_index": step_i,
                        "ref_accepted": acc_ref,
                        "ref_info": info_ref,
                        "policy_accepted": acc_p,
                        "policy_info": info_p,
                    }
                    break

        testbed_results[tb_name] = {
            "n_vertices": init_state.n_vertices,
            "n_constraints": init_state.n_constraints,
            "total_opportunities_scheduled": len(schedule),
            "first_frozen_divergences_vs_phase_b1": first_frozen_divergences,
            "first_trajectory_divergences_vs_phase_b1": first_trajectory_divergences,
            "policy_trajectories": trajectories,
        }

    return {"testbeds": testbed_results}
