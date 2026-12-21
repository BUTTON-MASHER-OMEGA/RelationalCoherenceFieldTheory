"""
Experiments D and E — Proposal Grammar vs. Admissibility (Section 7) and
Multi-Period Repeated Relational Disturbances with Strict Intervention vs. LCO
Accounting (Section 8) (`lco_p3_core/experiments_de.py`).
"""

from __future__ import annotations

import itertools
import math
import random
import sys
sys.dont_write_bytecode = True
from typing import Any, Sequence

import numpy as np

from .evaluator import DotProductMismatch, NeighborhoodEvaluator, ProposedEvent, ProposedEventEvaluator
from .policies import DEFAULT_STRICT_TOL, AcceptancePolicy, AtomicEventCommitter
from .preflight import build_bw3_domino, graph_total_relational_L
from .state import MemoryRecord, RelationalConstraint, RelationalState


_PRIM = DotProductMismatch()
_NEV = NeighborhoodEvaluator(_PRIM)


def _edge_ell(st: RelationalState, cid: Any) -> float:
    c = st.constraint(cid)
    return _PRIM.evaluate_constraint(c, st.mode(c.u), st.mode(c.v))


def _subset_L(st: RelationalState, cids: Sequence[Any]) -> float:
    return float(sum(_edge_ell(st, cid) for cid in cids))


# =============================================================================
# SECTION 7 — EXPERIMENT D: PROPOSAL GRAMMAR VERSUS ADMISSIBILITY
# =============================================================================

def _build_bw3_grammar_instructions(
    st_template: RelationalState,
    grammar: str,
    order_mode: str = "original_first",
    rng_seed: int = 20263001,
) -> list[tuple[str, Any]]:
    """
    Constructs state-adaptive local opportunity instructions `(kind, payload)` for the
    4-stage `BW3` carrier across 5 grammars (`G1..G5`) and 3 orderings.
    """
    spine_guide_ops = [("NEIGHBOR_MIX", (f"s_{k}", f"e_s{k}_guide", 1.0)) for k in (1, 2, 3, 4)]

    if grammar == "G1_restricted_original":
        accom_ops: list[tuple[str, Any]] = []
    elif grammar == "G2_neighbor_mix_coarse":
        accom_ops = []
        for k in (1, 2, 3, 4):
            v = f"s_{k}"
            for cid in st_template.incident_constraint_ids(v):
                for a in (0.5, 1.0):
                    if not (cid == f"e_s{k}_guide" and a == 1.0):
                        accom_ops.append(("NEIGHBOR_MIX", (v, cid, a)))
            accom_ops.append(("NEIGHBOR_MIX", (f"s{k}_neg", f"e_s{k}_neg", 1.0)))
    elif grammar == "G3_resultant_plus_guide":
        accom_ops = []
        for k in (1, 2, 3, 4):
            accom_ops.append(("RESULTANT_MIX", (f"s_{k}", 0.5)))
            accom_ops.append(("RESULTANT_MIX", (f"s_{k}", 1.0)))
            accom_ops.append(("RESULTANT_MIX", (f"s{k}_neg", 1.0)))
    elif grammar == "G4_fine_angular_neighbor":
        accom_ops = []
        for k in (1, 2, 3, 4):
            v = f"s_{k}"
            for cid in st_template.incident_constraint_ids(v):
                for a in (0.10, 0.25, 0.50, 0.75):
                    accom_ops.append(("NEIGHBOR_MIX", (v, cid, a)))
    elif grammar == "G5_supported_joint_proposals":
        accom_ops = []
        for k in (1, 2, 3, 4):
            # Joint two-mode `(s_k, s_k_neg) -> guide` + joint mode+transport pad resolution
            accom_ops.append(("JOINT_TWO_MODE_GUIDE", k))
            accom_ops.append(("JOINT_TILT_AND_NEG_FLIP", k))
    else:
        raise ValueError(f"Unknown grammar: {grammar}")

    if order_mode == "original_first":
        ops = spine_guide_ops + accom_ops
    elif order_mode == "accommodation_first":
        ops = accom_ops + spine_guide_ops
    elif order_mode == "shuffled":
        ops = list(spine_guide_ops + accom_ops)
        random.Random(rng_seed).shuffle(ops)
    else:
        raise ValueError(f"Unknown order_mode: {order_mode}")
    return ops


def _instantiate_bw3_op(st: RelationalState, kind: str, payload: Any) -> ProposedEvent | None:
    if kind == "NEIGHBOR_MIX":
        v, cid, alpha = payload
        c = st.constraint(cid)
        nb = c.other_endpoint(v)
        t_vec = c.transport_into(v, st.mode(nb))
        raw = (1.0 - alpha) * st.mode(v) + alpha * t_vec
        if float(np.linalg.norm(raw)) <= 1e-11:
            return None
        vec = raw / float(np.linalg.norm(raw))
        if np.allclose(vec, st.mode(v), atol=1e-12):
            return None
        return ProposedEvent("SINGLE_MODE", initiating_vertices=(v,), declared_participants=(v,), mode_updates={v: vec}, label=f"nmix_{v}_{cid}_{alpha:g}")

    if kind == "RESULTANT_MIX":
        v, alpha = payload
        nb_ev = _NEV.evaluate_vertex(st, v, ignore_state_memory=True)
        if nb_ev.resultant_norm <= 1e-11:
            return None
        r_dir = nb_ev.transported_resultant / nb_ev.resultant_norm
        raw = (1.0 - alpha) * st.mode(v) + alpha * r_dir
        if float(np.linalg.norm(raw)) <= 1e-11:
            return None
        vec = raw / float(np.linalg.norm(raw))
        if np.allclose(vec, st.mode(v), atol=1e-12):
            return None
        return ProposedEvent("SINGLE_MODE", initiating_vertices=(v,), declared_participants=(v,), mode_updates={v: vec}, label=f"rmix_{v}_{alpha:g}")

    if kind == "JOINT_TWO_MODE_GUIDE":
        k = int(payload)
        sk = f"s_{k}"
        nk = f"s{k}_neg"
        g_vec = st.mode(f"s{k}_guide")
        if np.allclose(st.mode(sk), g_vec, atol=1e-12) and np.allclose(st.mode(nk), g_vec, atol=1e-12):
            return None
        return ProposedEvent(
            "TWO_MODE",
            initiating_vertices=(sk, nk),
            declared_participants=(sk, nk),
            mode_updates={sk: g_vec, nk: g_vec},
            label=f"joint2m_s{k}_and_neg_to_guide",
        )

    if kind == "JOINT_TILT_AND_NEG_FLIP":
        k = int(payload)
        sk = f"s_{k}"
        nk = f"s{k}_neg"
        ecid = f"e_s{k}_neg"
        cur_bit = st.constraint(ecid).central_sign_bit or 0
        if cur_bit == 1:
            return None
        # Compute resultant if `e_s{k}_neg` were flipped to -I_2
        hyp_c = RelationalConstraint(ecid, sk, nk, st.mode_dim, sign_bit=1)
        nb_hyp = _NEV.evaluate_vertex(st, sk, transport_overrides={ecid: hyp_c}, ignore_state_memory=True)
        if nb_hyp.resultant_norm <= 1e-11:
            return None
        t_dir = nb_hyp.transported_resultant / nb_hyp.resultant_norm
        return ProposedEvent(
            "JOINT_MODE_TRANSPORT",
            initiating_vertices=(sk, nk),
            initiating_constraints=(ecid,),
            declared_participants=(sk, nk),
            mode_updates={sk: t_dir},
            transport_updates={ecid: 1},
            label=f"joint_mt_s{k}_and_neg_flip",
        )

    raise ValueError(f"Unknown op kind: {kind}")


def _run_bw3_grammar_cell(
    grammar: str,
    policy_name: str,
    order_mode: str,
    memory_mode: str,
    n_periods: int = 2,
) -> dict[str, Any]:
    pev = ProposedEventEvaluator()
    pol = AcceptancePolicy(policy_name, tol=DEFAULT_STRICT_TOL)

    if memory_mode == "none":
        st0, seed, _ = build_bw3_domino(n_stages=4)
        ignore_mem = True
    elif memory_mode == "initial_gamma05":
        st_tmp, _, _ = build_bw3_domino(n_stages=4)
        mem = {v: MemoryRecord(st_tmp.mode(v), 0.5) for v in st_tmp.vertices}
        st0, seed, _ = build_bw3_domino(n_stages=4, memory=mem)
        ignore_mem = False
    elif memory_mode == "tension135_gamma075":
        anc135 = np.array([-1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)])
        mem = {f"s_{k}": MemoryRecord(anc135, 0.75) for k in range(5)}
        st0, seed, _ = build_bw3_domino(n_stages=4, memory=mem)
        ignore_mem = False
    else:
        raise ValueError(memory_mode)

    committer = AtomicEventCommitter(pev, pol)
    ev_seed = pev.evaluate(st0, seed, ignore_state_memory=ignore_mem)
    dec_seed = pol.decide(ev_seed)

    # Edge shell index (0 for Stage-0 star, k for Stage-k star)
    seed_aff = set(ev_seed.affected_constraints)
    shell_of_edge: dict[str, int] = {}
    for cid in st0.constraint_ids:
        if cid in seed_aff:
            shell_of_edge[cid] = 0
        else:
            c = st0.constraint(cid)
            for k in (1, 2, 3, 4):
                if c.u == f"s_{k}" or c.v == f"s_{k}":
                    shell_of_edge[cid] = k
                    break

    if not dec_seed.accepted:
        return {
            "seed_accepted": False,
            "max_outward_shell_C": 0,
            "max_outward_shell_S": 0,
            "seed_dependent_shell_excess": 0,
            "outward_generated_R_C": 0.0,
            "cumulative_B_C": 0.0,
            "cumulative_R_C": 0.0,
            "final_L_C": graph_total_relational_L(st0),
            "termination_mechanism": "seed_rejected",
        }

    st_c = st0.clone()
    st_s = st0.clone()
    committer.evaluate_and_maybe_commit(st_c, seed, ignore_state_memory=ignore_mem)

    ops = _build_bw3_grammar_instructions(st0, grammar, order_mode=order_mode)
    cum_B_c = ev_seed.resolved_benefit_B
    cum_R_c = ev_seed.resolved_generated_R
    outward_R_c = 0.0
    max_shell_c = 0
    max_shell_s = 0
    acc_c = 0

    for _ in range(n_periods):
        for kind, payload in ops:
            pc = _instantiate_bw3_op(st_c, kind, payload)
            if pc is not None:
                evc, dc, okc = committer.evaluate_and_maybe_commit(st_c, pc, ignore_state_memory=ignore_mem)
                if okc:
                    acc_c += 1
                    cum_B_c += evc.resolved_benefit_B
                    cum_R_c += evc.resolved_generated_R
                    for cid, rec in evc.constraint_deltas.items():
                        if cid not in seed_aff and rec.delta_mismatch > DEFAULT_STRICT_TOL:
                            outward_R_c += rec.delta_mismatch
                            max_shell_c = max(max_shell_c, shell_of_edge.get(cid, 0))

            ps = _instantiate_bw3_op(st_s, kind, payload)
            if ps is not None:
                evs, ds, oks = committer.evaluate_and_maybe_commit(st_s, ps, ignore_state_memory=ignore_mem)
                if oks:
                    for cid, rec in evs.constraint_deltas.items():
                        if cid not in seed_aff and rec.delta_mismatch > DEFAULT_STRICT_TOL:
                            max_shell_s = max(max_shell_s, shell_of_edge.get(cid, 0))

    if acc_c == 0:
        term = "policy_blocked_post_seed"
    elif max_shell_c == 4 and max_shell_s == 0:
        term = "full_4stage_seed_dependent_cascade_then_exhaustion"
    elif max_shell_c == 4 and max_shell_s > 0:
        term = "memory_enabled_seed_independent_cascade"
    else:
        term = "accommodated_or_attenuated_before_stage4"

    return {
        "seed_accepted": True,
        "accepted_post_seed_C": acc_c,
        "max_outward_shell_C": max_shell_c,
        "max_outward_shell_S": max_shell_s,
        "seed_dependent_shell_excess": max_shell_c - max_shell_s,
        "outward_generated_R_C": outward_R_c,
        "cumulative_B_C": cum_B_c,
        "cumulative_R_C": cum_R_c,
        "final_L_C": graph_total_relational_L(st_c),
        "termination_mechanism": term,
    }


def _enumerate_bounded_3step_domain() -> dict[str, Any]:
    """
    Exhaustive enumeration of all `4^3 = 64` 3-step opportunity sequences on the 1-stage
    `BW3` carrier across `R1_natural_written_sum_B1`, `R2_natural_written_veto_B1`,
    `P2_complete_B1`, and `P3_total_relational`.
    """
    st0, seed, _ = build_bw3_domino(n_stages=1)
    st_c0 = st0.with_updates(mode_updates=seed.mode_updates)
    seed_aff = set(ProposedEventEvaluator().evaluate(st0, seed, True).affected_constraints)

    atomic_ops = [
        ("NEIGHBOR_MIX", ("s_1", "e_s1_guide", 1.0)),
        ("RESULTANT_MIX", ("s_1", 1.0)),
        ("NEIGHBOR_MIX", ("s1_neg", "e_s1_neg", 1.0)),
        ("JOINT_TWO_MODE_GUIDE", 1),
    ]

    summary_by_policy: dict[str, Any] = {}
    for pname in (
        "R1_natural_written_sum_B1",
        "R2_natural_written_veto_B1",
        "P2_complete_B1",
        "P3_total_relational",
        "R5_complete_affected_veto_B1",
    ):
        use_fast_1hop = pname in ("R1_natural_written_sum_B1", "R2_natural_written_veto_B1", "P3_total_relational")
        pev = ProposedEventEvaluator(participant_scope_only=use_fast_1hop)
        pol = AcceptancePolicy(pname)
        outward_gen_seqs = 0
        net_amp_seqs = 0
        accommodating_seqs = 0
        L_start = graph_total_relational_L(st_c0)

        for seq in itertools.product(range(4), repeat=3):
            st_c = st_c0.clone()
            st_s = st0.clone()
            comm_c = AtomicEventCommitter(pev, pol)
            comm_s = AtomicEventCommitter(pev, pol)
            had_c_only_outward = False

            for idx in seq:
                kind, payload = atomic_ops[idx]
                pc = _instantiate_bw3_op(st_c, kind, payload)
                ps = _instantiate_bw3_op(st_s, kind, payload)
                evc, dc, okc = comm_c.evaluate_and_maybe_commit(st_c, pc, True) if pc else (None, None, False)
                evs, ds, oks = comm_s.evaluate_and_maybe_commit(st_s, ps, True) if ps else (None, None, False)
                if okc and (not oks) and evc is not None:
                    if any(cid not in seed_aff and r.delta_mismatch > DEFAULT_STRICT_TOL for cid, r in evc.constraint_deltas.items()):
                        had_c_only_outward = True

            L_end = graph_total_relational_L(st_c)
            if had_c_only_outward:
                outward_gen_seqs += 1
            if L_end > L_start + DEFAULT_STRICT_TOL:
                net_amp_seqs += 1
            elif L_end < L_start - DEFAULT_STRICT_TOL:
                accommodating_seqs += 1

        summary_by_policy[pname] = {
            "total_sequences_enumerated": 64,
            "sequences_with_seed_enabled_outward_generation": outward_gen_seqs,
            "sequences_net_amplifying_post_seed": net_amp_seqs,
            "sequences_net_accommodating_post_seed": accommodating_seqs,
        }
    return summary_by_policy


def run_experiment_d_grammar_vs_admissibility() -> dict[str, Any]:
    grammars = [
        "G1_restricted_original",
        "G2_neighbor_mix_coarse",
        "G3_resultant_plus_guide",
        "G4_fine_angular_neighbor",
        "G5_supported_joint_proposals",
    ]
    policies = [
        "R1_natural_written_sum_B1",
        "R2_natural_written_veto_B1",
        "P2_complete_B1",
        "P3_total_relational",
        "P5_initiating_mean",
        "R5_complete_affected_veto_B1",
    ]
    orders = ["original_first", "accommodation_first", "shuffled"]
    memories = ["none", "initial_gamma05", "tension135_gamma075"]

    factorial_results: list[dict[str, Any]] = []
    for g in grammars:
        for p in policies:
            for m in memories:
                for o in orders:
                    res = _run_bw3_grammar_cell(g, p, o, m, n_periods=2)
                    factorial_results.append({
                        "grammar": g,
                        "policy": p,
                        "order": o,
                        "memory": m,
                        **res,
                    })

    # Generalized right-angle threshold-cell count comparison (`p=0..6, q=0..3, g=1..3` = 84 cells):
    # Compare single-mode R1 (`P1`) vs single-mode P2 vs joint-2-mode `(s, neg_0) -> guide` under P2!
    pev = ProposedEventEvaluator()
    p_r1 = AcceptancePolicy("R1_natural_written_sum_B1")
    p_p2 = AcceptancePolicy("P2_complete_B1")
    cell_counts = {
        "total_cells": 0,
        "enabled_single_mode_R1": 0,
        "enabled_net_generating_single_mode_R1": 0,
        "enabled_single_mode_P2": 0,
        "enabled_joint_two_mode_P2": 0,
        "enabled_net_generating_joint_two_mode_P2": 0,
    }
    e0 = np.array([1.0, 0.0])
    e1 = np.array([0.0, 1.0])
    for p_cnt in range(7):
        for q_cnt in range(4):
            for g_cnt in range(1, 4):
                cell_counts["total_cells"] += 1
                modes = {"up": e0.copy(), "focal": e0.copy()}
                cs = [RelationalConstraint("e_up", "up", "focal", 2)]
                for i in range(p_cnt):
                    modes[f"p_{i}"] = e0.copy()
                    cs.append(RelationalConstraint(f"e_p_{i}", "focal", f"p_{i}", 2))
                for j in range(q_cnt):
                    modes[f"q_{j}"] = -e0.copy()
                    cs.append(RelationalConstraint(f"e_q_{j}", "focal", f"q_{j}", 2))
                for l_idx in range(g_cnt):
                    modes[f"g_{l_idx}"] = e1.copy()
                    cs.append(RelationalConstraint(f"e_g_{l_idx}", "focal", f"g_{l_idx}", 2))
                st_s = RelationalState(2, modes, cs)
                st_c = st_s.with_updates(mode_updates={"up": e1.copy()})

                pr_1m = ProposedEvent("SINGLE_MODE", initiating_vertices=("focal",), mode_updates={"focal": e1.copy()})
                ev_c1 = pev.evaluate(st_c, pr_1m, True)
                ev_s1 = pev.evaluate(st_s, pr_1m, True)
                if p_r1.decide(ev_c1).accepted and (not p_r1.decide(ev_s1).accepted):
                    cell_counts["enabled_single_mode_R1"] += 1
                    if ev_c1.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL and p_cnt > 0:
                        cell_counts["enabled_net_generating_single_mode_R1"] += 1
                if p_p2.decide(ev_c1).accepted and (not p_p2.decide(ev_s1).accepted):
                    cell_counts["enabled_single_mode_P2"] += 1

                if q_cnt >= 1:
                    pr_2m = ProposedEvent(
                        "TWO_MODE",
                        initiating_vertices=("focal", "q_0"),
                        declared_participants=("focal", "q_0"),
                        mode_updates={"focal": e1.copy(), "q_0": e1.copy()},
                    )
                    ev_c2 = pev.evaluate(st_c, pr_2m, True)
                    ev_s2 = pev.evaluate(st_s, pr_2m, True)
                    if p_p2.decide(ev_c2).accepted and (not p_p2.decide(ev_s2).accepted):
                        cell_counts["enabled_joint_two_mode_P2"] += 1
                        if ev_c2.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL and p_cnt > 0:
                            cell_counts["enabled_net_generating_joint_two_mode_P2"] += 1

    return {
        "factorial_runs": factorial_results,
        "generalized_threshold_cell_grammar_x_scope": cell_counts,
        "exhaustive_64_sequence_domain": _enumerate_bounded_3step_domain(),
    }


# =============================================================================
# SECTION 8 — EXPERIMENT E: REPEATED RELATIONAL DISTURBANCES
# =============================================================================

RECEIVING_TOPOLOGIES_8V: dict[str, list[tuple[int, int]]] = {
    # Pair 1: 8 edges — regular ring vs irregular core-plus-leaves
    "ring_C8_8e": [(i, (i + 1) % 8) for i in range(8)],
    "irregular_core_leaves_8e": [
        (0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 4), (3, 5), (0, 6), (4, 7),
    ][:8],  # wait: check connectivity of 8 vertices with 8 edges!
    # Wait: 8 vertices connected requires >= 7 edges! With 8 edges, there is 1 cycle:
    # triangle (0,1),(1,2),(2,0) + tree edges (0,3),(1,4),(2,5),(3,6),(4,7) -> 8 edges, ALL 8 vertices connected!
    # Pair 2: 12 edges, EXACT SAME 3-regular degree sequence `[3]*8`!
    #   - `cubic_ladder_12e`: bipartite prism C_4 x K_2 (0 triangles, clustering = 0.0)
    #   - `clustered_two_K4_bridge_12e`: two K_4 minus 1 edge each + 2 bridges (4 triangles, clustering = 0.5, 2-edge bottleneck!)
    "cubic_ladder_12e": [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (4, 5), (5, 6), (6, 7), (7, 4),
        (0, 4), (1, 5), (2, 6), (3, 7),
    ],
    "clustered_two_K4_bridge_12e": [
        (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
        (4, 6), (4, 7), (5, 6), (5, 7), (6, 7),
        (0, 4), (1, 5),
    ],
    # Pair 3: 16 edges, EXACT SAME 4-regular degree sequence `[4]*8`!
    #   - `chorded_ring_16e`: circulant C_8(1, 2) (clustering = 0.50)
    #   - `bipartite_K44_16e`: complete bipartite K_{4,4} (0 triangles, clustering = 0.0)
    "chorded_ring_16e": (
        [(i, (i + 1) % 8) for i in range(8)]
        + [(i, (i + 2) % 8) for i in range(8)]
    ),
    "bipartite_K44_16e": [(i, 4 + j) for i in range(4) for j in range(4)],
    # Dense 7-regular clique: 28 edges (clustering = 1.0)
    "complete_K8_28e": [(i, j) for i in range(8) for j in range(i + 1, 8)],
}
# Fix `irregular_core_leaves_8e` explicitly to the connected unicyclic 8-edge graph:
RECEIVING_TOPOLOGIES_8V["irregular_core_leaves_8e"] = [
    (0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5), (3, 6), (4, 7),
]


def compute_graph_structural_descriptors(edges: Sequence[tuple[int, int]], n_verts: int = 8) -> dict[str, Any]:
    adj = {i: set() for i in range(n_verts)}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    degs = [len(adj[i]) for i in range(n_verts)]
    clusts = []
    triangles_3x = 0
    for i in range(n_verts):
        nbs = list(adj[i])
        k = len(nbs)
        if k < 2:
            clusts.append(0.0)
            continue
        links = sum(1 for a in range(k) for b in range(a + 1, k) if nbs[b] in adj[nbs[a]])
        triangles_3x += links
        clusts.append(2.0 * links / (k * (k - 1)))
    # Algebraic connectivity (Fiedler eigenvalue lambda_2 of Laplacian)
    lap = np.zeros((n_verts, n_verts), dtype=np.float64)
    for i in range(n_verts):
        lap[i, i] = float(degs[i])
        for j in adj[i]:
            lap[i, j] = -1.0
    eigvals = np.sort(np.linalg.eigvalsh(lap))
    return {
        "n_vertices": n_verts,
        "n_edges": len(edges),
        "edge_density": 2.0 * len(edges) / (n_verts * (n_verts - 1)),
        "degree_sequence_sorted": sorted(degs, reverse=True),
        "mean_degree": float(np.mean(degs)),
        "mean_clustering": float(np.mean(clusts)),
        "triangle_count": triangles_3x // 3,
        "fiedler_algebraic_connectivity": float(eigvals[1]),
    }


def build_receiving_disturbance_state(
    topo_name: str,
    init_state_kind: str = "tight",  # 'perfect', 'tight', 'loose', 'frustrated'
    boundary_contacts: tuple[int, ...] = (0, 1),
    gamma: float = 0.0,
    anchor_mode: str = "initial",    # 'initial' or 'transverse_90deg'
) -> tuple[RelationalState, list[str], list[str], str, list[str]]:
    """
    Constructs an 8-vertex receiving graph `r_0..r_7` in R^3 coupled to external driver
    vertices `ext_0..ext_{c-1}` (`e_bnd_k`) and one outward passive probe `probe_out`
    (`e_probe` attached to `r_4`).
    """
    edges = RECEIVING_TOPOLOGIES_8V[topo_name]
    if init_state_kind in ("perfect", "frustrated"):
        cone_deg = 0.0
    elif init_state_kind == "tight":
        cone_deg = 6.0
    elif init_state_kind == "loose":
        cone_deg = 35.0
    else:
        raise ValueError(init_state_kind)

    th = math.radians(cone_deg)
    modes: dict[str, np.ndarray] = {}
    for i in range(8):
        phi = 2.0 * math.pi * i / 8.0
        v = np.array([math.cos(th), math.sin(th) * math.cos(phi), math.sin(th) * math.sin(phi)], dtype=np.float64)
        modes[f"r_{i}"] = v / np.linalg.norm(v)

    ext_ids = [f"ext_{idx}" for idx in range(len(boundary_contacts))]
    for eid in ext_ids:
        modes[eid] = np.array([1.0, 0.0, 0.0])
    modes["probe_out"] = modes["r_4"].copy()

    cs: list[RelationalConstraint] = []
    int_cids: list[str] = []
    for idx, (u, v) in enumerate(edges):
        cid = f"e_int_{u}_{v}"
        sbit = 1 if (init_state_kind == "frustrated" and idx == 0) else 0
        cs.append(RelationalConstraint(cid, f"r_{u}", f"r_{v}", 3, sign_bit=sbit))
        int_cids.append(cid)

    bnd_cids: list[str] = []
    for idx, r_idx in enumerate(boundary_contacts):
        cid = f"e_bnd_{idx}"
        cs.append(RelationalConstraint(cid, f"ext_{idx}", f"r_{r_idx}", 3, sign_bit=0))
        bnd_cids.append(cid)

    probe_cid = "e_probe_r4_out"
    cs.append(RelationalConstraint(probe_cid, "r_4", "probe_out", 3, sign_bit=0))

    mem_map: dict[str, MemoryRecord] | None = None
    if gamma > 0.0:
        mem_map = {}
        for i in range(8):
            vid = f"r_{i}"
            anc = modes[vid].copy() if anchor_mode == "initial" else np.array([0.0, 1.0, 0.0])
            mem_map[vid] = MemoryRecord(anc, gamma, provenance=anchor_mode)

    st = RelationalState(3, modes, cs, memory=mem_map)
    return st, int_cids, bnd_cids, probe_cid, ext_ids


def _disturbance_vector_r3(protocol: str, period_idx: int, step_deg: float = 15.0) -> np.ndarray:
    """
    Computes the external driver unit vector in R^3 at period `t = 1..T` (NEVER resets receiver!).
    """
    if protocol == "monotone_same_direction":
        ang = math.radians(step_deg * period_idx)
        return np.array([math.cos(ang), math.sin(ang), 0.0])
    if protocol == "alternating_sign":
        sgn = 1.0 if (period_idx % 2 == 1) else -1.0
        ang = math.radians(25.0 * sgn)
        return np.array([math.cos(ang), math.sin(ang), 0.0])
    if protocol == "cyclic_precession":
        az = 2.0 * math.pi * period_idx / 16.0
        el = math.radians(30.0 * math.sin(az))
        return np.array([math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el)])
    if protocol == "randomized_bounded":
        rng = np.random.default_rng(20263050 + period_idx)
        ang1 = math.radians(float(rng.uniform(-25.0, 25.0)))
        ang2 = math.radians(float(rng.uniform(-25.0, 25.0)))
        v = np.array([math.cos(ang1) * math.cos(ang2), math.sin(ang1) * math.cos(ang2), math.sin(ang2)])
        return v / np.linalg.norm(v)
    if protocol == "shock_then_recovery":
        # Periods 1..4: 75-deg shock; Periods 5..16: held steady at 75 deg so receiver can recover internal coherence!
        ang = math.radians(75.0)
        return np.array([math.cos(ang), math.sin(ang), 0.0])
    raise ValueError(f"Unknown protocol: {protocol}")


def simulate_repeated_disturbance_trajectory(
    topo_name: str,
    init_state_kind: str = "tight",
    protocol: str = "monotone_same_direction",
    n_periods: int = 16,
    sweeps_per_period: int = 2,
    step_deg: float = 15.0,
    policy_name: str = "R1_natural_written_sum_B1",
    gamma: float = 0.0,
    adaptive_eta: float = 0.0,
    boundary_contacts: tuple[int, ...] = (0, 1),
    alphas: tuple[float, ...] = (0.20, 0.50, 1.0),
) -> dict[str, Any]:
    """
    Executes a continuous multi-period external boundary disturbance & local LCO
    accommodation run WITHOUT resetting state between periods, strictly separating:
      - External intervention mismatch delta (`intervention_B`, `intervention_R`),
      - LCO-accepted event mismatch delta (`lco_internal_B/R`, `lco_boundary_B/R`, `lco_probe_R`),
      - Gauge-invariant internal pairwise Gram / edge-alignment deformation vs initial organization!
    """
    st, int_cids, bnd_cids, probe_cid, ext_ids = build_receiving_disturbance_state(
        topo_name, init_state_kind, boundary_contacts=boundary_contacts, gamma=gamma
    )
    pev = ProposedEventEvaluator(
        participant_scope_only=(policy_name not in ("P2_complete_B1", "R5_complete_affected_veto_B1", "R6_score_changed_sum_B1"))
    )
    pol = AcceptancePolicy(policy_name, tol=DEFAULT_STRICT_TOL)
    committer = AtomicEventCommitter(pev, pol, adaptive_anchor_eta=adaptive_eta)
    ignore_mem = (gamma <= 0.0)

    recv_verts = [f"r_{i}" for i in range(8)]
    active_lco_verts = recv_verts + ["probe_out"]
    int_set = set(int_cids)
    bnd_set = set(bnd_cids)

    # Initial internal per-edge alignment vector (100% gauge-invariant shape fingerprint!)
    init_int_ells = np.array([_edge_ell(st, cid) for cid in int_cids], dtype=np.float64)
    init_int_mean = float(np.mean(init_int_ells))
    # Initial pairwise Gram matrix on flat internal subgraph (for flat topologies, O(3)-invariant shape!)
    M0 = np.vstack([st.mode(v) for v in recv_verts])
    G0 = M0 @ M0.T

    cum_intervention_B = 0.0
    cum_intervention_R = 0.0
    cum_lco_int_B = 0.0
    cum_lco_int_R = 0.0
    cum_lco_bnd_B = 0.0
    cum_lco_bnd_R = 0.0
    cum_lco_probe_R = 0.0
    total_lco_commits = 0

    period_trace: list[dict[str, Any]] = []

    for t in range(1, n_periods + 1):
        # 1. External boundary intervention (explicitly NOT an LCO event!)
        drv_vec = _disturbance_vector_r3(protocol, t, step_deg=step_deg)
        bnd_before = {cid: _edge_ell(st, cid) for cid in bnd_cids}
        st = st.with_updates(mode_updates={eid: drv_vec for eid in ext_ids})
        bnd_after_int = {cid: _edge_ell(st, cid) for cid in bnd_cids}

        int_step_B = sum(max(0.0, bnd_before[cid] - bnd_after_int[cid]) for cid in bnd_cids)
        int_step_R = sum(max(0.0, bnd_after_int[cid] - bnd_before[cid]) for cid in bnd_cids)
        cum_intervention_B += int_step_B
        cum_intervention_R += int_step_R

        # 2. Ordinary local LCO proposal opportunities (`sweeps_per_period` sweeps)
        period_commits = 0
        for _ in range(sweeps_per_period):
            for v in active_lco_verts:
                for cid in st.incident_constraint_ids(v):
                    for a in alphas:
                        pr = _instantiate_bw3_op(st, "NEIGHBOR_MIX", (v, cid, a))
                        if pr is not None:
                            ev, _, ok = committer.evaluate_and_maybe_commit(st, pr, ignore_state_memory=ignore_mem)
                            if ok:
                                period_commits += 1
                                total_lco_commits += 1
                                for ecid, rec in ev.constraint_deltas.items():
                                    d_e = rec.delta_mismatch
                                    if ecid in int_set:
                                        if d_e < 0:
                                            cum_lco_int_B += -d_e
                                        elif d_e > 0:
                                            cum_lco_int_R += d_e
                                    elif ecid in bnd_set:
                                        if d_e < 0:
                                            cum_lco_bnd_B += -d_e
                                        elif d_e > 0:
                                            cum_lco_bnd_R += d_e
                                    elif ecid == probe_cid and d_e > 0:
                                        cum_lco_probe_R += d_e
                for a_res in (0.5, 1.0):
                    pr_r = _instantiate_bw3_op(st, "RESULTANT_MIX", (v, a_res))
                    if pr_r is not None:
                        ev, _, ok = committer.evaluate_and_maybe_commit(st, pr_r, ignore_state_memory=ignore_mem)
                        if ok:
                            period_commits += 1
                            total_lco_commits += 1
                            for ecid, rec in ev.constraint_deltas.items():
                                d_e = rec.delta_mismatch
                                if ecid in int_set:
                                    if d_e < 0:
                                        cum_lco_int_B += -d_e
                                    elif d_e > 0:
                                        cum_lco_int_R += d_e
                                elif ecid in bnd_set:
                                    if d_e < 0:
                                        cum_lco_bnd_B += -d_e
                                    elif d_e > 0:
                                        cum_lco_bnd_R += d_e
                                elif ecid == probe_cid and d_e > 0:
                                    cum_lco_probe_R += d_e

        cur_int_ells = np.array([_edge_ell(st, cid) for cid in int_cids], dtype=np.float64)
        cur_int_mean = float(np.mean(cur_int_ells))
        cur_bnd_mean = float(np.mean([_edge_ell(st, cid) for cid in bnd_cids]))
        Mt = np.vstack([st.mode(v) for v in recv_verts])
        Gt = Mt @ Mt.T
        gram_rms_deform = float(np.sqrt(np.mean((Gt - G0) ** 2)))
        edge_profile_rms_diff = float(np.sqrt(np.mean((cur_int_ells - init_int_ells) ** 2)))

        # Relative alignment of mean receiving vector to external driver (frame-invariant via boundary transport +I_3!)
        mean_r = np.mean(Mt, axis=0)
        nrm_r = float(np.linalg.norm(mean_r))
        cos_to_driver = float(np.dot(mean_r / nrm_r, drv_vec)) if nrm_r > 1e-12 else 0.0

        period_trace.append({
            "period": t,
            "intervention_R": int_step_R,
            "intervention_B": int_step_B,
            "lco_commits_in_period": period_commits,
            "internal_mean_ell": cur_int_mean,
            "boundary_mean_ell_after_lco": cur_bnd_mean,
            "probe_ell_after_lco": _edge_ell(st, probe_cid),
            "gram_shape_deformation_rms": gram_rms_deform,
            "edge_mismatch_profile_rms_vs_init": edge_profile_rms_diff,
            "mean_mode_cosine_to_driver": cos_to_driver,
        })

    int_means = [p["internal_mean_ell"] for p in period_trace]
    gram_deforms = [p["gram_shape_deformation_rms"] for p in period_trace]

    return {
        "topology": topo_name,
        "init_state": init_state_kind,
        "protocol": protocol,
        "policy": policy_name,
        "sweeps_per_period": sweeps_per_period,
        "step_deg": step_deg,
        "initial_internal_mean_ell": init_int_mean,
        "peak_internal_mean_ell": float(max(int_means)),
        "final_internal_mean_ell": float(int_means[-1]),
        "final_boundary_mean_ell": float(period_trace[-1]["boundary_mean_ell_after_lco"]),
        "peak_gram_deformation_rms": float(max(gram_deforms)),
        "final_gram_deformation_rms": float(gram_deforms[-1]),
        "final_cosine_to_driver": float(period_trace[-1]["mean_mode_cosine_to_driver"]),
        "total_lco_commits": total_lco_commits,
        "cumulative_intervention_B": cum_intervention_B,
        "cumulative_intervention_R": cum_intervention_R,
        "cumulative_lco_internal_B": cum_lco_int_B,
        "cumulative_lco_internal_R": cum_lco_int_R,
        "cumulative_lco_boundary_B": cum_lco_bnd_B,
        "cumulative_lco_boundary_R": cum_lco_bnd_R,
        "cumulative_lco_outward_probe_R": cum_lco_probe_R,
        "period_trace": period_trace,
    }


def run_experiment_e_repeated_disturbances() -> dict[str, Any]:
    """
    Section 8 — Experiment E: Multi-period repeated relational disturbances across:
      - All 7 topologies (`ring_C8_8e`, `irregular_core_leaves_8e`, `cubic_ladder_12e`,
        `clustered_two_K4_bridge_12e`, `chorded_ring_16e`, `bipartite_K44_16e`, `complete_K8_28e`),
      - All 4 initial coherence states (`perfect`, `tight`, `loose`, `frustrated`),
      - All 5 disturbance protocols (`monotone_same_direction`, `alternating_sign`,
        `cyclic_precession`, `randomized_bounded`, `shock_then_recovery`),
      - Opportunity frequency & angular step comparisons (`sweeps in {1, 3}`, `step_deg in {8, 20, 40}`).
    """
    descriptors = {
        tname: compute_graph_structural_descriptors(edges, 8)
        for tname, edges in RECEIVING_TOPOLOGIES_8V.items()
    }

    # 1. Topology x Protocol survey (`tight` initial state, `n_periods=16`, `sweeps=2`)
    topo_protocol_runs: list[dict[str, Any]] = []
    protocols = [
        "monotone_same_direction",
        "alternating_sign",
        "cyclic_precession",
        "randomized_bounded",
        "shock_then_recovery",
    ]
    for tname in RECEIVING_TOPOLOGIES_8V:
        for proto in protocols:
            res = simulate_repeated_disturbance_trajectory(
                tname, init_state_kind="tight", protocol=proto, n_periods=16, sweeps_per_period=2
            )
            # Keep compact trace for representative runs, summary metrics for all
            keep_trace = proto in ("monotone_same_direction", "shock_then_recovery", "alternating_sign") and tname in (
                "ring_C8_8e",
                "cubic_ladder_12e",
                "clustered_two_K4_bridge_12e",
                "complete_K8_28e",
            )
            topo_protocol_runs.append(
                res if keep_trace else {k: v for k, v in res.items() if k != "period_trace"}
            )

    # 2. Initial coherence state comparison (`perfect`, `tight`, `loose`, `frustrated`) on representative topologies
    init_state_runs: list[dict[str, Any]] = []
    for tname in ("ring_C8_8e", "cubic_ladder_12e", "clustered_two_K4_bridge_12e", "complete_K8_28e"):
        for istate in ("perfect", "tight", "loose", "frustrated"):
            res = simulate_repeated_disturbance_trajectory(
                tname, init_state_kind=istate, protocol="cyclic_precession", n_periods=16, sweeps_per_period=2
            )
            init_state_runs.append({k: v for k, v in res.items() if k != "period_trace"})

    # 3. Disturbance increment & opportunity frequency sweep
    rate_freq_runs: list[dict[str, Any]] = []
    for tname in ("ring_C8_8e", "clustered_two_K4_bridge_12e", "complete_K8_28e"):
        for step_d in (8.0, 20.0, 40.0):
            for sw in (1, 3):
                res = simulate_repeated_disturbance_trajectory(
                    tname,
                    init_state_kind="tight",
                    protocol="monotone_same_direction",
                    n_periods=12,
                    sweeps_per_period=sw,
                    step_deg=step_d,
                )
                rate_freq_runs.append({k: v for k, v in res.items() if k != "period_trace"})

    return {
        "topology_descriptors": descriptors,
        "topology_x_protocol_runs": topo_protocol_runs,
        "initial_state_comparison": init_state_runs,
        "rate_and_frequency_sweep": rate_freq_runs,
    }
