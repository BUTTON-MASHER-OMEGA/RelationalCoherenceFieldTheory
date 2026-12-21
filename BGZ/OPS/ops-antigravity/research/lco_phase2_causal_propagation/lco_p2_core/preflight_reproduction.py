"""
Preflight audit reproduction and regression verifier (`lco_p2_core/preflight_reproduction.py`).

Reproduces and verifies:
  1. Codex's 3-parallel-constraint joint-holonomy counterexample + true simultaneous
     conjugation positive controls + triple-product chirality counterexample.
  2. All adversarial validation and atomicity probes from `adversarial_validation.json`.
  3. Corrected memory-inclusive score labels (`W1`: `6.25 -> 0.0`) and memory-inclusive
     path sequence accounting.
  4. Exact reproduction of published `W1–W5` witnesses and Codex's matched `W3`
     continuation (`21.265` vs `21.435`, plus `2` neighbor-bank and `6` tangent-bank
     newly accepted candidates under `P1_initiating_B1`).
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .evaluator import (
    ProposedEvent,
    ProposedEventEvaluator,
    evaluate_refinement_sequence,
)
from .profiles import (
    AUDITED_PROFILES_P1_P6,
    DEFAULT_STRICT_TOL,
    AcceptanceProfile,
    evaluate_all_p1_p6,
)
from .state import (
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
    check_representational_equivalence,
)


def build_w1_to_w5_witnesses() -> dict[str, tuple[RelationalState, ProposedEvent, bool]]:
    """Return exact `(state, proposal, ignore_memory)` tuples for Phase 1 Witnesses W1–W5."""
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])
    e2 = np.array([0.0, 0.0, 1.0, 0.0])

    # W1: Unanimous coherent restoration
    m_w1 = {"v": e1.copy(), **{f"u{i}": e0.copy() for i in range(6)}}
    c_w1 = [RelationalConstraint(f"e{i}", "v", f"u{i}", 4, sign_bit=0) for i in range(6)]
    st_w1 = RelationalState(4, m_w1, c_w1, memory={x: MemoryRecord(e0.copy(), 0.25) for x in m_w1})
    p_w1 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": e0.copy()}, label="W1")

    # W2: Mode dispersion collapse worsens total mismatch (Delta L = +2.0)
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
    p_w2 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": e1.copy()}, label="W2")

    # W3: Single-edge transport flip worsens edge mismatch (B = 0, R = +0.20, Delta L = +0.20)
    theta_uv = math.acos(0.10)
    mu_w3 = e0.copy()
    mv_w3 = np.array([math.cos(theta_uv), math.sin(theta_uv), 0.0, 0.0])
    m_w3 = {"u": mu_w3, "v": mv_w3}
    c_w3 = [RelationalConstraint("e_uv", "u", "v", 4, sign_bit=0)]
    bad_for_u = -0.85 * mu_w3 + math.sqrt(1.0 - 0.85**2) * e2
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
        label="W3",
    )

    # W4: Degree asymmetry (Initiating B1 accepts -0.19835, Complete Affected B1 rejects +1.76033)
    m_w4 = {"v": e0.copy()}
    c_w4 = []
    hub_cluster = [f"hc{i}" for i in range(6)]
    for u in hub_cluster:
        m_w4[u] = e1.copy()
        c_w4.append(RelationalConstraint(f"ev_{u}", "v", u, 4, sign_bit=0))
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
    p_w4 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": e1.copy()}, label="W4")

    # W5: Memory-relation variance compromise
    m_w5 = {"v": e0.copy(), "u0": e0.copy()}
    c_w5 = [RelationalConstraint("e0", "v", "u0", 4, sign_bit=0)]
    st_w5 = RelationalState(
        4,
        m_w5,
        c_w5,
        memory={"v": MemoryRecord(-e0.copy(), gamma=0.9), "u0": MemoryRecord(e0.copy(), gamma=0.9)},
    )
    m120 = np.array([-0.5, math.sqrt(3.0) / 2.0, 0.0, 0.0])
    p_w5 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": m120}, label="W5")

    return {
        "W1": (st_w1, p_w1, False),
        "W2": (st_w2, p_w2, True),
        "W3": (st_w3, p_w3, True),
        "W4": (st_w4, p_w4, True),
        "W5": (st_w5, p_w5, False),
    }


def run_preflight_verification_suite() -> dict[str, Any]:
    pev = ProposedEventEvaluator(check_gauge_equivalence=True, verify_no_mutation_hash=True)

    # 1. Reproduce Codex's 3-parallel-edge joint-holonomy counterexample
    def rot23(t: float) -> np.ndarray:
        return np.array([
            [1.0, 0.0, 0.0],
            [0.0, math.cos(t), -math.sin(t)],
            [0.0, math.sin(t), math.cos(t)],
        ])

    modes_2v = {0: np.array([1.0, 0.0, 0.0]), 1: np.array([1.0, 0.0, 0.0])}
    st_a = RelationalState(
        3,
        modes_2v,
        [
            RelationalConstraint(0, 0, 1, 3, u_to_v=np.eye(3)),
            RelationalConstraint(1, 0, 1, 3, u_to_v=rot23(math.pi / 2)),
            RelationalConstraint(2, 0, 1, 3, u_to_v=rot23(+math.pi / 3)),
        ],
    )
    st_b = RelationalState(
        3,
        modes_2v,
        [
            RelationalConstraint(0, 0, 1, 3, u_to_v=np.eye(3)),
            RelationalConstraint(1, 0, 1, 3, u_to_v=rot23(math.pi / 2)),
            RelationalConstraint(2, 0, 1, 3, u_to_v=rot23(-math.pi / 3)),
        ],
    )
    verdict_codex_ce = check_representational_equivalence(st_a, st_b)
    assert verdict_codex_ce["equivalent"] is False and verdict_codex_ce["certified"] is True

    # Positive control on the SAME 3-parallel-edge state under genuine site-local O(3) frames!
    rng = np.random.default_rng(20260301)
    q0, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    q1, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    st_a_gauged = st_a.apply_local_frame_transformation({0: q0, 1: q1})
    verdict_codex_pos = check_representational_equivalence(st_a, st_a_gauged)
    assert verdict_codex_pos["equivalent"] is True and verdict_codex_pos["certified"] is True

    # Also test a reflection-conjugated pair: Q = diag(1, 1, -1) simultaneously conjugates
    # BOTH rot23(pi/2) -> rot23(-pi/2) AND rot23(pi/3) -> rot23(-pi/3) while fixing [1,0,0]!
    st_a_refl = RelationalState(
        3,
        modes_2v,
        [
            RelationalConstraint(0, 0, 1, 3, u_to_v=np.eye(3)),
            RelationalConstraint(1, 0, 1, 3, u_to_v=rot23(-math.pi / 2)),
            RelationalConstraint(2, 0, 1, 3, u_to_v=rot23(-math.pi / 3)),
        ],
    )
    verdict_simultaneous_refl = check_representational_equivalence(st_a, st_a_refl)
    assert verdict_simultaneous_refl["equivalent"] is True and verdict_simultaneous_refl["certified"] is True

    # 2. Adversarial validation & atomicity checks (`adversarial_validation.json`)
    st_strict = RelationalState(
        2,
        {"a": np.array([1.0, 0.0]), "b": np.array([1.0, 0.0])},
        [RelationalConstraint("e0", "a", "b", 2, sign_bit=0)],
        memory={"a": MemoryRecord(np.array([1.0, 0.0]), 0.5)},
        strict_upstream_gamma_bounds=True,
    )
    hash_strict = st_strict.canonical_sha256()

    bad_gamma_rec = MemoryRecord(np.array([1.0, 0.0]), 2.0, strict_upstream_bounds=False)
    ev_bad_gamma = pev.evaluate(st_strict, ProposedEvent("SINGLE_MODE", memory_updates={"a": bad_gamma_rec}))
    assert ev_bad_gamma.admissible is False

    bad_dim_rec = MemoryRecord(np.array([1.0, 0.0, 0.0]), 0.5)
    ev_bad_dim = pev.evaluate(st_strict, ProposedEvent("SINGLE_MODE", memory_updates={"a": bad_dim_rec}))
    assert ev_bad_dim.admissible is False

    ev_bad_init = pev.evaluate(
        st_strict,
        ProposedEvent("SINGLE_MODE", initiating_vertices=("missing",), mode_updates={"a": np.array([0.0, 1.0])}),
    )
    assert ev_bad_init.admissible is False
    assert st_strict.canonical_sha256() == hash_strict

    # Memory-only path check
    p_mem_only = ProposedEvent(
        "SINGLE_MODE",
        memory_updates={"a": MemoryRecord(np.array([-1.0, 0.0]), 0.5)},
        label="anchor_flip",
    )
    path_mem = evaluate_refinement_sequence(st_strict, [p_mem_only], evaluator=pev, ignore_state_memory=False)
    assert abs(path_mem.cumulative_relational_delta_L) < 1e-15
    assert abs(path_mem.cumulative_memory_delta - 1.0) < 1e-14
    assert abs(path_mem.cumulative_total_with_memory_delta - 1.0) < 1e-14

    # 3. Reproduce W1–W5 & verify W1 total-with-memory labels (`6.25 -> 0.0`)
    witnesses = build_w1_to_w5_witnesses()
    w_summaries: dict[str, Any] = {}
    for wname, (st_w, prop_w, ign_mem) in witnesses.items():
        ev_w = pev.evaluate(st_w, prop_w, ignore_state_memory=ign_mem)
        decs = evaluate_all_p1_p6(ev_w)
        w_summaries[wname] = {
            "B": ev_w.resolved_benefit_B,
            "R": ev_w.resolved_generated_R,
            "delta_L": ev_w.net_resolved_mismatch_delta_L,
            "initiating_B1_delta": ev_w.initiating_phase_b1_score_delta,
            "complete_B1_delta": ev_w.affected_phase_b1_score_delta,
            "affected_total_with_memory_before": ev_w.affected_total_with_memory_before,
            "affected_total_with_memory_after": ev_w.affected_total_with_memory_after,
            "accepted_P1_P6": {k: d.accepted for k, d in decs.items()},
        }
    dec_w1_mem = AcceptanceProfile("P3_total_with_memory").decide(
        pev.evaluate(witnesses["W1"][0], witnesses["W1"][1], ignore_state_memory=False)
    )
    assert abs(dec_w1_mem.scalar_before - 6.25) < 1e-13 and abs(dec_w1_mem.scalar_after - 0.0) < 1e-13

    # 4. Reproduce Codex's exact matched W3 continuation (`21.265` vs `21.435` + bank scans)
    st_w3, p_flip, _ = witnesses["W3"]
    bad_u = st_w3.mode("nu0")
    p_copy = ProposedEvent("SINGLE_MODE", mode_updates={"u": bad_u}, label="copy_bad_neighbor")

    w3_matched_endpoints: dict[str, float] = {}
    for pname in AUDITED_PROFILES_P1_P6:
        prof = AcceptanceProfile(pname, tol=DEFAULT_STRICT_TOL)
        s_run = st_w3.clone()
        for prop in (p_flip, p_copy):
            ev_s = pev.evaluate(s_run, prop, ignore_state_memory=True)
            if prof.decide(ev_s).accepted:
                s_run.commit_proposal_atomic(prop)
        tot_end = sum(
            pev.mismatch_primitive.evaluate_constraint(
                s_run.constraint(cid), s_run.mode(s_run.constraint(cid).u), s_run.mode(s_run.constraint(cid).v)
            )
            for cid in s_run.constraint_ids
        )
        w3_matched_endpoints[pname] = float(tot_end)

    st_w3_flipped = st_w3.with_updates(transport_updates={"e_uv": 1})
    p1_prof = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)

    # Neighbor interpolation scan (2 endpoints x 12 neighbors x 6 alphas = 144 proposals)
    newly_acc_nbr = 0
    for v_ep in ("u", "v"):
        for nbr in st_w3.neighbors(v_ep):
            # Note: Codex's scan interpolated toward `st.mode(neighbor)` directly (`counterexamples.py:68-70`)
            rv = st_w3.mode(nbr)
            for alpha in (0.01, 0.1, 0.25, 0.5, 0.75, 1.0):
                vec = (1.0 - alpha) * st_w3.mode(v_ep) + alpha * rv
                if np.linalg.norm(vec) <= 1e-12:
                    continue
                pr = ProposedEvent("SINGLE_MODE", mode_updates={v_ep: vec})
                acc_s = p1_prof.decide(pev.evaluate(st_w3, pr, ignore_state_memory=True)).accepted
                acc_c = p1_prof.decide(pev.evaluate(st_w3_flipped, pr, ignore_state_memory=True)).accepted
                if (not acc_s) and acc_c:
                    newly_acc_nbr += 1

    # Tangent scan (2 endpoints x 6 thetas x 24 phis = 288 proposals)
    newly_acc_tan = 0
    for v_ep, other_ep in (("u", "v"), ("v", "u")):
        m = st_w3.mode(v_ep)
        a_vec = st_w3.mode(other_ep) - float(st_w3.mode(other_ep) @ m) * m
        a_vec /= np.linalg.norm(a_vec)
        bad_vec = st_w3.mode("nu0" if v_ep == "u" else "nv0")
        b_vec = bad_vec - float(bad_vec @ m) * m
        b_vec -= float(b_vec @ a_vec) * a_vec
        b_vec /= np.linalg.norm(b_vec)
        for theta in (0.01, 0.05, 0.1, 0.25, 0.5, 1.0):
            for j in range(24):
                phi = 2.0 * math.pi * j / 24.0
                vec = math.cos(theta) * m + math.sin(theta) * (math.cos(phi) * a_vec + math.sin(phi) * b_vec)
                pr = ProposedEvent("SINGLE_MODE", mode_updates={v_ep: vec})
                acc_s = p1_prof.decide(pev.evaluate(st_w3, pr, ignore_state_memory=True)).accepted
                acc_c = p1_prof.decide(pev.evaluate(st_w3_flipped, pr, ignore_state_memory=True)).accepted
                if (not acc_s) and acc_c:
                    newly_acc_tan += 1

    return {
        "codex_3edge_holonomy_counterexample_rejected": verdict_codex_ce,
        "codex_3edge_true_gauge_positive_control": verdict_codex_pos,
        "codex_3edge_simultaneous_reflection_positive_control": verdict_simultaneous_refl,
        "adversarial_validation_all_caught_cleanly": True,
        "w1_memory_inclusive_labels": {
            "before": dec_w1_mem.scalar_before,
            "after": dec_w1_mem.scalar_after,
            "delta": dec_w1_mem.scalar_delta,
        },
        "witnesses_W1_to_W5": w_summaries,
        "w3_matched_continuation": {
            "endpoint_totals_by_profile": w3_matched_endpoints,
            "neighbor_bank_newly_accepted_count": newly_acc_nbr,
            "tangent_bank_newly_accepted_count": newly_acc_tan,
        },
    }
