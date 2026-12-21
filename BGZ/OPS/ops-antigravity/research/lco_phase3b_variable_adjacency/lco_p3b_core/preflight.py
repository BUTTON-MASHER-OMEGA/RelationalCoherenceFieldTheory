"""
Phase 3B Preflight Verification Suite (`lco_p3b_core/preflight.py`).

Executed and verified BEFORE running main ensemble trajectories:
  1. Fixed-adjacency Phase 3A reference reproduction (`BW3` `-0.140625` / `+0.078125`,
     `SW1` single-transport `R1` vs `R2` split, `CW1a` `D1`-irreducible two-mode barrier,
     and near-dependent `O(3)` constructive frame-equivalence witness check).
  2. Composed open-wedge transport `O(3)` frame covariance AND non-flat multipath
     fixture (`u -> v1 -> w` admitted vs `u -> v2 -> w` rejected under identical modes,
     both invariant to `< 1e-14` across random site-local `O(3)` frames including reflections).
  3. Exact bijective relabeling invariance across multi-cycle variable-adjacency runs
     (including births, eliminations, transport updates, and adaptive EMA anchors) AND
     permuted storage order with mapped schedules.
  4. Slot-capacity saturation blocking birth, explicit consecutive-examination persistence
     (`consec_exceed` increment, reset on accommodation, unevaluated edges untouched),
     and atomic slot release enabling subsequent birth.
  5. Pre-commit atomic rollback safety on malformed/invalid updates (`canonical_sha256`
     preserved identically).
  6. Persistent `eliminated_pairs` blocking rebirth (`forbid_rebirth=True`) vs sensitivity
     comparator (`forbid_rebirth=False`).
  7. Lossless deterministic replay from compressed `.jsonl.gz` event ledgers.
"""

from __future__ import annotations

import math
from pathlib import Path
import sys
sys.dont_write_bytecode = True
import tempfile
from typing import Any

import numpy as np

from .operators import (
    EpisodeLedgerRecorder,
    MacroCycleConfig,
    RefinementProposal,
    evaluate_and_maybe_commit_wedge_encounter,
    evaluate_refinement_proposal,
    load_episodes_jsonl_gz,
    replay_episode_ledger,
    run_macro_cycle,
    test_two_write_d1_irreducibility,
    write_episodes_jsonl_gz,
)
from .state import (
    EdgeRecord,
    MemoryRecord,
    VariableAdjacencyState,
    check_representational_equivalence,
    compose_wedge_transport,
)


def random_orthogonal(rng: np.random.Generator, d: int, allow_reflection: bool = True) -> np.ndarray:
    q, r = np.linalg.qr(rng.normal(size=(d, d)))
    signs = np.sign(np.diag(r))
    signs[signs == 0.0] = 1.0
    q = q * signs[None, :]
    if (not allow_reflection) and np.linalg.det(q) < 0.0:
        q[:, 0] *= -1.0
    return q


def _verify_phase3a_fixed_references() -> dict[str, Any]:
    """Reproduce exact fixed-adjacency Phase 3A reference numbers inside `lco_p3b_core`."""
    # 1. BW3 1-stage domino (14V, 13E): enabled delta = -9/64 = -0.140625; skipped = +5/64 = +0.078125
    e0 = np.array([1.0, 0.0], dtype=np.float64)
    e1 = np.array([0.0, 1.0], dtype=np.float64)
    modes_bw3: dict[str, np.ndarray] = {"s_0": e0, "s_1": e0}
    edges_bw3: list[EdgeRecord] = [EdgeRecord("e_spine_0_1", "s_0", "s_1", 2, sign_bit=0)]
    for i in range(3):
        modes_bw3[f"s0_pos_{i}"] = e0
        edges_bw3.append(EdgeRecord(f"e_s0_pos_{i}", "s_0", f"s0_pos_{i}", 2, sign_bit=0))
    for j in range(2):
        modes_bw3[f"s0_neg_{j}"] = -e0
        edges_bw3.append(EdgeRecord(f"e_s0_neg_{j}", "s_0", f"s0_neg_{j}", 2, sign_bit=0))
    modes_bw3["s0_guide"] = e1
    edges_bw3.append(EdgeRecord("e_s0_guide", "s_0", "s0_guide", 2, sign_bit=0))

    for i in range(4):
        modes_bw3[f"s1_pos_{i}"] = e0
        edges_bw3.append(EdgeRecord(f"e_s1_pos_{i}", "s_1", f"s1_pos_{i}", 2, sign_bit=0))
    modes_bw3["s1_neg"] = -e0
    edges_bw3.append(EdgeRecord("e_s1_neg", "s_1", "s1_neg", 2, sign_bit=0))
    modes_bw3["s1_guide"] = e1
    edges_bw3.append(EdgeRecord("e_s1_guide", "s_1", "s1_guide", 2, sign_bit=0))

    st_bw3 = VariableAdjacencyState(2, modes_bw3, edges_bw3, slot_capacity=8)
    prop_s1 = RefinementProposal("SINGLE_MODE", "s1_to_guide", mode_updates={"s_1": e1})
    ev_skipped = evaluate_refinement_proposal(st_bw3, prop_s1)

    st_enabled = st_bw3.clone()
    st_enabled.commit_refinement_atomic(mode_updates={"s_0": e1})
    ev_enabled = evaluate_refinement_proposal(st_enabled, prop_s1)

    bw3_ok = (
        st_bw3.n_internal_vertices == 14
        and st_bw3.n_internal_edges == 13
        and abs(ev_skipped.r1_sum_delta - 0.078125) < 1e-14
        and (not ev_skipped.r2_accepted)
        and abs(ev_enabled.r1_sum_delta - (-0.140625)) < 1e-14
        and ev_enabled.r2_accepted
        and (not ev_enabled.p2_would_accept)  # Passive pads absorb mismatch -> P2 > 0!
    )

    # 2. SW1 single-edge transport split: R1 sum accepts while R2 participant veto rejects!
    modes_sw1 = {
        "u": [1.0, 0.0],
        "a1": [-1.0, 0.0],
        "a2": [-1.0, 0.0],
        "v": [1.0, 0.0],
        "b1": [1.0, 0.0],
        "b2": [1.0, 0.0],
        "b3": [1.0, 0.0],
        "b4": [1.0, 0.0],
    }
    edges_sw1 = [
        EdgeRecord("e_uv", "u", "v", 2, sign_bit=0),
        EdgeRecord("e_ua1", "u", "a1", 2, sign_bit=0),
        EdgeRecord("e_ua2", "u", "a2", 2, sign_bit=0),
        EdgeRecord("e_vb1", "v", "b1", 2, sign_bit=0),
        EdgeRecord("e_vb2", "v", "b2", 2, sign_bit=0),
        EdgeRecord("e_vb3", "v", "b3", 2, sign_bit=0),
        EdgeRecord("e_vb4", "v", "b4", 2, sign_bit=0),
    ]
    st_sw1 = VariableAdjacencyState(2, modes_sw1, edges_sw1, slot_capacity=6)
    ang = math.acos(0.95)
    u_rot = np.array([[math.cos(ang), -math.sin(ang)], [math.sin(ang), math.cos(ang)]], dtype=np.float64)
    prop_sw1 = RefinementProposal(
        "SINGLE_TRANSPORT",
        "SW1_transport",
        transport_updates={"e_uv": st_sw1.edge("e_uv").with_transport(u_rot)},
    )
    ev_sw1 = evaluate_refinement_proposal(st_sw1, prop_sw1)
    sw1_ok = (
        ev_sw1.r1_would_accept
        and (not ev_sw1.r2_accepted)
        and ev_sw1.r1_r2_diverged
        and ev_sw1.per_participant_deltas["u"] < -1e-4
        and ev_sw1.per_participant_deltas["v"] > 1e-4
    )

    # 3. Exact Phase 3A CW1a two-mode barrier on P_4 (`a - u - v - b` with 10-deg tilt on `a, b`):
    # neither single-mode constituent is admissible alone, while joint `(u -> -e0, v -> -e0)` is D1-irreducible!
    ang10 = math.radians(10.0)
    modes_cw1 = {
        "a": [-math.cos(ang10), math.sin(ang10)],
        "u": [1.0, 0.0],
        "v": [1.0, 0.0],
        "b": [-math.cos(ang10), -math.sin(ang10)],
    }
    edges_cw1 = [
        EdgeRecord("e_au", "a", "u", 2, sign_bit=0),
        EdgeRecord("e_uv", "u", "v", 2, sign_bit=0),
        EdgeRecord("e_vb", "v", "b", 2, sign_bit=0),
    ]
    st_cw1 = VariableAdjacencyState(2, modes_cw1, edges_cw1, slot_capacity=4)
    ca = RefinementProposal("SINGLE_MODE_CONSTITUENT", "CW1a_u", mode_updates={"u": -e0})
    cb = RefinementProposal("SINGLE_MODE_CONSTITUENT", "CW1a_v", mode_updates={"v": -e0})
    p_joint = RefinementProposal(
        "TWO_WRITE_ADJACENT_MODES",
        "CW1a_synergistic_two_mode_barrier",
        mode_updates={"u": -e0, "v": -e0},
        constituent_a=ca,
        constituent_b=cb,
    )
    d1_res = test_two_write_d1_irreducibility(st_cw1, p_joint, policy="R2")
    cw1_ok = bool(d1_res["joint_accepted"] and d1_res["d1_irreducible"])

    # 4. Near-dependent O(3) frame-equivalence check (`eps = 1.01e-8`)
    rng = np.random.default_rng(314159)
    eps = 1.01e-8
    st_nd = VariableAdjacencyState(
        3,
        {
            0: [1.0, 0.0, 0.0],
            1: [1.0, eps, 0.0],
            2: [1.0, -eps, 0.5 * eps],
            3: [1.0, 0.25 * eps, -eps],
        },
        [
            EdgeRecord("e01", 0, 1, 3, u_to_v=random_orthogonal(rng, 3)),
            EdgeRecord("e12", 1, 2, 3, u_to_v=random_orthogonal(rng, 3)),
            EdgeRecord("e23", 2, 3, 3, u_to_v=random_orthogonal(rng, 3)),
            EdgeRecord("e30", 3, 0, 3, u_to_v=random_orthogonal(rng, 3)),
        ],
        slot_capacity=4,
    )
    q_frames = {v: random_orthogonal(rng, 3) for v in st_nd.vertices}
    st_nd_g = st_nd.apply_local_frame_transformation(q_frames)
    eq_nd = check_representational_equivalence(st_nd, st_nd_g, tol=1e-8)
    nd_ok = bool(eq_nd["equivalent"] and eq_nd["certified"] and eq_nd["max_witness_reconstruction_err"] < 1e-13)

    return {
        "passed": bool(bw3_ok and sw1_ok and cw1_ok and nd_ok),
        "bw3_enabled_delta": ev_enabled.r1_sum_delta,
        "bw3_skipped_delta": ev_skipped.r1_sum_delta,
        "bw3_p2_affected_sum": ev_enabled.p2_affected_sum_delta,
        "sw1_r1_sum_delta": ev_sw1.r1_sum_delta,
        "sw1_per_participant": ev_sw1.per_participant_deltas,
        "cw1a_d1_irreducible": d1_res["d1_irreducible"],
        "near_dependent_equiv_max_err": eq_nd["max_witness_reconstruction_err"],
    }


def build_nonflat_multipath_wedge_fixture() -> VariableAdjacencyState:
    """
    Construct a 4-vertex open-wedge diamond (`u, v1, v2, w` in R^3) with non-flat loop
    holonomy `H != I_3`:
      - Path 1 (`u -> v1 -> w`): composed transport `I_3`, prospective mismatch `~0.034 < 0.25` (ADMITTED).
      - Path 2 (`u -> v2 -> w`): composed transport `R_z(90 deg)`, prospective mismatch `~1.259 >= 0.25` (REJECTED).
    """
    ang_w = math.radians(15.0)
    modes = {
        "u": [1.0, 0.0, 0.0],
        "v1": [1.0, 0.0, 0.0],
        "v2": [1.0, 0.0, 0.0],
        "w": [math.cos(ang_w), math.sin(ang_w), 0.0],
    }
    rz_90 = np.array(
        [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    edges = [
        EdgeRecord("e_u_v1", "u", "v1", 3, sign_bit=0),
        EdgeRecord("e_v1_w", "v1", "w", 3, sign_bit=0),
        EdgeRecord("e_u_v2", "u", "v2", 3, sign_bit=0),
        EdgeRecord("e_v2_w", "v2", "w", 3, u_to_v=rz_90),
    ]
    return VariableAdjacencyState(3, modes, edges, slot_capacity=4)


def _verify_wedge_gauge_covariance_and_multipath() -> dict[str, Any]:
    st = build_nonflat_multipath_wedge_fixture()
    u_p1 = compose_wedge_transport(st.edge("e_u_v1"), st.edge("e_v1_w"), "u", "v1", "w")
    u_p2 = compose_wedge_transport(st.edge("e_u_v2"), st.edge("e_v2_w"), "u", "v2", "w")
    ell_p1 = 1.0 - float(np.dot(st.mode("w"), u_p1 @ st.mode("u")))
    ell_p2 = 1.0 - float(np.dot(st.mode("w"), u_p2 @ st.mode("u")))
    holonomy_loop = u_p2.T @ u_p1
    nonflat_norm = float(np.linalg.norm(holonomy_loop - np.eye(3)))

    # Mediator sampling check: draw=0.1 selects v1 (admitted); draw=0.8 selects v2 (rejected)!
    st_med1 = st.clone()
    res_m1 = evaluate_and_maybe_commit_wedge_encounter(
        st_med1, u="u", step1_slot=0, step2_slot=0, mediator_choice_draw=0.10, theta_birth=0.25
    )
    st_med2 = st.clone()
    res_m2 = evaluate_and_maybe_commit_wedge_encounter(
        st_med2, u="u", step1_slot=0, step2_slot=0, mediator_choice_draw=0.85, theta_birth=0.25
    )

    # Random O(3) gauge transformations (including reflections det = -1) across 12 trials
    rng = np.random.default_rng(20261202)
    max_mismatch_drift = 0.0
    max_postbirth_equiv_err = 0.0
    all_equiv = True

    for _ in range(12):
        frames = {v: random_orthogonal(rng, 3, allow_reflection=True) for v in st.vertices}
        st_g = st.apply_local_frame_transformation(frames)

        up1_g = compose_wedge_transport(st_g.edge("e_u_v1"), st_g.edge("e_v1_w"), "u", "v1", "w")
        up2_g = compose_wedge_transport(st_g.edge("e_u_v2"), st_g.edge("e_v2_w"), "u", "v2", "w")
        ell1_g = 1.0 - float(np.dot(st_g.mode("w"), up1_g @ st_g.mode("u")))
        ell2_g = 1.0 - float(np.dot(st_g.mode("w"), up2_g @ st_g.mode("u")))
        max_mismatch_drift = max(max_mismatch_drift, abs(ell1_g - ell_p1), abs(ell2_g - ell_p2))

        res_g = evaluate_and_maybe_commit_wedge_encounter(
            st_g, u="u", step1_slot=0, step2_slot=0, mediator_choice_draw=0.10, theta_birth=0.25
        )
        eq = check_representational_equivalence(st_med1, st_g, tol=1e-8)
        all_equiv = all_equiv and bool(res_g["accepted"] and eq["equivalent"] and eq["certified"])
        max_postbirth_equiv_err = max(max_postbirth_equiv_err, float(eq["max_witness_reconstruction_err"] or 0.0))

    passed = (
        nonflat_norm > 1.0
        and ell_p1 < 0.25
        and ell_p2 > 0.25
        and res_m1["accepted"]
        and res_m1["mediator"] == "v1"
        and (not res_m2["accepted"])
        and res_m2["mediator"] == "v2"
        and max_mismatch_drift < 1e-14
        and all_equiv
        and max_postbirth_equiv_err < 1e-13
    )
    return {
        "passed": bool(passed),
        "path1_prospective_mismatch": round(ell_p1, 8),
        "path2_prospective_mismatch": round(ell_p2, 8),
        "holonomy_nonflat_frobenius_norm": round(nonflat_norm, 6),
        "mediator_v1_accepted": bool(res_m1["accepted"]),
        "mediator_v2_accepted": bool(res_m2["accepted"]),
        "max_gauge_mismatch_drift": max_mismatch_drift,
        "max_postbirth_witness_err": max_postbirth_equiv_err,
    }


def _verify_bijective_relabeling_and_mapped_schedules() -> dict[str, Any]:
    rng_init = np.random.default_rng(7701)
    n_v = 8
    modes = {}
    mem = {}
    for i in range(n_v):
        # Coherent +e0 domain (0..5) + orthogonal +e1 domain (6, 7) so BOTH births and eliminations occur!
        if i in (6, 7):
            vec = np.array([0.04, 0.995, 0.08], dtype=np.float64)
            g_val = 0.90
        else:
            ang = 0.12 * i
            vec = np.array([math.cos(ang), math.sin(ang), 0.06 * (i % 2)], dtype=np.float64)
            g_val = 0.45
        vec = vec / np.linalg.norm(vec)
        modes[i] = vec
        mem[i] = MemoryRecord(anchor=vec, gamma=g_val, provenance="preflight_ema")

    # Connected simple graph with open coherent wedges on (0..5) AND orthogonal cross-domain bridges (0, 6), (3, 7) (`ell ~ 0.95 > 0.75`)
    raw_pairs = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 6), (3, 7), (6, 7)]
    edges = [
        EdgeRecord(f"e_{idx}", u, v, 3, sign_bit=0)
        for idx, (u, v) in enumerate(raw_pairs)
    ]
    caps = {i: 5 for i in range(n_v)}
    st_a = VariableAdjacencyState(3, modes, edges, slot_capacity=caps, memory=mem)

    # Arbitrary non-monotonic string labels to defeat any hidden lexicographic sorting!
    v_labels = ["zeta_9", "alpha_2", "omega_0", "beta_7", "mu_1", "delta_8", "kappa_3", "xi_4"]
    v_map = {i: v_labels[i] for i in range(n_v)}
    inv_v_map = {v_labels[i]: i for i in range(n_v)}
    e_map = {f"e_{idx}": f"rel_{99 - idx}_tag" for idx in range(len(raw_pairs))}
    inv_e_map = {v: k for k, v in e_map.items()}

    st_b = st_a.relabel(v_map, e_map)

    cfg = MacroCycleConfig(
        enable_topology_changes=True,
        bank_name="B_default",
        refinement_policy="R2",
        theta_birth=0.25,
        theta_elim=0.75,
        k_persist=2,
        forbid_rebirth=True,
        n_encounter_draws=14,
        memory_eta=0.25,
    )
    rng_a = np.random.default_rng(8802)
    rng_b = np.random.default_rng(8802)

    counters_match = True
    tot_births = 0
    tot_elims = 0
    for cyc in range(6):
        ca = run_macro_cycle(st_a, rng_a, cyc, cfg)
        cb = run_macro_cycle(st_b, rng_b, cyc, cfg)
        if ca != cb:
            counters_match = False
        tot_births += ca["births_committed"]
        tot_elims += ca["eliminations_committed"]

    # Map st_b back via inverse bijection (born edges eb_0, eb_1... keep identical sequence IDs)
    st_b_back = st_b.relabel(inv_v_map, inv_e_map)
    sha_equal = (st_a.canonical_sha256() == st_b_back.canonical_sha256())
    eq_verdict = check_representational_equivalence(st_a, st_b_back, tol=1e-12)

    # Also test full storage-order permutation (`pi_v`) with explicitly mapped event schedule!
    pi_order = [5, 2, 7, 0, 4, 1, 6, 3]
    modes_perm = {v_labels[i]: modes[i] for i in pi_order}
    mem_perm = {v_labels[i]: mem[i] for i in pi_order}
    caps_perm = {v_labels[i]: caps[i] for i in pi_order}
    edges_perm = [
        EdgeRecord(e_map[f"e_{idx}"], v_map[u], v_map[v], 3, sign_bit=0)
        for idx, (u, v) in enumerate(raw_pairs)
    ]
    st_orig_sched = VariableAdjacencyState(3, modes, edges, slot_capacity=caps, memory=mem)
    st_perm_sched = VariableAdjacencyState(3, modes_perm, edges_perm, slot_capacity=caps_perm, memory=mem_perm)

    # Execute identical mapped sequence of explicit operations on both states:
    for c_idx in range(len(raw_pairs)):
        cid_o = f"e_{c_idx}"
        cid_p = e_map[cid_o]
        st_orig_sched.commit_examination_atomic(cid_o, theta_elim=0.75, k_persist=2, cycle=0)
        st_perm_sched.commit_examination_atomic(cid_p, theta_elim=0.75, k_persist=2, cycle=0)
    evaluate_and_maybe_commit_wedge_encounter(st_orig_sched, u=0, step1_slot=0, step2_slot=0, mediator_choice_draw=0.0, theta_birth=0.25, cycle=0)
    evaluate_and_maybe_commit_wedge_encounter(st_perm_sched, u=v_map[0], step1_slot=0, step2_slot=0, mediator_choice_draw=0.0, theta_birth=0.25, cycle=0)
    for c_idx in range(len(raw_pairs)):
        cid_o = f"e_{c_idx}"
        cid_p = e_map[cid_o]
        st_orig_sched.commit_examination_atomic(cid_o, theta_elim=0.75, k_persist=2, cycle=1)
        st_perm_sched.commit_examination_atomic(cid_p, theta_elim=0.75, k_persist=2, cycle=1)

    # Align vertex insertion order back to 0..7 to compare exact equivalence
    reordered_modes = {i: st_perm_sched.mode(v_map[i]) for i in range(n_v)}
    reordered_mem = {i: st_perm_sched.memory_record(v_map[i]) for i in range(n_v) if st_perm_sched.has_memory(v_map[i])}
    reordered_edges = [
        EdgeRecord(
            inv_e_map.get(cid, cid),
            inv_v_map[st_perm_sched.edge(cid).u],
            inv_v_map[st_perm_sched.edge(cid).v],
            3,
            u_to_v=st_perm_sched.edge(cid).u_to_v,
            consec_exceed=st_perm_sched.edge(cid).consec_exceed,
            is_initial=st_perm_sched.edge(cid).is_initial,
        )
        for cid in st_perm_sched.constraint_ids
    ]
    st_perm_aligned = VariableAdjacencyState(
        3, reordered_modes, reordered_edges, slot_capacity=caps, next_born_seq=st_perm_sched.next_born_seq
    )
    eq_perm = check_representational_equivalence(
        VariableAdjacencyState(3, {i: st_orig_sched.mode(i) for i in range(n_v)}, [st_orig_sched.edge(c) for c in st_orig_sched.constraint_ids], slot_capacity=caps),
        st_perm_aligned,
        include_memory=False,
        tol=1e-12,
    )
    perm_sched_ok = bool(
        eq_perm["equivalent"]
        and st_orig_sched.n_internal_edges == st_perm_sched.n_internal_edges
        and st_orig_sched.n_eliminated_pairs == st_perm_sched.n_eliminated_pairs
        and st_orig_sched.n_eliminated_pairs >= 1
    )

    return {
        "passed": bool(
            counters_match and sha_equal and eq_verdict["equivalent"] and perm_sched_ok and tot_births >= 1 and tot_elims >= 1
        ),
        "counters_identical_all_cycles": counters_match,
        "inverse_relabeled_sha256_exact_match": sha_equal,
        "permuted_storage_mapped_schedule_match": perm_sched_ok,
        "total_births_exercised": tot_births,
        "total_eliminations_exercised": tot_elims,
    }


def _verify_capacity_persistence_rollback_and_rebirth() -> dict[str, Any]:
    # Graph: u(0) — m(1) — w(2), plus u(0) — bad(3) (antipodal mismatch ell = 2.0 > 0.75)
    # and u(0) — keep(4) (`ell = 0.0`, NEVER examined -> stays consec_exceed = 0).
    # Give u(0) capacity kappa(0) = 3: initially deg(0) = 3 (saturated! 0 spare slots!).
    modes = {
        0: [1.0, 0.0, 0.0],
        1: [1.0, 0.0, 0.0],
        2: [1.0, 0.0, 0.0],
        3: [-1.0, 0.0, 0.0],
        4: [1.0, 0.0, 0.0],
    }
    edges = [
        EdgeRecord("e01", 0, 1, 3, sign_bit=0),
        EdgeRecord("e12", 1, 2, 3, sign_bit=0),
        EdgeRecord("e03_bad", 0, 3, 3, sign_bit=0),
        EdgeRecord("e04_unexamined", 0, 4, 3, sign_bit=0),
    ]
    caps = {0: 3, 1: 4, 2: 3, 3: 2, 4: 2}
    st = VariableAdjacencyState(3, modes, edges, slot_capacity=caps)

    # 1. Capacity saturation blocks coherent open wedge (0 -> 1 -> 2)
    b_blocked = evaluate_and_maybe_commit_wedge_encounter(
        st, u=0, step1_slot=0, step2_slot=0, mediator_choice_draw=0.0, theta_birth=0.25
    )
    cap_blocked_ok = (b_blocked["outcome"] == "blocked_slot_capacity" and not b_blocked["accepted"])

    # 2. Atomic rollback tests (must preserve exact SHA-256 on every rejected/invalid call)
    sha0 = st.canonical_sha256()
    rollback_checks = []
    for bad_fn in (
        lambda: st.commit_birth_wedge_atomic(0, 1, 2),  # over capacity at 0
        lambda: st.commit_refinement_atomic(mode_updates={0: [0.0, 0.0, 0.0]}),  # zero vector
        lambda: st.commit_refinement_atomic(transport_updates={"e01": np.zeros((3, 3))}),  # non-orthogonal
        lambda: st.commit_refinement_atomic(
            transport_updates={"e01": EdgeRecord("spoof_cid", 0, 1, 3, sign_bit=0)}
        ),  # cid mismatch
        lambda: st.commit_examination_atomic("nonexistent_edge", theta_elim=0.75, k_persist=2),
    ):
        raised = False
        try:
            bad_fn()
        except (ValueError, KeyError):
            raised = True
        rollback_checks.append(raised and (st.canonical_sha256() == sha0))
    rollback_ok = all(rollback_checks)

    # 3. Examination #1 on e03_bad: consec_exceed 0 -> 1 (not eliminated yet; e04_unexamined stays 0!)
    ex1 = st.commit_examination_atomic("e03_bad", theta_elim=0.75, k_persist=2, cycle=1)
    ex1_ok = (
        (not ex1["eliminated"])
        and st.edge("e03_bad").consec_exceed == 1
        and st.edge("e04_unexamined").consec_exceed == 0
    )

    # 3b. Verify reset on cloned branch if mismatch drops <= theta_elim before examination #2
    st_reset = st.clone()
    st_reset.commit_refinement_atomic(mode_updates={3: [1.0, 0.0, 0.0]})
    ex_reset = st_reset.commit_examination_atomic("e03_bad", theta_elim=0.75, k_persist=2, cycle=2)
    reset_ok = ((not ex_reset["eliminated"]) and st_reset.edge("e03_bad").consec_exceed == 0)

    # 4. Examination #2 on e03_bad: consec_exceed == 2 -> eliminated! Releases 1 slot at u(0)!
    ex2 = st.commit_examination_atomic("e03_bad", theta_elim=0.75, k_persist=2, cycle=2)
    slot_released_ok = (
        ex2["eliminated"]
        and st.spare_slots(0) == 1
        and st.is_pair_eliminated(0, 3)
        and st.edge("e04_unexamined").consec_exceed == 0
    )

    # 5. Open wedge (0 -> 1 -> 2) NOW births cleanly using the released slot!
    b_admitted = evaluate_and_maybe_commit_wedge_encounter(
        st, u=0, step1_slot=0, step2_slot=0, mediator_choice_draw=0.0, theta_birth=0.25, cycle=2
    )
    birth_after_release_ok = bool(b_admitted["accepted"] and st.has_live_internal_edge_between(0, 2))

    # 6. Eliminate newly born edge (0, 2), restore alignment, and verify forbid_rebirth=True vs False!
    born_cid = b_admitted["cid"]
    st.commit_refinement_atomic(mode_updates={2: [-1.0, 0.0, 0.0]})
    st.commit_examination_atomic(born_cid, theta_elim=0.75, k_persist=2, cycle=3)
    ex_born2 = st.commit_examination_atomic(born_cid, theta_elim=0.75, k_persist=2, cycle=4)
    st.commit_refinement_atomic(mode_updates={2: [1.0, 0.0, 0.0]})

    st_rebirth_forbid = st.clone()
    rb_forbid = evaluate_and_maybe_commit_wedge_encounter(
        st_rebirth_forbid, u=0, step1_slot=0, step2_slot=0, mediator_choice_draw=0.0, theta_birth=0.25, forbid_rebirth=True
    )
    st_rebirth_allow = st.clone()
    rb_allow = evaluate_and_maybe_commit_wedge_encounter(
        st_rebirth_allow, u=0, step1_slot=0, step2_slot=0, mediator_choice_draw=0.0, theta_birth=0.25, forbid_rebirth=False
    )
    rebirth_gate_ok = (
        ex_born2["eliminated"]
        and rb_forbid["outcome"] == "blocked_eliminated_ledger"
        and (not rb_forbid["accepted"])
        and rb_allow["accepted"]
    )

    return {
        "passed": bool(
            cap_blocked_ok
            and rollback_ok
            and ex1_ok
            and reset_ok
            and slot_released_ok
            and birth_after_release_ok
            and rebirth_gate_ok
        ),
        "capacity_saturation_blocked_birth": cap_blocked_ok,
        "atomic_rollback_all_5_invalid_commits": rollback_ok,
        "persistence_step1_and_unexamined_zero": ex1_ok,
        "persistence_reset_when_accommodated": reset_ok,
        "elimination_released_slot_and_enabled_birth": bool(slot_released_ok and birth_after_release_ok),
        "retained_elimination_blocks_rebirth": rebirth_gate_ok,
    }


def _verify_deterministic_ledger_replay() -> dict[str, Any]:
    rng = np.random.default_rng(9105)
    modes = {i: random_orthogonal(rng, 3)[:, 0] for i in range(6)}
    modes[0] = np.array([1.0, 0.0, 0.0])
    modes[1] = np.array([0.99, 0.141, 0.0]) / math.hypot(0.99, 0.141)
    modes[2] = np.array([0.98, -0.198, 0.0]) / math.hypot(0.98, 0.198)
    edges = [
        EdgeRecord("e01", 0, 1, 3, sign_bit=0),
        EdgeRecord("e12", 1, 2, 3, sign_bit=0),
        EdgeRecord("e23", 2, 3, 3, sign_bit=0),
        EdgeRecord("e34", 3, 4, 3, sign_bit=0),
        EdgeRecord("e45", 4, 5, 3, sign_bit=0),
        EdgeRecord("e50", 5, 0, 3, sign_bit=0),
    ]
    mem = {i: MemoryRecord(anchor=modes[i], gamma=0.4, provenance="init") for i in range(6)}
    st = VariableAdjacencyState(3, modes, edges, slot_capacity=4, memory=mem)

    rec = EpisodeLedgerRecorder("preflight_replay_ep", st, metadata={"purpose": "preflight_replay"})
    cfg = MacroCycleConfig(bank_name="B_two_write", memory_eta=0.25, n_encounter_draws=12)
    for cyc in range(4):
        run_macro_cycle(st, rng, cyc, cfg, ledger=rec)

    contacts = [("ext_0", np.array([0.0, 1.0, 0.0]), 0, "c_ext_0", None)]
    st = st.attach_external_contacts_atomic(contacts)
    rec.record_attach_contacts(contacts)
    drive_upd = {"ext_0": np.array([-1.0, 0.0, 0.0])}
    st.commit_refinement_atomic(mode_updates=drive_upd)
    rec.record_boundary_drive(period=1, ext_mode_updates=drive_upd)
    run_macro_cycle(st, rng, 4, cfg, ledger=rec)
    ep_dict = rec.finalize(st)

    with tempfile.TemporaryDirectory() as tmpdir:
        gz_path = Path(tmpdir) / "test_ledger.jsonl.gz"
        write_episodes_jsonl_gz(gz_path, [ep_dict])
        loaded = load_episodes_jsonl_gz(gz_path)
        rep = replay_episode_ledger(loaded[0])

    return {
        "passed": bool(rep["initial_sha_verified"] and rep["final_sha_verified"] and rep["n_events_replayed"] >= 5),
        "n_events_replayed": rep["n_events_replayed"],
        "expected_sha256": rep["expected_final_sha256"],
        "replayed_sha256": rep["replayed_final_sha256"],
    }


def run_all_preflight_verifications() -> dict[str, Any]:
    ref_p3a = _verify_phase3a_fixed_references()
    wedge_cov = _verify_wedge_gauge_covariance_and_multipath()
    relabel = _verify_bijective_relabeling_and_mapped_schedules()
    cap_elim = _verify_capacity_persistence_rollback_and_rebirth()
    replay = _verify_deterministic_ledger_replay()

    all_ok = bool(
        ref_p3a["passed"]
        and wedge_cov["passed"]
        and relabel["passed"]
        and cap_elim["passed"]
        and replay["passed"]
    )
    return {
        "all_preflight_checks_passed": all_ok,
        "phase3a_fixed_reference": ref_p3a,
        "wedge_covariance_and_nonflat_multipath": wedge_cov,
        "bijective_relabeling_invariance": relabel,
        "capacity_persistence_rollback_rebirth": cap_elim,
        "deterministic_ledger_replay": replay,
    }
