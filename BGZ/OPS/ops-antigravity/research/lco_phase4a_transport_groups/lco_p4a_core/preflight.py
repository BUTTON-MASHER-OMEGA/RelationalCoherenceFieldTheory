"""
Phase 4A Preflight Verification Gate (`lco_p4a_core/preflight.py`).

Executed and asserted BEFORE running the Phase 4A grid:
  1. Section 1 positive control: `2I` power identities, 120-element exact closure, and
     nearest-neighbor graph isomorphism against repository 600-cell references, plus all
     7 seeded group specifications.
  2. Section 1 holonomy invariance: independence from root, spanning tree, chord
     orientation, vertex/edge relabeling, and independent site-local `S^3` frames
     (preserving `q != -q` on odd-order `C5`), plus negative proof on open-edge products.
  3. Section 2 operator algebra: exhaustive single-step wedge syncs on `Butterfly_5V`
     (`6/6 -> C10`) vs `K4_4V` (`12/12 -> 2I`) vs `K4_alt_BA` (`6/12 -> 2I, 6/12 -> loss`),
     and 300-chain monotonicity/irreversibility of `<H, -1>`.
  4. Section 3 LCO integrity:
     - Zero mutation on evaluated/rejected proposals & pre-commit rollback on invalid writes.
     - Exact local `S^3` frame covariance across a 6-sweep driven trajectory with mode,
       transport, boundary-drive, and EMA anchor updates (`< 1e-12` state & score drift).
     - Bit-exact deterministic replay of recorded witness traces.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .holonomy_diagnostics import (
    build_carrier_state,
    verify_holonomy_gauge_tree_root_and_open_edge_controls,
    verify_section2_operator_algebra_and_carrier_redundancy,
)
from .lco_operators import (
    REVERSIBLE_DRIVE_SCHEDULE_DEG,
    WitnessTraceRecorder,
    commit_proposal_with_ema,
    compute_covariant_boundary_drive_modes,
    evaluate_lco_proposal,
    generate_mode_proposals_for_vertex,
    generate_transport_proposals_for_edge,
    replay_witness_trace,
)
from .quat_algebra import q_inv, q_mul, q_normalize, verify_2i_and_600cell_positive_control
from .state import QuatEdgeRecord


def verify_lco_rollback_frame_covariance_and_replay() -> dict[str, Any]:
    rng = np.random.default_rng(20260403)
    st0, meta0 = build_carrier_state(
        "K4_alt_BA",
        "G5_binary_icosahedral_2I",
        seed_id=102,
        memory_gamma=0.4,
        fixed_or_adaptive_tag="adaptive_ema",
    )
    st0 = st0.attach_external_contacts(meta0["contact_specs"])

    # 1. Rejection non-mutation & exception rollback safety
    sha_before = st0.canonical_sha256()
    for vid in st0.internal_vertices:
        for p in generate_mode_proposals_for_vertex(st0, vid):
            _ = evaluate_lco_proposal(st0, p)
    for cid in st0.internal_edge_ids:
        for p in generate_transport_proposals_for_edge(st0, cid, include_noops_for_census=True):
            _ = evaluate_lco_proposal(st0, p)
    no_eval_mutation = (st0.canonical_sha256() == sha_before)

    rollback_trials = []
    for bad_call in (
        lambda: st0.commit_update_atomic(mode_updates={"v0": [0.0, 0.0, 0.0, 0.0]}),
        lambda: st0.commit_update_atomic(mode_updates={"unknown_v": [1.0, 0.0, 0.0, 0.0]}),
        lambda: st0.commit_update_atomic(
            transport_updates={"e_01": QuatEdgeRecord("wrong_id", "v0", "v1", [1.0, 0.0, 0.0, 0.0])}
        ),
        lambda: st0.commit_update_atomic(
            transport_updates={"c_ext_1": QuatEdgeRecord("c_ext_1", "ext_1", "v1", [1.0, 0.0, 0.0, 0.0], is_external_contact=True)}
        ),
    ):
        caught = False
        try:
            bad_call()
        except (ValueError, KeyError):
            caught = True
        rollback_trials.append(caught and (st0.canonical_sha256() == sha_before))
    rollback_ok = all(rollback_trials)

    # 2. Multi-sweep S^3 local frame covariance (including external drive + EMA memory + transport edits!)
    frames = {v: q_normalize(rng.normal(size=4)) for v in st0.vertices}
    st_ref = st0.clone()
    st_gauged = st0.apply_local_frame_transformation(frames, transform_anchors=True)

    base_ext_ref = {ev: st_ref.mode(ev).copy() for ev in st_ref.external_vertices}
    base_ext_gauged = {ev: st_gauged.mode(ev).copy() for ev in st_gauged.external_vertices}

    trace_rec = WitnessTraceRecorder("preflight_k4_driven_ema", st_ref, metadata=meta0)

    rng_ref = np.random.default_rng(77001)
    rng_gauged = np.random.default_rng(77001)
    max_score_diff = 0.0
    decisions_identical = True
    n_mode_commits = 0
    n_trans_commits = 0

    int_v = st_ref.internal_vertices
    int_e = st_ref.internal_edge_ids
    n_opps = len(int_v) + len(int_e)

    for sw in range(6):
        ang = REVERSIBLE_DRIVE_SCHEDULE_DEG[sw]
        upd_ref = compute_covariant_boundary_drive_modes(st_ref, base_ext_ref, ang)
        upd_g = compute_covariant_boundary_drive_modes(st_gauged, base_ext_gauged, ang)
        st_ref.commit_update_atomic(mode_updates=upd_ref)
        st_gauged.commit_update_atomic(mode_updates=upd_g)
        trace_rec.record_boundary_drive(sw + 1, ang, upd_ref)

        perm = rng_ref.permutation(n_opps).tolist()
        _ = rng_gauged.permutation(n_opps).tolist()
        for opp in perm:
            if opp < len(int_v):
                vid = int_v[opp]
                ps_r = generate_mode_proposals_for_vertex(st_ref, vid, "M_fine")
                ps_g = generate_mode_proposals_for_vertex(st_gauged, vid, "M_fine")
            else:
                cid = int_e[opp - len(int_v)]
                ps_r = generate_transport_proposals_for_edge(st_ref, cid, "T_full")
                ps_g = generate_transport_proposals_for_edge(st_gauged, cid, "T_full")

            if len(ps_r) != len(ps_g):
                decisions_identical = False
                break

            for pr, pg in zip(ps_r, ps_g):
                ev_r = evaluate_lco_proposal(st_ref, pr)
                ev_g = evaluate_lco_proposal(st_gauged, pg)
                max_score_diff = max(
                    max_score_diff,
                    abs(ev_r.r1_sum_delta - ev_g.r1_sum_delta),
                    abs(ev_r.p2_affected_sum_delta - ev_g.p2_affected_sum_delta),
                    abs(ev_r.net_mismatch_delta_L - ev_g.net_mismatch_delta_L),
                )
                if ev_r.r2_accepted != ev_g.r2_accepted:
                    decisions_identical = False
                if ev_r.r2_accepted:
                    mem_u = commit_proposal_with_ema(st_ref, pr, memory_eta=0.25)
                    commit_proposal_with_ema(st_gauged, pg, memory_eta=0.25)
                    trace_rec.record_lco_commit(sw + 1, pr, mem_u)
                    if pr.kind == "MODE":
                        n_mode_commits += 1
                    else:
                        n_trans_commits += 1
                    break

    # Compare final transformed st_ref against st_gauged directly via initial frames!
    st_ref_mapped = st_ref.apply_local_frame_transformation(frames, transform_anchors=True)
    max_final_state_err = 0.0
    for v in st_ref.vertices:
        max_final_state_err = max(max_final_state_err, float(np.linalg.norm(st_ref_mapped.mode(v) - st_gauged.mode(v))))
        if st_ref.has_memory(v):
            max_final_state_err = max(
                max_final_state_err,
                float(np.linalg.norm(st_ref_mapped.memory_record(v).anchor - st_gauged.memory_record(v).anchor)),  # type: ignore[union-attr]
            )
    for cid in st_ref.edge_ids:
        max_final_state_err = max(
            max_final_state_err,
            float(np.linalg.norm(st_ref_mapped.edge(cid).u_to_v - st_gauged.edge(cid).u_to_v)),
        )

    # 3. Deterministic witness-trace replay check
    final_trace = trace_rec.finalize(st_ref)
    rep_res = replay_witness_trace(final_trace)

    passed = bool(
        no_eval_mutation
        and rollback_ok
        and decisions_identical
        and max_score_diff < 1e-13
        and max_final_state_err < 1e-12
        and rep_res["initial_sha_verified"]
        and rep_res["final_sha_verified"]
        and n_mode_commits >= 4
    )
    return {
        "passed": passed,
        "no_evaluation_mutation": no_eval_mutation,
        "invalid_commit_rollback_verified": rollback_ok,
        "local_S3_frame_decisions_identical": decisions_identical,
        "max_proposal_score_gauge_drift": max_score_diff,
        "max_final_state_gauge_drift": max_final_state_err,
        "n_mode_commits_exercised": n_mode_commits,
        "n_transport_commits_exercised": n_trans_commits,
        "witness_replay_verified": bool(rep_res["initial_sha_verified"] and rep_res["final_sha_verified"]),
        "witness_events_replayed": rep_res["n_events_replayed"],
    }


def run_all_phase4a_preflight_checks(rcf_repo_root: Path) -> dict[str, Any]:
    s1_600 = verify_2i_and_600cell_positive_control(rcf_repo_root)
    s1_hol = verify_holonomy_gauge_tree_root_and_open_edge_controls()
    s2_alg = verify_section2_operator_algebra_and_carrier_redundancy()
    s3_lco = verify_lco_rollback_frame_covariance_and_replay()

    all_ok = bool(s1_600["passed"] and s1_hol["passed"] and s2_alg["passed"] and s3_lco["passed"])
    return {
        "all_preflight_checks_passed": all_ok,
        "section1_2I_and_600cell_control": s1_600,
        "section1_holonomy_and_frame_invariance": s1_hol,
        "section2_operator_theorems_and_redundancy": s2_alg,
        "section3_lco_rollback_covariance_and_replay": s3_lco,
    }
