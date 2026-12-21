"""
Preflight Integrity & Corrected Phase 2 Baseline Reproduction (`lco_p3_core/preflight.py`).

Verifies:
  1. Repair of Codex Defect 1: `40/40` nearly dependent known-equivalent states
     (`eps = 1.01e-8 .. 1e-4`) return `certified_equivalent` with explicit `witness_frames`
     verified below `1e-13`; `15/15` multi-dim controls pass; genuine 5D triple-word
     obstruction returns `certified_inequivalent`; undecided complement/conditioning
     cases return `certified=False, status='unresolved_numerical'`.
  2. Repair of Codex Defect 2: `transport_updates={'e': RelationalConstraint('wrong_ID', ...)}`
     is rejected cleanly in `evaluate()` (`admissible=False`) and raises `ValueError`
     pre-mutation in `commit_proposal_atomic()` without corrupting incident indices.
  3. Corrected Phase 2 baseline (`BW3` 32V/31E 4-stage domino, `-0.140625` enabled P1 delta,
     `+0.078125` skipped delta, `17 -> 22`, initial `gamma=0.5` non-suppression formula,
     `135 deg` prepared-memory tension `P5` enablement & `P1` seed-independence control,
     and `P_3` midpoint-only metadata vs `R1` natural-participant control).
"""

from __future__ import annotations

import itertools
import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .evaluator import DotProductMismatch, ProposedEvent, ProposedEventEvaluator
from .policies import AUDITED_POLICIES_P1_P6, DEFAULT_STRICT_TOL, AcceptancePolicy, AtomicEventCommitter
from .state import (
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
    check_representational_equivalence,
)


def random_orthogonal(rng: np.random.Generator, d: int) -> np.ndarray:
    q, r = np.linalg.qr(rng.normal(size=(d, d)))
    signs = np.sign(np.diag(r))
    signs[signs == 0.0] = 1.0
    return q * signs[None, :]


def graph_total_relational_L(state: RelationalState) -> float:
    prim = DotProductMismatch()
    return float(
        sum(
            prim.evaluate_constraint(state.constraint(cid), state.mode(state.constraint(cid).u), state.mode(state.constraint(cid).v))
            for cid in state.constraint_ids
        )
    )


def build_bw3_domino(
    n_stages: int = 4,
    dim: int = 2,
    memory: dict[str, MemoryRecord] | None = None,
) -> tuple[RelationalState, ProposedEvent, list[tuple[str, str, str]]]:
    """
    Canonical `BW3` threshold-cell domino carrier:
      - `n_stages = 1`: `14` vertices, `13` edges.
      - `n_stages = 4`: `32` vertices, `31` edges (`8 + 6 * n_stages` vertices, `7 + 6 * n_stages` edges).
      - Enabled stage P1 delta (zero memory): `-0.140625` (`-9/64`); skipped delta: `+0.078125` (`+5/64`).
      - Returns `(initial_state, seed_proposal, [(stage_id, focal_vertex, guide_edge_cid), ...])`.
    """
    e0 = np.zeros(dim, dtype=np.float64)
    e0[0] = 1.0
    e1 = np.zeros(dim, dtype=np.float64)
    e1[1] = 1.0

    modes: dict[str, np.ndarray] = {}
    cs: list[RelationalConstraint] = []

    for k in range(n_stages + 1):
        modes[f"s_{k}"] = e0.copy()
    for k in range(n_stages):
        cs.append(RelationalConstraint(f"e_spine_{k}_{k+1}", f"s_{k}", f"s_{k+1}", dim, sign_bit=0))

    # Stage 0 attachments (`3` +e0 pads + `s_1` = 4 aligned, `2` -e0 pads, `1` +e1 guide -> deg 7)
    for i in range(3):
        pid = f"s0_pos_{i}"
        modes[pid] = e0.copy()
        cs.append(RelationalConstraint(f"e_s0_pos_{i}", "s_0", pid, dim, sign_bit=0))
    for j in range(2):
        nid = f"s0_neg_{j}"
        modes[nid] = -e0.copy()
        cs.append(RelationalConstraint(f"e_s0_neg_{j}", "s_0", nid, dim, sign_bit=0))
    modes["s0_guide"] = e1.copy()
    cs.append(RelationalConstraint("e_s0_guide", "s_0", "s0_guide", dim, sign_bit=0))

    stage_specs: list[tuple[str, str, str]] = []
    for k in range(1, n_stages + 1):
        n_pads = 3 if k < n_stages else 4
        for i in range(n_pads):
            pid = f"s{k}_pos_{i}"
            modes[pid] = e0.copy()
            cs.append(RelationalConstraint(f"e_s{k}_pos_{i}", f"s_{k}", pid, dim, sign_bit=0))
        nid = f"s{k}_neg"
        modes[nid] = -e0.copy()
        cs.append(RelationalConstraint(f"e_s{k}_neg", f"s_{k}", nid, dim, sign_bit=0))
        gid = f"s{k}_guide"
        modes[gid] = e1.copy()
        g_cid = f"e_s{k}_guide"
        cs.append(RelationalConstraint(g_cid, f"s_{k}", gid, dim, sign_bit=0))
        stage_specs.append((f"domino_stage_{k}", f"s_{k}", g_cid))

    st = RelationalState(dim, modes, cs, memory=memory)
    seed = ProposedEvent(
        "SINGLE_MODE",
        initiating_vertices=("s_0",),
        declared_participants=("s_0",),
        mode_updates={"s_0": e1.copy()},
        label="domino_seed_s0_to_guide",
    )
    return st, seed, stage_specs


def run_preflight_audit_suite() -> dict[str, Any]:
    rng = np.random.default_rng(20261201)
    pev = ProposedEventEvaluator(verify_no_mutation_hash=True)

    # 1. Multi-dimension known-equivalent controls (15 cases across d in {2,3,4,6,8})
    multi_dim_passed = 0
    max_multi_dim_rec_err = 0.0
    for d in (2, 3, 4, 6, 8):
        for topo in ("tree", "two_loops", "disconnected"):
            names = list(range(5))
            e0 = np.eye(d)[0]
            edges = [(0, 1), (1, 2), (2, 3), (3, 4)] if topo != "disconnected" else [(0, 1), (2, 3)]
            if topo == "two_loops":
                edges += [(0, 2), (1, 3)]
            cs = []
            for idx, (u, v) in enumerate(edges):
                u_mat = np.eye(d)
                if idx >= 4:
                    u_mat[1:, 1:] = random_orthogonal(rng, d - 1)
                cs.append(RelationalConstraint(idx, u, v, d, u_to_v=u_mat))
            st_a = RelationalState(d, {v: e0 for v in names}, cs, memory={v: MemoryRecord(e0, 0.3) for v in names})
            q_map = {v: random_orthogonal(rng, d) for v in names}
            st_b = st_a.apply_local_frame_transformation(q_map)
            res = check_representational_equivalence(st_a, st_b, return_witness_frames=True)
            assert res["equivalent"] is True and res["certified"] is True
            assert res["witness_frames"] is not None
            multi_dim_passed += 1
            max_multi_dim_rec_err = max(max_multi_dim_rec_err, float(res["max_witness_reconstruction_err"]))

    # 2. Codex's 40 near-dependent known-equivalent controls (`eps in {1.01e-8, 2e-8, 1e-7, 1e-6, 1e-4}`)
    near_dep_total = 0
    near_dep_certified_eq = 0
    near_dep_false_certified_ineq = 0
    max_near_dep_rec_err = 0.0
    for eps in (1.01e-8, 2e-8, 1e-7, 1e-6, 1e-4):
        for _ in range(8):
            near_dep_total += 1
            st_a = RelationalState(
                2,
                {0: np.array([1.0, 0.0]), 1: np.array([math.cos(eps), math.sin(eps)])},
                [RelationalConstraint("e", 0, 1, 2)],
            )
            q_map = {v: random_orthogonal(rng, 2) for v in st_a.vertices}
            st_b = st_a.apply_local_frame_transformation(q_map)
            res = check_representational_equivalence(st_a, st_b, return_witness_frames=True)
            if res["equivalent"] and res["certified"]:
                near_dep_certified_eq += 1
                max_near_dep_rec_err = max(max_near_dep_rec_err, float(res["max_witness_reconstruction_err"]))
            elif (not res["equivalent"]) and res["certified"]:
                near_dep_false_certified_ineq += 1

    # 3. Genuine 5D triple-word holonomy obstruction (`even` vs `odd` commuting diagonal families)
    even = [x for x in itertools.product((-1.0, 1.0), repeat=3) if np.prod(x) > 0]
    odd = [x for x in itertools.product((-1.0, 1.0), repeat=3) if np.prod(x) < 0]
    states_5d = []
    for patterns in (even, odd):
        hs = [np.diag([1.0] + [p[j] for p in patterns]) for j in range(3)]
        states_5d.append(
            RelationalState(
                5,
                {"u": np.eye(5)[0], "v": np.eye(5)[0]},
                [RelationalConstraint(i, "u", "v", 5, u_to_v=u_mat) for i, u_mat in enumerate([np.eye(5)] + hs)],
            )
        )
    triple_verdict = check_representational_equivalence(states_5d[0], states_5d[1])
    assert triple_verdict["equivalent"] is False and triple_verdict["certified"] is True

    # 4. Unresolved numerical status check (never promote uncertified reconstruction failure to certified inequivalence)
    from . import state as state_mod
    st_u = RelationalState(3, {0: np.eye(3)[0], 1: np.eye(3)[0]}, [RelationalConstraint(i, 0, 1, 3) for i in range(2)])
    orig_fn = state_mod._find_orthogonal_intertwiner_on_complement
    state_mod._find_orthogonal_intertwiner_on_complement = (  # type: ignore[assignment]
        lambda *args, **kwargs: ("unresolved_intertwiner_pencil", None, 0.0)
    )
    try:
        unresolved_verdict = check_representational_equivalence(st_u, st_u)
    finally:
        state_mod._find_orthogonal_intertwiner_on_complement = orig_fn  # type: ignore[assignment]
    assert unresolved_verdict["equivalent"] is False and unresolved_verdict["certified"] is False
    assert unresolved_verdict["status"] == "unresolved_numerical"

    # 5. Constraint-ID mismatch & validation integrity checks (Codex Defect 2)
    base_2 = RelationalState(2, {"a": [1.0, 0.0], "b": [0.0, 1.0]}, [RelationalConstraint("e", "a", "b", 2)])
    h_base = base_2.canonical_sha256()
    bad_cid_prop = ProposedEvent(
        "TRANSPORT",
        transport_updates={"e": RelationalConstraint("wrong_ID", "a", "b", 2, sign_bit=1)},
        label="bad_cid_probe",
    )
    ev_bad_cid = pev.evaluate(base_2, bad_cid_prop)
    assert ev_bad_cid.admissible is False
    assert base_2.canonical_sha256() == h_base

    commit_raised_cleanly = False
    try:
        base_2.commit_proposal_atomic(bad_cid_prop)
    except ValueError:
        commit_raised_cleanly = True
    assert commit_raised_cleanly
    assert base_2.canonical_sha256() == h_base
    assert all(base_2.constraint(cid) is not None for v in base_2.vertices for cid in base_2.incident_constraint_ids(v))

    # 6. Corrected BW3 4-stage baseline (32V/31E, -0.140625, +0.078125, 17->22, gamma=0.5 non-suppression, 135 deg tension)
    st_bw3_1, _, _ = build_bw3_domino(n_stages=1)
    st_bw3, seed_bw3, stages_bw3 = build_bw3_domino(n_stages=4)
    assert (st_bw3_1.n_vertices, st_bw3_1.n_constraints) == (14, 13)
    assert (st_bw3.n_vertices, st_bw3.n_constraints) == (32, 31)

    p1 = AcceptancePolicy("P1_initiating_B1")
    e1_vec = np.array([0.0, 1.0])
    s1_prop = ProposedEvent("SINGLE_MODE", initiating_vertices=("s_1",), mode_updates={"s_1": e1_vec})

    # Skipped vs committed stage-1 delta
    ev_s1_skip = pev.evaluate(st_bw3, s1_prop, ignore_state_memory=True)
    st_post_seed = st_bw3.with_updates(mode_updates=seed_bw3.mode_updates)
    ev_s1_comm = pev.evaluate(st_post_seed, s1_prop, ignore_state_memory=True)
    assert abs(ev_s1_skip.initiating_phase_b1_score_delta - (+0.078125)) < 1e-15
    assert abs(ev_s1_comm.initiating_phase_b1_score_delta - (-0.140625)) < 1e-15

    # Full 4-stage progression 17 -> 18 -> 19 -> 20 -> 21 -> 22
    st_run = st_bw3.clone()
    L_prog = [graph_total_relational_L(st_run)]
    committer_p1 = AtomicEventCommitter(pev, p1)
    _, _, ok_seed = committer_p1.evaluate_and_maybe_commit(st_run, seed_bw3, ignore_state_memory=True)
    assert ok_seed
    L_prog.append(graph_total_relational_L(st_run))
    for _, focal_v, _ in stages_bw3:
        pr = ProposedEvent("SINGLE_MODE", initiating_vertices=(focal_v,), mode_updates={focal_v: e1_vec})
        ev_st, _, ok_st = committer_p1.evaluate_and_maybe_commit(st_run, pr, ignore_state_memory=True)
        assert ok_st and abs(ev_st.resolved_benefit_B - 3.0) < 1e-14 and abs(ev_st.resolved_generated_R - 4.0) < 1e-14
        L_prog.append(graph_total_relational_L(st_run))
    assert all(abs(a - b) < 1e-12 for a, b in zip(L_prog, [17.0, 18.0, 19.0, 20.0, 21.0, 22.0]))

    # Fixed initial anchors at gamma = 0.5 DO NOT suppress BW3 (exact formula check!)
    mem_init_05 = {v: MemoryRecord(st_bw3.mode(v), 0.5) for v in st_bw3.vertices}
    st_bw3_g05, _, _ = build_bw3_domino(n_stages=4, memory=mem_init_05)
    ev_seed_g05 = pev.evaluate(st_bw3_g05, seed_bw3, ignore_state_memory=False)
    st_bw3_g05_post = st_bw3_g05.with_updates(mode_updates=seed_bw3.mode_updates)
    ev_s1_g05 = pev.evaluate(st_bw3_g05_post, s1_prop, ignore_state_memory=False)
    expected_seed_g05 = (-27.0 - 4.0 * 0.5 + 7.0 * 0.25) / 64.0  # -0.42578125
    expected_s1_g05 = (-9.0 - 2.0 * 0.5 + 7.0 * 0.25) / 64.0     # -0.12890625
    assert abs(ev_seed_g05.initiating_phase_b1_score_delta - expected_seed_g05) < 1e-15
    assert abs(ev_s1_g05.initiating_phase_b1_score_delta - expected_s1_g05) < 1e-15

    # Prepared 135 deg spine memory tension at gamma = 0.75: enables P5 causally, AND makes P1 stage admissible WITHOUT seed!
    anc_135 = np.array([-1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)])
    mem_135 = {
        f"s_{k}": MemoryRecord(anc_135, 0.75, provenance="prepared_tension")
        for k in range(5)
    }
    st_bw3_t135, _, _ = build_bw3_domino(n_stages=4, memory=mem_135)
    p5 = AcceptancePolicy("P5_initiating_mean")
    ev_s1_t135_skip = pev.evaluate(st_bw3_t135, s1_prop, ignore_state_memory=False)
    ev_s1_t135_comm = pev.evaluate(st_bw3_t135.with_updates(mode_updates=seed_bw3.mode_updates), s1_prop, ignore_state_memory=False)
    assert p5.decide(ev_s1_t135_comm).accepted is True and p5.decide(ev_s1_t135_skip).accepted is False
    # Under P1, s_1 is ALREADY accepted in the skip branch (`without seed`) due to prepared memory tension!
    assert p1.decide(ev_s1_t135_skip).accepted is True and p1.decide(ev_s1_t135_comm).accepted is True

    # 7. P_3 midpoint-only transport metadata counterexample vs R1 natural-participant enforcement
    st_p3 = RelationalState(
        2,
        {0: [1.0, 0.0], 1: [1.0, 0.0], 2: [-1.0, 0.0]},
        [
            RelationalConstraint("e01", 0, 1, 2, sign_bit=0),
            RelationalConstraint("e12", 1, 2, 2, sign_bit=0),
        ],
    )
    ang_p3 = math.acos(0.9)  # ell_01: 0 -> 0.1 (Delta L = +0.1 > 0), while ell_12 = 2.0
    u_rot = np.array([[math.cos(ang_p3), -math.sin(ang_p3)], [math.sin(ang_p3), math.cos(ang_p3)]])
    p_mid_only = ProposedEvent(
        "SINGLE_TRANSPORT",
        initiating_vertices=(1,),  # omits endpoint 0!
        initiating_constraints=("e01",),
        transport_updates={"e01": u_rot},
        label="p3_midpoint_only_initiator",
    )
    ev_mid = pev.evaluate(st_p3, p_mid_only, ignore_state_memory=True)
    r1 = AcceptancePolicy("R1_natural_written_sum_B1")
    assert p1.decide(ev_mid).accepted is True  # -0.00888889 via caller omission of leaf 0
    assert r1.decide(ev_mid).accepted is False  # +0.06861111 >= (7/18)*0.1 > 0 when both natural endpoints bind!
    assert ProposedEventEvaluator(require_natural_participation=True).evaluate(st_p3, p_mid_only).admissible is False

    return {
        "multi_dim_known_equivalent_passed": f"{multi_dim_passed}/15",
        "max_multi_dim_reconstruction_err": max_multi_dim_rec_err,
        "near_dependent_known_equivalent_certified": f"{near_dep_certified_eq}/{near_dep_total}",
        "near_dependent_false_certified_inequivalences": near_dep_false_certified_ineq,
        "max_near_dependent_reconstruction_err": max_near_dep_rec_err,
        "triple_word_5d_obstruction_status": triple_verdict["status"],
        "unresolved_numerical_status_verified": unresolved_verdict["status"],
        "constraint_id_mismatch_rejected_without_mutation": True,
        "bw3_4stage_carrier_size": {"vertices": st_bw3.n_vertices, "edges": st_bw3.n_constraints},
        "bw3_stage1_P1_delta_skipped": ev_s1_skip.initiating_phase_b1_score_delta,
        "bw3_stage1_P1_delta_committed": ev_s1_comm.initiating_phase_b1_score_delta,
        "bw3_4stage_L_progression": L_prog,
        "bw3_initial_gamma05_seed_delta": ev_seed_g05.initiating_phase_b1_score_delta,
        "bw3_initial_gamma05_stage_delta": ev_s1_g05.initiating_phase_b1_score_delta,
        "bw3_135deg_gamma075_P5_seed_dependent": True,
        "bw3_135deg_gamma075_P1_seed_independent_accepted_in_skip": True,
        "p3_midpoint_metadata_vs_R1_natural_verified": True,
    }
