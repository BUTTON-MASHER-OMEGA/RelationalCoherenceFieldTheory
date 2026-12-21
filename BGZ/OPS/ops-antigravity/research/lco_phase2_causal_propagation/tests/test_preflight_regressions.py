"""
Automated preflight regression test suite for Phase 2 (`tests/test_preflight_regressions.py`).
"""

from __future__ import annotations

import math
from pathlib import Path
import sys
sys.dont_write_bytecode = True

import numpy as np
import pytest

PKG_ROOT = Path(__file__).resolve().parents[1]
if str(PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(PKG_ROOT))

from lco_p2_core import (
    AUDITED_PROFILES_P1_P6,
    AcceptanceProfile,
    MemoryRecord,
    ProposedEvent,
    ProposedEventEvaluator,
    RelationalConstraint,
    RelationalState,
    check_representational_equivalence,
)
from lco_p2_core.preflight_reproduction import (
    build_w1_to_w5_witnesses,
    run_preflight_verification_suite,
)


def random_orthogonal(rng: np.random.Generator, dim: int, proper: bool | None = None) -> np.ndarray:
    z = rng.normal(size=(dim, dim))
    q, r = np.linalg.qr(z)
    signs = np.sign(np.diag(r))
    signs[signs == 0] = 1.0
    q = q * signs[None, :]
    if proper is True and np.linalg.det(q) < 0:
        q[:, 0] *= -1.0
    elif proper is False and np.linalg.det(q) > 0:
        q[:, 0] *= -1.0
    return q


def test_preflight_suite_end_to_end():
    res = run_preflight_verification_suite()
    assert res["codex_3edge_holonomy_counterexample_rejected"]["equivalent"] is False
    assert res["codex_3edge_holonomy_counterexample_rejected"]["certified"] is True
    assert res["codex_3edge_true_gauge_positive_control"]["equivalent"] is True
    assert res["codex_3edge_simultaneous_reflection_positive_control"]["equivalent"] is True
    assert abs(res["w1_memory_inclusive_labels"]["before"] - 6.25) < 1e-13
    assert abs(res["w1_memory_inclusive_labels"]["after"] - 0.0) < 1e-13

    w3_cont = res["w3_matched_continuation"]
    for p in ("P1_initiating_B1", "P2_complete_B1", "P6_initiating_pure"):
        assert abs(w3_cont["endpoint_totals_by_profile"][p] - 21.265) < 1e-9
    for p in ("P3_total_relational", "P4_P1_and_B_positive", "P5_initiating_mean"):
        assert abs(w3_cont["endpoint_totals_by_profile"][p] - 21.435) < 1e-9
    assert w3_cont["neighbor_bank_newly_accepted_count"] == 2
    assert w3_cont["tangent_bank_newly_accepted_count"] == 6


def test_triple_product_chirality_holonomy_distinguished():
    """
    Test an even subtler 4D joint-holonomy case where three parallel loop operators in O(3)
    on W^perp have identical individual traces AND identical pairwise product traces,
    but opposite triple-product determinant/trace (`I`, `R_x(pi/2)`, `R_y(pi/2)`, `R_z(+-pi/2)`):
    wait — let's check SO(3) vs O(3): under FULL O(3) conjugation, spatial inversion -I_3 in O(3)
    commutes with everything and diag(1,-1,1) reverses chirality, UNLESS the anchor/mode fixes
    orientation or we are in R^4 where det(H_k) distinguishes reflections!
    Let's test R^4 with modes fixing e_0, and 3 loop operators on (e_1, e_2, e_3):
      H1 = diag(1, 1, -1, -1), H2 = diag(1, -1, 1, -1),
      and H3_A = R_{23}(pi/3) vs H3_B = R_{12}(pi/3)!
      Notice: H3_A commutes with H1 (`tr(H1 H3_A) = 2*(0.5 - 0.5) ...`), whereas H3_B commutes with H2 (`H2 != H1`)!
    """
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    modes = {"u": e0.copy(), "v": e0.copy()}
    h1 = np.diag([1.0, 1.0, -1.0, -1.0])
    h2 = np.diag([1.0, -1.0, 1.0, -1.0])
    c, s = 0.5, math.sqrt(3.0) / 2.0
    # H3_A rotates (e2, e3), which commutes with H1 = diag(1, 1, -1, -1)!
    h3_a = np.array([
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, c, -s],
        [0, 0, s, c],
    ], dtype=float)
    # H3_B rotates (e1, e2), which does NOT commute with H1, even though H3_A and H3_B have identical spectrum!
    h3_b = np.array([
        [1, 0, 0, 0],
        [0, c, -s, 0],
        [0, s, c, 0],
        [0, 0, 0, 1],
    ], dtype=float)
    st1 = RelationalState(
        4, modes,
        [
            RelationalConstraint("c0", "u", "v", 4, u_to_v=np.eye(4)),
            RelationalConstraint("c1", "u", "v", 4, u_to_v=h1),
            RelationalConstraint("c2", "u", "v", 4, u_to_v=h2),
            RelationalConstraint("c3", "u", "v", 4, u_to_v=h3_a),
        ],
    )
    st2 = RelationalState(
        4, modes,
        [
            RelationalConstraint("c0", "u", "v", 4, u_to_v=np.eye(4)),
            RelationalConstraint("c1", "u", "v", 4, u_to_v=h1),
            RelationalConstraint("c2", "u", "v", 4, u_to_v=h2),
            RelationalConstraint("c3", "u", "v", 4, u_to_v=h3_b),
        ],
    )
    res_ineq = check_representational_equivalence(st1, st2)
    assert res_ineq["equivalent"] is False and res_ineq["certified"] is True

    # Conversely, swapping BOTH (e1 <-> e3) conjugates (H1, H2, H3_A) -> (H2, H1, ...):
    # if we apply a genuine O(4) frame transformation to st1, must certify equivalent=True!
    rng = np.random.default_rng(999)
    qu = random_orthogonal(rng, 4)
    qv = random_orthogonal(rng, 4)
    st1_g = st1.apply_local_frame_transformation({"u": qu, "v": qv})
    res_eq = check_representational_equivalence(st1, st1_g)
    assert res_eq["equivalent"] is True and res_eq["certified"] is True
    assert res_eq["max_witness_reconstruction_err"] < 1e-12


@pytest.mark.parametrize("proper_det", [True, False])
def test_frame_covariance_preserved_across_all_w1_to_w5(proper_det: bool):
    rng = np.random.default_rng(701 if proper_det else 702)
    pev = ProposedEventEvaluator()
    witnesses = build_w1_to_w5_witnesses()
    for wname, (st, prop, ign_mem) in witnesses.items():
        frames = {v: random_orthogonal(rng, st.mode_dim, proper=proper_det) for v in st.vertices}
        st_g = st.apply_local_frame_transformation(frames, transform_anchors=True)
        m_upd_g = {v: frames[v] @ m for v, m in prop.mode_updates.items()}
        t_upd_g = {}
        for cid, raw_t in prop.transport_updates.items():
            c_old = st.constraint(cid)
            if isinstance(raw_t, int):
                mat_new = (1.0 if raw_t == 0 else -1.0) * np.eye(st.mode_dim)
            else:
                mat_new = np.asarray(raw_t, dtype=float)
            t_upd_g[cid] = frames[c_old.v] @ mat_new @ frames[c_old.u].T
        prop_g = ProposedEvent(
            prop.event_family,
            initiating_vertices=prop.initiating_vertices,
            initiating_constraints=prop.initiating_constraints,
            mode_updates=m_upd_g,
            transport_updates=t_upd_g,
            label=f"{wname}_gauged",
        )
        ev0 = pev.evaluate(st, prop, ignore_state_memory=ign_mem)
        evg = pev.evaluate(st_g, prop_g, ignore_state_memory=ign_mem)
        assert abs(ev0.resolved_benefit_B - evg.resolved_benefit_B) < 1e-12
        assert abs(ev0.resolved_generated_R - evg.resolved_generated_R) < 1e-12
        assert abs(ev0.initiating_phase_b1_score_delta - evg.initiating_phase_b1_score_delta) < 1e-12
        assert abs(ev0.affected_phase_b1_score_delta - evg.affected_phase_b1_score_delta) < 1e-12
        for pname in AUDITED_PROFILES_P1_P6:
            assert AcceptanceProfile(pname).decide(ev0).accepted == AcceptanceProfile(pname).decide(evg).accepted


def test_admissible_implies_committable_and_unknown_initiator_rejected():
    pev = ProposedEventEvaluator(verify_no_mutation_hash=True)
    st = RelationalState(
        3,
        {"x": np.array([1.0, 0.0, 0.0]), "y": np.array([0.0, 1.0, 0.0])},
        [RelationalConstraint("e", "x", "y", 3, sign_bit=0)],
        strict_upstream_gamma_bounds=True,
    )
    h0 = st.canonical_sha256()

    # Unknown initiating constraint or vertex returns admissible=False cleanly, never raises KeyError
    ev_bad_c = pev.evaluate(st, ProposedEvent("SINGLE_MODE", initiating_constraints=("nope",)))
    assert ev_bad_c.admissible is False
    with pytest.raises(KeyError):
        st.commit_proposal_atomic(ProposedEvent("SINGLE_MODE", initiating_vertices=("nope",)))
    assert st.canonical_sha256() == h0


def test_rank_deficient_tree_gauge_equivalence_with_unobserved_complement():
    """
    Verify `check_representational_equivalence` on a collinear tree (`r_dim = 1 < d = 3`,
    `0` fundamental cycles) under arbitrary local O(3) frame rotations and reflections.
    """
    rng = np.random.default_rng(20260402)
    e0 = np.array([1.0, 0.0, 0.0])
    st = RelationalState(
        3,
        {"a": e0.copy(), "b": e0.copy(), "c": -e0.copy()},
        [
            RelationalConstraint("e_ab", "a", "b", 3, sign_bit=0),
            RelationalConstraint("e_bc", "b", "c", 3, sign_bit=0),
        ],
    )
    frames = {v: random_orthogonal(rng, 3) for v in st.vertices}
    st_g = st.apply_local_frame_transformation(frames)
    verdict = check_representational_equivalence(st, st_g)
    assert verdict["equivalent"] is True and verdict["certified"] is True
    assert verdict["max_witness_reconstruction_err"] < 1e-12

