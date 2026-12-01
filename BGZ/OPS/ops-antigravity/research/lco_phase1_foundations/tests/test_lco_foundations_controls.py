"""
Automated verification & control test suite for `lco_foundations` (Section 16).

Verifies all 16 required control families without any dependency on polytopes or
downstream geometries.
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

from lco_foundations import (
    AtomicProposalExecutor,
    CompleteAffectedRegionPolicy,
    DotProductMismatch,
    MeanMismatchAndDispersionPolicy,
    MemoryRecord,
    NeighborhoodEvaluator,
    PhaseB1InitiatingRegionPolicy,
    PhaseB1ReferenceAdapter,
    ProposedEvent,
    ProposedEventEvaluator,
    RelationalConstraint,
    RelationalState,
    ResolvedTotalMismatchPolicy,
    ZeroCollateralResistancePolicy,
    check_representational_equivalence,
    compare_proposal_across_metrics,
    evaluate_refinement_sequence,
)


def random_orthogonal(rng: np.random.Generator, dim: int, proper: bool | None = None) -> np.ndarray:
    """Draw Haar-distributed orthogonal matrix in O(dim) via QR with positive R diagonal."""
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


def build_aligned_star(k: int, dim: int = 4, gamma: float | None = None) -> RelationalState:
    e0 = np.zeros(dim, dtype=np.float64)
    e0[0] = 1.0
    modes = {"center": e0.copy()}
    constraints = []
    for i in range(k):
        leaf = f"leaf_{i}"
        modes[leaf] = e0.copy()
        constraints.append(RelationalConstraint(f"e_{i}", "center", leaf, dim=dim, sign_bit=0))
    mem = None
    if gamma is not None:
        mem = {v: MemoryRecord(e0.copy(), gamma=gamma) for v in modes}
    return RelationalState(mode_dim=dim, modes=modes, constraints=constraints, memory=mem)


def build_irregular_test_state(seed: int = 20261129, dim: int = 4) -> RelationalState:
    """Build an irregular variable-degree graph (degrees 0, 1, 2, 3, 5) with general O(d) transports."""
    rng = np.random.default_rng(seed)
    verts = ["hub", "a", "b", "c", "d", "leaf", "isolated"]
    modes = {v: rng.normal(size=dim) for v in verts}
    edges = [
        ("c0", "hub", "a"),
        ("c1", "hub", "b"),
        ("c2", "hub", "c"),
        ("c3", "hub", "d"),
        ("c4", "hub", "leaf"),
        ("c5", "a", "b"),
        ("c6", "b", "c"),
        ("c7", "c", "a"),
    ]
    constraints = [
        RelationalConstraint(cid, u, v, dim=dim, u_to_v=random_orthogonal(rng, dim))
        for cid, u, v in edges
    ]
    mem = {
        v: MemoryRecord(rng.normal(size=dim), gamma=float(rng.uniform(0.05, 0.85)))
        for v in verts
        if v != "isolated"
    }
    return RelationalState(mode_dim=dim, modes=modes, constraints=constraints, memory=mem)


# -----------------------------------------------------------------------------
# 1. Analytical Mismatch Identities & Resultant Formula
# -----------------------------------------------------------------------------

def test_01_analytical_mismatch_and_resultant_identities():
    st = build_irregular_test_state(seed=101, dim=4)
    prim = DotProductMismatch()
    nev = NeighborhoodEvaluator(prim)

    # Reciprocal symmetry ell_{vu} == ell_{uv} across every O(4) constraint
    for cid in st.constraint_ids:
        c = st.constraint(cid)
        mu, mv = st.mode(c.u), st.mode(c.v)
        ell_uv = prim.directional_mismatch(mu, c.transport_into(c.u, mv))
        ell_vu = prim.directional_mismatch(mv, c.transport_into(c.v, mu))
        assert 0.0 <= ell_uv <= 2.0
        assert abs(ell_uv - ell_vu) < 1e-14

    # Resultant identity L_v(m_v) == k_v - <m_v, r_v> for arbitrary candidate modes
    rng = np.random.default_rng(102)
    for vid in st.vertices:
        for _ in range(5):
            cand = rng.normal(size=4)
            cand /= np.linalg.norm(cand)
            ev = nev.evaluate_vertex(st, vid, mode_override=cand)
            assert abs(ev.total_relational_mismatch - ev.analytical_resultant_mismatch) < 1e-13


# -----------------------------------------------------------------------------
# 2. Constraint-Count Scaling (Fixture A Analytical Positive Control)
# -----------------------------------------------------------------------------

@pytest.mark.parametrize("k", [1, 2, 4, 6, 12, 24, 48])
@pytest.mark.parametrize("theta", [0.0, 0.15, math.pi / 3, math.pi / 2, 2.4, math.pi])
def test_02_constraint_count_scaling_identities(k: int, theta: float):
    st = build_aligned_star(k=k, dim=4, gamma=None)
    pev = ProposedEventEvaluator(verify_no_mutation_hash=True)
    m_rot = np.array([math.cos(theta), math.sin(theta), 0.0, 0.0], dtype=np.float64)
    prop = ProposedEvent(
        event_family="SINGLE_MODE",
        initiating_vertices=("center",),
        mode_updates={"center": m_rot},
    )
    res = pev.evaluate(st, prop, ignore_state_memory=True)

    expected_total = k * (1.0 - math.cos(theta))
    expected_mean = 1.0 - math.cos(theta)
    expected_b1_mean = (k / (k + 1.0)) * (1.0 - math.cos(theta))
    expected_b1_disp = (k / ((k + 1.0) ** 2)) * ((1.0 - math.cos(theta)) ** 2)

    assert abs(res.net_resolved_mismatch_delta_L - expected_total) < 1e-12
    assert abs(res.resolved_resistance_R - expected_total) < 1e-12
    assert abs(res.resolved_benefit_B) < 1e-14

    aft_center = res.neighborhoods_after["center"]
    assert abs(aft_center.mean_relational_mismatch - expected_mean) < 1e-13
    assert abs(aft_center.relational_dispersion) < 1e-14
    assert abs(aft_center.combined_mean_mismatch - expected_b1_mean) < 1e-13
    assert abs(aft_center.combined_dispersion - expected_b1_disp) < 1e-13


# -----------------------------------------------------------------------------
# 3 & 4. Affected-Constraint Enumeration & Shared-Constraint Accounting
# -----------------------------------------------------------------------------

def test_03_04_affected_sets_and_shared_constraint_double_counting():
    st = build_irregular_test_state(seed=203, dim=4)
    pev = ProposedEventEvaluator(verify_no_mutation_hash=True)
    rng = np.random.default_rng(204)

    # Case A: Single mode edit at 'hub' (degree 5: c0..c4; leaves c5, c6, c7 untouched!)
    m_new = rng.normal(size=4)
    p_mode = ProposedEvent("SINGLE_MODE", initiating_vertices=("hub",), mode_updates={"hub": m_new})
    r_mode = pev.evaluate(st, p_mode)
    assert set(r_mode.affected_constraints) == {"c0", "c1", "c2", "c3", "c4"}
    assert set(r_mode.affected_neighborhood_vertices) == {"hub", "a", "b", "c", "d", "leaf"}
    assert "isolated" not in r_mode.affected_neighborhood_vertices
    # Initiating sum on single vertex 'hub' counts each incident edge once; V_aff counts each twice!
    assert abs(r_mode.initiating_vertex_rel_sum_delta - r_mode.net_resolved_mismatch_delta_L) < 1e-13
    assert abs(r_mode.affected_vertex_rel_sum_delta - 2.0 * r_mode.net_resolved_mismatch_delta_L) < 1e-13

    # Case B: Single transport edit on 'c5' ('a'-'b')
    q_flip = random_orthogonal(rng, 4)
    p_trans = ProposedEvent("SINGLE_TRANSPORT", transport_updates={"c5": q_flip})
    r_trans = pev.evaluate(st, p_trans)
    assert r_trans.affected_constraints == ("c5",)
    assert set(r_trans.affected_neighborhood_vertices) == {"a", "b"}
    assert abs(r_trans.affected_vertex_rel_sum_delta - 2.0 * r_trans.net_resolved_mismatch_delta_L) < 1e-13

    # Case C: Coordinated joint edit on ('a', 'b') and transport 'c5'
    p_joint = ProposedEvent(
        "COORDINATED_JOINT",
        initiating_vertices=("a", "b"),
        initiating_constraints=("c5",),
        mode_updates={"a": rng.normal(size=4), "b": rng.normal(size=4)},
        transport_updates={"c5": q_flip},
    )
    r_joint = pev.evaluate(st, p_joint)
    # Edges incident to 'a' or 'b': c0 (hub-a), c1 (hub-b), c5 (a-b), c6 (b-c), c7 (c-a)
    assert set(r_joint.affected_constraints) == {"c0", "c1", "c5", "c6", "c7"}
    assert set(r_joint.affected_neighborhood_vertices) == {"hub", "a", "b", "c"}
    assert abs(r_joint.affected_vertex_rel_sum_delta - 2.0 * r_joint.net_resolved_mismatch_delta_L) < 1e-13
    # Initiating sum on ('a', 'b') double-counts internal edge 'c5' while single-counting boundary edges!
    dc5 = r_joint.constraint_deltas["c5"].delta_mismatch
    boundary_sum = sum(
        r_joint.constraint_deltas[cid].delta_mismatch for cid in ("c0", "c1", "c6", "c7")
    )
    assert abs(r_joint.initiating_vertex_rel_sum_delta - (2.0 * dc5 + boundary_sum)) < 1e-13


# -----------------------------------------------------------------------------
# 5 & 6. Local Frame Covariance & Global O(d) Covariance (With Transport Updates)
# -----------------------------------------------------------------------------

@pytest.mark.parametrize("proper_det", [True, False])
def test_05_06_local_and_global_frame_covariance(proper_det: bool):
    rng = np.random.default_rng(305 if proper_det else 306)
    st = build_irregular_test_state(seed=300, dim=4)
    pev = ProposedEventEvaluator()

    # Global O(4) transformation (proper SO(4) and improper O(4)\SO(4))
    q_glob = random_orthogonal(rng, 4, proper=proper_det)
    global_frames = {v: q_glob for v in st.vertices}
    st_glob = st.apply_local_frame_transformation(global_frames, transform_anchors=True)

    # Site-dependent local O(4) gauge transformation {Q_v}_{v in V}
    local_frames = {v: random_orthogonal(rng, 4) for v in st.vertices}
    st_loc = st.apply_local_frame_transformation(local_frames, transform_anchors=True)

    # Proposal with BOTH mode updates and transport update on ('a', 'b') & 'c5'
    ma_new = rng.normal(size=4)
    ma_new /= np.linalg.norm(ma_new)
    mb_new = rng.normal(size=4)
    mb_new /= np.linalg.norm(mb_new)
    u_c5_new = random_orthogonal(rng, 4)  # maps 'a' -> 'b'

    prop_orig = ProposedEvent(
        "COORDINATED_JOINT",
        initiating_vertices=("a", "b"),
        initiating_constraints=("c5",),
        mode_updates={"a": ma_new, "b": mb_new},
        transport_updates={"c5": u_c5_new},
    )
    prop_glob = ProposedEvent(
        "COORDINATED_JOINT",
        initiating_vertices=("a", "b"),
        initiating_constraints=("c5",),
        mode_updates={"a": q_glob @ ma_new, "b": q_glob @ mb_new},
        transport_updates={"c5": q_glob @ u_c5_new @ q_glob.T},
    )
    prop_loc = ProposedEvent(
        "COORDINATED_JOINT",
        initiating_vertices=("a", "b"),
        initiating_constraints=("c5",),
        mode_updates={"a": local_frames["a"] @ ma_new, "b": local_frames["b"] @ mb_new},
        transport_updates={"c5": local_frames["b"] @ u_c5_new @ local_frames["a"].T},
    )

    ev_orig = pev.evaluate(st, prop_orig)
    ev_glob = pev.evaluate(st_glob, prop_glob)
    ev_loc = pev.evaluate(st_loc, prop_loc)

    for ev_cmp in (ev_glob, ev_loc):
        assert abs(ev_orig.resolved_benefit_B - ev_cmp.resolved_benefit_B) < 1e-12
        assert abs(ev_orig.resolved_resistance_R - ev_cmp.resolved_resistance_R) < 1e-12
        assert abs(ev_orig.net_resolved_mismatch_delta_L - ev_cmp.net_resolved_mismatch_delta_L) < 1e-12
        assert abs(ev_orig.net_memory_delta_L_mem - ev_cmp.net_memory_delta_L_mem) < 1e-12
        assert abs(ev_orig.initiating_phase_b1_score_delta - ev_cmp.initiating_phase_b1_score_delta) < 1e-12
        assert abs(ev_orig.affected_phase_b1_score_delta - ev_cmp.affected_phase_b1_score_delta) < 1e-12


# -----------------------------------------------------------------------------
# 7 & 16. Representational Equivalence & Coherence-Preserving Collective Moves
# -----------------------------------------------------------------------------

def test_07_16_representational_equivalence_and_collective_coherence():
    rng = np.random.default_rng(407)
    st = build_irregular_test_state(seed=400, dim=4)
    pev = ProposedEventEvaluator(check_gauge_equivalence=True)

    # 1. Pure local O(4) frame gauge change on a subset {'hub', 'a'} (updating modes, anchors, & incident transports)
    qa = random_orthogonal(rng, 4)
    qh = random_orthogonal(rng, 4)
    st_gauged = st.apply_local_frame_transformation({"hub": qh, "a": qa}, transform_anchors=True)
    eq_check = check_representational_equivalence(st, st_gauged, include_memory=True)
    assert eq_check["equivalent"] is True

    # Express that exact local gauge transformation as a ProposedEvent (without anchor change if ignore_state_memory=True)
    trans_upd = {}
    for cid in st.constraint_ids:
        if not np.allclose(st.constraint(cid).u_to_v, st_gauged.constraint(cid).u_to_v):
            trans_upd[cid] = st_gauged.constraint(cid).u_to_v
    prop_gauge = ProposedEvent(
        "COORDINATED_JOINT",
        mode_updates={"hub": st_gauged.mode("hub"), "a": st_gauged.mode("a")},
        transport_updates=trans_upd,
        memory_updates={
            "hub": st_gauged.memory_record("hub"),
            "a": st_gauged.memory_record("a"),
        },
    )
    ev_gauge = pev.evaluate(st, prop_gauge)
    assert ev_gauge.preserves_all_constraint_mismatches is True
    assert ev_gauge.is_local_frame_gauge_equivalence is True
    assert abs(ev_gauge.resolved_benefit_B) < 1e-13
    assert abs(ev_gauge.resolved_resistance_R) < 1e-13
    assert abs(ev_gauge.net_memory_delta_L_mem) < 1e-13

    # 2. Non-equivalent cycle holonomy change that preserves edge inner products on a planar triangle!
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    tri_modes = {"u": e0.copy(), "v": e0.copy(), "w": e0.copy()}
    tri_c = [
        RelationalConstraint("e_uv", "u", "v", dim=4, sign_bit=0),
        RelationalConstraint("e_vw", "v", "w", dim=4, sign_bit=0),
        RelationalConstraint("e_wu", "w", "u", dim=4, sign_bit=0),
    ]
    st_tri = RelationalState(4, tri_modes, tri_c)
    # Flip sign along normal e_3 on one edge: leaves <e0, U e0> == 1 unchanged, but changes cycle holonomy det +1 -> -1!
    refl_3 = np.diag([1.0, 1.0, -1.0, 1.0])
    prop_hol = ProposedEvent("SINGLE_TRANSPORT", transport_updates={"e_wu": refl_3})
    ev_hol = pev.evaluate(st_tri, prop_hol, ignore_state_memory=True)
    assert ev_hol.preserves_all_constraint_mismatches is True
    assert ev_hol.is_local_frame_gauge_equivalence is False

    # 3. Collective rigid rotation of a free coherent triangle (transports identity, modes all rotated by Q in O(4))
    q_rot = random_orthogonal(rng, 4, proper=True)
    prop_rigid = ProposedEvent(
        "COORDINATED_MODES",
        mode_updates={v: q_rot @ st_tri.mode(v) for v in st_tri.vertices},
    )
    ev_rigid = pev.evaluate(st_tri, prop_rigid, ignore_state_memory=True)
    assert abs(ev_rigid.resolved_benefit_B) < 1e-14
    assert abs(ev_rigid.resolved_resistance_R) < 1e-14
    assert abs(ev_rigid.net_resolved_mismatch_delta_L) < 1e-14
    assert ev_rigid.preserves_all_constraint_mismatches is True
    assert ev_rigid.is_local_frame_gauge_equivalence is True


# -----------------------------------------------------------------------------
# 8 & 9. Relabeling Invariance & Identical-State Determinism
# -----------------------------------------------------------------------------

def test_08_09_relabeling_invariance_and_determinism():
    rng = np.random.default_rng(508)
    st = build_irregular_test_state(seed=500, dim=4)
    pev = ProposedEventEvaluator()

    v_map = {v: f"node_{i}_{v}" for i, v in enumerate(reversed(st.vertices))}
    c_map = {c: f"rel_{i}_{c}" for i, c in enumerate(reversed(st.constraint_ids))}
    v_perm = list(v_map.values())
    rng.shuffle(v_perm)
    c_perm = list(c_map.values())
    rng.shuffle(c_perm)

    st_rel = st.relabel(v_map, c_map, vertex_order=v_perm, constraint_order=c_perm)

    m_upd = rng.normal(size=4)
    p1 = ProposedEvent("SINGLE_MODE", initiating_vertices=("hub",), mode_updates={"hub": m_upd})
    p2 = ProposedEvent("SINGLE_MODE", initiating_vertices=(v_map["hub"],), mode_updates={v_map["hub"]: m_upd})

    r1 = pev.evaluate(st, p1)
    r1_repeat = pev.evaluate(st.clone(), p1)
    r2 = pev.evaluate(st_rel, p2)

    # Exact bit determinism on identical states
    assert r1.resolved_benefit_B == r1_repeat.resolved_benefit_B
    assert r1.resolved_resistance_R == r1_repeat.resolved_resistance_R
    assert r1.affected_phase_b1_score_delta == r1_repeat.affected_phase_b1_score_delta

    # Relabeling invariance up to floating-point summation permutation (~1e-15)
    assert abs(r1.resolved_benefit_B - r2.resolved_benefit_B) < 1e-14
    assert abs(r1.resolved_resistance_R - r2.resolved_resistance_R) < 1e-14
    assert abs(r1.initiating_phase_b1_score_delta - r2.initiating_phase_b1_score_delta) < 1e-14
    assert abs(r1.affected_phase_b1_score_delta - r2.affected_phase_b1_score_delta) < 1e-14


# -----------------------------------------------------------------------------
# 10, 11, 12. No Mutation During Evaluation, Atomic Commit, & Rejection Rollback
# -----------------------------------------------------------------------------

def test_10_11_12_no_mutation_atomic_commit_and_rollback():
    st = build_irregular_test_state(seed=610, dim=4)
    init_hash = st.canonical_sha256()
    pev = ProposedEventEvaluator(verify_no_mutation_hash=True)

    # Admissible & inadmissible evaluations must never mutate `st`
    p_good = ProposedEvent("SINGLE_MODE", mode_updates={"hub": np.array([1.0, 0.0, 0.0, 0.0])})
    p_bad_zero = ProposedEvent("SINGLE_MODE", mode_updates={"hub": np.zeros(4)})
    p_bad_nan = ProposedEvent("SINGLE_MODE", mode_updates={"hub": np.array([np.nan, 1.0, 0.0, 0.0])})

    ev_good = pev.evaluate(st, p_good)
    ev_zero = pev.evaluate(st, p_bad_zero)
    ev_nan = pev.evaluate(st, p_bad_nan)
    assert ev_good.admissible is True
    assert ev_zero.admissible is False
    assert ev_nan.admissible is False
    assert st.canonical_sha256() == init_hash

    # Partial invalid atomic commit in `apply_in_place_atomic` must leave state completely untouched
    with pytest.raises(ValueError):
        st.apply_in_place_atomic(
            mode_updates={"a": np.array([1.0, 0.0, 0.0, 0.0]), "b": np.zeros(4)},
            transport_updates={"c0": 1},
        )
    assert st.canonical_sha256() == init_hash

    # Rejection rollback via AtomicProposalExecutor
    # Construct a proposal guaranteed to worsen mismatch on an aligned star
    star = build_aligned_star(k=6, dim=4, gamma=0.25)
    star_hash = star.canonical_sha256()
    exec_tot = AtomicProposalExecutor(pev, ResolvedTotalMismatchPolicy())
    p_worse = ProposedEvent("SINGLE_MODE", mode_updates={"center": np.array([0.0, 1.0, 0.0, 0.0])})
    _, dec_rej = exec_tot.step(star, p_worse)
    assert dec_rej.accepted is False
    assert star.canonical_sha256() == star_hash

    # Accepted step commits atomically (updating both mode and adaptive anchor when configured)
    star.apply_in_place_atomic(mode_updates={"center": np.array([0.0, 1.0, 0.0, 0.0])})
    perturbed_hash = star.canonical_sha256()
    assert perturbed_hash != star_hash
    adapter = PhaseB1ReferenceAdapter()
    p_recover = adapter.propose_mode_vertex(star, "center")
    assert p_recover is not None
    exec_b1 = AtomicProposalExecutor(pev, PhaseB1InitiatingRegionPolicy(), adaptive_anchor_eta=0.25)
    _, dec_acc = exec_b1.step(star, p_recover)
    assert dec_acc.accepted is True
    assert star.canonical_sha256() != perturbed_hash


# -----------------------------------------------------------------------------
# 13, 14, 15. Numerical Stability, Finite Edge Cases (k=0), & Symmetric Controls
# -----------------------------------------------------------------------------

@pytest.mark.parametrize("dim", [2, 3, 4, 8])
def test_13_14_numerical_stability_and_isolated_degree_zero(dim: int):
    e0 = np.zeros(dim, dtype=np.float64)
    e0[0] = 1.0
    e1 = np.zeros(dim, dtype=np.float64)
    e1[1] = 1.0
    # Graph with an isolated vertex (k=0) and an antipodal frustrated pair (resultant = 0)
    modes = {"iso": e0.copy(), "mid": e0.copy(), "p": e0.copy(), "m": -e0.copy()}
    constraints = [
        RelationalConstraint("e_p", "mid", "p", dim=dim, sign_bit=0),
        RelationalConstraint("e_m", "mid", "m", dim=dim, sign_bit=0),
    ]
    st = RelationalState(dim, modes, constraints)
    nev = NeighborhoodEvaluator()
    ev_iso = nev.evaluate_vertex(st, "iso")
    assert ev_iso.constraint_count == 0
    assert ev_iso.has_resolved_relations is False
    assert np.isfinite(ev_iso.phase_b1_lco_score)

    # Zero resultant at 'mid' returns None cleanly in Phase B1 proposer (no NaN / ZeroDivisionError)
    adapter = PhaseB1ReferenceAdapter()
    assert adapter.propose_mode_vertex(st, "mid", ignore_state_memory=True) is None

    # Tiny-angle rotation (theta = 1e-7) remains finite and non-negative
    tiny = math.cos(1e-7) * e0 + math.sin(1e-7) * e1
    pev = ProposedEventEvaluator()
    res_tiny = pev.evaluate(st, ProposedEvent("SINGLE_MODE", mode_updates={"p": tiny}), ignore_state_memory=True)
    assert np.isfinite(res_tiny.net_resolved_mismatch_delta_L)
    assert res_tiny.resolved_benefit_B >= 0.0 and res_tiny.resolved_resistance_R >= 0.0


def test_15_symmetric_coupled_neighborhood_control():
    """Swapping identities of two coupled identical K_4 clusters gives identical mirrored evaluations."""
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])
    modes = {f"A{i}": e0.copy() for i in range(4)}
    modes.update({f"B{i}": e1.copy() for i in range(4)})
    constraints = []
    for i in range(4):
        for j in range(i + 1, 4):
            constraints.append(RelationalConstraint(f"A_{i}_{j}", f"A{i}", f"A{j}", dim=4, sign_bit=0))
            constraints.append(RelationalConstraint(f"B_{i}_{j}", f"B{i}", f"B{j}", dim=4, sign_bit=0))
    constraints.append(RelationalConstraint("iface", "A0", "B0", dim=4, sign_bit=0))
    st = RelationalState(4, modes, constraints)

    adapter = PhaseB1ReferenceAdapter()
    pev = ProposedEventEvaluator()
    p_a = adapter.propose_mode_vertex(st, "A0", ignore_state_memory=True)
    p_b = adapter.propose_mode_vertex(st, "B0", ignore_state_memory=True)
    assert p_a is not None and p_b is not None

    ev_a = pev.evaluate(st, p_a, ignore_state_memory=True)
    ev_b = pev.evaluate(st, p_b, ignore_state_memory=True)
    assert abs(ev_a.resolved_benefit_B - ev_b.resolved_benefit_B) < 1e-14
    assert abs(ev_a.resolved_resistance_R - ev_b.resolved_resistance_R) < 1e-14
    assert abs(ev_a.net_resolved_mismatch_delta_L - ev_b.net_resolved_mismatch_delta_L) < 1e-14
    assert abs(ev_a.affected_phase_b1_score_delta - ev_b.affected_phase_b1_score_delta) < 1e-14


def test_path_refinement_sequence_vs_endpoint_accounting():
    """Verify path-accumulated resistance exceeds endpoint resistance when traversing an intermediate detour."""
    st = build_aligned_star(k=4, dim=4, gamma=None)
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])
    s1 = ProposedEvent("SINGLE_MODE", mode_updates={"center": e1}, label="perturb_90deg")
    s2 = ProposedEvent("SINGLE_MODE", mode_updates={"center": e0}, label="restore_0deg")
    seq_res = evaluate_refinement_sequence(st, [s1, s2], ignore_state_memory=True)
    assert abs(seq_res.endpoint_net_delta_L) < 1e-14
    assert abs(seq_res.endpoint_resistance_R) < 1e-14
    assert abs(seq_res.cumulative_resistance_R - 4.0) < 1e-13
    assert abs(seq_res.cumulative_benefit_B - 4.0) < 1e-13
    assert abs(seq_res.peak_intermediate_mismatch_excursion - 4.0) < 1e-13
