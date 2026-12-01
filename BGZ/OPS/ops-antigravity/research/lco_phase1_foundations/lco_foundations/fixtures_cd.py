"""
Fixtures C and D — Connected Constraint Dependencies & Structural vs Historical Memory (Sections 9 & 10).
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .neighborhood import NeighborhoodEvaluator
from .policies import AtomicProposalExecutor, PhaseB1InitiatingRegionPolicy
from .proposal_evaluator import ProposedEvent, ProposedEventEvaluator
from .state import MemoryRecord, RelationalConstraint, RelationalState, VertexId


def _relax_free_subset_to_equilibrium(
    state: RelationalState,
    free_vertices: list[VertexId],
    pinned_overrides: dict[VertexId, np.ndarray],
    max_iters: int = 200,
    tol: float = 1e-12,
) -> dict[VertexId, np.ndarray]:
    """
    Deterministically relax `free_vertices` to minimize total resolved relational mismatch
    holding all other vertices fixed (including `pinned_overrides`).
    Used purely as a controlled fixture measurement of multi-vertex patch accommodation capacity.
    """
    modes = {v: state.mode(v).copy() for v in state.vertices}
    for v, mv in pinned_overrides.items():
        modes[v] = mv / np.linalg.norm(mv)

    for _ in range(max_iters):
        max_shift = 0.0
        for v in free_vertices:
            r_vec = np.zeros(state.mode_dim, dtype=np.float64)
            for cid in state.incident_constraint_ids(v):
                c = state.constraint(cid)
                u = c.other_endpoint(v)
                r_vec += c.transport_into(v, modes[u])
            nrm = float(np.linalg.norm(r_vec))
            if nrm > 1e-12:
                m_next = r_vec / nrm
                max_shift = max(max_shift, float(np.linalg.norm(m_next - modes[v])))
                modes[v] = m_next
        if max_shift < tol:
            break

    out = dict(pinned_overrides)
    for v in free_vertices:
        out[v] = modes[v]
    return out


def _make_graph_state(
    vertices: list[str],
    edges: list[tuple[str, str, int]],
    dim: int = 4,
    init_modes: dict[str, np.ndarray] | None = None,
) -> RelationalState:
    e0 = np.zeros(dim, dtype=np.float64)
    e0[0] = 1.0
    modes = {v: (init_modes[v].copy() if init_modes and v in init_modes else e0.copy()) for v in vertices}
    cs = [
        RelationalConstraint(f"e_{i}_{u}_{v}", u, v, dim=dim, sign_bit=sb)
        for i, (u, v, sb) in enumerate(edges)
    ]
    return RelationalState(dim, modes, cs)


def _bfs_ball(state: RelationalState, root: VertexId, radius: int) -> list[VertexId]:
    dist = {root: 0}
    q = [root]
    out = [root]
    while q:
        cur = q.pop(0)
        if dist[cur] >= radius:
            continue
        for nb in state.neighbors(cur):
            if nb not in dist:
                dist[nb] = dist[cur] + 1
                out.append(nb)
                q.append(nb)
    return out


def run_fixture_c_connected_dependencies() -> dict[str, Any]:
    """
    Section 9 — Fixture C: Connected Constraint Dependencies.
    Compares chains, trees, triangles (flat & frustrated), cycles (flat & frustrated),
    cliques, and matched 3-regular graphs with distinct internal triangle clustering
    (`prism_K3xK2` vs `bipartite_K33`), across Scope 1 (focal only), Scope 2 (focal + 1-hop),
    and Scope 3 (focal + 2-hop / whole component), plus coherence-preserving & gauge controls.
    """
    pev = ProposedEventEvaluator(check_gauge_equivalence=True)
    theta_test = math.pi / 2.0  # 90 deg focal perturbation: 1 - cos(theta) = 1.0
    m_rot90 = np.array([0.0, 1.0, 0.0, 0.0], dtype=np.float64)

    graphs: dict[str, tuple[RelationalState, str, str]] = {}

    # 1. Chain P_7 (focal = v0 at one end vs v3 in middle; also test pinned outer ends!)
    p7_verts = [f"v{i}" for i in range(7)]
    p7_edges = [(f"v{i}", f"v{i+1}", 0) for i in range(6)]
    graphs["chain_P7_center_v3"] = (_make_graph_state(p7_verts, p7_edges), "v3", "v0")

    # 2. Binary tree (7 nodes: root r, children c0,c1, leaves l00,l01,l10,l11)
    t_verts = ["r", "c0", "c1", "l00", "l01", "l10", "l11"]
    t_edges = [
        ("r", "c0", 0), ("r", "c1", 0),
        ("c0", "l00", 0), ("c0", "l01", 0),
        ("c1", "l10", 0), ("c1", "l11", 0),
    ]
    graphs["tree_binary_7"] = (_make_graph_state(t_verts, t_edges), "r", "l11")

    # 3. Flat & frustrated triangles C_3
    c3_v = ["v0", "v1", "v2"]
    graphs["triangle_C3_flat"] = (
        _make_graph_state(c3_v, [("v0", "v1", 0), ("v1", "v2", 0), ("v2", "v0", 0)]),
        "v0",
        "v2",
    )
    # Frustrated C_3 relaxed to its ground state (total mismatch = 3*(1 - cos(pi/3)) = 1.5!)
    c3_frust_init = {
        "v0": np.array([1.0, 0.0, 0.0, 0.0]),
        "v1": np.array([0.5, math.sqrt(3.0) / 2.0, 0.0, 0.0]),
        "v2": np.array([-0.5, math.sqrt(3.0) / 2.0, 0.0, 0.0]),  # edge v2-v0 has sign_bit=1 (-I) -> <-v2, v0> = +0.5!
    }
    graphs["triangle_C3_frustrated"] = (
        _make_graph_state(c3_v, [("v0", "v1", 0), ("v1", "v2", 0), ("v2", "v0", 1)], init_modes=c3_frust_init),
        "v0",
        "v2",
    )

    # 4. Flat & frustrated 6-cycles C_6
    c6_v = [f"v{i}" for i in range(6)]
    graphs["cycle_C6_flat"] = (
        _make_graph_state(c6_v, [(f"v{i}", f"v{(i+1)%6}", 0) for i in range(6)]),
        "v0",
        "v3",
    )
    c6_frust_init = {
        f"v{i}": np.array([math.cos(math.pi * i / 6.0), math.sin(math.pi * i / 6.0), 0.0, 0.0])
        for i in range(6)
    }
    c6_f_edges = [(f"v{i}", f"v{(i+1)%6}", 1 if i == 5 else 0) for i in range(6)]
    graphs["cycle_C6_frustrated"] = (
        _make_graph_state(c6_v, c6_f_edges, init_modes=c6_frust_init),
        "v0",
        "v3",
    )

    # 5. Interconnected cluster K_5 (degree 4 everywhere)
    k5_v = [f"v{i}" for i in range(5)]
    k5_e = [(f"v{i}", f"v{j}", 0) for i in range(5) for j in range(i + 1, 5)]
    graphs["clique_K5"] = (_make_graph_state(k5_v, k5_e), "v0", "v4")

    # 6. Matched 3-regular 6-vertex graphs (|V|=6, |E|=9, every vertex has degree 3!):
    #    - Prism K_3 x K_2 (2 triangles: v0-v1-v2 and u0-u1-u2, plus rungs v_i - u_i)
    #    - Complete bipartite K_{3,3} (0 triangles: {a0,a1,a2} x {b0,b1,b2})
    prism_v = ["v0", "v1", "v2", "u0", "u1", "u2"]
    prism_e = [
        ("v0", "v1", 0), ("v1", "v2", 0), ("v2", "v0", 0),
        ("u0", "u1", 0), ("u1", "u2", 0), ("u2", "u0", 0),
        ("v0", "u0", 0), ("v1", "u1", 0), ("v2", "u2", 0),
    ]
    graphs["matched_3reg_prism_clustered"] = (_make_graph_state(prism_v, prism_e), "v0", "u2")

    k33_v = ["a0", "a1", "a2", "b0", "b1", "b2"]
    k33_e = [(f"a{i}", f"b{j}", 0) for i in range(3) for j in range(3)]
    graphs["matched_3reg_K33_triangle_free"] = (_make_graph_state(k33_v, k33_e), "a0", "b2")

    results_by_graph: dict[str, Any] = {}
    for gname, (st, focal, anchor_pin) in graphs.items():
        # Initial total graph mismatch
        init_total_L = sum(
            pev.mismatch_primitive.evaluate_constraint(
                st.constraint(cid), st.mode(st.constraint(cid).u), st.mode(st.constraint(cid).v)
            )
            for cid in st.constraint_ids
        )

        # Rotate `focal` by 90 deg in its local plane
        m_f0 = st.mode(focal)
        e_perp = np.array([-m_f0[1], m_f0[0], 0.0, 0.0], dtype=np.float64)
        if np.linalg.norm(e_perp) < 1e-12:
            e_perp = m_rot90
        else:
            e_perp /= np.linalg.norm(e_perp)
        m_target = e_perp  # 90 deg from m_f0

        # Scope 1: Only focal vertex changes
        p_s1 = ProposedEvent("SINGLE_MODE", initiating_vertices=(focal,), mode_updates={focal: m_target})
        r_s1 = pev.evaluate(st, p_s1, ignore_state_memory=True)

        # Scope 2: Focal fixed at m_target, immediate 1-hop neighbors N(focal) allowed to co-refine
        b1_nodes = _bfs_ball(st, focal, radius=1)
        free_1hop = [v for v in b1_nodes if v != focal]
        upd_s2 = _relax_free_subset_to_equilibrium(st, free_1hop, {focal: m_target})
        r_s2 = pev.evaluate(
            st,
            ProposedEvent("COORDINATED_MODES", initiating_vertices=(focal,), mode_updates=upd_s2),
            ignore_state_memory=True,
        )

        # Scope 3a (Free outer boundary): Focal + 2-hop ball B_2(focal) allowed to co-refine
        b2_nodes = _bfs_ball(st, focal, radius=2)
        free_2hop_unpinned = [v for v in b2_nodes if v != focal]
        upd_s3_free = _relax_free_subset_to_equilibrium(st, free_2hop_unpinned, {focal: m_target})
        r_s3_free = pev.evaluate(
            st,
            ProposedEvent("COORDINATED_MODES", initiating_vertices=(focal,), mode_updates=upd_s3_free),
            ignore_state_memory=True,
        )

        # Scope 3b (Pinned boundary node `anchor_pin`): separates boundary-condition resistance from event-scope resistance!
        free_all_pinned = [v for v in st.vertices if v not in (focal, anchor_pin)]
        upd_s3_pinned = _relax_free_subset_to_equilibrium(
            st, free_all_pinned, {focal: m_target, anchor_pin: st.mode(anchor_pin)}
        )
        r_s3_pinned = pev.evaluate(
            st,
            ProposedEvent("COORDINATED_MODES", initiating_vertices=(focal,), mode_updates=upd_s3_pinned),
            ignore_state_memory=True,
        )

        results_by_graph[gname] = {
            "n_vertices": st.n_vertices,
            "n_constraints": st.n_constraints,
            "focal_degree": st.degree(focal),
            "initial_graph_total_L": init_total_L,
            "scope_1_focal_only": {
                "write_count": len(r_s1.write_vertices),
                "affected_constraints": r_s1.affected_constraint_count,
                "B": r_s1.resolved_benefit_B,
                "R": r_s1.resolved_resistance_R,
                "delta_L": r_s1.net_resolved_mismatch_delta_L,
            },
            "scope_2_1hop_patch": {
                "write_count": len(r_s2.write_vertices),
                "affected_constraints": r_s2.affected_constraint_count,
                "B": r_s2.resolved_benefit_B,
                "R": r_s2.resolved_resistance_R,
                "delta_L": r_s2.net_resolved_mismatch_delta_L,
            },
            "scope_3a_2hop_free_boundary": {
                "write_count": len(r_s3_free.write_vertices),
                "affected_constraints": r_s3_free.affected_constraint_count,
                "B": r_s3_free.resolved_benefit_B,
                "R": r_s3_free.resolved_resistance_R,
                "delta_L": r_s3_free.net_resolved_mismatch_delta_L,
            },
            "scope_3b_full_patch_with_1_pinned_boundary": {
                "write_count": len(r_s3_pinned.write_vertices),
                "affected_constraints": r_s3_pinned.affected_constraint_count,
                "B": r_s3_pinned.resolved_benefit_B,
                "R": r_s3_pinned.resolved_resistance_R,
                "delta_L": r_s3_pinned.net_resolved_mismatch_delta_L,
            },
        }

    # Explicit analytical chain-length scaling test: open chain P_{L+1} of length L in {1, 2, 4, 8, 16}
    # with endpoints pinned at 0 and 90 deg -> exact minimum mismatch is L * (1 - cos(pi / (2L))) ~ pi^2 / (8L)!
    chain_pinned_scaling = []
    for length_edges in [1, 2, 4, 8, 16]:
        vs = [f"x{i}" for i in range(length_edges + 1)]
        es = [(f"x{i}", f"x{i+1}", 0) for i in range(length_edges)]
        st_c = _make_graph_state(vs, es)
        free_int = [f"x{i}" for i in range(1, length_edges)]
        upd_c = _relax_free_subset_to_equilibrium(
            st_c,
            free_int,
            {"x0": np.array([1.0, 0.0, 0.0, 0.0]), f"x{length_edges}": m_rot90},
            max_iters=1000,
        )
        rc = pev.evaluate(st_c, ProposedEvent("COORDINATED_MODES", mode_updates=upd_c), ignore_state_memory=True)
        exact_min = length_edges * (1.0 - math.cos((math.pi / 2.0) / length_edges))
        chain_pinned_scaling.append({
            "chain_edge_length": length_edges,
            "relaxed_delta_L": rc.net_resolved_mismatch_delta_L,
            "exact_harmonic_minimum": exact_min,
            "abs_error": abs(rc.net_resolved_mismatch_delta_L - exact_min),
        })

    # Control: Local frame gauge flip on `prism` (flip mode sign at v0 AND flip incident transport bits) -> zero resistance!
    st_prism = graphs["matched_3reg_prism_clustered"][0]
    inc_v0 = {cid: 1 - int(st_prism.constraint(cid).central_sign_bit or 0) for cid in st_prism.incident_constraint_ids("v0")}
    ev_gauge = pev.evaluate(
        st_prism,
        ProposedEvent("COORDINATED_JOINT", mode_updates={"v0": -st_prism.mode("v0")}, transport_updates=inc_v0),
        ignore_state_memory=True,
    )

    return {
        "matched_3regular_comparison_summary": {
            "prism_1hop_delta_L": results_by_graph["matched_3reg_prism_clustered"]["scope_2_1hop_patch"]["delta_L"],
            "K33_1hop_delta_L": results_by_graph["matched_3reg_K33_triangle_free"]["scope_2_1hop_patch"]["delta_L"],
            "explanation": (
                "Both graphs are 3-regular on 6 vertices (9 edges), so Scope-1 single-vertex resistance is identical "
                "(delta_L = 3.0). Under Scope-2 (1-hop ball B_1(v0), 4 vertices), in Prism the 3 neighbors of v0 share "
                "a triangle edge (v1-v2) inside B_1(v0) leaving only 4 cut edges to V\\B_1(v0), whereas in triangle-free "
                "K_{3,3} the 3 neighbors of a0 have ZERO internal edges among themselves and 6 cut edges to {a1,a2}!"
            ),
        },
        "frustration_vs_transport_cure": {
            "C3_frustrated_mode_only_floor_L": results_by_graph["triangle_C3_frustrated"]["initial_graph_total_L"],
            "C6_frustrated_mode_only_floor_L": results_by_graph["cycle_C6_frustrated"]["initial_graph_total_L"],
        },
        "pinned_chain_length_scaling": chain_pinned_scaling,
        "local_frame_gauge_control_on_prism": {
            "B": ev_gauge.resolved_benefit_B,
            "R": ev_gauge.resolved_resistance_R,
            "delta_L": ev_gauge.net_resolved_mismatch_delta_L,
            "is_local_frame_gauge_equivalence": ev_gauge.is_local_frame_gauge_equivalence,
        },
        "graphs": results_by_graph,
    }


def run_fixture_d_memory_types() -> dict[str, Any]:
    """
    Section 10 — Fixture D: Structural (D1) vs Historical (D2) vs Hidden Relational (D3) Memory.
    """
    pev = ProposedEventEvaluator()
    nev = NeighborhoodEvaluator()
    e0 = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
    e1 = np.array([0.0, 1.0, 0.0, 0.0], dtype=np.float64)

    # -------------------------------------------------------------------------
    # D1: Structural Memory Without Historical Anchors
    # -------------------------------------------------------------------------
    d1_cases: list[dict[str, Any]] = []
    for n_clique in [2, 4, 7, 13]:  # internal degree k = n_clique - 1 in {1, 3, 6, 12}
        vs = [f"v{i}" for i in range(n_clique)]
        es = [(f"v{i}", f"v{j}", 0) for i in range(n_clique) for j in range(i + 1, n_clique)]
        st_coh = _make_graph_state(vs, es)
        # Apply 60-deg perturbation to v0 (1 - cos 60 = 0.5)
        m_60 = np.array([0.5, math.sqrt(3.0) / 2.0, 0.0, 0.0])
        ev_perturb = pev.evaluate(st_coh, ProposedEvent("SINGLE_MODE", mode_updates={"v0": m_60}), ignore_state_memory=True)

        st_pert = st_coh.with_updates(mode_updates={"v0": m_60})
        # Candidate 1: Perturbed v0 snaps back to +e0 (restoration)
        ev_restore = pev.evaluate(st_pert, ProposedEvent("SINGLE_MODE", mode_updates={"v0": e0}), ignore_state_memory=True)
        # Candidate 2: Coherent neighbor v1 conforms to v0's perturbed direction m_60 (contagion)
        ev_contagion = pev.evaluate(st_pert, ProposedEvent("SINGLE_MODE", mode_updates={"v1": m_60}), ignore_state_memory=True)
        # Candidate 3: Collective rigid rotation of entire clique to m_60 from coherent state
        ev_collective = pev.evaluate(
            st_coh,
            ProposedEvent("COORDINATED_MODES", mode_updates={v: m_60 for v in vs}),
            ignore_state_memory=True,
        )

        d1_cases.append({
            "topology": f"K_{n_clique}",
            "degree_k": n_clique - 1,
            "perturbation_cost_delta_L": ev_perturb.net_resolved_mismatch_delta_L,
            "restore_v0_to_cluster": {
                "B": ev_restore.resolved_benefit_B,
                "R": ev_restore.resolved_resistance_R,
                "delta_L": ev_restore.net_resolved_mismatch_delta_L,
            },
            "neighbor_v1_conforms_to_perturbed_v0": {
                "B": ev_contagion.resolved_benefit_B,
                "R": ev_contagion.resolved_resistance_R,
                "delta_L": ev_contagion.net_resolved_mismatch_delta_L,
            },
            "collective_rigid_rotation_delta_L": ev_collective.net_resolved_mismatch_delta_L,
        })

    # Contrast D1 on a Star S_7 when HUB is perturbed vs when LEAF is perturbed:
    # When HUB is perturbed to m_60, each leaf has degree 1 (0 mutual edges among leaves!), so leaves conform with R=0!
    s7_v = ["hub"] + [f"lf{i}" for i in range(6)]
    s7_e = [("hub", f"lf{i}", 0) for i in range(6)]
    m_60 = np.array([0.5, math.sqrt(3.0) / 2.0, 0.0, 0.0])
    st_s7_hub_pert = _make_graph_state(s7_v, s7_e).with_updates(mode_updates={"hub": m_60})
    ev_s7_leaf_follows_hub = pev.evaluate(
        st_s7_hub_pert, ProposedEvent("SINGLE_MODE", mode_updates={"lf0": m_60}), ignore_state_memory=True
    )

    # -------------------------------------------------------------------------
    # D2: Explicit Historical Memory (Identical Resolved Current State, Distinct Histories)
    # -------------------------------------------------------------------------
    k6_v = [f"v{i}" for i in range(6)]
    k6_e = [(f"v{i}", f"v{j}", 0) for i in range(6) for j in range(i + 1, 6)]
    gamma_d2 = 0.25

    # History A: Initialized at +e0 with anchors +e0; stays at +e0.
    st_hist_a = RelationalState(
        4,
        {v: e0.copy() for v in k6_v},
        [RelationalConstraint(f"e_{i}_{u}_{v}", u, v, 4, sign_bit=0) for i, (u, v, _) in enumerate(k6_e)],
        memory={v: MemoryRecord(e0.copy(), gamma=gamma_d2, provenance="history_A_stationary") for v in k6_v},
    )

    # History B: Initialized at +e1 (anchors at +e1), then explicitly evolved through 3 collective transitions
    # (+e1 -> 60 deg -> 30 deg -> +e0) updating adaptive EMA anchors with eta = 0.25 at each step!
    h_b = e1.copy()
    for ang in [math.pi / 3.0, math.pi / 6.0, 0.0]:
        m_step = math.cos(ang) * e0 + math.sin(ang) * e1
        h_b = (1.0 - 0.25) * h_b + 0.25 * m_step
        h_b = h_b / np.linalg.norm(h_b)
    st_hist_b = RelationalState(
        4,
        {v: e0.copy() for v in k6_v},
        [RelationalConstraint(f"e_{i}_{u}_{v}", u, v, 4, sign_bit=0) for i, (u, v, _) in enumerate(k6_e)],
        memory={v: MemoryRecord(h_b.copy(), gamma=gamma_d2, provenance="history_B_ema_from_e1") for v in k6_v},
    )

    # Verify current modes & transports of st_hist_a and st_hist_b are BIT-FOR-BIT IDENTICAL!
    modes_identical = all(np.array_equal(st_hist_a.mode(v), st_hist_b.mode(v)) for v in k6_v)
    trans_identical = all(
        np.array_equal(st_hist_a.constraint(cid).u_to_v, st_hist_b.constraint(cid).u_to_v)
        for cid in st_hist_a.constraint_ids
    )
    assert modes_identical and trans_identical

    # Offer identical probe proposals: rotate v0 by +45 deg toward +e1 vs -45 deg toward -e1
    p_plus = ProposedEvent("SINGLE_MODE", initiating_vertices=("v0",), mode_updates={"v0": (e0 + e1) / math.sqrt(2.0)})
    p_minus = ProposedEvent("SINGLE_MODE", initiating_vertices=("v0",), mode_updates={"v0": (e0 - e1) / math.sqrt(2.0)})

    # History-independent evaluation (`ignore_state_memory=True`) MUST be bit-identical!
    ra_plus_nomem = pev.evaluate(st_hist_a, p_plus, ignore_state_memory=True)
    rb_plus_nomem = pev.evaluate(st_hist_b, p_plus, ignore_state_memory=True)
    history_indep_exact = (
        ra_plus_nomem.net_resolved_mismatch_delta_L == rb_plus_nomem.net_resolved_mismatch_delta_L
        and ra_plus_nomem.affected_pure_rel_score_delta == rb_plus_nomem.affected_pure_rel_score_delta
    )

    # Anchor-including evaluations differ strictly via retained H_v!
    ra_plus_mem = pev.evaluate(st_hist_a, p_plus, ignore_state_memory=False)
    ra_minus_mem = pev.evaluate(st_hist_a, p_minus, ignore_state_memory=False)
    rb_plus_mem = pev.evaluate(st_hist_b, p_plus, ignore_state_memory=False)
    rb_minus_mem = pev.evaluate(st_hist_b, p_minus, ignore_state_memory=False)

    # Also test collective rotation of all 6 vertices toward +e1: pure relational delta_L = 0, historical delta_L_mem < 0 in B!
    p_coll_e1 = ProposedEvent("COORDINATED_MODES", mode_updates={v: e1.copy() for v in k6_v})
    ra_coll = pev.evaluate(st_hist_a, p_coll_e1, ignore_state_memory=False)
    rb_coll = pev.evaluate(st_hist_b, p_coll_e1, ignore_state_memory=False)

    # -------------------------------------------------------------------------
    # D3: Hidden Relational Structure (Identical Coarse Subgraph, Different Unresolved Subgraphs)
    # -------------------------------------------------------------------------
    d3_cases: list[dict[str, Any]] = []
    # Coarse visible graph: 3-vertex path `c_left - focal - c_right` all aligned at +e0
    st_coarse_only = _make_graph_state(["c_left", "focal", "c_right"], [("c_left", "focal", 0), ("focal", "c_right", 0)])
    ev_coarse = pev.evaluate(
        st_coarse_only,
        ProposedEvent("SINGLE_MODE", initiating_vertices=("focal",), mode_updates={"focal": e1}),
        ignore_state_memory=True,
    )

    for m_hidden in [0, 4, 12]:
        vs_h = ["c_left", "focal", "c_right"] + [f"h{i}" for i in range(m_hidden)]
        # Case 1: Hidden nodes form a rigid mutual clique K_{m_hidden} attached to `focal`
        es_clique = [("c_left", "focal", 0), ("focal", "c_right", 0)]
        es_clique += [("focal", f"h{i}", 0) for i in range(m_hidden)]
        es_clique += [(f"h{i}", f"h{j}", 0) for i in range(m_hidden) for j in range(i + 1, m_hidden)]
        st_hc = _make_graph_state(vs_h, es_clique)

        # Case 2: Hidden nodes are uncrosslinked degree-1 leaves attached ONLY to `focal`
        es_leaves = [("c_left", "focal", 0), ("focal", "c_right", 0)] + [("focal", f"h{i}", 0) for i in range(m_hidden)]
        st_hl = _make_graph_state(vs_h, es_leaves)

        # Case 3: Hidden clique ALSO tethered to coarse boundary (`c_left` and `c_right`), i.e. multi-point bridged!
        es_bridged = list(es_clique)
        for i in range(m_hidden):
            es_bridged.append(("c_left" if i % 2 == 0 else "c_right", f"h{i}", 0))
        st_hb = _make_graph_state(vs_h, es_bridged)

        # Frozen single-step perturbation of `focal` -> +e1
        ev_hc_frozen = pev.evaluate(st_hc, ProposedEvent("SINGLE_MODE", mode_updates={"focal": e1}), ignore_state_memory=True)
        ev_hl_frozen = pev.evaluate(st_hl, ProposedEvent("SINGLE_MODE", mode_updates={"focal": e1}), ignore_state_memory=True)

        # Relaxed response when hidden nodes are allowed to co-refine (holding coarse neighbors c_left, c_right at +e0 and focal at +e1!)
        hid_nodes = [f"h{i}" for i in range(m_hidden)]
        upd_hc_rel = _relax_free_subset_to_equilibrium(
            st_hc, hid_nodes, {"focal": e1, "c_left": e0, "c_right": e0}
        )
        upd_hl_rel = _relax_free_subset_to_equilibrium(
            st_hl, hid_nodes, {"focal": e1, "c_left": e0, "c_right": e0}
        )
        upd_hb_rel = _relax_free_subset_to_equilibrium(
            st_hb, hid_nodes, {"focal": e1, "c_left": e0, "c_right": e0}
        )
        ev_hc_rel = pev.evaluate(st_hc, ProposedEvent("COORDINATED_MODES", mode_updates=upd_hc_rel), ignore_state_memory=True)
        ev_hl_rel = pev.evaluate(st_hl, ProposedEvent("COORDINATED_MODES", mode_updates=upd_hl_rel), ignore_state_memory=True)
        ev_hb_rel = pev.evaluate(st_hb, ProposedEvent("COORDINATED_MODES", mode_updates=upd_hb_rel), ignore_state_memory=True)

        d3_cases.append({
            "hidden_node_count": m_hidden,
            "coarse_apparent_delta_L": ev_coarse.net_resolved_mismatch_delta_L,
            "full_frozen_delta_L_hidden_clique": ev_hc_frozen.net_resolved_mismatch_delta_L,
            "full_frozen_delta_L_hidden_leaves": ev_hl_frozen.net_resolved_mismatch_delta_L,
            "full_relaxed_delta_L_floating_hidden_clique": ev_hc_rel.net_resolved_mismatch_delta_L,
            "full_relaxed_delta_L_hidden_leaves": ev_hl_rel.net_resolved_mismatch_delta_L,
            "full_relaxed_delta_L_bridged_hidden_clique": ev_hb_rel.net_resolved_mismatch_delta_L,
        })

    return {
        "D1_structural_memory": {
            "clique_scaling": d1_cases,
            "star_hub_perturbed_leaf_conforms": {
                "B": ev_s7_leaf_follows_hub.resolved_benefit_B,
                "R": ev_s7_leaf_follows_hub.resolved_resistance_R,
                "delta_L": ev_s7_leaf_follows_hub.net_resolved_mismatch_delta_L,
            },
        },
        "D2_historical_memory": {
            "modes_and_transports_bit_identical": True,
            "history_independent_evaluator_bit_identical": history_indep_exact,
            "retained_anchor_B": h_b.tolist(),
            "history_A_plus45_vs_minus45_delta_total_with_mem": [
                ra_plus_mem.net_total_with_memory_delta,
                ra_minus_mem.net_total_with_memory_delta,
            ],
            "history_B_plus45_vs_minus45_delta_total_with_mem": [
                rb_plus_mem.net_total_with_memory_delta,
                rb_minus_mem.net_total_with_memory_delta,
            ],
            "collective_rotation_to_e1_net_delta_with_mem": {
                "pure_relational_delta_L": ra_coll.net_resolved_mismatch_delta_L,
                "history_A_delta_mem": ra_coll.net_memory_delta_L_mem,
                "history_B_delta_mem": rb_coll.net_memory_delta_L_mem,
            },
        },
        "D3_hidden_relational_structure": d3_cases,
    }
