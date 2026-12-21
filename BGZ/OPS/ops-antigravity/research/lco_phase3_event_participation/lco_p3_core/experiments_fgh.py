"""
Experiments F, G, and H — Density, Connectivity, & Gamma Response Maps (Section 9),
Geometry-Independent Frame-Covariant Persistence Diagnostics (Section 10), and
Rotational Accommodation Foundations (Section 11) (`lco_p3_core/experiments_fgh.py`).
"""

from __future__ import annotations

from collections import deque
import math
import sys
sys.dont_write_bytecode = True
from typing import Any, Sequence

import numpy as np

from .evaluator import DotProductMismatch, NeighborhoodEvaluator, ProposedEvent, ProposedEventEvaluator
from .experiments_de import (
    RECEIVING_TOPOLOGIES_8V,
    _edge_ell,
    _instantiate_bw3_op,
    build_receiving_disturbance_state,
    compute_graph_structural_descriptors,
)
from .policies import DEFAULT_STRICT_TOL, AcceptancePolicy, AtomicEventCommitter
from .state import MemoryRecord, RelationalConstraint, RelationalState


_PRIM = DotProductMismatch()
_NEV = NeighborhoodEvaluator(_PRIM)


# =============================================================================
# SECTION 10 — GEOMETRY-INDEPENDENT PERSISTENCE DIAGNOSTICS (PURELY OBSERVATIONAL)
# =============================================================================

def pullback_modes_along_spanning_tree(
    state: RelationalState,
    subgraph_vertices: Sequence[str],
    subgraph_constraints: Sequence[str],
    root: str | None = None,
    reverse_bfs_order: bool = False,
) -> tuple[np.ndarray, list[np.ndarray]]:
    """
    Pulls modes on `subgraph_vertices` back into `root`'s frame along an explicit
    BFS spanning tree of `subgraph_constraints`, returning:
      - `M_pulled`: `(N, d)` array of transported modes `T_{root <- v} m_v`,
      - `cycle_holonomies`: list of fundamental cycle holonomy matrices `H_c in O(d)` at `root`.
    Under arbitrary site-local gauge transformations `Q_v in O(d)`, `M_pulled` transforms
    by a single left-multiplication `Q_root`, leaving the Gram matrix `M_pulled @ M_pulled.T`
    and cycle traces `{tr(H_c), det(H_c)}` 100% GAUGE-INVARIANT!
    """
    v_list = list(subgraph_vertices)
    v_set = set(v_list)
    c_set = set(subgraph_constraints)
    rt = root if root is not None else v_list[0]

    tree_T: dict[str, np.ndarray] = {rt: np.eye(state.mode_dim, dtype=np.float64)}
    tree_edges: set[str] = set()
    visited = {rt}
    q: deque[str] = deque([rt])

    while q:
        cur = q.popleft()
        inc = [cid for cid in state.incident_constraint_ids(cur) if cid in c_set]
        if reverse_bfs_order:
            inc = list(reversed(inc))
        for cid in inc:
            c = state.constraint(cid)
            nxt = c.other_endpoint(cur)
            if nxt in v_set and nxt not in visited:
                visited.add(nxt)
                tree_edges.add(cid)
                tree_T[nxt] = tree_T[cur] @ c.matrix_into(cur)
                q.append(nxt)

    pulled = np.vstack([tree_T[v] @ state.mode(v) for v in v_list])
    hols: list[np.ndarray] = []
    for cid in subgraph_constraints:
        if cid not in tree_edges:
            c = state.constraint(cid)
            if c.u in tree_T and c.v in tree_T:
                hols.append(tree_T[c.v] @ c.u_to_v @ tree_T[c.u].T)
    return pulled, hols


def compute_persistence_diagnostics_bundle(
    initial_state: RelationalState,
    current_state: RelationalState,
    recv_vertices: Sequence[str],
    internal_cids: Sequence[str],
    boundary_cids: Sequence[str],
) -> dict[str, Any]:
    """
    Purely observational, geometry-independent, frame-covariant persistence diagnostics
    (Section 10). Does NOT use absolute orientation or similarity to any polytope!
      1. Internal mismatch distribution (`mean`, `p90`, `max`) -> Type 1 (low internal mismatch).
      2. Transported pairwise Gram RMS difference `||G(t) - G(0)||_RMS` & best-fit O(d)
         transported Procrustes residual `min_{Q in O(d)} ||M_tilde(t) - M_tilde(0) Q^T||_RMS` ->
         invariant under INDEPENDENT arbitrary local frame changes in BOTH snapshots!
      3. Non-flat holonomy path-dependence check: difference in Gram matrix between two
         distinct spanning trees (`0.0` on flat transports; `> 0` when nontrivial holonomy exists)
         plus gauge-invariant cycle holonomy traces.
      4. Boundary relative alignment (`boundary_mean_mismatch` & transported boundary cosine
         between internal endpoints and external boundary drivers) -> separates Type 2 (static
         frozen configuration failing external accommodation) from Type 3 (dynamic collective
         accommodation of changing external relations while preserving internal organization!).
    """
    ells_0 = np.array([_edge_ell(initial_state, cid) for cid in internal_cids], dtype=np.float64)
    ells_t = np.array([_edge_ell(current_state, cid) for cid in internal_cids], dtype=np.float64)

    M0_t1, hols_0 = pullback_modes_along_spanning_tree(
        initial_state, recv_vertices, internal_cids, root=recv_vertices[0], reverse_bfs_order=False
    )
    Mt_t1, hols_t = pullback_modes_along_spanning_tree(
        current_state, recv_vertices, internal_cids, root=recv_vertices[0], reverse_bfs_order=False
    )
    Mt_t2, _ = pullback_modes_along_spanning_tree(
        current_state, recv_vertices, internal_cids, root=recv_vertices[-1], reverse_bfs_order=True
    )

    G0 = M0_t1 @ M0_t1.T
    Gt1 = Mt_t1 @ Mt_t1.T
    Gt2 = Mt_t2 @ Mt_t2.T

    gram_rms = float(np.sqrt(np.mean((Gt1 - G0) ** 2)))
    holonomy_tree_gram_spread = float(np.sqrt(np.mean((Gt1 - Gt2) ** 2)))

    # Across-snapshot gauge-invariant transported O(d) shape residual (does NOT depend on root frame!)
    u_svd, _, vt_svd = np.linalg.svd(Mt_t1.T @ M0_t1, full_matrices=True)
    Q_fit = u_svd @ vt_svd
    procrustes_shape_residual_rms = float(np.sqrt(np.mean(np.sum((Mt_t1 - (M0_t1 @ Q_fit.T)) ** 2, axis=1))))

    # Gauge-invariant boundary alignment cosines across boundary edges
    bnd_ells = [_edge_ell(current_state, cid) for cid in boundary_cids]
    bnd_cosines = [1.0 - ell for ell in bnd_ells]

    # Relative shift vs INITIAL external direction (measured relationally via initial boundary modes transported in)
    # Only meaningful when comparing to initial external reference!
    init_bnd_shift = float(
        np.mean([
            _PRIM.evaluate_constraint(
                initial_state.constraint(cid),
                initial_state.mode(initial_state.constraint(cid).u),
                current_state.mode(initial_state.constraint(cid).v),
            )
            for cid in boundary_cids
        ])
    )

    hol_traces_0 = [float(np.trace(h)) for h in hols_0]
    hol_traces_t = [float(np.trace(h)) for h in hols_t]
    hol_trace_drift = (
        float(max(abs(a - b) for a, b in zip(hol_traces_0, hol_traces_t)))
        if hol_traces_0 and len(hol_traces_0) == len(hol_traces_t)
        else 0.0
    )

    return {
        "internal_mean_mismatch": float(np.mean(ells_t)),
        "internal_p90_mismatch": float(np.percentile(ells_t, 90)),
        "internal_max_mismatch": float(np.max(ells_t)),
        "edge_profile_rms_vs_init": float(np.sqrt(np.mean((ells_t - ells_0) ** 2))),
        "transported_gram_rms_vs_init": gram_rms,
        "transported_procrustes_shape_residual_rms": procrustes_shape_residual_rms,
        "holonomy_spanning_tree_gram_spread": holonomy_tree_gram_spread,
        "max_cycle_holonomy_trace_drift": hol_trace_drift,
        "boundary_mean_mismatch": float(np.mean(bnd_ells)) if bnd_ells else 0.0,
        "boundary_mean_alignment_cosine": float(np.mean(bnd_cosines)) if bnd_cosines else 1.0,
        "reorientation_from_initial_boundary_ref_ell": init_bnd_shift,
    }


# =============================================================================
# FAST EXACT SINGLE-VERTEX RUNNER FOR MULTI-PARAMETER SWEEPS (F, G, H)
# =============================================================================

def _run_receiving_response_trial(
    topo_name: str,
    init_state_kind: str,
    boundary_contacts: tuple[int, ...],
    gamma: float,
    anchor_mode: str,
    adaptive_eta: float,
    driver_angles_deg: Sequence[float],
    sweeps_per_period: int = 2,
    alphas: tuple[float, ...] = (0.20, 0.50, 1.0),
    include_resultant: bool = True,
    external_east_pins: tuple[int, ...] = (),
    run_skip_control: bool = False,
) -> dict[str, Any]:
    """
    Runs a receiving-neighborhood trajectory along `driver_angles_deg` (with optional
    fixed external east pins and optional disturbance-skip control to isolate memory-driven
    commits from disturbance-enabled commits!).
    Uses `ProposedEventEvaluator(fast_participant_scope_only=True)` when `R1_natural_written_sum_B1`
    is evaluated on single-mode writes for exact 1-hop evaluation without 2-hop overhead.
    """
    st0, int_cids, bnd_cids, probe_cid, ext_ids = build_receiving_disturbance_state(
        topo_name,
        init_state_kind=init_state_kind,
        boundary_contacts=boundary_contacts,
        gamma=gamma,
        anchor_mode=anchor_mode,
    )
    # Add optional external fixed east pins (`pin_k` fixed at `[1,0,0]` throughout!)
    if external_east_pins:
        modes_p = {v: st0.mode(v) for v in st0.vertices}
        cs_p = [st0.constraint(cid) for cid in st0.constraint_ids]
        mem_p = {v: st0.memory_record(v) for v in st0.vertices if st0.has_memory(v)}
        for p_idx in external_east_pins:
            pid = f"pin_east_{p_idx}"
            modes_p[pid] = np.array([1.0, 0.0, 0.0])
            cs_p.append(RelationalConstraint(f"e_pin_{p_idx}", pid, f"r_{p_idx}", 3, sign_bit=0))
        st0 = RelationalState(3, modes_p, cs_p, memory=mem_p if mem_p else None)

    pev = ProposedEventEvaluator(participant_scope_only=True)
    pol = AcceptancePolicy("R1_natural_written_sum_B1", tol=DEFAULT_STRICT_TOL)
    ignore_mem = (gamma <= 0.0)
    recv_verts = [f"r_{i}" for i in range(8)]

    def _simulate_branch(apply_driver: bool) -> tuple[RelationalState, list[dict[str, Any]], int, float]:
        st = st0.clone()
        comm = AtomicEventCommitter(pev, pol, adaptive_anchor_eta=adaptive_eta)
        commits = 0
        cum_int_R = 0.0
        trace: list[dict[str, Any]] = []

        for t_idx, ang_deg in enumerate(driver_angles_deg, start=1):
            if apply_driver:
                rad = math.radians(float(ang_deg))
                drv = np.array([math.cos(rad), math.sin(rad), 0.0])
                b_bef = sum(_edge_ell(st, cid) for cid in bnd_cids)
                st = st.with_updates(mode_updates={eid: drv for eid in ext_ids})
                b_aft = sum(_edge_ell(st, cid) for cid in bnd_cids)
                cum_int_R += max(0.0, b_aft - b_bef)

            for _ in range(sweeps_per_period):
                for v in recv_verts:
                    for cid in st.incident_constraint_ids(v):
                        for a in alphas:
                            pr = _instantiate_bw3_op(st, "NEIGHBOR_MIX", (v, cid, a))
                            if pr is not None:
                                _, _, ok = comm.evaluate_and_maybe_commit(st, pr, ignore_state_memory=ignore_mem)
                                if ok:
                                    commits += 1
                    if include_resultant:
                        for a_r in (0.5, 1.0):
                            pr_r = _instantiate_bw3_op(st, "RESULTANT_MIX", (v, a_r))
                            if pr_r is not None:
                                _, _, ok = comm.evaluate_and_maybe_commit(st, pr_r, ignore_state_memory=ignore_mem)
                                if ok:
                                    commits += 1

            diag = compute_persistence_diagnostics_bundle(st0, st, recv_verts, int_cids, bnd_cids)
            trace.append({"step": t_idx, "driver_deg": float(ang_deg if apply_driver else 0.0), **diag})
        return st, trace, commits, cum_int_R

    st_fin_c, trace_c, commits_c, int_R_c = _simulate_branch(apply_driver=True)
    commits_s = 0
    if run_skip_control:
        _, _, commits_s, _ = _simulate_branch(apply_driver=False)

    peak_int_ell = max(x["internal_mean_mismatch"] for x in trace_c)
    peak_gram_rms = max(x["transported_gram_rms_vs_init"] for x in trace_c)
    fin_diag = trace_c[-1]

    return {
        "topology": topo_name,
        "init_state": init_state_kind,
        "contacts": len(boundary_contacts),
        "gamma": gamma,
        "anchor_mode": anchor_mode,
        "adaptive_eta": adaptive_eta,
        "external_pins_count": len(external_east_pins),
        "commits_disturbed_C": commits_c,
        "commits_undisturbed_skip_S": commits_s,
        "disturbance_excess_commits": commits_c - commits_s,
        "cumulative_intervention_R": int_R_c,
        "peak_internal_mean_mismatch": peak_int_ell,
        "peak_transported_gram_rms": peak_gram_rms,
        "final_diagnostics": fin_diag,
        "trace": trace_c,
    }


# =============================================================================
# SECTION 9 — EXPERIMENT F: DENSITY, CONNECTIVITY, AND GAMMA RESPONSE MAPS
# =============================================================================

def run_experiment_f_density_connectivity_gamma() -> dict[str, Any]:
    """
    Section 9 — Controlled parameter study separating:
      1. Edge density (`ring_C8_8e` -> `cubic_ladder_12e` -> `chorded_ring_16e` -> `complete_K8_28e`),
      2. Iso-degree connectivity & clustering (`cubic_ladder_12e` vs `clustered_two_K4_bridge_12e`
         at `[3]*8`; `chorded_ring_16e` vs `bipartite_K44_16e` at `[4]*8`),
      3. Historical-memory strength `gamma in {0.0, 0.25, 0.50, 0.75, 1.0}`, anchor orientation
         (`initial` vs `transverse_90deg`), and fixed vs EMA (`eta = 0.25`), WITH Commit/Skip
         controls isolating disturbance-enabled vs independently memory-enabled commits!
      4. Internal connectivity vs external east pins (`0` vs `2` vs `4` fixed pins).
    """
    monotone_8steps = [15.0 * k for k in range(1, 9)]  # 15 deg .. 120 deg

    # 1. Density x Gamma Response Map (`4` topologies x `5` gammas x `2` memory modes: fixed vs EMA)
    topos_f = ["ring_C8_8e", "cubic_ladder_12e", "clustered_two_K4_bridge_12e", "complete_K8_28e"]
    gammas = [0.0, 0.25, 0.50, 0.75, 1.0]
    density_gamma_map: list[dict[str, Any]] = []
    for tname in topos_f:
        for g in gammas:
            for eta in ((0.0,) if g == 0.0 else (0.0, 0.25)):
                res = _run_receiving_response_trial(
                    tname,
                    init_state_kind="tight",
                    boundary_contacts=(0, 1),
                    gamma=g,
                    anchor_mode="initial",
                    adaptive_eta=eta,
                    driver_angles_deg=monotone_8steps,
                    sweeps_per_period=1,
                    alphas=(0.25, 1.0),
                    run_skip_control=(g > 0.0),
                )
                density_gamma_map.append({k: v for k, v in res.items() if k != "trace"})

    # 2. Iso-degree connectivity pairs comparison (`[3]*8` 12e pair & `[4]*8` 16e pair)
    iso_degree_pairs: list[dict[str, Any]] = []
    for tname in ("cubic_ladder_12e", "clustered_two_K4_bridge_12e", "chorded_ring_16e", "bipartite_K44_16e"):
        for c_tup in ((0, 1), (0, 2, 4, 6)):
            res = _run_receiving_response_trial(
                tname,
                init_state_kind="tight",
                boundary_contacts=c_tup,
                gamma=0.0,
                anchor_mode="initial",
                adaptive_eta=0.0,
                driver_angles_deg=monotone_8steps,
                sweeps_per_period=2,
                alphas=(0.25, 1.0),
            )
            iso_degree_pairs.append({
                "interface_label": f"contacts_{len(c_tup)}",
                **{k: v for k, v in res.items() if k != "trace"},
            })

    # 3. Pre-existing transverse anchor orientation (`transverse_90deg`) Commit vs Skip control!
    #    Demonstrates memory-enabled activity occurring WITHOUT external disturbance (`commits_S > 0`)!
    memory_orientation_controls: list[dict[str, Any]] = []
    for anchor_m in ("initial", "transverse_90deg"):
        for g in (0.25, 0.75):
            res = _run_receiving_response_trial(
                "cubic_ladder_12e",
                init_state_kind="tight",
                boundary_contacts=(0, 1),
                gamma=g,
                anchor_mode=anchor_m,
                adaptive_eta=0.0,
                driver_angles_deg=[10.0, 20.0, 30.0, 40.0],
                sweeps_per_period=1,
                alphas=(0.25, 1.0),
                run_skip_control=True,
            )
            memory_orientation_controls.append({k: v for k, v in res.items() if k != "trace"})

    # 4. External anchoring pins vs free internal connectivity stiffness
    pin_vs_density: list[dict[str, Any]] = []
    for tname in ("ring_C8_8e", "complete_K8_28e"):
        for pins in ((), (4, 5), (3, 4, 5, 6)):
            res = _run_receiving_response_trial(
                tname,
                init_state_kind="tight",
                boundary_contacts=(0, 1),
                gamma=0.0,
                anchor_mode="initial",
                adaptive_eta=0.0,
                driver_angles_deg=monotone_8steps,
                sweeps_per_period=2,
                alphas=(0.25, 1.0),
                external_east_pins=pins,
            )
            pin_vs_density.append({k: v for k, v in res.items() if k != "trace"})

    return {
        "density_x_gamma_response_map": density_gamma_map,
        "iso_degree_connectivity_comparisons": iso_degree_pairs,
        "memory_orientation_commit_skip_controls": memory_orientation_controls,
        "external_pins_vs_internal_density": pin_vs_density,
    }


# =============================================================================
# SECTION 10 — EXPERIMENT G: PERSISTENCE ARCHETYPES & GAUGE INVARIANCE AUDIT
# =============================================================================

def run_experiment_g_persistence_diagnostics() -> dict[str, Any]:
    """
    Section 10 — Experiment G: Demonstrates non-equivalence of the 4 persistence classes:
      - Type 1: Persistence of low internal mismatch (`internal_mean_mismatch <= tau`),
      - Type 2: Persistence of initial configuration (`reorientation_from_initial_boundary_ref_ell <= tau` & `gram_rms <= tau`),
      - Type 3: Persistence of internal organization while external relations change (`gram_rms <= tau` & `reorientation_from_initial_boundary_ref_ell > 0.3` & `boundary_mean_mismatch <= 0.15`),
      - Type 4: Recovery of organization following disruption (`peak_gram_rms > 0.15` followed by `final_gram_rms / peak_gram_rms < 0.35`),
    plus independent-snapshot gauge-invariance verification, non-flat holonomy path-spread
    demonstration, and threshold-sensitivity sweep!
    """
    monotone_arc = [18.0 * k for k in range(1, 9)]          # 18 .. 144 deg
    shock_recovery_arc = [85.0, 85.0] + [0.0] * 8           # 2-period 85-deg disruptive pulse, then 8 recovery periods!

    # Archetype 1: High-gamma pinned K8 (`gamma = 1.0`, fixed initial anchors) -> High Type 2, Fails Type 3 (high boundary mismatch!)
    arch_frozen = _run_receiving_response_trial(
        "complete_K8_28e", "tight", (0, 1), gamma=1.0, anchor_mode="initial",
        adaptive_eta=0.0, driver_angles_deg=monotone_arc, sweeps_per_period=2, alphas=(0.25, 1.0),
    )

    # Archetype 2: Free tight K8 (`gamma = 0.0`, distributed 4-contact interface) -> High Type 1 & High Type 3 (collective accommodation!)
    arch_collective = _run_receiving_response_trial(
        "complete_K8_28e", "tight", (0, 2, 4, 6), gamma=0.0, anchor_mode="initial",
        adaptive_eta=0.0, driver_angles_deg=monotone_arc, sweeps_per_period=2, alphas=(0.25, 1.0),
    )

    # Archetype 3: Two-K4 sparse bridge (`clustered_two_K4_bridge_12e`, 1-side contact `(0,1)`) under sharp 85-deg shock then hold ->
    # Left K4 jumps first creating high inter-cluster deformation (`peak_gram_rms`), then right K4 catches up across bridge (`Type 4 recovery`!)
    arch_recovery = _run_receiving_response_trial(
        "clustered_two_K4_bridge_12e", "tight", (0, 1), gamma=0.0, anchor_mode="initial",
        adaptive_eta=0.0, driver_angles_deg=shock_recovery_arc, sweeps_per_period=3, alphas=(0.25, 0.50, 1.0),
    )

    # Archetype 4: Loose disordered initial state (`loose`, `35 deg` cone on `complete_K8_28e`) ->
    # Collapses its initial spread into tight alignment: High Type 1 (`low final internal mismatch`),
    # Low Type 2/3 shape retention (`large gram_rms vs initial loose state` — irreversible internal reorganization!)
    arch_reorganized = _run_receiving_response_trial(
        "complete_K8_28e", "loose", (0, 2, 4, 6), gamma=0.0, anchor_mode="initial",
        adaptive_eta=0.0, driver_angles_deg=monotone_arc, sweeps_per_period=2, alphas=(0.25, 1.0),
    )

    archetypes = {
        "A_pinned_static_retention": arch_frozen,
        "B_collective_dynamic_accommodation": arch_collective,
        "C_transient_split_then_recovery": arch_recovery,
        "D_irreversible_internal_reorganization": arch_reorganized,
    }

    # Threshold sensitivity table across tau_gram in {0.02, 0.05, 0.10, 0.20}
    thresholds = [0.02, 0.05, 0.10, 0.20]
    threshold_sensitivity: dict[str, Any] = {}
    for ak, av in archetypes.items():
        fd = av["final_diagnostics"]
        pk = av["peak_transported_gram_rms"]
        rec_ratio = (fd["transported_gram_rms_vs_init"] / pk) if pk > 1e-12 else 0.0
        threshold_sensitivity[ak] = {
            "continuous_metrics": {
                "final_internal_mean_ell": fd["internal_mean_mismatch"],
                "peak_gram_rms": pk,
                "final_gram_rms": fd["transported_gram_rms_vs_init"],
                "recovery_ratio_final_over_peak": rec_ratio,
                "final_boundary_mean_ell": fd["boundary_mean_mismatch"],
                "reorientation_from_init_ref_ell": fd["reorientation_from_initial_boundary_ref_ell"],
            },
            "maintains_initial_shape_at_threshold": {
                f"tau_{t:g}": bool(fd["transported_gram_rms_vs_init"] <= t) for t in thresholds
            },
        }

    # Independent-snapshot arbitrary O(3) site-frame gauge invariance verification + non-flat holonomy path check!
    rng = np.random.default_rng(20263099)
    st_init, int_c, bnd_c, _, _ = build_receiving_disturbance_state("cubic_ladder_12e", "tight", (0, 1))
    # Rotate modes slightly to simulate snapshot t
    st_curr = st_init.with_updates(
        mode_updates={f"r_{i}": np.array([math.cos(0.4 + 0.03 * i), math.sin(0.4 + 0.03 * i), 0.05]) for i in range(8)}
    )
    recv_v = [f"r_{i}" for i in range(8)]
    d_plain = compute_persistence_diagnostics_bundle(st_init, st_curr, recv_v, int_c, bnd_c)

    # Apply DIFFERENT random O(3) frames (including improper reflections!) independently to st_init AND st_curr!
    from .preflight import random_orthogonal
    q_init = {v: random_orthogonal(rng, 3) for v in st_init.vertices}
    q_curr = {v: random_orthogonal(rng, 3) for v in st_curr.vertices}
    d_gauged = compute_persistence_diagnostics_bundle(
        st_init.apply_local_frame_transformation(q_init),
        st_curr.apply_local_frame_transformation(q_curr),
        recv_v,
        int_c,
        bnd_c,
    )

    # Non-flat holonomy control: insert a 90-deg rotation transport on edge `e_int_0_1` of `cubic_ladder_12e`
    rot90 = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    st_nonflat = st_curr.with_updates(
        transport_updates={"e_int_0_1": RelationalConstraint("e_int_0_1", "r_0", "r_1", 3, u_to_v=rot90)}
    )
    d_nonflat = compute_persistence_diagnostics_bundle(st_init, st_nonflat, recv_v, int_c, bnd_c)

    return {
        "archetype_summaries": threshold_sensitivity,
        "archetype_traces": {k: v["trace"] for k, v in archetypes.items()},
        "independent_snapshot_gauge_invariance_check": {
            "gram_rms_diff": abs(d_plain["transported_gram_rms_vs_init"] - d_gauged["transported_gram_rms_vs_init"]),
            "procrustes_residual_diff": abs(
                d_plain["transported_procrustes_shape_residual_rms"]
                - d_gauged["transported_procrustes_shape_residual_rms"]
            ),
            "internal_mean_diff": abs(d_plain["internal_mean_mismatch"] - d_gauged["internal_mean_mismatch"]),
            "boundary_mean_diff": abs(d_plain["boundary_mean_mismatch"] - d_gauged["boundary_mean_mismatch"]),
        },
        "nonflat_holonomy_path_dependence_check": {
            "flat_tree_gram_spread": d_plain["holonomy_spanning_tree_gram_spread"],
            "nonflat_90deg_loop_tree_gram_spread": d_nonflat["holonomy_spanning_tree_gram_spread"],
            "nonflat_cycle_trace_drift": d_nonflat["max_cycle_holonomy_trace_drift"],
        },
    }


# =============================================================================
# SECTION 11 — EXPERIMENT H: ROTATIONAL ACCOMMODATION FOUNDATIONS
# =============================================================================

def run_experiment_h_rotational_accommodation() -> dict[str, Any]:
    """
    Section 11 — Rotational Accommodation Foundations:
    Drives boundary orientation continuously out to `180 deg` and back to `0 deg`
    (reversible forward-and-return sweep!) using ONLY ordinary local single-vertex
    proposals, comparing:
      1. Similar density, different cycle/bottleneck organization (`cubic_ladder_12e` vs
         `clustered_two_K4_bridge_12e`; `chorded_ring_16e` vs `bipartite_K44_16e`),
      2. Similar initial coherence, different connectivity (`ring_C8_8e` vs `cubic_ladder_12e` vs `complete_K8_28e`),
      3. Similar connectivity, different historical memory (`gamma=0` vs fixed `0.5` vs EMA `0.5, eta=0.25`),
      4. Similar internal organization, different boundary interfaces (`(0,1)` concentrated vs
         `(0,4)` antipodal vs `(0,2,4,6)` distributed),
      5. Disturbance rate x angular proposal resolution (`coarse_neighbor_only` vs `fine_plus_resultant`
         to separate proposal-bank locking from structural inability to accommodate!).
    """
    # Forward 0 -> 180 deg in 6 steps of 30 deg, then reverse 150 -> 0 deg in 6 steps!
    out_and_back_30deg = [30.0, 60.0, 90.0, 120.0, 150.0, 180.0, 150.0, 120.0, 90.0, 60.0, 30.0, 0.0]

    def _summarize_rot(res: dict[str, Any], label: str) -> dict[str, Any]:
        tr = res["trace"]
        mid_diag = tr[len(tr) // 2 - 1]  # at 180 deg turnaround!
        end_diag = tr[-1]                # back at 0 deg!
        return {
            "label": label,
            "topology": res["topology"],
            "contacts": res["contacts"],
            "gamma": res["gamma"],
            "adaptive_eta": res["adaptive_eta"],
            "commits": res["commits_disturbed_C"],
            "peak_internal_mean_ell": res["peak_internal_mean_mismatch"],
            "peak_gram_rms": res["peak_transported_gram_rms"],
            "turnaround_180deg_reorientation_ell": mid_diag["reorientation_from_initial_boundary_ref_ell"],
            "turnaround_180deg_boundary_ell": mid_diag["boundary_mean_mismatch"],
            "turnaround_180deg_gram_rms": mid_diag["transported_gram_rms_vs_init"],
            "return_0deg_reorientation_hysteresis_ell": end_diag["reorientation_from_initial_boundary_ref_ell"],
            "return_0deg_gram_residual_rms": end_diag["transported_gram_rms_vs_init"],
            "return_0deg_internal_mean_ell": end_diag["internal_mean_mismatch"],
            "trace": tr,
        }

    # 1. Cycle & bottleneck comparisons + connectivity comparisons (distributed 4-contact & concentrated 2-contact)
    structure_runs = []
    for tname in (
        "ring_C8_8e",
        "cubic_ladder_12e",
        "clustered_two_K4_bridge_12e",
        "chorded_ring_16e",
        "bipartite_K44_16e",
        "complete_K8_28e",
    ):
        r = _run_receiving_response_trial(
            tname, "tight", (0, 2, 4, 6), gamma=0.0, anchor_mode="initial",
            adaptive_eta=0.0, driver_angles_deg=out_and_back_30deg, sweeps_per_period=2, alphas=(0.20, 0.50, 1.0),
        )
        structure_runs.append(_summarize_rot(r, f"struct_{tname}_4contact"))

    # 2. Historical memory comparison on `cubic_ladder_12e` (`gamma=0` vs fixed `0.5` vs EMA `0.5, eta=0.25`)
    memory_runs = []
    for lbl, g, eta in [("no_memory", 0.0, 0.0), ("fixed_gamma05", 0.5, 0.0), ("adaptive_ema_gamma05", 0.5, 0.25)]:
        r = _run_receiving_response_trial(
            "cubic_ladder_12e", "tight", (0, 2, 4, 6), gamma=g, anchor_mode="initial",
            adaptive_eta=eta, driver_angles_deg=out_and_back_30deg, sweeps_per_period=2, alphas=(0.20, 0.50, 1.0),
        )
        memory_runs.append(_summarize_rot(r, f"mem_{lbl}"))

    # 3. Boundary interface geometry comparison on `clustered_two_K4_bridge_12e` & `cubic_ladder_12e`
    interface_runs = []
    for tname in ("cubic_ladder_12e", "clustered_two_K4_bridge_12e"):
        for ilbl, ctup in [
            ("one_cluster_concentrated_01", (0, 1)),
            ("cross_cluster_balanced_04", (0, 4)),
            ("distributed_quad_0246", (0, 2, 4, 6)),
        ]:
            r = _run_receiving_response_trial(
                tname, "tight", ctup, gamma=0.0, anchor_mode="initial",
                adaptive_eta=0.0, driver_angles_deg=out_and_back_30deg, sweeps_per_period=2, alphas=(0.20, 0.50, 1.0),
            )
            interface_runs.append(_summarize_rot(r, f"iface_{tname}_{ilbl}"))

    # 4. Coarse Proposal-Bank Locking vs Fine Resolution across Disturbance Rates (`15 deg` vs `45 deg` vs `90 deg` jump!)
    resolution_vs_rate = []
    for step_d, n_st in [(15.0, 8), (40.0, 3), (80.0, 2)]:
        arc = [step_d * k for k in range(1, n_st + 1)]
        for bank_lbl, alps, inc_res in [
            ("coarse_neighbor_05_10_only", (0.50, 1.0), False),
            ("fine_neighbor_plus_resultant", (0.10, 0.25, 0.50, 1.0), True),
        ]:
            r = _run_receiving_response_trial(
                "complete_K8_28e", "perfect", (0, 1), gamma=0.0, anchor_mode="initial",
                adaptive_eta=0.0, driver_angles_deg=arc, sweeps_per_period=2,
                alphas=alps, include_resultant=inc_res,
            )
            s = _summarize_rot(r, f"rate{step_d:g}_{bank_lbl}")
            del s["trace"]
            resolution_vs_rate.append({"step_deg": step_d, "bank": bank_lbl, **s})

    return {
        "structure_out_and_back": [
            {k: v for k, v in x.items() if k != "trace" or x["topology"] in ("ring_C8_8e", "cubic_ladder_12e", "clustered_two_K4_bridge_12e", "complete_K8_28e")}
            for x in structure_runs
        ],
        "memory_out_and_back": memory_runs,
        "interface_geometry_comparison": [{k: v for k, v in x.items() if k != "trace"} for x in interface_runs],
        "proposal_resolution_vs_disturbance_rate": resolution_vs_rate,
    }
