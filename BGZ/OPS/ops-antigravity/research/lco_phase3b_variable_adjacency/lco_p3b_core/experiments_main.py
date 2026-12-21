"""
Main Phase 3B Variable-Adjacency Ensemble: Stage I Endogenous Formation, Candidate
Region Registration, Degree-Matched Rewired Twins, and Four-Branch Stage II Rotational
Disturbance, Reversal, & Recovery (`lco_p3b_core/experiments_main.py`).

Zero teleology:
  - Generic unlabeled simple graphs (`N = 12` in R^3, `sparse_start` |E0|=14 and
    `dense_start` |E0|=24, plus degree-preserving Maslov-Sneppen rewired twins).
  - Slot capacities and random anchors sampled from dedicated independent RNG streams.
  - All candidate regions (including dissolved/fragmented runs) retained in all tables
    with explicit lost-edge denominators.
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import networkx as nx
import numpy as np

from .operators import (
    EpisodeLedgerRecorder,
    MacroCycleConfig,
    count_exhaustion_diagnostics,
    run_macro_cycle,
)
from .postrun_taxonomy import (
    check_finer_or_two_write_unlocking,
    compute_coherence_degree_association,
    evaluate_registered_region_retention,
    register_candidate_regions,
)
from .state import EdgeRecord, MemoryRecord, VariableAdjacencyState, normalize_unit_vector


def rodrigues_rotation_3d(axis: np.ndarray, angle_rad: float) -> np.ndarray:
    u = normalize_unit_vector(axis)
    ux, uy, uz = float(u[0]), float(u[1]), float(u[2])
    c = math.cos(float(angle_rad))
    s = math.sin(float(angle_rad))
    one_c = 1.0 - c
    return np.array(
        [
            [c + ux * ux * one_c, ux * uy * one_c - uz * s, ux * uz * one_c + uy * s],
            [uy * ux * one_c + uz * s, c + uy * uy * one_c, uy * uz * one_c - ux * s],
            [uz * ux * one_c - uy * s, uz * uy * one_c + ux * s, c + uz * uz * one_c],
        ],
        dtype=np.float64,
    )


def generate_bounded_degree_connected_simple_graph(
    n_vertices: int,
    n_edges: int,
    max_initial_degree: int,
    seed: int,
) -> list[tuple[int, int]]:
    """
    Generate a generic unlabeled connected simple graph on `0 .. n_vertices - 1`
    with exact `n_edges` and max vertex degree `<= max_initial_degree`.
    """
    rng = np.random.default_rng(seed)
    for _ in range(500):
        # Start from a random bounded-degree spanning tree (random permutation path + random tree swaps)
        perm = rng.permutation(n_vertices).tolist()
        g = nx.Graph()
        g.add_nodes_from(range(n_vertices))
        edge_order: list[tuple[int, int]] = []

        # Build random spanning tree respecting max_initial_degree
        in_tree = [perm[0]]
        for nxt in perm[1:]:
            eligible_parents = [u for u in in_tree if g.degree(u) < max_initial_degree]
            parent = int(eligible_parents[int(rng.integers(0, len(eligible_parents)))])
            g.add_edge(parent, nxt)
            edge_order.append((parent, nxt))
            in_tree.append(nxt)

        # Add remaining random chords respecting simple-graph and max_initial_degree
        all_candidates = [
            (i, j)
            for i in range(n_vertices)
            for j in range(i + 1, n_vertices)
            if not g.has_edge(i, j)
        ]
        rng.shuffle(all_candidates)
        for u, v in all_candidates:
            if g.number_of_edges() >= n_edges:
                break
            if g.degree(u) < max_initial_degree and g.degree(v) < max_initial_degree:
                g.add_edge(u, v)
                edge_order.append((u, v))

        if g.number_of_edges() == n_edges and nx.is_connected(g):
            return edge_order
    raise RuntimeError(f"Could not construct bounded simple graph (N={n_vertices}, E={n_edges}).")


def maslov_sneppen_degree_matched_rewire(
    edge_pairs: list[tuple[int, int]],
    n_vertices: int,
    seed: int,
    n_swaps_target: int = 40,
) -> list[tuple[int, int]]:
    """
    Exact degree-sequence-preserving Maslov-Sneppen double-edge swap rewiring
    maintaining simple-graph connectedness (`Decision 4` degree-matched control).
    """
    rng = np.random.default_rng(seed)
    g = nx.Graph()
    g.add_nodes_from(range(n_vertices))
    for u, v in edge_pairs:
        g.add_edge(u, v)

    orig_deg = [g.degree(i) for i in range(n_vertices)]
    swaps_done = 0
    attempts = 0
    edges_list = list(g.edges())

    while swaps_done < n_swaps_target and attempts < 800 and len(edges_list) >= 2:
        attempts += 1
        i1, i2 = rng.choice(len(edges_list), size=2, replace=False)
        u, v = edges_list[int(i1)]
        x, y = edges_list[int(i2)]
        if rng.random() < 0.5:
            x, y = y, x
        if len({u, v, x, y}) < 4:
            continue
        if g.has_edge(u, x) or g.has_edge(v, y):
            continue
        g.remove_edge(u, v)
        g.remove_edge(x, y)
        g.add_edge(u, x)
        g.add_edge(v, y)
        if nx.is_connected(g):
            edges_list = list(g.edges())
            swaps_done += 1
        else:
            g.remove_edge(u, x)
            g.remove_edge(v, y)
            g.add_edge(u, v)
            g.add_edge(x, y)

    assert [g.degree(i) for i in range(n_vertices)] == orig_deg
    # Preserve deterministic creation order from swapped edge list
    return [(int(a), int(b)) for a, b in edges_list]


def assign_independent_slot_capacities(
    n_vertices: int,
    initial_degrees: dict[int, int],
    density_class: str,
    cap_regime: str,
    seed: int,
) -> dict[int, int]:
    """
    Assign integer slot capacities `kappa(v)` strictly independently of mode alignment
    and memory weight `gamma` (`Decision 4`).
    """
    if cap_regime == "tight_cap":
        val = 4 if density_class == "sparse_start" else 5
        return {v: max(val, initial_degrees[v]) for v in range(n_vertices)}
    if cap_regime == "moderate_cap":
        val = 6 if density_class == "sparse_start" else 7
        return {v: max(val, initial_degrees[v]) for v in range(n_vertices)}
    if cap_regime == "ample_cap":
        val = 8 if density_class == "sparse_start" else 10
        return {v: max(val, initial_degrees[v]) for v in range(n_vertices)}
    if cap_regime == "heterogeneous_independent":
        rng_cap = np.random.default_rng(9000 + int(seed))
        draws = rng_cap.integers(4, 8, size=n_vertices)
        return {v: max(int(draws[v]), initial_degrees[v]) for v in range(n_vertices)}
    raise ValueError(f"Unknown cap_regime {cap_regime!r}.")


def build_initial_condition(
    density_class: str,
    rewired_twin: bool,
    mode_prep: str,
    memory_regime: str,
    cap_regime: str,
    seed: int,
    gamma_override: float | None = None,
) -> tuple[VariableAdjacencyState, dict[str, Any]]:
    """
    Construct a seeded `N = 12` initial `VariableAdjacencyState` in R^3.
    """
    n_v = 12
    n_e = 14 if density_class == "sparse_start" else 24
    max_deg0 = 4 if density_class == "sparse_start" else 5

    base_pairs = generate_bounded_degree_connected_simple_graph(
        n_vertices=n_v,
        n_edges=n_e,
        max_initial_degree=max_deg0,
        seed=1000 + int(seed) + (0 if density_class == "sparse_start" else 500),
    )
    edge_pairs = (
        maslov_sneppen_degree_matched_rewire(base_pairs, n_vertices=n_v, seed=2000 + int(seed))
        if rewired_twin
        else base_pairs
    )

    deg0 = {i: 0 for i in range(n_v)}
    for u, v in edge_pairs:
        deg0[u] += 1
        deg0[v] += 1

    caps = assign_independent_slot_capacities(
        n_vertices=n_v,
        initial_degrees=deg0,
        density_class=density_class,
        cap_regime=cap_regime,
        seed=seed,
    )

    rng_m = np.random.default_rng(3000 + int(seed) + (0 if mode_prep == "tight_modes" else 300))
    modes: dict[int, np.ndarray] = {}
    if mode_prep == "tight_modes":
        cone_rad = math.radians(8.0)
        for i in range(n_v):
            perp = rng_m.normal(size=3)
            perp[0] = 0.0
            perp = perp / max(1e-12, float(np.linalg.norm(perp)))
            ang = float(rng_m.uniform(0.2, 1.0)) * cone_rad
            modes[i] = normalize_unit_vector(np.array([math.cos(ang), 0.0, 0.0]) + math.sin(ang) * perp)
        hol_angle_deg = 6.0
    elif mode_prep == "loose_modes":
        # Competing local directional domains (~85 deg apart with 22 deg intra-domain scatter)
        # so within-domain open wedges pass theta_birth while cross-domain bridges face pruning!
        scatter_rad = math.radians(22.0)
        perm_dom = rng_m.permutation(n_v).tolist()
        dom_a = set(perm_dom[:7])
        for i in range(n_v):
            base_dir = np.array([1.0, 0.0, 0.0]) if i in dom_a else np.array([0.08, 0.9968, 0.0])
            base_dir = base_dir / np.linalg.norm(base_dir)
            noise = rng_m.normal(size=3)
            noise = noise - np.dot(noise, base_dir) * base_dir
            noise = noise / max(1e-12, float(np.linalg.norm(noise)))
            ang = float(rng_m.uniform(0.15, 1.0)) * scatter_rad
            modes[i] = normalize_unit_vector(math.cos(ang) * base_dir + math.sin(ang) * noise)
        hol_angle_deg = 12.0
    else:
        raise ValueError(f"Unknown mode_prep {mode_prep!r}.")

    edges: list[EdgeRecord] = []
    for idx, (u, v) in enumerate(edge_pairs):
        ax = rng_m.normal(size=3)
        ang_e = math.radians(float(rng_m.uniform(-hol_angle_deg, hol_angle_deg)))
        u_mat = rodrigues_rotation_3d(ax, ang_e)
        edges.append(EdgeRecord(f"e0_{idx}", u, v, 3, u_to_v=u_mat, is_initial=True))

    # Memory initialization (`gamma` in [0, 1])
    g_default = 0.4 if memory_regime != "none" else 0.0
    gamma_val = float(g_default if gamma_override is None else gamma_override)
    memory: dict[int, MemoryRecord] = {}
    memory_eta = 0.0

    if memory_regime == "none" or gamma_val == 0.0:
        memory_eta = 0.0
    elif memory_regime == "fixed_aligned":
        for i in range(n_v):
            memory[i] = MemoryRecord(anchor=modes[i], gamma=gamma_val, provenance="fixed_aligned")
    elif memory_regime == "fixed_independent_random":
        rng_anc = np.random.default_rng(7000 + int(seed))
        for i in range(n_v):
            rand_vec = normalize_unit_vector(rng_anc.normal(size=3))
            memory[i] = MemoryRecord(anchor=rand_vec, gamma=gamma_val, provenance="fixed_independent_random")
    elif memory_regime == "adaptive_ema":
        memory_eta = 0.25
        for i in range(n_v):
            memory[i] = MemoryRecord(anchor=modes[i], gamma=gamma_val, provenance="adaptive_ema")
    else:
        raise ValueError(f"Unknown memory_regime {memory_regime!r}.")

    st = VariableAdjacencyState(
        mode_dim=3,
        modes=modes,
        edges=edges,
        slot_capacity=caps,
        memory=memory,
    )
    init_ells = [st.edge_mismatch(cid) for cid in st.internal_edge_ids]
    meta = {
        "density_class": density_class,
        "rewired_twin": bool(rewired_twin),
        "mode_prep": mode_prep,
        "memory_regime": memory_regime,
        "cap_regime": cap_regime,
        "gamma": gamma_val,
        "memory_eta": memory_eta,
        "seed": int(seed),
        "initial_edges": n_e,
        "initial_mean_mismatch": round(float(np.mean(init_ells)), 6),
        "initial_edge_pairs": edge_pairs,
    }
    return st, meta


# =============================================================================
# STAGE I (FORMATION) -> REGISTRATION -> 4-BRANCH STAGE II (RETENTION)
# =============================================================================

ROTATIONAL_DRIVE_ANGLES_DEG: tuple[float, ...] = (
    25.0, 50.0, 75.0, 100.0,  # Forward turn (Periods 1..4)
    75.0, 50.0, 25.0, 0.0,    # Reverse turn (Periods 5..8)
    0.0, 0.0, 0.0, 0.0,       # Recovery hold (Periods 9..12)
)


def _choose_orthogonal_rotation_axis(vecs: list[np.ndarray]) -> np.ndarray:
    mean_v = np.mean(np.stack(vecs, axis=0), axis=0)
    if float(np.linalg.norm(mean_v)) < 1e-8:
        return np.array([0.0, 0.0, 1.0], dtype=np.float64)
    m_hat = mean_v / np.linalg.norm(mean_v)
    ref = np.array([0.0, 0.0, 1.0]) if abs(float(m_hat[2])) < 0.85 else np.array([0.0, 1.0, 0.0])
    axis = np.cross(m_hat, ref)
    return normalize_unit_vector(axis)


def run_paired_formation_and_four_branch_retention(
    initial_state: VariableAdjacencyState,
    init_meta: dict[str, Any],
    base_cfg: MacroCycleConfig,
    t_form: int = 10,
    record_ledger: bool = False,
    run_id_prefix: str = "run",
) -> dict[str, Any]:
    """
    Execute:
      1. Stage I (`t_form` cycles) on variable-adjacency state AND paired `Twin_InitFixed`
         fixed-adjacency state from identical initial modes/transports/anchors and RNG seeds.
      2. Candidate Region Registration at `t = t_form`.
      3. Four matched Stage II branches (`12` periods: forward `100 deg`, reverse `0 deg`,
         recovery hold `0 deg`):
           - `Live_Driven`: variable adjacency + rotational drive
           - `Live_Undriven`: variable adjacency + stationary `0 deg` contacts
           - `Frozen_PostForm_Driven`: adjacency frozen at `E_reg` + rotational drive
           - `Twin_InitFixed_Driven`: adjacency frozen at `E_0` + rotational drive
    """
    seed_val = int(init_meta["seed"])
    st_var = initial_state.clone()
    st_fixed = initial_state.clone()

    cfg_var = MacroCycleConfig(
        enable_topology_changes=True,
        bank_name=base_cfg.bank_name,
        refinement_policy=base_cfg.refinement_policy,
        theta_birth=base_cfg.theta_birth,
        theta_elim=base_cfg.theta_elim,
        k_persist=base_cfg.k_persist,
        forbid_rebirth=base_cfg.forbid_rebirth,
        birth_requires_r2_descent=base_cfg.birth_requires_r2_descent,
        n_encounter_draws=base_cfg.n_encounter_draws,
        memory_eta=float(init_meta["memory_eta"]),
        reverse_opportunity_order=base_cfg.reverse_opportunity_order,
        tol=base_cfg.tol,
    )
    cfg_fixed = MacroCycleConfig(
        enable_topology_changes=False,
        bank_name=base_cfg.bank_name,
        refinement_policy=base_cfg.refinement_policy,
        theta_birth=base_cfg.theta_birth,
        theta_elim=base_cfg.theta_elim,
        k_persist=base_cfg.k_persist,
        forbid_rebirth=base_cfg.forbid_rebirth,
        birth_requires_r2_descent=base_cfg.birth_requires_r2_descent,
        n_encounter_draws=0,
        memory_eta=float(init_meta["memory_eta"]),
        reverse_opportunity_order=base_cfg.reverse_opportunity_order,
        tol=base_cfg.tol,
    )

    ledger_var = (
        EpisodeLedgerRecorder(f"{run_id_prefix}_Live_Driven", st_var, metadata=init_meta)
        if record_ledger
        else None
    )

    rng_var = np.random.default_rng(50000 + seed_val)
    rng_fix = np.random.default_rng(50000 + seed_val)

    stage1_totals: dict[str, int] = {}
    stage1_edge_trace: list[int] = [st_var.n_internal_edges]
    fixed_edge_trace: list[int] = [st_fixed.n_internal_edges]

    for cyc in range(t_form):
        c_var = run_macro_cycle(st_var, rng_var, cyc, cfg_var, ledger=ledger_var)
        run_macro_cycle(st_fixed, rng_fix, cyc, cfg_fixed, ledger=None)
        for k, v in c_var.items():
            stage1_totals[k] = stage1_totals.get(k, 0) + int(v)
        stage1_edge_trace.append(st_var.n_internal_edges)
        fixed_edge_trace.append(st_fixed.n_internal_edges)

    exhaustion_post_form = count_exhaustion_diagnostics(
        st_var, theta_birth=cfg_var.theta_birth, forbid_rebirth=cfg_var.forbid_rebirth
    )
    coh_deg_var = compute_coherence_degree_association(st_var)
    coh_deg_fix = compute_coherence_degree_association(st_fixed)

    # Register candidate regions at t = T_form on BOTH st_var and st_fixed
    reg_var = register_candidate_regions(st_var, fallback_initial_edges=init_meta["initial_edge_pairs"])
    reg_fix = register_candidate_regions(st_fixed, fallback_initial_edges=init_meta["initial_edge_pairs"])
    prim_var = reg_var["primary_region"]
    prim_fix = reg_fix["primary_region"]

    # Choose the 3 boundary-driver target internal vertices from primary_region (matched across ALL 4 branches!)
    reg_v_list = list(prim_var["registered_vertices"])
    contact_targets = reg_v_list[: min(3, len(reg_v_list))]

    def _prepare_branch_with_contacts(
        st_base: VariableAdjacencyState,
        rec_ledger: EpisodeLedgerRecorder | None = None,
    ) -> tuple[VariableAdjacencyState, dict[str, np.ndarray], np.ndarray]:
        contacts = []
        base_ext_modes: dict[str, np.ndarray] = {}
        target_vecs: list[np.ndarray] = []
        for idx_c, int_vid in enumerate(contact_targets):
            ext_vid = f"ext_drv_{idx_c}"
            m0 = st_base.mode(int_vid).copy()
            base_ext_modes[ext_vid] = m0
            target_vecs.append(m0)
            contacts.append((ext_vid, m0, int_vid, f"c_drv_{idx_c}", None))
        st_attached = st_base.attach_external_contacts_atomic(contacts)
        if rec_ledger is not None:
            rec_ledger.record_attach_contacts(contacts)
        rot_axis = _choose_orthogonal_rotation_axis(target_vecs)
        return st_attached, base_ext_modes, rot_axis

    # Build the 4 Stage-II branches from exact clones
    b_live_driven, ext0_ld, axis_ld = _prepare_branch_with_contacts(st_var.clone(), rec_ledger=ledger_var)
    b_live_undriven, ext0_lu, axis_lu = _prepare_branch_with_contacts(st_var.clone(), rec_ledger=None)
    b_frozen_post, ext0_fp, axis_fp = _prepare_branch_with_contacts(st_var.clone(), rec_ledger=None)
    b_twin_fixed, ext0_tf, axis_tf = _prepare_branch_with_contacts(st_fixed.clone(), rec_ledger=None)

    branches = {
        "Live_Driven": (b_live_driven, ext0_ld, axis_ld, cfg_var, prim_var, True, ledger_var),
        "Live_Undriven": (b_live_undriven, ext0_lu, axis_lu, cfg_var, prim_var, False, None),
        "Frozen_PostForm_Driven": (b_frozen_post, ext0_fp, axis_fp, cfg_fixed, prim_var, True, None),
        "Twin_InitFixed_Driven": (b_twin_fixed, ext0_tf, axis_tf, cfg_fixed, prim_fix, True, None),
    }

    branch_results: dict[str, Any] = {}
    for b_name, (st_b, ext0_map, axis_vec, cfg_b, prim_reg, is_driven, b_led) in branches.items():
        rng_b = np.random.default_rng(80000 + seed_val)
        period_trace: list[dict[str, Any]] = []
        stage2_totals: dict[str, int] = {}

        for p_idx, ang_deg in enumerate(ROTATIONAL_DRIVE_ANGLES_DEG):
            eff_deg = float(ang_deg) if is_driven else 0.0
            rot_mat = rodrigues_rotation_3d(axis_vec, math.radians(eff_deg))
            ext_upd = {ext_v: normalize_unit_vector(rot_mat @ m0) for ext_v, m0 in ext0_map.items()}
            st_b.commit_refinement_atomic(mode_updates=ext_upd)
            if b_led is not None:
                b_led.record_boundary_drive(period=p_idx + 1, ext_mode_updates=ext_upd)

            c_b = run_macro_cycle(st_b, rng_b, t_form + p_idx, cfg_b, ledger=b_led)
            for k, v in c_b.items():
                stage2_totals[k] = stage2_totals.get(k, 0) + int(v)

            ret_eval = evaluate_registered_region_retention(
                st_b, prim_reg, theta_elim=cfg_b.theta_elim
            )
            ret_eval["period"] = p_idx + 1
            ret_eval["drive_angle_deg"] = eff_deg
            period_trace.append(ret_eval)

        # Checkpoint snapshots at peak drive (period 4 = 100 deg), end of reversal (period 8 = 0 deg),
        # and end of recovery (period 12 = 0 deg)
        peak_p4 = period_trace[3]
        rev_p8 = period_trace[7]
        final_p12 = period_trace[11]
        unlock_end = check_finer_or_two_write_unlocking(st_b, policy=cfg_b.refinement_policy, tol=cfg_b.tol)

        branch_results[b_name] = {
            "peak_drive_p4": peak_p4,
            "reversal_end_p8": rev_p8,
            "final_recovery_p12": final_p12,
            "stage2_funnel_totals": stage2_totals,
            "finer_moves_available_at_end": unlock_end,
            "period_trace": period_trace,
        }

    finalized_ledger = ledger_var.finalize(b_live_driven) if ledger_var is not None else None

    var_ells_post = [st_var.edge_mismatch(cid) for cid in st_var.internal_edge_ids]
    fix_ells_post = [st_fixed.edge_mismatch(cid) for cid in st_fixed.internal_edge_ids]

    return {
        "run_id": run_id_prefix,
        "init_meta": init_meta,
        "config": {
            "bank_name": base_cfg.bank_name,
            "refinement_policy": base_cfg.refinement_policy,
            "theta_birth": base_cfg.theta_birth,
            "theta_elim": base_cfg.theta_elim,
            "k_persist": base_cfg.k_persist,
            "forbid_rebirth": base_cfg.forbid_rebirth,
            "birth_requires_r2_descent": base_cfg.birth_requires_r2_descent,
            "reverse_opportunity_order": base_cfg.reverse_opportunity_order,
        },
        "stage1_formation": {
            "initial_edges": init_meta["initial_edges"],
            "post_formation_edges": st_var.n_internal_edges,
            "fixed_twin_edges": st_fixed.n_internal_edges,
            "net_edge_change": st_var.n_internal_edges - int(init_meta["initial_edges"]),
            "post_formation_mean_mismatch": (round(float(np.mean(var_ells_post)), 6) if var_ells_post else None),
            "fixed_twin_mean_mismatch": (round(float(np.mean(fix_ells_post)), 6) if fix_ells_post else None),
            "n_eliminated_pairs_ledger": st_var.n_eliminated_pairs,
            "funnel_totals": stage1_totals,
            "candidate_exhaustion": exhaustion_post_form,
            "coherence_degree_var": coh_deg_var,
            "coherence_degree_fixed_twin": coh_deg_fix,
            "edge_count_trace": stage1_edge_trace,
            "registration_var": {
                "n_candidate_regions_ge3": reg_var["n_candidate_regions_ge3"],
                "primary_n_vertices": prim_var["n_registered_vertices"],
                "primary_n_edges": prim_var["n_registered_edges"],
                "primary_lambda2": prim_var["algebraic_connectivity_lambda2"],
                "primary_taxonomy": prim_var["taxonomy_at_registration"],
            },
            "registration_fixed_twin": {
                "n_candidate_regions_ge3": reg_fix["n_candidate_regions_ge3"],
                "primary_n_vertices": prim_fix["n_registered_vertices"],
                "primary_n_edges": prim_fix["n_registered_edges"],
                "primary_lambda2": prim_fix["algebraic_connectivity_lambda2"],
                "primary_taxonomy": prim_fix["taxonomy_at_registration"],
            },
        },
        "stage2_branches": branch_results,
        "ledger_episode": finalized_ledger,
    }


def run_main_baseline_ensemble() -> dict[str, Any]:
    """
    Execute the complete preregistered `96`-run Stage I formation ensemble (`384` Stage II
    rotational-retention branches), recording full replayable `.jsonl.gz` ledgers on
    representative runs across every density, mode-prep, and memory regime.
    """
    densities = ("sparse_start", "dense_start")
    rewired_flags = (False, True)
    seeds = (101, 102, 103)
    mode_preps = ("tight_modes", "loose_modes")
    mem_regimes = ("none", "fixed_aligned", "fixed_independent_random", "adaptive_ema")

    base_cfg = MacroCycleConfig(
        enable_topology_changes=True,
        bank_name="B_default",
        refinement_policy="R2",
        theta_birth=0.25,
        theta_elim=0.75,
        k_persist=2,
        forbid_rebirth=True,
        birth_requires_r2_descent=False,
        n_encounter_draws=16,
    )

    runs: list[dict[str, Any]] = []
    recorded_ledgers: list[dict[str, Any]] = []

    for dens in densities:
        for rew in rewired_flags:
            for mprep in mode_preps:
                for mem_r in mem_regimes:
                    for sd in seeds:
                        st0, meta0 = build_initial_condition(
                            density_class=dens,
                            rewired_twin=rew,
                            mode_prep=mprep,
                            memory_regime=mem_r,
                            cap_regime="moderate_cap",
                            seed=sd,
                        )
                        rew_tag = "rew" if rew else "orig"
                        rid = f"main_{dens}_{rew_tag}_{mprep}_{mem_r}_s{sd}"
                        # Record full event ledger for seed 101 of every original cell (16 full episodes)
                        rec_flag = bool((not rew) and sd == 101)
                        res = run_paired_formation_and_four_branch_retention(
                            initial_state=st0,
                            init_meta=meta0,
                            base_cfg=base_cfg,
                            t_form=10,
                            record_ledger=rec_flag,
                            run_id_prefix=rid,
                        )
                        if res["ledger_episode"] is not None:
                            recorded_ledgers.append(res["ledger_episode"])
                        res_clean = {k: v for k, v in res.items() if k != "ledger_episode"}
                        runs.append(res_clean)

    summary = summarize_main_ensemble(runs)
    return {
        "n_formation_runs": len(runs),
        "n_stage2_branch_trajectories": len(runs) * 4,
        "aggregate_summary": summary,
        "runs": runs,
        "recorded_ledgers": recorded_ledgers,
    }


def summarize_main_ensemble(runs: list[dict[str, Any]]) -> dict[str, Any]:
    """
    Aggregate Stage I formation funnels and Stage II 4-branch retention metrics,
    explicitly retaining all dissolved/fragmented runs in every denominator.
    """
    by_cell: dict[str, dict[str, Any]] = {}
    tax_counts_stage1: dict[str, int] = {}
    tax_counts_stage2_live_driven: dict[str, int] = {}

    for r in runs:
        m = r["init_meta"]
        key = f"{m['density_class']}|{('rewired' if m['rewired_twin'] else 'orig')}|{m['mode_prep']}|{m['memory_regime']}"
        by_cell.setdefault(key, {"runs": []})["runs"].append(r)

        t1 = r["stage1_formation"]["registration_var"]["primary_taxonomy"]["taxonomy_class"]
        tax_counts_stage1[t1] = tax_counts_stage1.get(t1, 0) + 1

        t2 = r["stage2_branches"]["Live_Driven"]["final_recovery_p12"]["survivor_taxonomy"]["taxonomy_class"]
        tax_counts_stage2_live_driven[t2] = tax_counts_stage2_live_driven.get(t2, 0) + 1

    cell_summaries: dict[str, Any] = {}
    for key, bucket in by_cell.items():
        rs = bucket["runs"]
        n_r = len(rs)
        s1_edges = [x["stage1_formation"]["post_formation_edges"] for x in rs]
        s1_births = [x["stage1_formation"]["funnel_totals"].get("births_committed", 0) for x in rs]
        s1_elims = [x["stage1_formation"]["funnel_totals"].get("eliminations_committed", 0) for x in rs]
        s1_wedges = [x["stage1_formation"]["funnel_totals"].get("open_wedges_found", 0) for x in rs]
        s1_elig = [x["stage1_formation"]["funnel_totals"].get("capacity_and_ledger_eligible", 0) for x in rs]
        s1_props = [x["stage1_formation"]["funnel_totals"].get("prospective_threshold_proposals", 0) for x in rs]
        s1_lam2_var = [x["stage1_formation"]["registration_var"]["primary_lambda2"] for x in rs]
        s1_lam2_fix = [x["stage1_formation"]["registration_fixed_twin"]["primary_lambda2"] for x in rs]

        branch_agg: dict[str, Any] = {}
        for b_name in ("Live_Driven", "Live_Undriven", "Frozen_PostForm_Driven", "Twin_InitFixed_Driven"):
            fin = [x["stage2_branches"][b_name]["final_recovery_p12"] for x in rs]
            pk = [x["stage2_branches"][b_name]["peak_drive_p4"] for x in rs]
            grams = [f["transported_gram_rms_on_lcc"] for f in fin if f["transported_gram_rms_on_lcc"] is not None]
            live_ells = [f["live_mean_mismatch"] for f in fin if f["live_mean_mismatch"] is not None]
            pk_ells = [p["loss_penalized_registered_mismatch"] for p in pk]
            branch_agg[b_name] = {
                "n_runs": n_r,
                "dissolved_count": sum(1 for f in fin if f["dissolved"]),
                "mean_registered_edge_retention": round(float(np.mean([f["registered_edge_retention"] for f in fin])), 6),
                "mean_loss_penalized_mismatch_p12": round(float(np.mean([f["loss_penalized_registered_mismatch"] for f in fin])), 6),
                "mean_loss_penalized_mismatch_peak_p4": round(float(np.mean(pk_ells)), 6),
                "mean_live_mismatch_p12": (round(float(np.mean(live_ells)), 6) if live_ells else None),
                "mean_lcc_fraction_p12": round(float(np.mean([f["lcc_fraction"] for f in fin])), 6),
                "mean_lambda2_p12": round(float(np.mean([f["algebraic_connectivity_lcc"] for f in fin])), 6),
                "mean_gram_rms_p12": (round(float(np.mean(grams)), 6) if grams else None),
            }

        cell_summaries[key] = {
            "n_runs": n_r,
            "mean_post_form_edges": round(float(np.mean(s1_edges)), 4),
            "mean_open_wedges_found": round(float(np.mean(s1_wedges)), 2),
            "mean_cap_ledger_eligible": round(float(np.mean(s1_elig)), 2),
            "mean_threshold_proposals": round(float(np.mean(s1_props)), 2),
            "mean_births_committed": round(float(np.mean(s1_births)), 2),
            "mean_eliminations_committed": round(float(np.mean(s1_elims)), 2),
            "mean_lambda2_var_post_form": round(float(np.mean(s1_lam2_var)), 6),
            "mean_lambda2_fixed_twin_post_form": round(float(np.mean(s1_lam2_fix)), 6),
            "branches": branch_agg,
        }

    # Global 4-branch rollup across all 96 runs (and split by sparse vs dense, tight vs loose)
    overall_branches: dict[str, Any] = {}
    for b_name in ("Live_Driven", "Live_Undriven", "Frozen_PostForm_Driven", "Twin_InitFixed_Driven"):
        fin = [r["stage2_branches"][b_name]["final_recovery_p12"] for r in runs]
        pk = [r["stage2_branches"][b_name]["peak_drive_p4"] for r in runs]
        grams = [f["transported_gram_rms_on_lcc"] for f in fin if f["transported_gram_rms_on_lcc"] is not None]
        live_ells = [f["live_mean_mismatch"] for f in fin if f["live_mean_mismatch"] is not None]
        overall_branches[b_name] = {
            "n_total_runs": len(runs),
            "dissolved_count": sum(1 for f in fin if f["dissolved"]),
            "survival_count": sum(1 for f in fin if not f["dissolved"]),
            "mean_registered_edge_retention": round(float(np.mean([f["registered_edge_retention"] for f in fin])), 6),
            "mean_loss_penalized_mismatch_peak_p4": round(float(np.mean([p["loss_penalized_registered_mismatch"] for p in pk])), 6),
            "mean_loss_penalized_mismatch_p12": round(float(np.mean([f["loss_penalized_registered_mismatch"] for f in fin])), 6),
            "mean_live_mismatch_p12": (round(float(np.mean(live_ells)), 6) if live_ells else None),
            "mean_lcc_fraction_p12": round(float(np.mean([f["lcc_fraction"] for f in fin])), 6),
            "mean_lambda2_p12": round(float(np.mean([f["algebraic_connectivity_lcc"] for f in fin])), 6),
            "mean_gram_rms_p12": (round(float(np.mean(grams)), 6) if grams else None),
        }

    # Original vs Rewired Twin rollup (testing degree-sequence vs higher-order initial topology)
    orig_vs_rewired: dict[str, Any] = {}
    for tag, flag in (("original", False), ("rewired_twin", True)):
        sub = [r for r in runs if bool(r["init_meta"]["rewired_twin"]) is flag]
        fin_ld = [r["stage2_branches"]["Live_Driven"]["final_recovery_p12"] for r in sub]
        orig_vs_rewired[tag] = {
            "n_runs": len(sub),
            "mean_post_form_edges": round(float(np.mean([r["stage1_formation"]["post_formation_edges"] for r in sub])), 4),
            "mean_births_stage1": round(float(np.mean([r["stage1_formation"]["funnel_totals"].get("births_committed", 0) for r in sub])), 4),
            "mean_elims_stage1": round(float(np.mean([r["stage1_formation"]["funnel_totals"].get("eliminations_committed", 0) for r in sub])), 4),
            "live_driven_edge_retention_p12": round(float(np.mean([f["registered_edge_retention"] for f in fin_ld])), 6),
            "live_driven_loss_penalized_mismatch_p12": round(float(np.mean([f["loss_penalized_registered_mismatch"] for f in fin_ld])), 6),
            "live_driven_dissolved_count": sum(1 for f in fin_ld if f["dissolved"]),
        }

    return {
        "overall_four_branches": overall_branches,
        "original_vs_degree_matched_rewired": orig_vs_rewired,
        "taxonomy_counts_post_formation": tax_counts_stage1,
        "taxonomy_counts_final_live_driven": tax_counts_stage2_live_driven,
        "by_cell": cell_summaries,
    }
