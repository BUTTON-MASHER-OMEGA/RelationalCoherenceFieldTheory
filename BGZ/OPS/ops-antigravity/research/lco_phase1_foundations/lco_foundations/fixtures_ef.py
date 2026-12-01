"""
Fixtures E and F — Asymmetric Neighborhood Alignment & Effective Gamma Drag (Sections 11 & 12).
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .neighborhood import NeighborhoodEvaluator
from .phase_b1_adapter import PhaseB1ReferenceAdapter
from .policies import (
    AcceptancePolicy,
    AtomicProposalExecutor,
    CompleteAffectedRegionPolicy,
    PhaseB1InitiatingRegionPolicy,
    ResolvedTotalMismatchPolicy,
)
from .proposal_evaluator import ProposedEvent, ProposedEventEvaluator
from .state import MemoryRecord, RelationalConstraint, RelationalState


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v)


def _build_coupled_neighborhoods(
    n_a: int,
    topo_a: str,  # 'clique' or 'star_hub' or 'star_leaf'
    n_b: int,
    topo_b: str,
    interface_edges_count: int,
    phi_rad: float,
    disp_a_rad: float = 0.0,
    disp_b_rad: float = 0.0,
    swap_labels: bool = False,
) -> tuple[RelationalState, list[str], list[str], np.ndarray, np.ndarray]:
    """Build untwisted coupled neighborhoods A and B with zero preferential weights."""
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    m_a0 = e0.copy()
    m_b0 = np.array([math.cos(phi_rad), math.sin(phi_rad), 0.0, 0.0])

    pref_a = "B" if swap_labels else "A"
    pref_b = "A" if swap_labels else "B"

    a_nodes = [f"{pref_a}{i}" for i in range(n_a)]
    b_nodes = [f"{pref_b}{i}" for i in range(n_b)]

    modes: dict[str, np.ndarray] = {}
    for i, u in enumerate(a_nodes):
        ang = disp_a_rad * math.cos(2.0 * math.pi * i / max(1, n_a)) if disp_a_rad > 0 else 0.0
        modes[u] = _unit(math.cos(ang) * m_a0 + math.sin(ang) * np.array([0.0, 0.0, 1.0, 0.0]))
    for i, v in enumerate(b_nodes):
        ang = disp_b_rad * math.cos(2.0 * math.pi * i / max(1, n_b)) if disp_b_rad > 0 else 0.0
        modes[v] = _unit(math.cos(ang) * m_b0 + math.sin(ang) * np.array([0.0, 0.0, 1.0, 0.0]))

    def internal_edges(nodes: list[str], topo: str, tag: str) -> list[RelationalConstraint]:
        out = []
        if topo == "clique":
            idx = 0
            for i in range(len(nodes)):
                for j in range(i + 1, len(nodes)):
                    out.append(RelationalConstraint(f"{tag}_int_{idx}", nodes[i], nodes[j], 4, sign_bit=0))
                    idx += 1
        elif topo in ("star_hub", "star_leaf"):
            # nodes[0] is hub if star_hub; nodes[-1] is hub if star_leaf (so nodes[0] is a leaf!)
            hub = nodes[0] if topo == "star_hub" else nodes[-1]
            idx = 0
            for x in nodes:
                if x != hub:
                    out.append(RelationalConstraint(f"{tag}_star_{idx}", hub, x, 4, sign_bit=0))
                    idx += 1
        else:
            raise ValueError(f"Unknown topology {topo!r}.")
        return out

    cs = internal_edges(a_nodes, topo_a, pref_a) + internal_edges(b_nodes, topo_b, pref_b)

    # Connect first `interface_edges_count` pairs (wrapping around smaller boundary if needed)
    for k in range(interface_edges_count):
        ua = a_nodes[k % len(a_nodes)]
        vb = b_nodes[k % len(b_nodes)]
        cs.append(RelationalConstraint(f"iface_{k}", ua, vb, 4, sign_bit=0))

    order_nodes = (b_nodes + a_nodes) if swap_labels else (a_nodes + b_nodes)
    ordered_modes = {x: modes[x] for x in order_nodes}
    return RelationalState(4, ordered_modes, cs), a_nodes, b_nodes, m_a0, m_b0


def _run_symmetric_interleaved_refinement(
    init_state: RelationalState,
    a_nodes: list[str],
    b_nodes: list[str],
    m_a0: np.ndarray,
    m_b0: np.ndarray,
    policy: AcceptancePolicy,
    n_sweeps: int = 25,
) -> dict[str, Any]:
    """
    Exogenous symmetric schedule alternating A0, B0, A1, B1, ... so neither neighborhood
    receives preferential scheduling, weights, or protection.
    """
    st = init_state.clone()
    pev = ProposedEventEvaluator()
    adapter = PhaseB1ReferenceAdapter(step_alphas=(0.5, 1.0))
    executor = AtomicProposalExecutor(pev, policy, adaptive_anchor_eta=0.0)

    # Interleave vertices evenly from A and B
    max_len = max(len(a_nodes), len(b_nodes))
    schedule: list[str] = []
    for i in range(max_len):
        if i < len(a_nodes):
            schedule.append(a_nodes[i])
        if i < len(b_nodes):
            schedule.append(b_nodes[i])

    cum_b = 0.0
    cum_r = 0.0
    acc_a = 0
    acc_b = 0
    moved_set_a: set[str] = set()
    moved_set_b: set[str] = set()
    a_set = set(a_nodes)

    for _ in range(n_sweeps):
        any_acc = False
        for vid in schedule:
            prop = adapter.propose_mode_vertex(st, vid, ignore_state_memory=True)
            if prop is None:
                continue
            ev, dec = executor.step(st, prop, ignore_state_memory=True)
            if dec.accepted:
                any_acc = True
                cum_b += ev.resolved_benefit_B
                cum_r += ev.resolved_resistance_R
                if vid in a_set:
                    acc_a += 1
                    moved_set_a.add(vid)
                else:
                    acc_b += 1
                    moved_set_b.add(vid)
        if not any_acc:
            break

    # Measure mean angular shift of A from m_a0 and B from m_b0
    def mean_angle_deg(nodes: list[str], ref: np.ndarray) -> float:
        angs = [
            math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(st.mode(v), ref))))))
            for v in nodes
        ]
        return float(np.mean(angs))

    shift_a_deg = mean_angle_deg(a_nodes, m_a0)
    shift_b_deg = mean_angle_deg(b_nodes, m_b0)

    # Internal coherence retained & remaining interface mismatch
    nev = NeighborhoodEvaluator()
    iface_rem = sum(
        pev.mismatch_primitive.evaluate_constraint(st.constraint(cid), st.mode(st.constraint(cid).u), st.mode(st.constraint(cid).v))
        for cid in st.constraint_ids
        if str(cid).startswith("iface_")
    )
    int_a_rem = sum(
        pev.mismatch_primitive.evaluate_constraint(st.constraint(cid), st.mode(st.constraint(cid).u), st.mode(st.constraint(cid).v))
        for cid in st.constraint_ids
        if not str(cid).startswith("iface_") and st.constraint(cid).u in a_set and st.constraint(cid).v in a_set
    )
    int_b_rem = sum(
        pev.mismatch_primitive.evaluate_constraint(st.constraint(cid), st.mode(st.constraint(cid).u), st.mode(st.constraint(cid).v))
        for cid in st.constraint_ids
        if not str(cid).startswith("iface_") and st.constraint(cid).u not in a_set and st.constraint(cid).v not in a_set
    )

    return {
        "policy": policy.name,
        "mean_shift_A_deg": shift_a_deg,
        "mean_shift_B_deg": shift_b_deg,
        "shift_ratio_B_over_A": (shift_b_deg / shift_a_deg) if shift_a_deg > 1e-9 else (float("inf") if shift_b_deg > 1e-9 else 1.0),
        "accepted_updates_A": acc_a,
        "accepted_updates_B": acc_b,
        "propagation_fraction_A": len(moved_set_a) / len(a_nodes),
        "propagation_fraction_B": len(moved_set_b) / len(b_nodes),
        "remaining_interface_mismatch": iface_rem,
        "remaining_internal_mismatch_A": int_a_rem,
        "remaining_internal_mismatch_B": int_b_rem,
        "cumulative_B": cum_b,
        "cumulative_R": cum_r,
    }


def run_fixture_e_asymmetric_alignment() -> dict[str, Any]:
    """
    Section 11 — Fixture E: Asymmetric Neighborhood Alignment & Dominant-Attractor Audit.
    """
    pev = ProposedEventEvaluator()
    mid_dir = _unit(np.array([1.0, 1.0, 0.0, 0.0]))  # 45 deg midpoint for phi = 90 deg

    scenarios = [
        ("E1_symmetric_control_K6_vs_K6", 6, "clique", 6, "clique", 1, math.pi / 2, 0.0, 0.0),
        ("E2_size_asymmetry_K8_vs_K2", 8, "clique", 2, "clique", 1, math.pi / 2, 0.0, 0.0),
        ("E3_size_asymmetry_K8_vs_K4", 8, "clique", 4, "clique", 2, math.pi / 2, 0.0, 0.0),
        ("E4_coherence_asymmetry_cohK6_vs_dispK6", 6, "clique", 6, "clique", 2, math.pi / 2, 0.0, 0.75),
        ("E5_connectivity_cliqueK8_vs_starLeafS8", 8, "clique", 8, "star_leaf", 1, math.pi / 2, 0.0, 0.0),
        # Counterexample 1: Star hub A (9 internal constraints at interface!) vs smaller Clique B = K_5 (4 internal constraints at interface!)
        ("E6_counterexample_starHubS10_vs_cliqueK5", 10, "star_hub", 5, "clique", 1, math.pi / 2, 0.0, 0.0),
        # Counterexample 2: Antipodal phi = pi standoff (K_10 vs K_4, c = 1) -> zero inducement!
        ("E7_counterexample_antipodal_standoff_K10_vs_K4", 10, "clique", 4, "clique", 1, math.pi, 0.0, 0.0),
    ]

    scenario_results: dict[str, Any] = {}
    for sname, na, ta, nb, tb, ic, phi, da, db in scenarios:
        st, a_nodes, b_nodes, ma0, mb0 = _build_coupled_neighborhoods(na, ta, nb, tb, ic, phi, da, db)

        # Evaluate 4 matched frozen candidate alternatives BEFORE any acceptance policy!
        # 1. Interface vertex B0 conforms to m_A0; 2. Interface vertex A0 conforms to m_B0;
        # 3. Both A0 and B0 move to midpoint; 4. Whole B conforms to A vs Whole A conforms to B.
        mid_phi = _unit(ma0 + mb0) if np.linalg.norm(ma0 + mb0) > 1e-9 else np.array([0.0, 1.0, 0.0, 0.0])
        frozen_alts = {
            "1_boundary_B0_to_A": pev.evaluate(
                st, ProposedEvent("SINGLE_MODE", initiating_vertices=(b_nodes[0],), mode_updates={b_nodes[0]: ma0}), True
            ),
            "2_boundary_A0_to_B": pev.evaluate(
                st, ProposedEvent("SINGLE_MODE", initiating_vertices=(a_nodes[0],), mode_updates={a_nodes[0]: mb0}), True
            ),
            "3_both_boundary_to_midpoint": pev.evaluate(
                st,
                ProposedEvent("COORDINATED_MODES", initiating_vertices=(a_nodes[0], b_nodes[0]), mode_updates={a_nodes[0]: mid_phi, b_nodes[0]: mid_phi}),
                True,
            ),
            "4a_whole_B_conforms_to_A": pev.evaluate(
                st, ProposedEvent("COORDINATED_MODES", mode_updates={v: ma0 for v in b_nodes}), True
            ),
            "4b_whole_A_conforms_to_B": pev.evaluate(
                st, ProposedEvent("COORDINATED_MODES", mode_updates={u: mb0 for u in a_nodes}), True
            ),
        }

        frozen_summary = {
            k: {
                "B": v.resolved_benefit_B,
                "R": v.resolved_resistance_R,
                "delta_L": v.net_resolved_mismatch_delta_L,
                "affected_constraints": v.affected_constraint_count,
                "initiating_b1_delta": v.initiating_phase_b1_score_delta,
                "affected_b1_delta": v.affected_phase_b1_score_delta,
            }
            for k, v in frozen_alts.items()
        }

        # Run symmetric exogenous refinement under Resolved Total Mismatch & Phase B1 policies
        dyn_total = _run_symmetric_interleaved_refinement(
            st, a_nodes, b_nodes, ma0, mb0, ResolvedTotalMismatchPolicy(include_memory=False)
        )
        dyn_b1_init = _run_symmetric_interleaved_refinement(
            st, a_nodes, b_nodes, ma0, mb0, PhaseB1InitiatingRegionPolicy()
        )
        dyn_b1_aff = _run_symmetric_interleaved_refinement(
            st, a_nodes, b_nodes, ma0, mb0, CompleteAffectedRegionPolicy()
        )

        scenario_results[sname] = {
            "params": {"n_a": na, "topo_a": ta, "n_b": nb, "topo_b": tb, "iface_edges": ic, "phi_deg": math.degrees(phi)},
            "frozen_alternatives": frozen_summary,
            "refinement_resolved_total_policy": dyn_total,
            "refinement_phase_b1_initiating_policy": dyn_b1_init,
            "refinement_complete_affected_policy": dyn_b1_aff,
        }

    # Verify exact identity-interchange invariance on E2 (`K_8` vs `K_2` swapped to `K_2` vs `K_8`):
    #   (a) Sequential Gauss-Seidel swap (`B0` scheduled before `A0` vs `A0` before `B0`) measures exact
    #       first-mover scheduler sensitivity (`5.31 deg` vs `3.03 deg`, while K_2 shifts `84.7–87.0 deg` in both!).
    #   (b) Matched-order relabeled state (relabeling A<->B while keeping topological evaluation order identical)
    #       verifies exact `0.0` evaluator/executor relabeling invariance!
    st_e2, a_e2, b_e2, ma_e2, mb_e2 = _build_coupled_neighborhoods(8, "clique", 2, "clique", 1, math.pi / 2)
    v_relabel_ab = {
        **{f"A{i}": f"B_rel_{i}" for i in range(8)},
        **{f"B{j}": f"A_rel_{j}" for j in range(2)},
    }
    st_e2_relabeled = st_e2.relabel(v_relabel_ab)
    dyn_relabeled_matched_order = _run_symmetric_interleaved_refinement(
        st_e2_relabeled,
        [f"B_rel_{i}" for i in range(8)],
        [f"A_rel_{j}" for j in range(2)],
        ma_e2,
        mb_e2,
        ResolvedTotalMismatchPolicy(include_memory=False),
    )

    st_swap, b_as_first, a_as_second, mb_s, ma_s = _build_coupled_neighborhoods(
        2, "clique", 8, "clique", 1, math.pi / 2, swap_labels=True
    )
    dyn_swap = _run_symmetric_interleaved_refinement(
        st_swap, b_as_first, a_as_second, mb_s, ma_s, ResolvedTotalMismatchPolicy(include_memory=False)
    )

    # Counterexample E8: Resistant Bulk != Inducing Attractor (Three-body interface bottleneck test)
    # Huge K_12 at +e0 connected by ONLY 1 edge to target node `T` (initially at +e2),
    # while small K_3 at +e1 connects by ALL 3 of its nodes to `T`!
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    e1 = np.array([0.0, 1.0, 0.0, 0.0])
    e2 = np.array([0.0, 0.0, 1.0, 0.0])
    m_3body = {f"A{i}": e0.copy() for i in range(12)}
    m_3body.update({f"C{i}": e1.copy() for i in range(3)})
    m_3body["T"] = e2.copy()
    c_3body = []
    for i in range(12):
        for j in range(i + 1, 12):
            c_3body.append(RelationalConstraint(f"A_{i}_{j}", f"A{i}", f"A{j}", 4, sign_bit=0))
    for i in range(3):
        for j in range(i + 1, 3):
            c_3body.append(RelationalConstraint(f"C_{i}_{j}", f"C{i}", f"C{j}", 4, sign_bit=0))
    c_3body.append(RelationalConstraint("iface_A0_T", "A0", "T", 4, sign_bit=0))
    for i in range(3):
        c_3body.append(RelationalConstraint(f"iface_C{i}_T", f"C{i}", "T", 4, sign_bit=0))
    st_3body = RelationalState(4, m_3body, c_3body)
    # Optimal alignment of target T has resultant r_T = 1*e0 + 3*e1 -> angle 18.43 deg from C (+e1) vs 71.57 deg from huge K_12 (+e0)!
    nev = NeighborhoodEvaluator()
    ev_t = nev.evaluate_vertex(st_3body, "T", ignore_state_memory=True)
    r_t_hat = ev_t.transported_resultant / ev_t.resultant_norm
    angle_T_to_huge_K12_deg = math.degrees(math.acos(float(np.dot(r_t_hat, e0))))
    angle_T_to_small_K3_deg = math.degrees(math.acos(float(np.dot(r_t_hat, e1))))

    return {
        "scenarios": scenario_results,
        "identity_swap_control_E2": {
            "original_shift_K8_deg": scenario_results["E2_size_asymmetry_K8_vs_K2"]["refinement_resolved_total_policy"]["mean_shift_A_deg"],
            "matched_order_relabeled_shift_K8_deg": dyn_relabeled_matched_order["mean_shift_A_deg"],
            "sequential_first_mover_swapped_shift_K8_deg": dyn_swap["mean_shift_B_deg"],
            "original_shift_K2_deg": scenario_results["E2_size_asymmetry_K8_vs_K2"]["refinement_resolved_total_policy"]["mean_shift_B_deg"],
            "matched_order_relabeled_shift_K2_deg": dyn_relabeled_matched_order["mean_shift_B_deg"],
            "sequential_first_mover_swapped_shift_K2_deg": dyn_swap["mean_shift_A_deg"],
        },
        "counterexample_E8_resistant_bulk_not_dominant_inducer": {
            "A_internal_constraints_K12": 66,
            "C_internal_constraints_K3": 3,
            "A_to_target_interface_edges": 1,
            "C_to_target_interface_edges": 3,
            "target_optimal_angle_to_huge_K12_deg": angle_T_to_huge_K12_deg,
            "target_optimal_angle_to_small_K3_deg": angle_T_to_small_K3_deg,
        },
    }


def run_fixture_f_effective_gamma() -> dict[str, Any]:
    """
    Section 12 — Fixture F: Effective Gamma Drag as Coarse-Grained Omitted Resistance.
    Uses strict calibration/evaluation proposal splits, tests double counting, compares
    scalar gamma (with naive vs resultant anchor) against second-moment directional tensor,
    and tests both fixed and compliant/anisotropic omitted substructures.
    """
    pev = ProposedEventEvaluator()
    nev = NeighborhoodEvaluator()
    e0 = np.array([1.0, 0.0, 0.0, 0.0])

    # Generate separate Calibration (12 small/moderate proposals) and Held-Out Test (40 wide 4D proposals) sets!
    rng_cal = np.random.default_rng(20261201)
    rng_tst = np.random.default_rng(20261202)

    cal_modes: list[np.ndarray] = []
    for ang in [0.1, 0.25, 0.5, 0.8]:
        for axis in (1, 2, 3):
            v = math.cos(ang) * e0.copy()
            v[axis] = math.sin(ang)
            cal_modes.append(_unit(v))

    test_modes: list[np.ndarray] = []
    for _ in range(40):
        raw = rng_tst.normal(size=4)
        test_modes.append(_unit(raw))

    # -------------------------------------------------------------------------
    # F1: Aligned Fixed-Neighbor Star Across Coarse Resolutions (k_full = 24)
    # -------------------------------------------------------------------------
    k_full = 24
    f1_resolutions: list[dict[str, Any]] = []
    full_modes = {"v": e0.copy(), **{f"u{i}": e0.copy() for i in range(k_full)}}
    full_cs = [RelationalConstraint(f"e{i}", "v", f"u{i}", 4, sign_bit=0) for i in range(k_full)]
    st_full_aligned = RelationalState(4, full_modes, full_cs)

    for k_ret in [0, 2, 4, 6, 12, 18, 22, 24]:
        k_omit = k_full - k_ret
        ret_modes = {"v": e0.copy(), **{f"u{i}": e0.copy() for i in range(k_ret)}}
        ret_cs = [RelationalConstraint(f"e{i}", "v", f"u{i}", 4, sign_bit=0) for i in range(k_ret)]

        # Calibrate gamma_eff strictly from omitted response on `cal_modes`
        # Model: delta_ell_mem(m') = gamma_eff * (1 - <H_eff, m'> - (1 - <H_eff, m0>))
        # Here omitted resultant on calibration set gives H_eff = e0, gamma_eff_tot = k_omit!
        cal_y = []
        cal_x = []
        for mc in cal_modes:
            ev_f = pev.evaluate(st_full_aligned, ProposedEvent("SINGLE_MODE", mode_updates={"v": mc}), True)
            st_r_plain = RelationalState(4, ret_modes, ret_cs)
            ev_r = pev.evaluate(st_r_plain, ProposedEvent("SINGLE_MODE", mode_updates={"v": mc}), True)
            omitted_delta_L = ev_f.net_resolved_mismatch_delta_L - ev_r.net_resolved_mismatch_delta_L
            cal_y.append(omitted_delta_L)
            cal_x.append(1.0 - float(np.dot(e0, mc)))
        gamma_fit = float(np.dot(cal_x, cal_y) / np.dot(cal_x, cal_x))
        avg_gamma_per_omitted = (gamma_fit / k_omit) if k_omit > 0 else 0.0

        # Evaluate on 40 held-out 4D test modes (AND test double-counted version calibrated on full!)
        st_coarse_surrogate = RelationalState(
            4,
            ret_modes,
            ret_cs,
            memory={"v": MemoryRecord(e0.copy(), gamma=gamma_fit, provenance="coarse_omitted", strict_upstream_bounds=False)},
            strict_upstream_gamma_bounds=False,
        )
        st_double_counted = RelationalState(
            4,
            ret_modes,
            ret_cs,
            memory={"v": MemoryRecord(e0.copy(), gamma=float(k_full), provenance="double_counted_bug", strict_upstream_bounds=False)},
            strict_upstream_gamma_bounds=False,
        )

        test_errs = []
        double_count_errs = []
        b1_mean_denom_diffs = []
        for mt in test_modes:
            ev_f = pev.evaluate(st_full_aligned, ProposedEvent("SINGLE_MODE", mode_updates={"v": mt}), True)
            ev_surr = pev.evaluate(st_coarse_surrogate, ProposedEvent("SINGLE_MODE", mode_updates={"v": mt}), False)
            ev_dc = pev.evaluate(st_double_counted, ProposedEvent("SINGLE_MODE", mode_updates={"v": mt}), False)

            test_errs.append(abs(ev_f.net_resolved_mismatch_delta_L - ev_surr.net_total_with_memory_delta))
            double_count_errs.append(abs(ev_f.net_resolved_mismatch_delta_L - ev_dc.net_total_with_memory_delta))

            # Compare fine pure-relational mean delta vs coarse `lco-core.md` (k_ret + 1)-denominator mean delta!
            fine_mean = ev_f.neighborhoods_after["v"].mean_relational_mismatch
            coarse_comb_mean = ev_surr.neighborhoods_after["v"].combined_mean_mismatch
            b1_mean_denom_diffs.append(abs(fine_mean - coarse_comb_mean))

        f1_resolutions.append({
            "k_full": k_full,
            "k_retained": k_ret,
            "k_omitted": k_omit,
            "calibrated_gamma_eff_total": gamma_fit,
            "average_drag_per_omitted_constraint": avg_gamma_per_omitted,
            "exceeds_upstream_unit_interval": gamma_fit > 1.0 + 1e-9,
            "heldout_max_abs_error_total_delta_L": float(np.max(test_errs)),
            "double_counting_heldout_mean_overprediction": float(np.mean(double_count_errs)),
            "upstream_k_ret_plus_1_mean_mismatch_discrepancy": float(np.mean(b1_mean_denom_diffs)),
        })

    # -------------------------------------------------------------------------
    # F2: General Fixed Omitted Substructures (Tilted Cone vs Bipolar Zero-Resultant)
    # -------------------------------------------------------------------------
    # Regime A: Omitted 12 neighbors form a tilted dispersed cluster (mean direction tilted 35 deg toward +e1,
    #           spread 40 deg -> ||r_omit|| < 12, H_eff != m_v(0)!)
    # Regime B: Omitted 12 neighbors are 6 at +e1 and 6 at -e1 while m_v(0) = +e0 -> ||r_omit|| = 0!
    f2_regimes: dict[str, Any] = {}

    tilted_center = _unit(math.cos(0.61) * e0 + math.sin(0.61) * np.array([0.0, 1.0, 0.0, 0.0]))
    omitted_vecs_tilted = []
    for i in range(12):
        ang = 0.70
        perp = np.array([0.0, 0.0, math.cos(2 * math.pi * i / 12), math.sin(2 * math.pi * i / 12)])
        omitted_vecs_tilted.append(_unit(math.cos(ang) * tilted_center + math.sin(ang) * perp))

    omitted_vecs_bipolar = (
        [np.array([0.0, 1.0, 0.0, 0.0]) for _ in range(6)]
        + [np.array([0.0, -1.0, 0.0, 0.0]) for _ in range(6)]
    )

    for rname, om_vecs in [("tilted_dispersed_12", omitted_vecs_tilted), ("bipolar_zero_resultant_12", omitted_vecs_bipolar)]:
        # 4 retained neighbors at +e0, 12 omitted neighbors `om_vecs`
        modes_g = {"v": e0.copy(), **{f"r{i}": e0.copy() for i in range(4)}}
        cs_ret = [RelationalConstraint(f"er{i}", "v", f"r{i}", 4, sign_bit=0) for i in range(4)]
        modes_full = dict(modes_g)
        cs_full = list(cs_ret)
        for j, ov in enumerate(om_vecs):
            modes_full[f"o{j}"] = ov.copy()
            cs_full.append(RelationalConstraint(f"eo{j}", "v", f"o{j}", 4, sign_bit=0))

        st_f = RelationalState(4, modes_full, cs_full)
        st_r = RelationalState(4, modes_g, cs_ret)

        r_omit = np.sum(np.stack(om_vecs, axis=0), axis=0)
        r_omit_norm = float(np.linalg.norm(r_omit))
        h_eff = (r_omit / r_omit_norm) if r_omit_norm > 1e-12 else e0.copy()
        # Second-moment covariance tensor M_omit = sum_{u in E_omit} r_u r_u^T (captures exact sum_u (1 - r_u.m)^2!)
        m_mat = np.stack(om_vecs, axis=0)  # (12, 4)
        cov_omit = m_mat.T @ m_mat         # (4, 4)

        # Fit naive scalar gamma (assuming H = m_v(0) = e0) on calibration set
        cal_x_naive = np.array([1.0 - float(np.dot(e0, mc)) for mc in cal_modes])
        cal_dl_omit = []
        for mc in cal_modes:
            df = pev.evaluate(st_f, ProposedEvent("SINGLE_MODE", mode_updates={"v": mc}), True).net_resolved_mismatch_delta_L
            dr = pev.evaluate(st_r, ProposedEvent("SINGLE_MODE", mode_updates={"v": mc}), True).net_resolved_mismatch_delta_L
            cal_dl_omit.append(df - dr)
        gamma_naive = max(0.0, float(np.dot(cal_x_naive, cal_dl_omit) / np.dot(cal_x_naive, cal_x_naive)))

        # Evaluate on 40 held-out 4D test modes:
        #   1. Naive scalar gamma (H = m_v(0)) on Delta L_omit
        #   2. Declared resultant-anchor scalar gamma_eff = ||r_omit||, H_eff = r_omit/||r_omit|| on Delta L_omit
        #   3. Failure of scalar (gamma_eff, H_eff) on collateral resistance R_omit and sum-of-squares / dispersion!
        #   4. Exact recovery of sum_{u in omit} ell_u^2 via directional tensor (k_omit, r_omit, cov_omit)!
        err_dl_naive = []
        err_dl_resultant_scalar = []
        err_R_resultant_scalar = []
        err_sq_scalar_single_term = []
        err_sq_second_moment_tensor = []

        dl0_eff = r_omit_norm * (1.0 - float(np.dot(h_eff, e0)))
        for mt in test_modes:
            ev_f = pev.evaluate(st_f, ProposedEvent("SINGLE_MODE", mode_updates={"v": mt}), True)
            ev_r = pev.evaluate(st_r, ProposedEvent("SINGLE_MODE", mode_updates={"v": mt}), True)

            true_dl_omit = ev_f.net_resolved_mismatch_delta_L - ev_r.net_resolved_mismatch_delta_L
            true_R_omit = ev_f.resolved_resistance_R - ev_r.resolved_resistance_R

            pred_dl_naive = gamma_naive * (1.0 - float(np.dot(e0, mt)))
            pred_dl_res = r_omit_norm * (1.0 - float(np.dot(h_eff, mt))) - dl0_eff
            pred_R_res = max(0.0, pred_dl_res)  # single memory relation can only produce max(0, delta ell_mem)!

            err_dl_naive.append(abs(true_dl_omit - pred_dl_naive))
            err_dl_resultant_scalar.append(abs(true_dl_omit - pred_dl_res))
            err_R_resultant_scalar.append(abs(true_R_omit - pred_R_res))

            # Sum of squared omitted mismatches sum_{u in omit} (1 - r_u . mt)^2:
            # True = 12 - 2 <r_omit, mt> + mt^T cov_omit mt
            ells_omit = 1.0 - (m_mat @ mt)
            true_sum_sq = float(np.sum(ells_omit * ells_omit))
            scalar_single_sq = (r_omit_norm * (1.0 - float(np.dot(h_eff, mt)))) ** 2
            tensor_sum_sq = float(len(om_vecs) - 2.0 * np.dot(r_omit, mt) + mt @ cov_omit @ mt)
            err_sq_scalar_single_term.append(abs(true_sum_sq - scalar_single_sq))
            err_sq_second_moment_tensor.append(abs(true_sum_sq - tensor_sum_sq))

        f2_regimes[rname] = {
            "k_omitted": len(om_vecs),
            "r_omit_norm": r_omit_norm,
            "average_drag_per_omitted": r_omit_norm / len(om_vecs),
            "naive_calibrated_gamma": gamma_naive,
            "heldout_rmse_delta_L_naive_anchor": float(np.sqrt(np.mean(np.square(err_dl_naive)))),
            "heldout_max_err_delta_L_resultant_anchor": float(np.max(err_dl_resultant_scalar)),
            "heldout_rmse_collateral_R_single_scalar_anchor": float(np.sqrt(np.mean(np.square(err_R_resultant_scalar)))),
            "heldout_rmse_sum_sq_single_scalar_term": float(np.sqrt(np.mean(np.square(err_sq_scalar_single_term)))),
            "heldout_max_err_sum_sq_second_moment_tensor": float(np.max(err_sq_second_moment_tensor)),
        }

    # -------------------------------------------------------------------------
    # F3: Compliant / Co-Refining Anisotropic Omitted Substructure
    # -------------------------------------------------------------------------
    # Focal `v` (at +e0) has 2 retained pinned neighbors (`r0, r1` at +e0) and 4 omitted branches:
    #   - Branches 0, 1: rigid omitted nodes (`rig0, rig1`) each tethered to 6 pinned background nodes at +e0
    #     (high effective stiffness ~ 6/(6+1) = 6/7 per branch when perturbed along ANY transverse axis, OR
    #      let's also compare isotropic vs directionally compliant omitted springs!)
    #   - Wait: on S^3 with central-sign/identity transport, a branch's spring constant k_ext/(k_ext + 1) is
    #     isotropic in transverse directions IF all background pins are at +e0, UNLESS different omitted branches
    #     have background pins at DIFFERENT angles (e.g. +e0 +/- alpha e1 vs +e0 +/- alpha e2)!
    #   Let's test BOTH:
    #     (a) Compliant spring softening: 6 omitted nodes each tethered to only 1 pinned node at +e0 ->
    #         frozen gamma_eff = 6.0, whereas relaxed omitted resistance for small theta is 6 * (1/2) = 3.0 (and nonlinear at large theta: 6 * 2*(1 - cos(theta/2)) != gamma*(1 - cos theta)!)
    #     (b) Anisotropic omitted background: 2 omitted nodes pinned rigidly at cos(45)e0 +- sin(45)e1 vs
    #         2 omitted nodes free (untethered degree-1 leaves)!
    vs_f3 = ["v", "r0", "r1"] + [f"om{i}" for i in range(6)] + [f"pin{i}" for i in range(6)]
    es_f3 = [("v", "r0", 0), ("v", "r1", 0)]
    for i in range(6):
        es_f3.append(("v", f"om{i}", 0))
        es_f3.append((f"om{i}", f"pin{i}", 0))
    modes_f3 = {x: e0.copy() for x in vs_f3}
    st_f3 = RelationalState(4, modes_f3, [RelationalConstraint(f"e_{k}", u, w, 4, sign_bit=0) for k, (u, w, _) in enumerate(es_f3)])

    # Calibrate scalar gamma_compliant on small calibration angles [0.1..0.8] where om{i} relax freely to midpoint theta/2!
    cal_x_f3 = []
    cal_y_f3 = []
    for mc in cal_modes:
        # Relax om0..om5 holding v=mc, r0=r1=pin0..pin5=e0: each om_i goes to normalize(mc + e0), mismatch = 2*(1 - cos(theta/2))!
        theta_c = math.acos(max(-1.0, min(1.0, float(np.dot(e0, mc)))))
        relaxed_om_L = 6.0 * 2.0 * (1.0 - math.cos(theta_c / 2.0))
        cal_x_f3.append(1.0 - math.cos(theta_c))
        cal_y_f3.append(relaxed_om_L)
    gamma_compliant_fit = float(np.dot(cal_x_f3, cal_y_f3) / np.dot(cal_x_f3, cal_x_f3))

    # Evaluate on held-out angles from 0 to pi:
    # Notice exact analytical curvature mismatch: 1 - cos(theta) = 2 sin^2(theta/2), while 2*(1 - cos(theta/2)) = 4 sin^2(theta/4)!
    # At small theta, ratio is (2 * (theta/2)^2 / 2) / (theta^2 / 2) = 0.5 -> gamma_eff ~ 3.0 (half of frozen 6.0!),
    # while at theta = pi, 1 - cos(pi) = 2 -> pred = 6.0, whereas relaxed 6 * 2 * (1 - cos(pi/2)) = 12.0 (100% error at large angle!!)!
    f3_angle_sweep = []
    for deg in [10, 30, 60, 90, 120, 150, 180]:
        th = math.radians(deg)
        frozen_L = 6.0 * (1.0 - math.cos(th))
        relaxed_L = 6.0 * 2.0 * (1.0 - math.cos(th / 2.0))
        pred_L = gamma_compliant_fit * (1.0 - math.cos(th))
        f3_angle_sweep.append({
            "theta_deg": deg,
            "frozen_omitted_delta_L": frozen_L,
            "true_relaxed_omitted_delta_L": relaxed_L,
            "scalar_gamma_pred_delta_L": pred_L,
            "abs_error_scalar_gamma": abs(relaxed_L - pred_L),
        })

    # F3b: Anisotropic compliant omitted branches with axial resultant r_omit || +e0!
    # Branch pair A (2 omitted nodes): pinned rigidly at cos(55 deg) e0 +- sin(55 deg) e1 via 8 pins each (stiff in e1 plane).
    # Branch pair B (2 omitted nodes): pinned weakly at cos(55 deg) e0 +- sin(55 deg) e2 via 1 pin each (compliant in e2 plane).
    # By +-e1 and +-e2 symmetry, net omitted resultant r_omit points PURELY along +e0, so ANY scalar
    # gamma_eff*(1 - <H_eff, m'>) with H_eff = +e0 predicts IDENTICAL resistance for rotations toward +e1 vs +e2!
    c55, s55 = math.cos(math.radians(55.0)), math.sin(math.radians(55.0))
    pin_dirs = [
        ("om_e1_pos", _unit(c55 * e0 + s55 * np.array([0.0, 1.0, 0.0, 0.0])), 8),
        ("om_e1_neg", _unit(c55 * e0 - s55 * np.array([0.0, 1.0, 0.0, 0.0])), 8),
        ("om_e2_pos", _unit(c55 * e0 + s55 * np.array([0.0, 0.0, 1.0, 0.0])), 1),
        ("om_e2_neg", _unit(c55 * e0 - s55 * np.array([0.0, 0.0, 1.0, 0.0])), 1),
    ]
    # Compute exact relaxed omitted mismatch at v = e0, at v rotated 60 deg toward +e1, and at v rotated 60 deg toward +e2
    def relaxed_aniso_omitted_L(m_v_vec: np.ndarray) -> float:
        tot = 0.0
        for _, pdir, n_pins in pin_dirs:
            # om_node connects to v (weight 1) and `n_pins` pinned nodes at `pdir`: optimal om mode is normalize(m_v + n_pins * pdir)!
            res_om = m_v_vec + n_pins * pdir
            m_om = res_om / np.linalg.norm(res_om)
            tot += (1.0 - float(np.dot(m_v_vec, m_om))) + n_pins * (1.0 - float(np.dot(pdir, m_om)))
        return tot

    base_aniso_L = relaxed_aniso_omitted_L(e0)
    m60_e1 = math.cos(math.pi / 3) * e0 + math.sin(math.pi / 3) * np.array([0.0, 1.0, 0.0, 0.0])
    m60_e2 = math.cos(math.pi / 3) * e0 + math.sin(math.pi / 3) * np.array([0.0, 0.0, 1.0, 0.0])
    dl_60_e1 = relaxed_aniso_omitted_L(m60_e1) - base_aniso_L
    dl_60_e2 = relaxed_aniso_omitted_L(m60_e2) - base_aniso_L

    return {
        "F1_aligned_fixed_resolution_sweep": f1_resolutions,
        "F2_general_fixed_omitted_regimes": f2_regimes,
        "F3_compliant_omitted_substructure": {
            "k_omitted": 6,
            "frozen_gamma_eff": 6.0,
            "small_angle_asymptotic_gamma_eff": 3.0,
            "calibrated_gamma_compliant": gamma_compliant_fit,
            "angle_sweep_comparison": f3_angle_sweep,
            "anisotropic_compliant_branches_at_60deg": {
                "net_omitted_resultant_direction": [1.0, 0.0, 0.0, 0.0],
                "scalar_gamma_isotropic_prediction_difference": 0.0,
                "true_relaxed_delta_L_toward_stiff_e1": dl_60_e1,
                "true_relaxed_delta_L_toward_compliant_e2": dl_60_e2,
                "directional_anisotropy_gap": abs(dl_60_e1 - dl_60_e2),
            },
        },
    }
