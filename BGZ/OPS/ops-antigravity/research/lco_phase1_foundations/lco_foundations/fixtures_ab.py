"""
Fixtures A and B — Constraint Count Scaling and Coherence at Fixed Degree (Sections 7 & 8).
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .neighborhood import NeighborhoodEvaluator
from .proposal_evaluator import ProposedEvent, ProposedEventEvaluator
from .state import MemoryRecord, RelationalConstraint, RelationalState


def _unit(vec: list[float] | np.ndarray) -> np.ndarray:
    arr = np.asarray(vec, dtype=np.float64)
    return arr / np.linalg.norm(arr)


def run_fixture_a_constraint_count() -> dict[str, Any]:
    """
    Section 7 — Fixture A: Constraint Count
    Aligned star neighborhoods with k in {1, 2, 4, 6, 12, 24, 48}, testing central rotations
    and comparing total mismatch, mean mismatch, dispersion, Phase B1 initiating score,
    complete affected-region score (both leaf-star and k-regular leaf embeddings), and
    explicit memory-anchor response.
    """
    degrees = [1, 2, 4, 6, 12, 24, 48]
    thetas = np.linspace(0.0, math.pi, 37).tolist()
    key_angle_indices = [0, 6, 12, 18, 24, 36]  # 0, 30, 60, 90, 120, 180 deg

    pev = ProposedEventEvaluator()
    e0 = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)

    max_total_identity_err = 0.0
    max_mean_identity_err = 0.0
    max_b1_analytic_err = 0.0

    curves_by_k: dict[str, Any] = {}
    summary_at_90deg: list[dict[str, Any]] = []
    free_neighbor_controls: list[dict[str, Any]] = []

    for k in degrees:
        # 1. Simple aligned star (center has degree k, leaves have degree 1)
        modes_star = {"center": e0.copy()}
        c_star = []
        for i in range(k):
            lf = f"leaf_{i}"
            modes_star[lf] = e0.copy()
            c_star.append(RelationalConstraint(f"e_{i}", "center", lf, dim=4, sign_bit=0))
        st_no_mem = RelationalState(4, modes_star, c_star)
        st_with_mem = RelationalState(
            4,
            modes_star,
            c_star,
            memory={v: MemoryRecord(e0.copy(), gamma=0.25) for v in modes_star},
        )

        # 2. Star whose leaves ALSO each have (k - 1) additional coherent background neighbors
        #    so every affected neighbor has degree k (testing affected-region scaling without leaf-degree=1 bias!)
        modes_reg = dict(modes_star)
        c_reg = list(c_star)
        for i in range(k):
            lf = f"leaf_{i}"
            for j in range(k - 1):
                bg = f"bg_{i}_{j}"
                modes_reg[bg] = e0.copy()
                c_reg.append(RelationalConstraint(f"ebg_{i}_{j}", lf, bg, dim=4, sign_bit=0))
        st_reg_no_mem = RelationalState(4, modes_reg, c_reg)

        rows_theta: list[dict[str, Any]] = []
        for ti, theta in enumerate(thetas):
            m_rot = np.array([math.cos(theta), math.sin(theta), 0.0, 0.0], dtype=np.float64)
            prop = ProposedEvent(
                event_family="SINGLE_MODE",
                initiating_vertices=("center",),
                mode_updates={"center": m_rot},
                label=f"rot_k{k}_theta{theta:.4f}",
            )
            ev0 = pev.evaluate(st_no_mem, prop, ignore_state_memory=True)
            evm = pev.evaluate(st_with_mem, prop, ignore_state_memory=False)
            ev_reg = pev.evaluate(st_reg_no_mem, prop, ignore_state_memory=True)

            one_minus_cos = 1.0 - math.cos(theta)
            analytic_tot = k * one_minus_cos
            analytic_mean = one_minus_cos
            analytic_b1_g0 = (k / (k + 1.0)) * one_minus_cos + (k / ((k + 1.0) ** 2)) * (one_minus_cos ** 2)

            max_total_identity_err = max(max_total_identity_err, abs(ev0.net_resolved_mismatch_delta_L - analytic_tot))
            aft0 = ev0.neighborhoods_after["center"]
            max_mean_identity_err = max(max_mean_identity_err, abs(aft0.mean_relational_mismatch - analytic_mean))
            max_b1_analytic_err = max(max_b1_analytic_err, abs(ev0.initiating_phase_b1_score_delta - analytic_b1_g0))

            rec = {
                "theta_rad": theta,
                "theta_deg": math.degrees(theta),
                "delta_L_total": ev0.net_resolved_mismatch_delta_L,
                "delta_L_mean_rel": aft0.mean_relational_mismatch,
                "delta_disp_rel": aft0.relational_dispersion,
                "delta_b1_initiating_gamma0": ev0.initiating_phase_b1_score_delta,
                "delta_b1_combined_disp_gamma0": aft0.combined_dispersion,
                "delta_b1_initiating_gamma025": evm.initiating_phase_b1_score_delta,
                "delta_explicit_mem_gamma025": evm.net_memory_delta_L_mem,
                "delta_b1_affected_star_leaves_deg1": ev0.affected_phase_b1_score_delta,
                "delta_b1_affected_leaves_deg_k": ev_reg.affected_phase_b1_score_delta,
            }
            rows_theta.append(rec)
            if ti == 18:  # theta = pi/2 (90 deg), where 1 - cos(theta) = 1.0
                summary_at_90deg.append({"k": k, **rec})

        # Positive control warning check: when all neighbors co-rotate freely, resistance vanishes!
        m_90 = np.array([0.0, 1.0, 0.0, 0.0], dtype=np.float64)
        prop_collective = ProposedEvent(
            event_family="COORDINATED_MODES",
            mode_updates={v: m_90 for v in st_no_mem.vertices},
            label=f"collective_corotate_k{k}",
        )
        ev_coll = pev.evaluate(st_no_mem, prop_collective, ignore_state_memory=True)
        free_neighbor_controls.append({
            "k": k,
            "collective_delta_L": ev_coll.net_resolved_mismatch_delta_L,
            "collective_R": ev_coll.resolved_resistance_R,
        })

        curves_by_k[str(k)] = {
            "all_angles": rows_theta,
            "key_angles": [rows_theta[idx] for idx in key_angle_indices],
        }

    return {
        "degrees_tested": degrees,
        "max_total_mismatch_identity_error": max_total_identity_err,
        "max_mean_mismatch_identity_error": max_mean_identity_err,
        "max_phase_b1_gamma0_analytic_error": max_b1_analytic_err,
        "summary_at_theta_90deg": summary_at_90deg,
        "free_neighbor_collective_controls": free_neighbor_controls,
        "aggregation_preservation_classification": {
            "preserves_linear_constraint_count_k": [
                "resolved_total_mismatch_delta_L (= k*(1-cos theta))",
                "affected_vertex_rel_sum_delta (= 2*k*(1-cos theta))",
                "delta_b1_affected_star_leaves_deg1 (only when neighbor degrees are fixed O(1))",
            ],
            "suppresses_or_saturates_constraint_count_k": [
                "mean_relational_mismatch (= 1-cos theta, strictly independent of k)",
                "relational_dispersion (= 0, independent of k)",
                "phase_b1_initiating_gamma0 (= k/(k+1)*(1-cos) + k/(k+1)^2*(1-cos)^2 -> 1-cos as k->inf)",
                "phase_b1_initiating_gamma025 (-> 1-cos as k->inf; explicit gamma diluted as gamma/(k+1))",
                "delta_b1_affected_leaves_deg_k (-> 2*(1-cos) as k->inf when neighbors also have degree k!)",
            ],
        },
        "curves_by_k": curves_by_k,
    }


def _build_fixture_b_neighborhoods() -> dict[str, RelationalState]:
    """
    Construct 7 fixed-degree (k = 12) star neighborhoods in R^4 with controlled directional
    organizations, including exact matched-resultant pairs!
    """
    k = 12
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    states: dict[str, RelationalState] = {}

    def make_star(nbr_vecs: list[np.ndarray], sign_bits: list[int] | None = None) -> RelationalState:
        assert len(nbr_vecs) == k
        modes = {"center": e0.copy()}
        cs = []
        for i, v in enumerate(nbr_vecs):
            lf = f"u_{i}"
            modes[lf] = _unit(v)
            sb = 0 if sign_bits is None else sign_bits[i]
            cs.append(RelationalConstraint(f"e_{i}", "center", lf, dim=4, sign_bit=sb))
        return RelationalState(4, modes, cs)

    # 1. Fully coherent: all 12 at +e0 (||r|| = 12, ell_bar = 0, Disp = 0)
    states["B1_fully_coherent"] = make_star([e0.copy() for _ in range(k)])

    # 2. Mildly dispersed 30-deg cone around +e0 in (e1, e2) ring (||r|| = 12*cos(30) = 10.3923, ell_bar = 0.1340)
    c30, s30 = math.cos(math.pi / 6), math.sin(math.pi / 6)
    vecs_30 = [
        np.array([c30, s30 * math.cos(2 * math.pi * i / k), s30 * math.sin(2 * math.pi * i / k), 0.0])
        for i in range(k)
    ]
    states["B2_mild_cone_30deg"] = make_star(vecs_30)

    # 3. Strongly dispersed 60-deg cone around +e0 in (e1, e2) ring (||r|| = 6.0, ell_bar = 0.50, Disp = 0.0)
    c60, s60 = 0.5, math.sqrt(3.0) / 2.0
    vecs_60 = [
        np.array([c60, s60 * math.cos(2 * math.pi * i / k), s60 * math.sin(2 * math.pi * i / k), 0.0])
        for i in range(k)
    ]
    states["B3_wide_cone_60deg"] = make_star(vecs_60)

    # 4. Opposing directional groups (9 at +e0, 3 at -e0): EXACT SAME ||r|| = 6.0 & ell_bar = 0.50 as B3, but Disp = 0.75!
    vecs_9_3 = [e0.copy() for _ in range(9)] + [-e0.copy() for _ in range(3)]
    states["B4_opposing_9_vs_3"] = make_star(vecs_9_3)

    # 5. Balanced opposing bipolar groups (6 at +e0, 6 at -e0): ||r|| = 0.0, ell_bar = 1.0, Disp = 1.0
    vecs_6_6 = [e0.copy() for _ in range(6)] + [-e0.copy() for _ in range(6)]
    states["B5_bipolar_6_vs_6"] = make_star(vecs_6_6)

    # 6. Balanced 3-axis octahedral frustration (2 each at +-e0, +-e1, +-e2): ||r|| = 0.0, ell_bar = 1.0, Disp = 1/3
    axes = [
        np.array([1.0, 0.0, 0.0, 0.0]),
        np.array([-1.0, 0.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0, 0.0]),
        np.array([0.0, -1.0, 0.0, 0.0]),
        np.array([0.0, 0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, -1.0, 0.0]),
    ]
    states["B6_octahedral_frustrated"] = make_star(axes * 2)

    # 7. Transport-frustrated star (all neighbor modes +e0, 6 edges have a_e = 1):
    #    Locally gauge-equivalent to B5 under fixed transport, curable to L=0 via transport flips!
    states["B7_transport_frustrated_6_vs_6"] = make_star(
        [e0.copy() for _ in range(k)],
        sign_bits=[0] * 6 + [1] * 6,
    )

    return states


def run_fixture_b_coherence_fixed_degree() -> dict[str, Any]:
    """
    Section 8 — Fixture B: Coherence at Fixed Degree (k = 12).
    Tests directional & magnitude dependence of (B, R, Delta L, Delta Disp), verifies
    L_v(m_v) = k - <m_v, r_v>, and proves what information is retained vs. lost by r_v.
    """
    states = _build_fixture_b_neighborhoods()
    nev = NeighborhoodEvaluator()
    pev = ProposedEventEvaluator()
    thetas = np.linspace(0.0, math.pi, 37).tolist()

    # Two orthogonal rotation planes from initial m_center = +e0:
    #   - 'in_spread_e1': rotates +e0 toward +e1 (cuts into cone/octahedral transverse spread)
    #   - 'out_of_spread_e3': rotates +e0 toward +e3 (orthogonal to all neighbor vectors in B1..B7!)
    planes = {
        "in_spread_e1": np.array([0.0, 1.0, 0.0, 0.0]),
        "out_of_spread_e3": np.array([0.0, 0.0, 0.0, 1.0]),
    }

    max_resultant_identity_err = 0.0
    configs_out: dict[str, Any] = {}

    for name, st in states.items():
        init_ev = nev.evaluate_vertex(st, "center", ignore_state_memory=True)
        max_resultant_identity_err = max(
            max_resultant_identity_err,
            abs(init_ev.total_relational_mismatch - init_ev.analytical_resultant_mismatch),
        )

        plane_curves: dict[str, list[dict[str, Any]]] = {}
        for pname, tangent in planes.items():
            rows = []
            for theta in thetas:
                m_cand = math.cos(theta) * np.array([1.0, 0.0, 0.0, 0.0]) + math.sin(theta) * tangent
                prop = ProposedEvent(
                    event_family="SINGLE_MODE",
                    initiating_vertices=("center",),
                    mode_updates={"center": m_cand},
                    label=f"{name}_{pname}_{theta:.4f}",
                )
                res = pev.evaluate(st, prop, ignore_state_memory=True)
                aft_c = res.neighborhoods_after["center"]
                max_resultant_identity_err = max(
                    max_resultant_identity_err,
                    abs(aft_c.total_relational_mismatch - aft_c.analytical_resultant_mismatch),
                )
                rows.append({
                    "theta_rad": theta,
                    "theta_deg": math.degrees(theta),
                    "B": res.resolved_benefit_B,
                    "R": res.resolved_resistance_R,
                    "delta_L": res.net_resolved_mismatch_delta_L,
                    "L_after": aft_c.total_relational_mismatch,
                    "disp_rel_before": init_ev.relational_dispersion,
                    "disp_rel_after": aft_c.relational_dispersion,
                    "delta_disp_rel": aft_c.relational_dispersion - init_ev.relational_dispersion,
                    "delta_b1_initiating_score": res.initiating_phase_b1_score_delta,
                })
            plane_curves[pname] = rows

        # Also test optimal single-edge transport flip & coordinated multi-edge transport cure!
        best_single_flip_delta_L = 0.0
        curing_flips: dict[str, int] = {}
        for cid in st.constraint_ids:
            c = st.constraint(cid)
            ell_cur = init_ev.individual_mismatches[cid]
            # Flipping central sign maps dot -> -dot, so ell: (1 - d) -> (1 + d) = 2 - ell_cur, delta = 2 - 2*ell_cur
            prop_f = ProposedEvent("SINGLE_TRANSPORT", transport_updates={cid: 1 - int(c.central_sign_bit or 0)})
            rf = pev.evaluate(st, prop_f, ignore_state_memory=True)
            best_single_flip_delta_L = min(best_single_flip_delta_L, rf.net_resolved_mismatch_delta_L)
            if rf.net_resolved_mismatch_delta_L < -1e-12:
                curing_flips[str(cid)] = 1 - int(c.central_sign_bit or 0)

        if curing_flips:
            res_multi_flip = pev.evaluate(
                st,
                ProposedEvent("COORDINATED_JOINT", transport_updates=curing_flips),
                ignore_state_memory=True,
            )
            post_transport_cure_L = res_multi_flip.neighborhoods_after["center"].total_relational_mismatch
        else:
            post_transport_cure_L = init_ev.total_relational_mismatch

        configs_out[name] = {
            "initial": {
                "k": init_ev.constraint_count,
                "total_L": init_ev.total_relational_mismatch,
                "mean_ell": init_ev.mean_relational_mismatch,
                "disp_rel": init_ev.relational_dispersion,
                "resultant_vector": init_ev.transported_resultant.tolist(),
                "resultant_norm": init_ev.resultant_norm,
                "concentration": init_ev.relational_concentration,
            },
            "best_single_transport_flip_delta_L": best_single_flip_delta_L,
            "min_mismatch_after_beneficial_sign_flips": post_transport_cure_L,
            "plane_90deg_comparison": {
                pname: plane_curves[pname][18] for pname in planes
            },
            "plane_curves": plane_curves,
        }

    # Highlight the two exact matched-resultant pairs at theta = 90 deg in `in_spread_e1`!
    b3_90 = configs_out["B3_wide_cone_60deg"]["plane_90deg_comparison"]["in_spread_e1"]
    b4_90 = configs_out["B4_opposing_9_vs_3"]["plane_90deg_comparison"]["in_spread_e1"]
    b5_90_in = configs_out["B5_bipolar_6_vs_6"]["plane_90deg_comparison"]["in_spread_e1"]
    b6_90_in = configs_out["B6_octahedral_frustrated"]["plane_90deg_comparison"]["in_spread_e1"]
    b6_90_out = configs_out["B6_octahedral_frustrated"]["plane_90deg_comparison"]["out_of_spread_e3"]

    return {
        "k_fixed": 12,
        "max_resultant_identity_error": max_resultant_identity_err,
        "matched_resultant_pair_1_norm_6": {
            "shared_resultant": [6.0, 0.0, 0.0, 0.0],
            "shared_initial_mean_mismatch": 0.5,
            "shared_net_delta_L_at_90deg": b3_90["delta_L"],
            "B3_wide_cone_60deg_at_90deg": {
                "B": b3_90["B"],
                "R": b3_90["R"],
                "delta_disp_rel": b3_90["delta_disp_rel"],
                "min_L_after_sign_flips": configs_out["B3_wide_cone_60deg"]["min_mismatch_after_beneficial_sign_flips"],
            },
            "B4_opposing_9_vs_3_at_90deg": {
                "B": b4_90["B"],
                "R": b4_90["R"],
                "delta_disp_rel": b4_90["delta_disp_rel"],
                "min_L_after_sign_flips": configs_out["B4_opposing_9_vs_3"]["min_mismatch_after_beneficial_sign_flips"],
            },
        },
        "matched_resultant_pair_2_norm_0": {
            "shared_resultant": [0.0, 0.0, 0.0, 0.0],
            "shared_initial_mean_mismatch": 1.0,
            "shared_net_delta_L_every_direction": 0.0,
            "B5_bipolar_6_vs_6_at_90deg_e1": {
                "B": b5_90_in["B"],
                "R": b5_90_in["R"],
                "delta_disp_rel": b5_90_in["delta_disp_rel"],
                "delta_b1_score": b5_90_in["delta_b1_initiating_score"],
            },
            "B6_octahedral_at_90deg_e1_vs_e3": {
                "in_spread_e1": {"B": b6_90_in["B"], "R": b6_90_in["R"], "delta_disp_rel": b6_90_in["delta_disp_rel"]},
                "out_of_spread_e3": {"B": b6_90_out["B"], "R": b6_90_out["R"], "delta_disp_rel": b6_90_out["delta_disp_rel"]},
            },
        },
        "configurations": configs_out,
    }
