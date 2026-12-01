"""
Automated verification tests for Phase 1 Fixtures (A–F), Phase B1 Cross-Metric
Divergence Witnesses (W1–W5), and Matched Policy Experiments (Sections 7–15).
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.dont_write_bytecode = True

import numpy as np

PKG_ROOT = Path(__file__).resolve().parents[1]
if str(PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(PKG_ROOT))

from lco_foundations.fixtures_ab import (
    run_fixture_a_constraint_count,
    run_fixture_b_coherence_fixed_degree,
)
from lco_foundations.fixtures_cd import (
    run_fixture_c_connected_dependencies,
    run_fixture_d_memory_types,
)
from lco_foundations.fixtures_ef import (
    run_fixture_e_asymmetric_alignment,
    run_fixture_f_effective_gamma,
)
from lco_foundations.policy_experiments import (
    run_section14_phase_b1_frozen_comparisons,
    run_section15_acceptance_policy_experiments,
)


def test_fixtures_a_and_b_exact_identities():
    ra = run_fixture_a_constraint_count()
    assert ra["max_total_mismatch_identity_error"] < 1e-12
    assert ra["max_mean_mismatch_identity_error"] < 1e-13
    assert ra["max_phase_b1_gamma0_analytic_error"] < 1e-13
    for ctrl in ra["free_neighbor_collective_controls"]:
        assert abs(ctrl["collective_delta_L"]) < 1e-13
        assert abs(ctrl["collective_R"]) < 1e-13

    rb = run_fixture_b_coherence_fixed_degree()
    assert rb["max_resultant_identity_error"] < 1e-13
    p1 = rb["matched_resultant_pair_1_norm_6"]
    assert abs(p1["B3_wide_cone_60deg_at_90deg"]["R"] - p1["B4_opposing_9_vs_3_at_90deg"]["R"]) > 1.0
    assert abs(p1["B4_opposing_9_vs_3_at_90deg"]["min_L_after_sign_flips"]) < 1e-13
    assert p1["B3_wide_cone_60deg_at_90deg"]["min_L_after_sign_flips"] > 5.0


def test_fixtures_c_and_d_connected_and_memory():
    rc = run_fixture_c_connected_dependencies()
    # Prism vs K_{3,3} matched 3-regular 1-hop difference
    assert rc["matched_3regular_comparison_summary"]["prism_1hop_delta_L"] < rc["matched_3regular_comparison_summary"]["K33_1hop_delta_L"] - 0.1
    # Local gauge control has zero resistance
    assert rc["local_frame_gauge_control_on_prism"]["is_local_frame_gauge_equivalence"] is True
    assert abs(rc["local_frame_gauge_control_on_prism"]["R"]) < 1e-13
    for row in rc["pinned_chain_length_scaling"]:
        assert row["abs_error"] < 1e-9

    rd = run_fixture_d_memory_types()
    assert rd["D2_historical_memory"]["modes_and_transports_bit_identical"] is True
    assert rd["D2_historical_memory"]["history_independent_evaluator_bit_identical"] is True
    # History B breaks +-45 deg symmetry while History A preserves +-45 deg symmetry!
    ha_p, ha_m = rd["D2_historical_memory"]["history_A_plus45_vs_minus45_delta_total_with_mem"]
    hb_p, hb_m = rd["D2_historical_memory"]["history_B_plus45_vs_minus45_delta_total_with_mem"]
    assert abs(ha_p - ha_m) < 1e-14
    assert hb_p < hb_m - 0.05


def test_fixtures_e_and_f_alignment_and_gamma():
    re = run_fixture_e_asymmetric_alignment()
    # Symmetric control K_6 vs K_6 shifts equally up to tiny round-robin tie symmetry
    s_sym = re["scenarios"]["E1_symmetric_control_K6_vs_K6"]["refinement_resolved_total_policy"]
    assert abs(s_sym["mean_shift_A_deg"] - s_sym["mean_shift_B_deg"]) < 5.0
    # Identity-swap control on K_8 vs K_2 (separating exact relabeling invariance from Gauss-Seidel first-mover effect!)
    sw = re["identity_swap_control_E2"]
    assert abs(sw["original_shift_K8_deg"] - sw["matched_order_relabeled_shift_K8_deg"]) < 1e-12
    assert abs(sw["original_shift_K2_deg"] - sw["matched_order_relabeled_shift_K2_deg"]) < 1e-12
    # Under sequential first-mover reversal, K_2 still shifts > 15x more than K_8 in both orders!
    assert sw["sequential_first_mover_swapped_shift_K2_deg"] > 15.0 * sw["sequential_first_mover_swapped_shift_K8_deg"]
    # Counterexample E7 antipodal standoff: zero movement!
    s_anti = re["scenarios"]["E7_counterexample_antipodal_standoff_K10_vs_K4"]["refinement_resolved_total_policy"]
    assert s_anti["mean_shift_A_deg"] == 0.0 and s_anti["mean_shift_B_deg"] == 0.0
    # Counterexample E8 resistant bulk != dominant inducer
    ce8 = re["counterexample_E8_resistant_bulk_not_dominant_inducer"]
    assert ce8["target_optimal_angle_to_small_K3_deg"] < ce8["target_optimal_angle_to_huge_K12_deg"]

    rf = run_fixture_f_effective_gamma()
    for row in rf["F1_aligned_fixed_resolution_sweep"]:
        assert abs(row["calibrated_gamma_eff_total"] - row["k_omitted"]) < 1e-11
        assert row["heldout_max_abs_error_total_delta_L"] < 1e-11
    f2_tilt = rf["F2_general_fixed_omitted_regimes"]["tilted_dispersed_12"]
    assert f2_tilt["heldout_max_err_delta_L_resultant_anchor"] < 1e-11
    assert f2_tilt["heldout_max_err_sum_sq_second_moment_tensor"] < 1e-11
    assert f2_tilt["heldout_rmse_delta_L_naive_anchor"] > 0.5
    f3_aniso = rf["F3_compliant_omitted_substructure"]["anisotropic_compliant_branches_at_60deg"]
    assert f3_aniso["scalar_gamma_isotropic_prediction_difference"] == 0.0
    assert f3_aniso["directional_anisotropy_gap"] > 0.05


def test_section14_and_15_divergences_and_determinism():
    s14 = run_section14_phase_b1_frozen_comparisons()["frozen_witness_catalog"]
    assert s14["W1_unanimous_coherent_restoration"]["policies_unanimous"] is True

    # W2: Mode update worsens total mismatch (delta_L > 0) yet Phase B1 initiating accepts!
    w2 = s14["W2_mode_dispersion_collapse_worsens_total_mismatch"]
    assert w2["metrics"]["2_resolved_total_mismatch_delta_L"] > 1.5
    assert w2["policy_decisions"]["phase_b1_initiating_region"]["accepted"] is True
    assert w2["policy_decisions"]["resolved_total_mismatch_pure_rel"]["accepted"] is False

    # W3: Single-edge transport flip worsens edge mismatch (delta_L > 0) yet Phase B1 accepts!
    w3 = s14["W3_transport_flip_worsens_mismatch_accepted_by_B1"]
    assert w3["metrics"]["2_resolved_total_mismatch_delta_L"] > 0.15
    assert w3["policy_decisions"]["phase_b1_initiating_region"]["accepted"] is True
    assert w3["policy_decisions"]["resolved_total_mismatch_pure_rel"]["accepted"] is False

    # W4: Degree asymmetry — initiating B1 & resolved total mismatch accept, complete affected B1 rejects!
    w4 = s14["W4_degree_asymmetry_initiating_accepts_affected_rejects"]
    assert w4["metrics"]["2_resolved_total_mismatch_delta_L"] < -1.5
    assert w4["policy_decisions"]["phase_b1_initiating_region"]["accepted"] is True
    assert w4["policy_decisions"]["complete_affected_region"]["accepted"] is False

    # Section 15 deterministic replay check
    s15_a = run_section15_acceptance_policy_experiments()
    s15_b = run_section15_acceptance_policy_experiments()
    for tb in s15_a["testbeds"]:
        for pol in s15_a["testbeds"][tb]["policy_trajectories"]:
            assert (
                s15_a["testbeds"][tb]["policy_trajectories"][pol]["final_state_sha256"]
                == s15_b["testbeds"][tb]["policy_trajectories"][pol]["final_state_sha256"]
            )
