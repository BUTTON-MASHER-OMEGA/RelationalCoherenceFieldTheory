"""
Automated Regression & Scientific Invariant Test Suite for LCO Phase 3
(`tests/test_phase3_experiments.py`).
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True

PKG_ROOT = Path(__file__).resolve().parents[1]
if str(PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(PKG_ROOT))

from lco_p3_core.analytical_and_controls import (
    run_all_phase3_negative_controls,
    run_analytical_verifications,
)
from lco_p3_core.experiments_abc import (
    run_experiment_a_event_anatomy,
    run_experiment_b_comparative_semantics,
    run_experiment_c_atomicity_and_composition,
)


def test_experiment_a_b_c_invariants():
    ra = run_experiment_a_event_anatomy()
    rb = run_experiment_b_comparative_semantics()
    rc = run_experiment_c_atomicity_and_composition()

    # Exp A: BW3 stage-1 original jump accepted by R1/R2 (-0.140625) and rejected by P2 (+0.171875) & R5
    c_orig = ra["candidates"][0]
    assert abs(c_orig["per_vertex_score_vector"]["s_1"]["b1_score_delta"] - (-0.140625)) < 1e-15
    assert c_orig["policy_decisions"]["R1_natural_written_sum_B1"]["accepted"] is True
    assert c_orig["policy_decisions"]["P2_complete_B1"]["accepted"] is False
    assert abs(c_orig["policy_decisions"]["P2_complete_B1"]["scalar_delta"] - 0.171875) < 1e-14

    # Exp A: Joint two-mode `(s_1, s1_neg) -> +e_1` (`A7`) flips P2_complete_B1 from False to True!
    c_joint2 = [c for c in ra["candidates"] if c["label"].startswith("A7_")][0]
    assert c_joint2["policy_decisions"]["P2_complete_B1"]["accepted"] is True
    assert c_joint2["policy_decisions"]["R5_complete_affected_veto_B1"]["accepted"] is False

    # Exp B: Exact separation witnesses SW1..SW5
    sw = rb["separation_witnesses"]
    assert sw["SW1_partner_gain_masks_partner_loss"]["policy_decisions"]["R1_natural_written_sum_B1"]["accepted"] is True
    assert sw["SW1_partner_gain_masks_partner_loss"]["policy_decisions"]["R2_natural_written_veto_B1"]["accepted"] is False
    assert sw["SW2_written_improves_nonparticipants_worsen"]["policy_decisions"]["R2_natural_written_veto_B1"]["accepted"] is True
    assert sw["SW2_written_improves_nonparticipants_worsen"]["policy_decisions"]["P2_complete_B1"]["accepted"] is False
    assert sw["SW3_pareto_nonincrease_vs_strict_unanimous"]["policy_decisions"]["R2_natural_written_veto_B1"]["accepted"] is True
    assert sw["SW3_pareto_nonincrease_vs_strict_unanimous"]["policy_decisions"]["R2s_natural_strict_unanimous_B1"]["accepted"] is False
    assert sw["SW4_complete_b1_improves_while_L_increases"]["policy_decisions"]["P2_complete_B1"]["accepted"] is True
    assert sw["SW4_complete_b1_improves_while_L_increases"]["policy_decisions"]["P3_total_relational"]["accepted"] is False
    assert sw["SW5_caller_omits_transport_endpoint"]["policy_decisions"]["P1_initiating_B1"]["accepted"] is True
    assert sw["SW5_caller_omits_transport_endpoint"]["policy_decisions"]["R1_natural_written_sum_B1"]["accepted"] is False

    # Exp C: Composition witnesses CW1a, CW1b, CW2, CW3, CW4
    cw = rc["composition_cases"]
    for k in ("CW1a_two_mode_synergistic_barrier", "CW1b_mode_and_transport_synergy"):
        r1d = cw[k]["by_policy"]["R1_natural_written_sum_B1"]
        assert r1d["A_independent"] is False and r1d["B_independent"] is False
        assert r1d["joint_atomic"] is True and r1d["d1_minimal_irreducible_under_policy"] is True
    assert cw["CW2_order_dependent_and_veto_divergent"]["by_policy"]["R2_natural_written_veto_B1"]["seq_A_then_B_complete"] is True
    assert cw["CW2_order_dependent_and_veto_divergent"]["by_policy"]["R2_natural_written_veto_B1"]["joint_atomic"] is False
    assert cw["CW3_admissible_constituents_inadmissible_joint"]["by_policy"]["R1_natural_written_sum_B1"]["joint_atomic"] is False
    assert cw["CW4_disjoint_subsidy_bundle"]["joint_affected_support_connected"] is False


def test_analytical_laws_and_twenty_negative_controls():
    ma = run_analytical_verifications()
    nc = run_all_phase3_negative_controls()

    assert ma["M1_threshold_cell_scope_formula_max_err"] < 1e-14
    assert ma["M2_two_mode_barrier_formula_max_err"] < 1e-14
    assert 2.98 < ma["M3_fixed_neighbor_K_times_theta_star_convergence_to_3"]["K_256"] < 3.01
    assert ma["M4_memory_quadratic_margin_max_err"] < 1e-14
    assert ma["M5_resolution_window_K64_4deg_accepted_8deg_rejected"]["accepted_4deg"] is True
    assert ma["M5_resolution_window_K64_4deg_accepted_8deg_rejected"]["accepted_8deg"] is False
    assert nc["total_controls"] == 20
    assert nc["all_twenty_controls_passed"] is True


def test_saved_de_fgh_json_artifacts_consistency():
    res_dir = PKG_ROOT / "results"
    assert (res_dir / "experiment_de_summary.json").is_file()
    assert (res_dir / "experiment_fgh_summary.json").is_file()

    de = json.loads((res_dir / "experiment_de_summary.json").read_text(encoding="utf-8"))
    fgh = json.loads((res_dir / "experiment_fgh_summary.json").read_text(encoding="utf-8"))

    # Verify iso-degree [3]*8 pair (`cubic_ladder_12e` vs `clustered_two_K4_bridge_12e`)
    desc = de["experiment_E"]["topology_descriptors"]
    assert desc["cubic_ladder_12e"]["degree_sequence_sorted"] == [3] * 8
    assert desc["clustered_two_K4_bridge_12e"]["degree_sequence_sorted"] == [3] * 8
    assert desc["cubic_ladder_12e"]["fiedler_algebraic_connectivity"] > desc["clustered_two_K4_bridge_12e"]["fiedler_algebraic_connectivity"]

    mono_runs = {
        r["topology"]: r
        for r in de["experiment_E"]["topology_x_protocol_runs"]
        if r["protocol"] == "monotone_same_direction"
    }
    assert mono_runs["clustered_two_K4_bridge_12e"]["final_gram_deformation_rms"] > 2.0 * mono_runs["cubic_ladder_12e"]["final_gram_deformation_rms"]

    # Verify Experiment G independent-snapshot gauge invariance (< 1e-14) & recovery (< 0.35)
    g_inv = fgh["experiment_G"]["independent_snapshot_gauge_invariance_check"]
    assert g_inv["gram_rms_diff"] < 1e-14
    assert g_inv["procrustes_residual_diff"] < 1e-14
    rec_c = fgh["experiment_G"]["archetype_summaries"]["C_transient_split_then_recovery"]["continuous_metrics"]
    assert rec_c["recovery_ratio_final_over_peak"] < 0.35
