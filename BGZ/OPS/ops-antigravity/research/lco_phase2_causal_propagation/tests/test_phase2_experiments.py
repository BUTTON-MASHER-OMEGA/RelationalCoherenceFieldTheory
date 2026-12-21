"""
Automated regression and scientific invariant test suite for LCO Phase 2
(`tests/test_phase2_experiments.py`).

Tests:
  1. Experiment A (`W3`): step-1 counterfactual classes, multi-step newly admissible
     outside-seed secondary generation at step 13, and concrete-write replay check.
  2. Experiment B: exact `|E| <= 2` (`P_3`) impossibility theorem (`Delta C_B1 >= 7/18 Delta L`),
     sharp 3-edge positive witnesses (`BW0_K3`, `BW0_P4`), `BW1`, `BW3`, and exhaustive
     4-cardinal small-graph bound.
  3. Experiment C: all outcome classes (`immediate_absorption`, `local_redistribution`,
     `secondary_generation_followed_by_termination`, `multi_hop_secondary_generation`,
     `unresolved_continuation_within_budget`) and intermediate skip-fork causal necessity.
  4. Experiment D & Section 12: density stiffness (`C8` vs `K8`), Procrustes rigid rotation
     fraction (`tight` > `loose`), and pure gauge vs physical reorientation separation.
  5. Experiment E: `P1..P6` + `P3_total_with_memory` sensitivity & `MW_mem` dispersion-free
     memory-initiated secondary generation under `P5_initiating_mean`.
  6. Experiment F: zero-double-counting disjoint shell sum (`< 1e-13`) and coexistence of
     global mismatch descent (`Delta L_global < 0`) with outward secondary generation (`Delta L_outer > 0`).
  7. Experiment G: schedule order speed vs 5-pass convergence, 10 random seed permutations,
     restricted vs rich proposal bank, continuation trees, and scalar-coincidence trap rejection.
  8. Section 13: all 9 negative controls (`all_nine_controls_passed == True`).
  9. Fixture reconstruction: reload `fixtures/minimal_positive_and_negative_witnesses.json`
     from disk and verify deterministic witness evaluation.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True

import numpy as np

ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from lco_p2_core.evaluator import ProposedEvent, ProposedEventEvaluator
from lco_p2_core.experiments_ab import (
    run_experiment_a_w3_counterfactual,
    run_experiment_b_witness_search,
)
from lco_p2_core.experiments_cd import (
    run_experiment_c_causal_continuation,
    run_experiment_d_receiving_structure,
)
from lco_p2_core.experiments_efg import (
    run_experiment_e_profile_and_memory_sensitivity,
    run_experiment_f_regional_accounting,
    run_experiment_g_scheduling_trees_and_recurrence,
    run_section13_negative_controls,
)
from lco_p2_core.profiles import DEFAULT_STRICT_TOL, AcceptanceProfile
from lco_p2_core.state import MemoryRecord, RelationalConstraint, RelationalState


def test_experiment_a_w3_counterfactual():
    res_a = run_experiment_a_w3_counterfactual()
    assert res_a["seed_event_summary"]["committed_in_C"] is True
    assert abs(res_a["seed_event_summary"]["delta_L"] - 0.2) < 1e-12
    # Step-1 frozen scan: 2 newly admissible pure resolutions, 0 immediate step-1 outside-seed gen
    assert res_a["step1_covariant_class_counts"]["newly_admissible_pure_resolution"] == 2
    assert len(res_a["concrete_write_secondary_generation_witnesses_on_W3"]) == 0
    # Multi-step matched trajectory: step 13 opens genuine newly admissible outside-seed generation!
    active = res_a["matched_trajectory_uv_first"]["summary"]["active_step_comparisons"]
    sec_steps = [s for s in active if s["satisfies_section6_primary_target_witness"]]
    assert len(sec_steps) >= 1
    assert sec_steps[0]["concrete_c_accepted_on_current_S"] is False
    assert sec_steps[0]["outside_seed_generated_R_in_C"] > 1.0


def test_experiment_b_sharp_witnesses_and_p3_impossibility():
    res_b = run_experiment_b_witness_search()

    # Verify sharp 3-edge positive witnesses & 5-node BW1 & 14-node net-amplifying BW3
    for wk in (
        "BW0_K3_minimal_graph",
        "BW0_P4_minimal_tree",
        "BW1_minimal_5node_redistributive",
        "BW3_covariant_net_amplifying_1stage",
    ):
        assert res_b[wk]["seed_delta_L"] > DEFAULT_STRICT_TOL
        assert res_b[wk]["profiles"]["P1_initiating_B1"]["qualifies_full_two_step_witness"] is True
        assert res_b[wk]["profiles"]["P3_total_relational"]["seed_accepted"] is False
        assert res_b[wk]["profiles"]["P5_initiating_mean"]["seed_accepted"] is False

    assert res_b["BW3_covariant_net_amplifying_1stage"]["profiles"]["P1_initiating_B1"][
        "qualifies_net_amplifying_both_steps"
    ] is True

    # Verify exhaustive 4-cardinal small-graph search yields 0 witnesses up to 5 nodes
    for tk, tv in res_b["exhaustive_4cardinal_small_graph_search"].items():
        assert tv["positive_secondary_witness_pairs_P1"] == 0
    assert res_b["exhaustive_4cardinal_small_graph_search"]["path3_3nodes_2edges"][
        "admissible_generating_seeds_with_unaffected_edges_P1"
    ] == 0

    # Random continuous verification of the exact P_3 two-edge impossibility theorem:
    # On P_3 (0 - 1 - 2) without memory, ANY single-mode edit at leaf 0 or single-transport edit on (0,1)
    # with Delta L > 0 satisfies Delta C_B1 >= (7/18) Delta L > 0!
    rng = np.random.default_rng(20260401)
    pev = ProposedEventEvaluator()
    for _ in range(50):
        vecs = rng.normal(size=(3, 3))
        vecs /= np.linalg.norm(vecs, axis=1, keepdims=True)
        U01, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        U12, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        st = RelationalState(
            3,
            {0: vecs[0], 1: vecs[1], 2: vecs[2]},
            [
                RelationalConstraint("e01", 0, 1, 3, u_to_v=U01),
                RelationalConstraint("e12", 1, 2, 3, u_to_v=U12),
            ],
        )
        m_new = rng.normal(size=3)
        m_new /= np.linalg.norm(m_new)
        ev_leaf = pev.evaluate(st, ProposedEvent("SINGLE_MODE", initiating_vertices=(0,), mode_updates={0: m_new}), True)
        if ev_leaf.net_resolved_mismatch_delta_L > 1e-8:
            assert ev_leaf.initiating_phase_b1_score_delta >= 0.5 * ev_leaf.net_resolved_mismatch_delta_L - 1e-12

        U01_new, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        ev_tr = pev.evaluate(
            st,
            ProposedEvent("SINGLE_TRANSPORT", initiating_vertices=(0, 1), initiating_constraints=("e01",), transport_updates={"e01": U01_new}),
            True,
        )
        if ev_tr.net_resolved_mismatch_delta_L > 1e-8:
            assert ev_tr.initiating_phase_b1_score_delta >= (7.0 / 18.0) * ev_tr.net_resolved_mismatch_delta_L - 1e-12


def test_experiment_c_continuation_and_skip_forks():
    rc = run_experiment_c_causal_continuation()
    assert rc["C0a_immediate_resistance"]["outcome_class"] == "immediate_absorption"
    assert rc["C0c_local_redistribution_without_outside_gen"]["outcome_class"] == "local_redistribution"
    assert rc["C0b_single_hop_secondary_then_termination"]["outcome_class"] == "secondary_generation_followed_by_termination"
    assert rc["C1_BW1_attenuating_chain"]["outcome_class"] == "multi_hop_secondary_generation"
    assert rc["C2_BW3_domino_4stage"]["outcome_class"] == "multi_hop_secondary_generation"
    assert rc["C3_W3_extended_3hop_chain"]["outcome_class"] == "unresolved_continuation_within_budget"

    # Skip fork k on 4-stage domino halts at exact hop k - 1!
    for k in (1, 2, 3, 4):
        fk = rc["C2_intermediate_skip_forks"][f"skip_stage_{k}"]
        assert fk["accepted_post_seed_events_C"] == k - 1
        assert fk["max_edge_distance_secondary_generation_C"] == k - 1
        assert abs(fk["final_L_C"] - (18.0 + (k - 1))) < 1e-12


def test_experiment_d_receiving_structure_and_section12():
    rd = run_experiment_d_receiving_structure()
    dc = rd["cases"]

    # Dense K8 rotates strictly less than Sparse C8 under identical interface contacts (1/K stiffness)
    assert dc["D4_dense_tight_c1"]["orientation_C"]["mean_resultant_rotation_deg"] < dc["D2_sparse_tight_c1"]["orientation_C"]["mean_resultant_rotation_deg"]
    assert dc["D4_dense_tight_c2"]["orientation_C"]["mean_resultant_rotation_deg"] < dc["D2_sparse_tight_c2"]["orientation_C"]["mean_resultant_rotation_deg"]
    assert dc["D4_dense_tight_c4"]["orientation_C"]["mean_resultant_rotation_deg"] < dc["D2_sparse_tight_c4"]["orientation_C"]["mean_resultant_rotation_deg"]

    # Dense tight moves substantially more as a rigid body than dense loose
    assert dc["D4_dense_tight_c2"]["orientation_C"]["rigid_collective_reorientation_fraction"] > 0.90
    assert dc["D3_dense_loose_c2"]["orientation_C"]["rigid_collective_reorientation_fraction"] < 0.40

    # Section 12 pure gauge vs physical reorientation control
    gc = rd["section12_gauge_vs_physical_reorientation_control"]
    assert gc["pure_gauge_equivalence_true"] is True
    assert abs(gc["pure_gauge_L_delta"]) < 1e-13
    assert gc["physical_collective_tilt_equivalence_false"] is True
    assert abs(gc["physical_collective_tilt_L_delta"]) > 0.1


def test_experiment_efg_and_negative_controls():
    re = run_experiment_e_profile_and_memory_sensitivity()
    rf = run_experiment_f_regional_accounting()
    rg = run_experiment_g_scheduling_trees_and_recurrence()
    rnc = run_section13_negative_controls()

    # Memory-initiated secondary generation under dispersion-free P5_initiating_mean
    mw = re["memory_initiated_dispersion_free_witness"]
    assert mw["with_intrinsic_memory"]["P5_initiating_mean"]["seed_accepted"] is True
    assert mw["with_intrinsic_memory"]["P5_initiating_mean"]["secondary_outside_seed_events"] == 1
    assert mw["without_memory_control"]["P5_initiating_mean"]["seed_accepted"] is False

    # Regional partition exactness & F1 global-descent + outer-generation coexistence
    assert rf["F1_compact_global_descent_with_outer_generation"]["coexists_global_decrease_and_outer_increase"] is True
    for fv in rf.values():
        assert fv["max_partition_identity_error"] < 1e-13

    # Domino schedule order: 1-pass speed sensitivity vs 5-pass order invariance
    assert rg["domino_schedule_order_1pass_max_hop"]["forward_1pass"] == 4
    assert rg["domino_schedule_order_1pass_max_hop"]["reverse_1pass"] == 1
    assert rg["domino_schedule_order_5pass_max_hop"]["reverse_5pass"] == 4
    assert all(r["C2_max_edge_dist"] == 4 and abs(r["C2_final_L"] - 22.0) < 1e-12 for r in rg["ten_random_seed_permutations"])

    # Recurrence vs scalar coincidence trap
    rec = rg["recurrence_vs_scalar_coincidence_audit"]
    assert rec["any_exact_recurrence_in_all_runs"] is False
    assert rec["scalar_L_identical"] is True
    assert rec["full_state_key_equal"] is False
    assert rec["gauge_equivalent"] is False

    # All 9 negative controls
    assert rnc["all_nine_controls_passed"] is True
    assert abs(rnc["naive_vertex_star_double_count_ratio"] - 2.0) < 1e-13


def test_saved_fixture_reload_and_replay():
    fx_path = ROOT_DIR / "fixtures" / "minimal_positive_and_negative_witnesses.json"
    assert fx_path.exists(), "Run run_phase2_experiments.py first to materialize fixtures."
    data = json.loads(fx_path.read_text(encoding="utf-8"))

    pev = ProposedEventEvaluator()
    p1 = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)

    bw1_fx = data["positive_witnesses"]["BW1_star_tail_cardinal_seed"]
    st_dict = bw1_fx["initial_state"]
    st = RelationalState(
        mode_dim=st_dict["mode_dim"],
        modes={k: np.array(v, dtype=np.float64) for k, v in st_dict["modes"].items()},
        constraints=[
            RelationalConstraint(c["cid"], c["u"], c["v"], st_dict["mode_dim"], u_to_v=np.array(c["u_to_v"], dtype=np.float64))
            for c in st_dict["constraints"]
        ],
        memory={
            k: MemoryRecord(anchor=np.array(m["anchor"]), gamma=m["gamma"], provenance=m["provenance"])
            for k, m in st_dict["memory"].items()
        },
    )
    seed_p = ProposedEvent("SINGLE_MODE", mode_updates={k: np.array(v) for k, v in bw1_fx["seed_mode_updates"].items()})
    next_p = ProposedEvent("SINGLE_MODE", mode_updates={k: np.array(v) for k, v in bw1_fx["next_mode_updates"].items()})
    ev_seed = pev.evaluate(st, seed_p, ignore_state_memory=True)
    assert p1.decide(ev_seed).accepted and ev_seed.net_resolved_mismatch_delta_L > 0.99
    st_c = st.with_updates(mode_updates=seed_p.mode_updates)
    assert p1.decide(pev.evaluate(st_c, next_p, ignore_state_memory=True)).accepted is True
    assert p1.decide(pev.evaluate(st, next_p, ignore_state_memory=True)).accepted is False
