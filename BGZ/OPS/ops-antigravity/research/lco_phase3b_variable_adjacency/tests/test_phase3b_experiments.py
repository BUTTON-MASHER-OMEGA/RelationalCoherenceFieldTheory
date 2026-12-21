"""
Comprehensive regression & artifact integrity suite for LCO Phase 3B
(`tests/test_phase3b_experiments.py`).
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lco_p3b_core.operators import load_episodes_jsonl_gz, replay_episode_ledger
from lco_p3b_core.postrun_taxonomy import (
    classify_survivor_component_exact,
    evaluate_registered_region_retention,
    register_candidate_regions,
)
from lco_p3b_core.state import EdgeRecord, VariableAdjacencyState


def test_runtime_modules_free_of_teleology_and_shape_targets() -> None:
    forbidden_substrings = (
        "600-cell",
        "600_cell",
        "120-cell",
        "120_cell",
        "1.618",
        "golden_ratio",
        "resemblance",
        "tetrahedr",
        "octahedr",
        "icosahedr",
        "cuboctahedr",
        "dodecahedr",
    )
    runtime_files = [
        ROOT / "lco_p3b_core" / "state.py",
        ROOT / "lco_p3b_core" / "operators.py",
        ROOT / "lco_p3b_core" / "experiments_main.py",
        ROOT / "lco_p3b_core" / "experiments_controls.py",
    ]
    for fpath in runtime_files:
        txt = fpath.read_text(encoding="utf-8").lower()
        for tok in forbidden_substrings:
            assert tok not in txt, f"Forbidden teleological token {tok!r} found in runtime module {fpath.name}"

    # Verify state.py and operators.py never import postrun_taxonomy
    for core_f in (ROOT / "lco_p3b_core" / "state.py", ROOT / "lco_p3b_core" / "operators.py"):
        assert "postrun_taxonomy" not in core_f.read_text(encoding="utf-8")


def test_exact_polyhedral_incidence_and_isoregular_negative_controls() -> None:
    # Positive exact controls
    assert classify_survivor_component_exact(nx.complete_graph(4))["exact_polyhedral_match"] == "tetrahedral_K4"
    assert classify_survivor_component_exact(nx.complete_multipartite_graph(2, 2, 2))["exact_polyhedral_match"] == "octahedral_K222"
    assert classify_survivor_component_exact(nx.convert_node_labels_to_integers(nx.hypercube_graph(3)))["exact_polyhedral_match"] == "cubical_Q3"
    cuboct = nx.convert_node_labels_to_integers(nx.line_graph(nx.hypercube_graph(3)))
    assert classify_survivor_component_exact(cuboct)["exact_polyhedral_match"] == "cuboctahedral"
    ico = nx.icosahedral_graph()
    assert classify_survivor_component_exact(ico)["exact_polyhedral_match"] == "icosahedral"

    # Negative control: 4-regular 12V/24E graph with identical degree sequence [4]^12
    # obtained by a single Maslov-Sneppen double-edge swap on cuboctahedron MUST NOT match!
    g_rew = cuboct.copy()
    edges = list(g_rew.edges())
    swapped = False
    for i in range(len(edges)):
        u, v = edges[i]
        for j in range(i + 1, len(edges)):
            x, y = edges[j]
            if len({u, v, x, y}) == 4 and (not g_rew.has_edge(u, x)) and (not g_rew.has_edge(v, y)):
                g_rew.remove_edge(u, v)
                g_rew.remove_edge(x, y)
                g_rew.add_edge(u, x)
                g_rew.add_edge(v, y)
                if not nx.is_isomorphic(g_rew, cuboct):
                    swapped = True
                    break
                g_rew.remove_edge(u, x)
                g_rew.remove_edge(v, y)
                g_rew.add_edge(u, v)
                g_rew.add_edge(x, y)
        if swapped:
            break
    assert swapped
    assert sorted((d for _, d in g_rew.degree()), reverse=True) == [4] * 12
    neg_cls = classify_survivor_component_exact(g_rew)
    assert neg_cls["exact_polyhedral_match"] is None
    assert not neg_cls["taxonomy_class"].startswith("exact_polyhedral")


def test_lost_edge_denominator_prevents_dissolution_masquerade() -> None:
    # 4-vertex cycle with 1 perfectly aligned edge (ell=0) and 3 high-mismatch edges (ell=0.9)
    modes = {
        0: [1.0, 0.0, 0.0],
        1: [1.0, 0.0, 0.0],
        2: [0.1, 0.994987, 0.0],
        3: [0.1, -0.994987, 0.0],
    }
    edges = [
        EdgeRecord("e01", 0, 1, 3, sign_bit=0),
        EdgeRecord("e12", 1, 2, 3, sign_bit=0),
        EdgeRecord("e23", 2, 3, 3, sign_bit=0),
        EdgeRecord("e30", 3, 0, 3, sign_bit=0),
    ]
    st = VariableAdjacencyState(3, modes, edges, slot_capacity=4)
    reg = register_candidate_regions(st)["primary_region"]
    ret_before = evaluate_registered_region_retention(st, reg, theta_elim=0.75)
    assert ret_before["n_registered_edges"] == 4
    assert ret_before["registered_edge_retention"] == 1.0

    # Eliminate the 3 high-mismatch edges so only (0, 1) with ell=0.0 survives!
    for cid in ("e12", "e23", "e30"):
        st.commit_examination_atomic(cid, theta_elim=0.75, k_persist=1, cycle=1)

    ret_after = evaluate_registered_region_retention(st, reg, theta_elim=0.75)
    assert ret_after["n_registered_edges"] == 4  # Denominator stays 4!
    assert ret_after["registered_edge_retention"] == 0.25
    assert ret_after["live_mean_mismatch"] == 0.0  # Surviving edge has 0 mismatch...
    # ...yet loss-penalized registered mismatch is 3 * 0.75 / 4 = 0.5625 > 0, and region is flagged dissolved!
    assert abs(ret_after["loss_penalized_registered_mismatch"] - 0.5625) < 1e-9
    assert ret_after["dissolved"] is True


def test_exported_results_ledgers_and_figures_integrity() -> None:
    results_dir = ROOT / "results"
    figures_dir = ROOT / "figures"

    pf = json.loads((results_dir / "preflight_verification.json").read_text(encoding="utf-8"))
    assert pf["all_preflight_checks_passed"] is True

    summary = json.loads((results_dir / "main_ensemble_summary.json").read_text(encoding="utf-8"))
    all_runs = json.loads((results_dir / "main_ensemble_all_runs.json").read_text(encoding="utf-8"))["runs"]
    assert summary["n_formation_runs"] == 96
    assert summary["n_stage2_branch_trajectories"] == 384
    assert len(all_runs) == 96

    # Check zero dropped runs in every branch denominator
    for b_name, b_stat in summary["aggregate_summary"]["overall_four_branches"].items():
        assert b_stat["n_total_runs"] == 96, b_name
        assert b_stat["dissolved_count"] + b_stat["survival_count"] == 96, b_name

    # Replay all 16 recorded episodes from .jsonl.gz and verify SHA-256
    eps = load_episodes_jsonl_gz(results_dir / "phase3b_replayable_ledger.jsonl.gz")
    assert len(eps) == 16
    for ep in eps:
        rep = replay_episode_ledger(ep)
        assert rep["initial_sha_verified"] is True
        assert rep["final_sha_verified"] is True

    controls = json.loads((results_dir / "controls_and_sensitivity.json").read_text(encoding="utf-8"))
    assert "R2_B_default" in controls["policy_and_bank_arms"]["arm_summaries"]
    assert "R1_continuation" in controls["policy_and_bank_arms"]["arm_summaries"]
    assert "B_coarse_locking_control" in controls["policy_and_bank_arms"]["arm_summaries"]
    assert "B_two_write_d1_arm" in controls["policy_and_bank_arms"]["arm_summaries"]

    expected_figs = [
        "fig1_preflight_and_encounter_funnel.png",
        "fig2_formation_vs_fixed_twins.png",
        "fig3_rotational_retention_four_branches.png",
        "fig4_sensitivity_brackets_and_policy_arms.png",
        "fig5_postrun_survivor_taxonomy_and_dissolution.png",
    ]
    for fn in expected_figs:
        fp = figures_dir / fn
        assert fp.is_file() and fp.stat().st_size > 10_000, f"Missing or empty figure {fn}"
