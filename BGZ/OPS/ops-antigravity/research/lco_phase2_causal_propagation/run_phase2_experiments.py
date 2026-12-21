"""
Master Reproducible Experiment & Artifact Pipeline for LCO Phase 2:
Causal Propagation and Secondary Mismatch Generation (`run_phase2_experiments.py`).

Generates:
  - `fixtures/minimal_positive_and_negative_witnesses.json`
  - `results/preflight_summary.json`
  - `results/experiment_ab_summary.json`
  - `results/experiment_cd_summary.json`
  - `results/experiment_efg_summary.json`
  - `results/negative_controls_summary.json`
  - `results/matched_branch_traces.jsonl.gz`
  - `figures/fig1_exp_ab_counterfactual_and_witnesses.png`
  - `figures/fig2_exp_c_causal_chains_and_skip_forks.png`
  - `figures/fig3_exp_d_receiving_structure_and_reorientation.png`
  - `figures/fig4_exp_ef_profiles_memory_and_regional_shells.png`
  - `figures/fig5_exp_g_scheduling_trees_and_recurrence.png`
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path
import sys
import time
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

ROOT_DIR = Path(__file__).resolve().parent
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from lco_p2_core.experiments_ab import (
    build_minimal_3edge_witnesses,
    build_minimal_5node_redistributive_witness,
    build_minimal_net_amplifying_domino_witness,
    run_experiment_a_w3_counterfactual,
    run_experiment_b_witness_search,
)
from lco_p2_core.experiments_cd import (
    _build_c0a_immediate_resistance_fixture,
    run_experiment_c_causal_continuation,
    run_experiment_d_receiving_structure,
)
from lco_p2_core.experiments_efg import (
    build_memory_initiated_secondary_witness,
    run_experiment_e_profile_and_memory_sensitivity,
    run_experiment_f_regional_accounting,
    run_experiment_g_scheduling_trees_and_recurrence,
    run_section13_negative_controls,
)
from lco_p2_core.plotting import generate_all_phase2_figures
from lco_p2_core.preflight_reproduction import run_preflight_verification_suite
from lco_p2_core.state import RelationalState


def _json_default(obj: Any) -> Any:
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def _serialize_state_fixture(st: RelationalState) -> dict[str, Any]:
    return {
        "mode_dim": st.mode_dim,
        "modes": {str(v): st.mode(v).tolist() for v in st.vertices},
        "constraints": [
            {
                "cid": str(cid),
                "u": str(st.constraint(cid).u),
                "v": str(st.constraint(cid).v),
                "central_sign_bit": st.constraint(cid).central_sign_bit,
                "u_to_v": st.constraint(cid).u_to_v.tolist(),
            }
            for cid in st.constraint_ids
        ],
        "memory": {
            str(v): {
                "anchor": st.memory_record(v).anchor.tolist(),
                "gamma": st.memory_record(v).gamma,
                "provenance": st.memory_record(v).provenance,
            }
            for v in st.vertices
            if st.has_memory(v)
        },
    }


def export_minimal_witness_fixtures(fixtures_dir: Path) -> Path:
    fixtures_dir.mkdir(parents=True, exist_ok=True)
    min3 = build_minimal_3edge_witnesses()
    st_k3, seed_k3, next_k3, _ = min3["BW0_K3_minimal_graph"]
    st_p4, seed_p4, next_p4, _ = min3["BW0_P4_minimal_tree"]
    st_bw1, seed_bw1, next_bw1, _ = build_minimal_5node_redistributive_witness()
    st_bw3, seed_bw3, instrs_bw3 = build_minimal_net_amplifying_domino_witness(n_stages=1)
    st_mw, seed_mw, _ = build_memory_initiated_secondary_witness()
    st_c0a, seed_c0a, _ = _build_c0a_immediate_resistance_fixture(alphas=(0.50, 1.0))

    payload = {
        "schema_version": "lco_phase2_witness_fixtures_v1",
        "positive_witnesses": {
            "BW0_K3_minimal_graph": {
                "classification": "Sharp 3-vertex, 3-edge minimal simple graph secondary generation witness (net-resolving step 2)",
                "initial_state": _serialize_state_fixture(st_k3),
                "seed_mode_updates": {k: v.tolist() for k, v in seed_k3.mode_updates.items()},
                "next_mode_updates": {k: v.tolist() for k, v in next_k3.mode_updates.items()},
            },
            "BW0_P4_minimal_tree": {
                "classification": "Sharp 4-vertex, 3-edge minimal tree secondary generation witness (trivial +I_2 transports)",
                "initial_state": _serialize_state_fixture(st_p4),
                "seed_mode_updates": {k: v.tolist() for k, v in seed_p4.mode_updates.items()},
                "next_mode_updates": {k: v.tolist() for k, v in next_p4.mode_updates.items()},
            },
            "BW1_star_tail_cardinal_seed": {
                "classification": "Minimal 5-vertex, 4-edge cardinal-initial-state secondary generation witness",
                "initial_state": _serialize_state_fixture(st_bw1),
                "seed_mode_updates": {k: v.tolist() for k, v in seed_bw1.mode_updates.items()},
                "next_mode_updates": {k: v.tolist() for k, v in next_bw1.mode_updates.items()},
            },
            "BW3_covariant_net_amplifying_1stage": {
                "classification": "Purely covariant (NEIGHBOR_MIX alpha=1.0) & 90-deg cardinal net-amplifying witness (Delta L_1 = +1, Delta L_2 = +1)",
                "initial_state": _serialize_state_fixture(st_bw3),
                "seed_mode_updates": {k: v.tolist() for k, v in seed_bw3.mode_updates.items()},
                "next_covariant_instruction": {
                    "op_id": instrs_bw3[0].op_id,
                    "kind": instrs_bw3[0].kind,
                    "target_vertex": instrs_bw3[0].target_vertex,
                    "target_constraint": instrs_bw3[0].target_constraint,
                    "alpha": instrs_bw3[0].alpha,
                },
            },
            "MW_memory_initiated_dispersion_free": {
                "classification": "Memory-compensated dispersion-free primary & secondary generation witness accepted under P5_initiating_mean",
                "initial_state": _serialize_state_fixture(st_mw),
                "seed_mode_updates": {k: v.tolist() for k, v in seed_mw.mode_updates.items()},
            },
        },
        "negative_witnesses": {
            "NEG1_P3_two_edge_impossibility_bound": {
                "classification": "Exact theorem: on any <=2-edge simple graph (K2 or P3) without memory, zero admissible Delta L > 0 seeds leave an unaffected edge",
                "vertices": [0, 1, 2],
                "edges": [[0, 1], [1, 2]],
                "min_initiating_B1_delta_over_delta_L": 7.0 / 18.0,
            },
            "NEG2_BW1_restricted_90deg_cardinal_stationarity": {
                "classification": "BW1 post-seed state restricted to 90-deg full-copy proposals: u1 -> north is a zero-delta [1,0]->[0,1] swap (rejected)",
                "initial_state": _serialize_state_fixture(st_bw1),
                "seed_mode_updates": {k: v.tolist() for k, v in seed_bw1.mode_updates.items()},
                "rejected_90deg_next_mode_updates": {"u1": [0.0, 1.0]},
            },
            "NEG3_C0a_dense_K8_discrete_resistance": {
                "classification": "Seed hub coupled to aligned K_8 clique: discrete alpha in {0.5, 1.0} proposals produce 0 secondary events (immediate_absorption)",
                "initial_state": _serialize_state_fixture(st_c0a),
                "seed_mode_updates": {k: v.tolist() for k, v in seed_c0a.mode_updates.items()},
            },
        },
    }
    out_path = fixtures_dir / "minimal_positive_and_negative_witnesses.json"
    out_path.write_text(json.dumps(payload, indent=2, default=_json_default) + "\n", encoding="utf-8")
    return out_path


def _write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, default=_json_default) + "\n", encoding="utf-8")


def main() -> dict[str, Any]:
    t_start = time.perf_counter()
    results_dir = ROOT_DIR / "results"
    figures_dir = ROOT_DIR / "figures"
    fixtures_dir = ROOT_DIR / "fixtures"
    results_dir.mkdir(parents=True, exist_ok=True)

    print("[1/6] Running preflight verification suite...")
    preflight = run_preflight_verification_suite()
    _write_json(results_dir / "preflight_summary.json", preflight)

    print("[2/6] Running Experiments A & B (counterfactual seed & witness search)...")
    exp_a = run_experiment_a_w3_counterfactual()
    exp_b = run_experiment_b_witness_search()
    # Keep compact summary in JSON and stream full matched traces to gzipped JSONL
    w3_traces_c = exp_a["matched_trajectory_uv_first"]["traces_C"]
    w3_traces_s = exp_a["matched_trajectory_uv_first"]["traces_S"]
    exp_a_compact = {
        **exp_a,
        "matched_trajectory_uv_first": {
            k: v
            for k, v in exp_a["matched_trajectory_uv_first"].items()
            if k not in ("traces_C", "traces_S")
        },
    }
    _write_json(results_dir / "experiment_ab_summary.json", {"experiment_A": exp_a_compact, "experiment_B": exp_b})

    print("[3/6] Running Experiments C & D (causal continuation, skip forks, receiving structure)...")
    exp_c = run_experiment_c_causal_continuation()
    exp_d = run_experiment_d_receiving_structure()
    _write_json(results_dir / "experiment_cd_summary.json", {"experiment_C": exp_c, "experiment_D": exp_d})

    print("[4/6] Running Experiments E, F, G & Section 13 Negative Controls...")
    exp_e = run_experiment_e_profile_and_memory_sensitivity()
    exp_f = run_experiment_f_regional_accounting()
    exp_g = run_experiment_g_scheduling_trees_and_recurrence()
    neg_ctrl = run_section13_negative_controls()
    _write_json(
        results_dir / "experiment_efg_summary.json",
        {"experiment_E": exp_e, "experiment_F": exp_f, "experiment_G": exp_g},
    )
    _write_json(results_dir / "negative_controls_summary.json", neg_ctrl)

    print("[5/6] Exporting minimal witness fixtures & gzipped JSONL matched traces...")
    export_minimal_witness_fixtures(fixtures_dir)
    traces_gz = results_dir / "matched_branch_traces.jsonl.gz"
    with gzip.open(traces_gz, "wt", encoding="utf-8", compresslevel=9) as gz:
        for rec in w3_traces_c:
            gz.write(json.dumps({"experiment": "A_W3", "branch": "C", **rec}, default=_json_default) + "\n")
        for rec in w3_traces_s:
            gz.write(json.dumps({"experiment": "A_W3", "branch": "S", **rec}, default=_json_default) + "\n")
        for cname in (
            "C0a_immediate_resistance",
            "C0b_single_hop_secondary_then_termination",
            "C1_BW1_attenuating_chain",
            "C2_BW3_domino_4stage",
            "C3_W3_extended_3hop_chain",
        ):
            for rec in exp_c[cname]["accepted_event_trace_C"]:
                gz.write(json.dumps({"experiment": cname, "branch": "C_accepted", **rec}, default=_json_default) + "\n")

    print("[6/6] Rendering Phase 2 visualizations...")
    figs = generate_all_phase2_figures(exp_a, exp_b, exp_c, exp_d, exp_e, exp_f, exp_g, figures_dir)

    elapsed = time.perf_counter() - t_start
    print(f"Done in {elapsed:.2f}s. Generated {len(figs)} figures and all JSON/JSONL artifacts.")
    return {
        "elapsed_seconds": elapsed,
        "figures": figs,
        "all_negative_controls_passed": neg_ctrl["all_nine_controls_passed"],
    }


if __name__ == "__main__":
    main()
