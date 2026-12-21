"""
Master Reproducible Experiment & Visualization Pipeline for LCO Phase 3:
Event Participation, Dynamic Accommodation, and Structural Persistence Foundations
(`run_phase3_experiments.py`).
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

from lco_p3_core.analytical_and_controls import (
    run_all_phase3_negative_controls,
    run_analytical_verifications,
)
from lco_p3_core.experiments_abc import (
    run_experiment_a_event_anatomy,
    run_experiment_b_comparative_semantics,
    run_experiment_c_atomicity_and_composition,
)
from lco_p3_core.experiments_de import (
    RECEIVING_TOPOLOGIES_8V,
    run_experiment_d_grammar_vs_admissibility,
    run_experiment_e_repeated_disturbances,
)
from lco_p3_core.experiments_fgh import (
    run_experiment_f_density_connectivity_gamma,
    run_experiment_g_persistence_diagnostics,
    run_experiment_h_rotational_accommodation,
)
from lco_p3_core.plotting import generate_all_phase3_figures
from lco_p3_core.preflight import run_preflight_audit_suite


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


def _write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, default=_json_default) + "\n", encoding="utf-8")


def main() -> dict[str, Any]:
    t0 = time.perf_counter()
    results_dir = ROOT_DIR / "results"
    figures_dir = ROOT_DIR / "figures"
    fixtures_dir = ROOT_DIR / "fixtures"
    results_dir.mkdir(parents=True, exist_ok=True)
    fixtures_dir.mkdir(parents=True, exist_ok=True)

    print("[1/7] Running preflight integrity & Phase 2 baseline verification...")
    preflight = run_preflight_audit_suite()
    _write_json(results_dir / "preflight_summary.json", preflight)

    print("[2/7] Running Experiments A, B, C (event anatomy, acceptance semantics, composition)...")
    exp_a = run_experiment_a_event_anatomy()
    exp_b = run_experiment_b_comparative_semantics()
    exp_c = run_experiment_c_atomicity_and_composition()
    _write_json(
        results_dir / "experiment_abc_summary.json",
        {"experiment_A": exp_a, "experiment_B": exp_b, "experiment_C": exp_c},
    )

    print("[3/7] Running Experiments D & E (proposal grammar vs admissibility & repeated disturbances)...")
    exp_d = run_experiment_d_grammar_vs_admissibility()
    exp_e = run_experiment_e_repeated_disturbances()
    _write_json(
        results_dir / "experiment_de_summary.json",
        {"experiment_D": exp_d, "experiment_E": exp_e},
    )

    print("[4/7] Running Experiments F, G, H (density-gamma maps, persistence diagnostics, rotational accommodation)...")
    exp_f = run_experiment_f_density_connectivity_gamma()
    exp_g = run_experiment_g_persistence_diagnostics()
    exp_h = run_experiment_h_rotational_accommodation()
    _write_json(
        results_dir / "experiment_fgh_summary.json",
        {"experiment_F": exp_f, "experiment_G": exp_g, "experiment_H": exp_h},
    )

    print("[5/7] Running Section 12 analytical verifications & Section 13 negative controls (20/20)...")
    analytical = run_analytical_verifications()
    neg_controls = run_all_phase3_negative_controls()
    _write_json(
        results_dir / "analytical_and_negative_controls.json",
        {"analytical_verifications": analytical, "negative_controls": neg_controls},
    )

    print("[6/7] Exporting machine-readable fixtures & gzipped JSONL trajectories...")
    _write_json(
        fixtures_dir / "phase3_minimal_witnesses_and_topologies.json",
        {
            "schema_version": "lco_phase3_fixtures_v1",
            "receiving_topologies_8v": {k: [list(e) for e in v] for k, v in RECEIVING_TOPOLOGIES_8V.items()},
            "separation_witnesses_summary": {
                k: {
                    "B": v["B"],
                    "R": v["R"],
                    "delta_L": v["delta_L"],
                    "accepted_policies": [pk for pk, pv in v["policy_decisions"].items() if pv["accepted"]],
                }
                for k, v in exp_b["separation_witnesses"].items()
            },
            "composition_witnesses_summary": exp_c["composition_cases"],
        },
    )

    traces_gz = results_dir / "phase3_event_and_disturbance_traces.jsonl.gz"
    with gzip.open(traces_gz, "wt", encoding="utf-8", compresslevel=9) as gz:
        for r in exp_e["topology_x_protocol_runs"]:
            if "period_trace" in r:
                for step_rec in r["period_trace"]:
                    gz.write(
                        json.dumps(
                            {"experiment": "E", "topology": r["topology"], "protocol": r["protocol"], **step_rec},
                            default=_json_default,
                        )
                        + "\n"
                    )
        for ak, atr in exp_g["archetype_traces"].items():
            for step_rec in atr:
                gz.write(json.dumps({"experiment": "G", "archetype": ak, **step_rec}, default=_json_default) + "\n")
        for item in exp_h["structure_out_and_back"]:
            if "trace" in item:
                for step_rec in item["trace"]:
                    gz.write(
                        json.dumps({"experiment": "H", "label": item["label"], **step_rec}, default=_json_default) + "\n"
                    )

    print("[7/7] Rendering all 6 Phase 3 visualizations...")
    figs = generate_all_phase3_figures(exp_a, exp_b, exp_c, exp_d, exp_e, exp_f, exp_g, exp_h, figures_dir)

    elapsed = time.perf_counter() - t0
    print(f"Phase 3 pipeline completed in {elapsed:.2f}s. Figures: {len(figs)}; 20/20 controls={neg_controls['all_twenty_controls_passed']}.")
    return {"elapsed_seconds": elapsed, "figures": figs}


if __name__ == "__main__":
    main()
