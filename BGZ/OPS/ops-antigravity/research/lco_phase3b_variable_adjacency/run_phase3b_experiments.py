"""
Master Reproducible Experiment Runner for LCO Phase 3B (`run_phase3b_experiments.py`).

Executes in strict preregistered order:
  1. Preflight Verification Gate (`preflight.py`) — aborts immediately if any check fails.
  2. Export canonical seeded initial fixtures and non-flat multipath carrier (`fixtures/`).
  3. Main 96-run Formation -> Candidate Region Registration -> 4-Branch Rotational
     Disturbance & Recovery Ensemble (`experiments_main.py`) + compressed replayable
     event ledger (`results/phase3b_replayable_ledger.jsonl.gz`).
  4. Policy Continuations (`R1` vs `R2`, `BirthR2Gate`), Coarse Bank Locking Control,
     Connected Two-Write `D1` Decomposition Arm, Independent Capacity/Gamma/Anchor Sweep,
     and Threshold/Persistence/Rebirth/Order Sensitivity Brackets (`experiments_controls.py`).
  5. Diagnostic Figures (`figures/fig1..fig5.png`).
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
import time

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lco_p3b_core.experiments_controls import run_all_controls_and_sensitivity_arms
from lco_p3b_core.experiments_main import build_initial_condition, run_main_baseline_ensemble
from lco_p3b_core.operators import (
    BANK_SPECIFICATIONS,
    load_episodes_jsonl_gz,
    replay_episode_ledger,
    serialize_state_snapshot,
    write_episodes_jsonl_gz,
)
from lco_p3b_core.plotting import generate_all_phase3b_figures
from lco_p3b_core.preflight import (
    build_nonflat_multipath_wedge_fixture,
    run_all_preflight_verifications,
)


def _write_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)


def main() -> None:
    t_start = time.perf_counter()
    fixtures_dir = ROOT / "fixtures"
    results_dir = ROOT / "results"
    figures_dir = ROOT / "figures"

    print("[1/5] Running Phase 3B Preflight Verification Suite...")
    preflight_res = run_all_preflight_verifications()
    if not preflight_res["all_preflight_checks_passed"]:
        raise RuntimeError(f"Preflight verification failed: {json.dumps(preflight_res, indent=2)}")
    _write_json(results_dir / "preflight_verification.json", preflight_res)
    print("      Preflight passed (5/5 verification suites).")

    print("[2/5] Exporting seeded initial fixtures & preregistered bank specs...")
    nonflat_st = build_nonflat_multipath_wedge_fixture()
    sample_seeds = {}
    for dens in ("sparse_start", "dense_start"):
        for rew in (False, True):
            st_s, meta_s = build_initial_condition(
                density_class=dens,
                rewired_twin=rew,
                mode_prep="loose_modes",
                memory_regime="adaptive_ema",
                cap_regime="moderate_cap",
                seed=101,
            )
            key = f"{dens}_{'rewired' if rew else 'original'}_s101"
            sample_seeds[key] = {
                "meta": meta_s,
                "snapshot": serialize_state_snapshot(st_s),
            }
    _write_json(
        fixtures_dir / "phase3b_fixtures_and_banks.json",
        {
            "bank_specifications": BANK_SPECIFICATIONS,
            "nonflat_multipath_wedge_fixture": serialize_state_snapshot(nonflat_st),
            "representative_initial_states": sample_seeds,
        },
    )

    print("[3/5] Running Main 96-Run Formation & 384-Branch Rotational Retention Grid...")
    main_raw = run_main_baseline_ensemble()
    ledgers = main_raw.pop("recorded_ledgers")
    ledger_gz_path = results_dir / "phase3b_replayable_ledger.jsonl.gz"
    write_episodes_jsonl_gz(ledger_gz_path, ledgers)

    # Verify deterministic replay on all 16 recorded ensemble ledgers immediately!
    loaded_eps = load_episodes_jsonl_gz(ledger_gz_path)
    replay_checks = [replay_episode_ledger(ep) for ep in loaded_eps]
    if not all(r["initial_sha_verified"] and r["final_sha_verified"] for r in replay_checks):
        raise RuntimeError("Ensemble ledger replay verification failed!")

    main_raw["ledger_replay_verification"] = {
        "ledger_file": "results/phase3b_replayable_ledger.jsonl.gz",
        "n_episodes_recorded_and_replayed": len(replay_checks),
        "total_atomic_events_replayed": sum(r["n_events_replayed"] for r in replay_checks),
        "all_sha256_verified": True,
    }
    _write_json(results_dir / "main_ensemble_summary.json", {k: v for k, v in main_raw.items() if k != "runs"})
    _write_json(results_dir / "main_ensemble_all_runs.json", {"runs": main_raw["runs"]})
    print(
        f"      Main grid done ({main_raw['n_formation_runs']} runs, "
        f"{len(replay_checks)} ledgers / {sum(r['n_events_replayed'] for r in replay_checks)} events replayed bit-exact)."
    )

    print("[4/5] Running Policy Continuations, Bank Locking, D1 Two-Write, Capacity & Threshold Controls...")
    controls_res = run_all_controls_and_sensitivity_arms()
    _write_json(results_dir / "controls_and_sensitivity.json", controls_res)
    print("      Controls & sensitivity brackets done.")

    print("[5/5] Rendering diagnostic figures...")
    figs = generate_all_phase3b_figures(preflight_res, main_raw, controls_res, figures_dir)
    elapsed = time.perf_counter() - t_start
    print(f"Completed Phase 3B pipeline in {elapsed:.2f}s. Figures: {figs}")


if __name__ == "__main__":
    main()
