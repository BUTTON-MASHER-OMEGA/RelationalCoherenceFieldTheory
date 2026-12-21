"""
Master Runner for LCO Phase 4A (`run_phase4a_experiments.py`).

Executes:
  1. Preflight & exact theorem verification (`results/preflight_and_theorems.json`).
  2. Checkpointed 218-arm study (`checkpoints/<arm_id>.json`, `--resume` / `--no-resume`).
  3. Compressed replayable witness ledger (`results/phase4a_witness_traces.jsonl.gz`) +
     end-to-end replay verification of every recorded trace.
  4. Machine-readable summary (`results/phase4a_summary.json`) & full per-arm dataset
     (`results/phase4a_all_arms.json`).
  5. Diagnostic figures (`figures/fig1..fig4.png`).
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
import time

from lco_p4a_core.experiment_runner import run_all_phase4a_arms_with_checkpoints
from lco_p4a_core.lco_operators import replay_witness_trace
from lco_p4a_core.plotting import render_all_phase4a_figures
from lco_p4a_core.preflight import run_all_phase4a_preflight_checks


PACKAGE_ROOT = Path(__file__).resolve().parent


def resolve_rcf_repo_root() -> Path:
    candidates = [
        Path(r"C:\Users\blaur\OneDrive\Desktop\theory\rcf"),
        PACKAGE_ROOT.parents[3] / "rcf",
        PACKAGE_ROOT.parents[4] / "rcf",
    ]
    for c in candidates:
        if (c / "core").is_dir() and (c / "modules").is_dir():
            return c
    raise FileNotFoundError("Could not locate authoritative `rcf` repository root.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run LCO Phase 4A Finite Transport Groups Experiment.")
    parser.add_argument(
        "--no-resume",
        action="store_true",
        help="Recompute all arms from scratch instead of loading existing checkpoints.",
    )
    args = parser.parse_args()
    resume = not bool(args.no_resume)

    t0 = time.perf_counter()
    results_dir = PACKAGE_ROOT / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir = PACKAGE_ROOT / "figures"

    rcf_root = resolve_rcf_repo_root()
    print(f"[Phase 4A] Running preflight & theorem checks against RCF root: {rcf_root}")
    preflight = run_all_phase4a_preflight_checks(rcf_root)
    if not preflight["all_preflight_checks_passed"]:
        raise RuntimeError("Phase 4A preflight gate FAILED! Refusing to run trajectory grid.")
    (results_dir / "preflight_and_theorems.json").write_text(
        json.dumps(preflight, indent=2), encoding="utf-8"
    )
    print(f"[Phase 4A] Preflight PASSED ({time.perf_counter() - t0:.1f}s).")

    t1 = time.perf_counter()
    print(f"[Phase 4A] Running 218-arm bounded trajectory study (resume={resume})...")
    bundle = run_all_phase4a_arms_with_checkpoints(PACKAGE_ROOT, resume=resume)
    summary = bundle["summary"]

    # Verify bit-exact replay of every witness trace written to phase4a_witness_traces.jsonl.gz
    wit_gz = results_dir / "phase4a_witness_traces.jsonl.gz"
    n_replayed = 0
    total_events = 0
    with gzip.open(wit_gz, "rt", encoding="utf-8") as gz:
        for line in gz:
            if not line.strip():
                continue
            payload = json.loads(line)
            chk = replay_witness_trace(payload)
            if not (chk["initial_sha_verified"] and chk["final_sha_verified"]):
                raise RuntimeError(f"Witness trace replay failed for {chk['arm_id']}!")
            n_replayed += 1
            total_events += int(chk["n_events_replayed"])

    summary["witness_ledger_verification"] = {
        "traces_verified": n_replayed,
        "total_events_replayed": total_events,
        "all_bit_exact": True,
    }
    summary["runtime_seconds"] = round(time.perf_counter() - t0, 2)

    (results_dir / "phase4a_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    (results_dir / "phase4a_all_arms.json").write_text(
        json.dumps(bundle["arms"], indent=2), encoding="utf-8"
    )
    print(
        f"[Phase 4A] Completed {summary['n_total_arms']} arms "
        f"(executed={summary['checkpoint_execution']['executed_this_run']}, "
        f"resumed={summary['checkpoint_execution']['loaded_from_checkpoints']}) in {time.perf_counter() - t1:.1f}s; "
        f"verified {n_replayed} witness traces ({total_events} events)."
    )

    fig_paths = render_all_phase4a_figures(preflight, bundle, figures_dir)
    print(f"[Phase 4A] Rendered {len(fig_paths)} diagnostic figures.")


if __name__ == "__main__":
    main()
