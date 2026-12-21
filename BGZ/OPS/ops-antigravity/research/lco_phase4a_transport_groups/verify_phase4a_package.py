"""
Package Reproducibility & Manifest Verifier for LCO Phase 4A (`verify_phase4a_package.py`).

Modes:
  - Default (`python -B verify_phase4a_package.py`): verifies required deliverables,
    replays all witness traces in `results/phase4a_witness_traces.jsonl.gz`, and writes
    `reproducibility_manifest.json`.
  - Audit check (`python -B verify_phase4a_package.py --check-only`): verifies every file
    hash against `reproducibility_manifest.json` without mutating any file, and replays
    all witness traces bit-for-bit.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True

from lco_p4a_core.lco_operators import replay_witness_trace


PACKAGE_ROOT = Path(__file__).resolve().parent

REQUIRED_RELATIVE_PATHS = (
    "README.md",
    "PROTOCOL_PREREGISTRATION.md",
    "FINAL_REPORT.md",
    "RESULT_TABLES.md",
    "CODEX_HANDOFF.md",
    "run_phase4a_experiments.py",
    "verify_phase4a_package.py",
    "lco_p4a_core/__init__.py",
    "lco_p4a_core/quat_algebra.py",
    "lco_p4a_core/state.py",
    "lco_p4a_core/lco_operators.py",
    "lco_p4a_core/holonomy_diagnostics.py",
    "lco_p4a_core/preflight.py",
    "lco_p4a_core/experiment_runner.py",
    "lco_p4a_core/plotting.py",
    "tests/test_preflight_phase4a.py",
    "tests/test_phase4a_experiments.py",
    "results/preflight_and_theorems.json",
    "results/phase4a_summary.json",
    "results/phase4a_all_arms.json",
    "results/phase4a_witness_traces.jsonl.gz",
    "figures/fig1_carrier_wedge_anatomy_and_walk_accessibility.png",
    "figures/fig2_primary_grid_survival_by_group_and_carrier.png",
    "figures/fig3_driven_response_and_diagnostic_blind_control.png",
    "figures/fig4_2I_survival_mechanisms_and_controls.png",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_package_files() -> dict[str, dict[str, int | str]]:
    records: dict[str, dict[str, int | str]] = {}
    for p in sorted(PACKAGE_ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(PACKAGE_ROOT).as_posix()
        if rel == "reproducibility_manifest.json" or "__pycache__" in rel or rel.endswith(".pyc"):
            continue
        records[rel] = {
            "sha256": sha256_file(p),
            "size_bytes": int(p.stat().st_size),
        }
    return records


def verify_witness_ledger() -> tuple[int, int]:
    wit_gz = PACKAGE_ROOT / "results" / "phase4a_witness_traces.jsonl.gz"
    n_traces = 0
    n_events = 0
    with gzip.open(wit_gz, "rt", encoding="utf-8") as gz:
        for line in gz:
            if not line.strip():
                continue
            payload = json.loads(line)
            res = replay_witness_trace(payload)
            if not (res["initial_sha_verified"] and res["final_sha_verified"]):
                raise RuntimeError(f"Witness trace replay FAILED for {res['arm_id']}!")
            n_traces += 1
            n_events += int(res["n_events_replayed"])
    return n_traces, n_events


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify LCO Phase 4A package integrity.")
    parser.add_argument("--check-only", action="store_true", help="Verify against existing manifest without writing.")
    args = parser.parse_args()

    missing = [rel for rel in REQUIRED_RELATIVE_PATHS if not (PACKAGE_ROOT / rel).is_file()]
    if missing:
        raise FileNotFoundError(f"Missing required Phase 4A files: {missing}")

    ckpt_files = sorted((PACKAGE_ROOT / "checkpoints").glob("*.json"))
    if len(ckpt_files) != 218:
        raise RuntimeError(f"Expected 218 checkpoint files, found {len(ckpt_files)}.")

    n_traces, n_events = verify_witness_ledger()
    current_files = collect_package_files()
    manifest_path = PACKAGE_ROOT / "reproducibility_manifest.json"

    if args.check_only:
        if not manifest_path.is_file():
            raise FileNotFoundError("reproducibility_manifest.json does not exist for --check-only.")
        saved = json.loads(manifest_path.read_text(encoding="utf-8"))
        saved_files = saved["files"]
        if set(saved_files.keys()) != set(current_files.keys()):
            diff_added = sorted(set(current_files.keys()) - set(saved_files.keys()))
            diff_missing = sorted(set(saved_files.keys()) - set(current_files.keys()))
            raise RuntimeError(f"File set mismatch! Added={diff_added}, Missing={diff_missing}")
        for rel, meta in current_files.items():
            if meta["sha256"] != saved_files[rel]["sha256"]:
                raise RuntimeError(f"SHA-256 mismatch on {rel}!")
        print(
            f"[Phase 4A Verify --check-only] PASSED: {len(current_files)} files hash-verified, "
            f"{n_traces} witness traces ({n_events} events) replayed bit-for-bit."
        )
    else:
        manifest = {
            "package": "lco_phase4a_transport_groups",
            "total_hashed_files": len(current_files),
            "checkpoint_files_count": len(ckpt_files),
            "witness_traces_verified": n_traces,
            "witness_events_replayed": n_events,
            "upstream_revisions": {
                "rcf": "c419353214ee83d83376747064912544aee257b9",
                "rcmt": "842669de01485ab018bbc910939cdb988ae3f6df",
                "ops_antigravity": "b4330aee70edbe4af8e9be5c0a9ba255bfe0fe34",
                "ops_codex": "cf98d342f54f765a027d4d7cf617be669ceeaaeb",
            },
            "files": current_files,
        }
        manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        print(
            f"[Phase 4A Verify] Wrote reproducibility_manifest.json ({len(current_files)} files hashed, "
            f"{n_traces} witness traces / {n_events} events verified)."
        )


if __name__ == "__main__":
    main()
