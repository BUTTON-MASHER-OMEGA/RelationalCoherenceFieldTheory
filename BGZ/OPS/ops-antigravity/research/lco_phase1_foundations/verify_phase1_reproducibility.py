#!/usr/bin/env python3
"""
Independent reproducibility and integrity verifier for `lco_phase1_foundations`.

Verifies:
  1. Zero geometric / forbidden downstream dependencies in `lco_foundations/`.
  2. SHA-256 integrity of all package files listed in `reproducibility_manifest.json`.
  3. Bit-exact deterministic re-evaluation of Witness W1–W5 and Policy Testbeds M1–M2
     against `results/reproducible_evaluations_ledger.jsonl.gz`.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

from lco_foundations.policy_experiments import (
    run_section14_phase_b1_frozen_comparisons,
    run_section15_acceptance_policy_experiments,
)

FORBIDDEN_TOKENS = (
    "SixHundredCell",
    "600cell",
    "120cell",
    "X40",
    "X15",
    "24cell",
    "hopf",
    "smg",
    "L_belt",
)


def main() -> None:
    # 1. Verify zero forbidden geometric/downstream tokens in core library
    lib_dir = PKG_DIR / "lco_foundations"
    for py_file in sorted(lib_dir.glob("*.py")):
        src = py_file.read_text(encoding="utf-8")
        # Ignore comments/docstrings? Even stricter: check code lines!
        for lineno, line in enumerate(src.splitlines(), start=1):
            stripped = line.strip()
            if stripped.startswith("#") or stripped.startswith('"""') or stripped.startswith("'"):
                continue
            for tok in FORBIDDEN_TOKENS:
                if tok.lower() in stripped.lower():
                    raise AssertionError(f"Forbidden token {tok!r} found in {py_file.name}:{lineno}")

    # 2. Verify SHA-256 manifest
    manifest_path = PKG_DIR / "reproducibility_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    expected_hashes: dict[str, str] = manifest["file_sha256"]
    for rel_path, exp_sha in expected_hashes.items():
        fpath = PKG_DIR / rel_path
        if not fpath.exists():
            raise FileNotFoundError(f"Missing manifest file: {rel_path}")
        actual_sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
        if actual_sha != exp_sha:
            raise AssertionError(f"SHA-256 mismatch for {rel_path}: {actual_sha} != {exp_sha}")

    # 3. Re-evaluate Section 14 & Section 15 and compare bit-for-bit against ledger
    s14_live = run_section14_phase_b1_frozen_comparisons()["frozen_witness_catalog"]
    s15_live = run_section15_acceptance_policy_experiments()["testbeds"]

    ledger_path = PKG_DIR / "results" / "reproducible_evaluations_ledger.jsonl.gz"
    records_checked = 0
    with gzip.open(ledger_path, "rt", encoding="utf-8") as gz:
        for line in gz:
            rec = json.loads(line)
            rtype = rec["record_type"]
            rid = rec["id"]
            if rtype == "section14_witness":
                assert s14_live[rid]["policy_decisions"] == rec["policy_decisions"]
                assert s14_live[rid]["metrics"] == rec["metrics"]
                records_checked += 1
            elif rtype == "section15_testbed":
                for pol_name, traj in rec["policy_trajectories"].items():
                    assert s15_live[rid]["policy_trajectories"][pol_name]["final_state_sha256"] == traj["final_state_sha256"]
                records_checked += 1

    print(
        json.dumps(
            {
                "zero_geometry_dependencies_verified": True,
                "manifest_files_verified": len(expected_hashes),
                "ledger_records_bit_exact": records_checked,
                "status": "PASS",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
