"""
Pytest preflight verification gate for Phase 3B (`tests/test_preflight_phase3b.py`).
"""

from __future__ import annotations

import sys
sys.dont_write_bytecode = True
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lco_p3b_core.preflight import run_all_preflight_verifications


def test_phase3b_preflight_gate_complete() -> None:
    report = run_all_preflight_verifications()
    assert report["phase3a_fixed_reference"]["passed"], report["phase3a_fixed_reference"]
    assert report["wedge_covariance_and_nonflat_multipath"]["passed"], report["wedge_covariance_and_nonflat_multipath"]
    assert report["bijective_relabeling_invariance"]["passed"], report["bijective_relabeling_invariance"]
    assert report["capacity_persistence_rollback_rebirth"]["passed"], report["capacity_persistence_rollback_rebirth"]
    assert report["deterministic_ledger_replay"]["passed"], report["deterministic_ledger_replay"]
    assert report["all_preflight_checks_passed"] is True
