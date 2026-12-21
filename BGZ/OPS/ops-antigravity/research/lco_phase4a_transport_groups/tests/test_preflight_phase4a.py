"""
Pytest preflight gate for LCO Phase 4A (`tests/test_preflight_phase4a.py`).
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lco_p4a_core.preflight import run_all_phase4a_preflight_checks


def test_phase4a_preflight_all_gates() -> None:
    # Resolve upstream RCF checkout relative to either workspace or mirror root
    cand_a = Path(r"C:\Users\blaur\OneDrive\Desktop\theory\rcf")
    rcf_root = cand_a if cand_a.is_dir() else ROOT.parents[2] / "rcf"
    res = run_all_phase4a_preflight_checks(rcf_root)
    assert res["section1_2I_and_600cell_control"]["passed"], res["section1_2I_and_600cell_control"]
    assert res["section1_holonomy_and_frame_invariance"]["passed"], res["section1_holonomy_and_frame_invariance"]
    assert res["section2_operator_theorems_and_redundancy"]["passed"], res["section2_operator_theorems_and_redundancy"]
    assert res["section3_lco_rollback_covariance_and_replay"]["passed"], res["section3_lco_rollback_covariance_and_replay"]
    assert res["all_preflight_checks_passed"] is True
