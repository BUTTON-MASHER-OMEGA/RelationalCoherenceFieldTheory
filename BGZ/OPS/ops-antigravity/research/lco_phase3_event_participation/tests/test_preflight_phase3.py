"""
Automated preflight regression test suite for LCO Phase 3 (`tests/test_preflight_phase3.py`).
"""

from __future__ import annotations

import math
from pathlib import Path
import sys
sys.dont_write_bytecode = True

import numpy as np
import pytest

PKG_ROOT = Path(__file__).resolve().parents[1]
if str(PKG_ROOT) not in sys.path:
    sys.path.insert(0, str(PKG_ROOT))

from lco_p3_core import (
    AcceptancePolicy,
    MemoryRecord,
    ProposedEvent,
    ProposedEventEvaluator,
    RelationalConstraint,
    RelationalState,
    check_representational_equivalence,
)
from lco_p3_core.preflight import build_bw3_domino, random_orthogonal, run_preflight_audit_suite


def test_full_preflight_audit_suite():
    res = run_preflight_audit_suite()
    assert res["multi_dim_known_equivalent_passed"] == "15/15"
    assert res["max_multi_dim_reconstruction_err"] < 1e-12
    assert res["near_dependent_known_equivalent_certified"] == "40/40"
    assert res["near_dependent_false_certified_inequivalences"] == 0
    assert res["max_near_dependent_reconstruction_err"] < 1e-13
    assert res["triple_word_5d_obstruction_status"] == "certified_inequivalent"
    assert res["unresolved_numerical_status_verified"] == "unresolved_numerical"
    assert res["constraint_id_mismatch_rejected_without_mutation"] is True
    assert res["bw3_4stage_carrier_size"] == {"vertices": 32, "edges": 31}
    assert abs(res["bw3_stage1_P1_delta_skipped"] - 0.078125) < 1e-15
    assert abs(res["bw3_stage1_P1_delta_committed"] - (-0.140625)) < 1e-15
    assert res["bw3_4stage_L_progression"] == [17.0, 18.0, 19.0, 20.0, 21.0, 22.0]


def test_constraint_key_id_consistency_at_construction_and_commit():
    # Mapping constructor must reject mismatched key != cid
    with pytest.raises(ValueError, match="mapping key"):
        RelationalState(
            2,
            {"u": [1.0, 0.0], "v": [0.0, 1.0]},
            {"e_key": RelationalConstraint("different_id", "u", "v", 2)},
        )

    st = RelationalState(
        2,
        {"u": [1.0, 0.0], "v": [0.0, 1.0]},
        [RelationalConstraint("e_uv", "u", "v", 2)],
    )
    h0 = st.canonical_sha256()
    bad_prop = ProposedEvent(
        "TRANSPORT",
        transport_updates={"e_uv": RelationalConstraint("spoofed_id", "u", "v", 2, sign_bit=1)},
    )
    ev = ProposedEventEvaluator().evaluate(st, bad_prop)
    assert ev.admissible is False
    assert "spoofed_id" in (ev.inadmissibility_reason or "")
    with pytest.raises(ValueError, match="spoofed_id"):
        st.commit_proposal_atomic(bad_prop)
    assert st.canonical_sha256() == h0
    assert st.constraint("e_uv").cid == "e_uv"


def test_extreme_sub_ulp_and_near_collinear_equivalence_never_false_negative():
    rng = np.random.default_rng(20260501)
    for eps in (0.0, 1e-15, 1e-12, 1e-9, 1.01e-8, 5e-8, 1e-6):
        st_a = RelationalState(
            3,
            {
                "a": [1.0, 0.0, 0.0],
                "b": [math.cos(eps), math.sin(eps), 0.0],
                "c": [math.cos(2 * eps), 0.0, math.sin(2 * eps)],
            },
            [
                RelationalConstraint("e1", "a", "b", 3),
                RelationalConstraint("e2", "b", "c", 3),
            ],
        )
        frames = {v: random_orthogonal(rng, 3) for v in st_a.vertices}
        st_b = st_a.apply_local_frame_transformation(frames)
        verdict = check_representational_equivalence(st_a, st_b, return_witness_frames=True)
        # Must NEVER return a false certified inequivalence!
        assert not ((not verdict["equivalent"]) and verdict["certified"])
        assert verdict["equivalent"] is True and verdict["certified"] is True
        assert verdict["max_witness_reconstruction_err"] < 1e-12
