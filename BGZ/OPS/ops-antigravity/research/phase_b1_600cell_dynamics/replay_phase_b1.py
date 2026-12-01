#!/usr/bin/env python3
"""
OPS PHASE B1 — STANDALONE EVENT-LEDGER REPLAY UTILITY & CHECKPOINT VERIFIER
================================================================================
Reconstructs the complete authoritative parent state (all 720 binary edge
transports, all 120 vertex directional modes, and all 120 memory anchors) at any
accepted event index strictly from the saved initial state and compressed event
ledger, and verifies bit-for-bit agreement against all saved checkpoints and
final-state SHA-256 digests.

Usage:
  python -B replay_phase_b1.py --verify-all
  python -B replay_phase_b1.py --run-id B1_W_fixed --event-index 50
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from phase_b1_engine import canonical_state_sha256


PACKAGE_DIR = Path(__file__).resolve().parent
STATES_DIR = PACKAGE_DIR / "states"
LEDGERS_DIR = PACKAGE_DIR / "ledgers"
CHECKPOINTS_DIR = PACKAGE_DIR / "checkpoints"
DIAG_DIR = PACKAGE_DIR / "diagnostics"


def apply_event_delta_inplace(
    modes: np.ndarray,
    anchors: np.ndarray,
    transports: np.ndarray,
    delta: dict[str, Any],
    verify_prev: bool = True,
) -> None:
    """Apply one accepted atomic event delta lossless record in-place."""
    if "transports" in delta:
        for ei_str, chg in delta["transports"].items():
            ei = int(ei_str)
            if verify_prev:
                assert int(transports[ei]) == int(chg["prev"]), f"Transport prev mismatch at edge {ei}"
            transports[ei] = np.uint8(chg["next"])

    if "modes" in delta:
        for vi_str, chg in delta["modes"].items():
            vi = int(vi_str)
            prev_arr = np.array(chg["prev"], dtype=np.float64)
            next_arr = np.array(chg["next"], dtype=np.float64)
            if verify_prev:
                assert np.array_equal(modes[vi], prev_arr), f"Mode prev mismatch at vertex {vi}"
            modes[vi] = next_arr

    if "anchors" in delta:
        for vi_str, chg in delta["anchors"].items():
            vi = int(vi_str)
            prev_arr = np.array(chg["prev"], dtype=np.float64)
            next_arr = np.array(chg["next"], dtype=np.float64)
            if verify_prev:
                assert np.array_equal(anchors[vi], prev_arr), f"Anchor prev mismatch at vertex {vi}"
            anchors[vi] = next_arr


def reconstruct_state_at_accepted_event(
    run_id: str,
    target_accepted_event_index: int | None = None,
    base_dir: Path = PACKAGE_DIR,
) -> dict[str, Any]:
    """
    Reconstruct authoritative ParentState arrays at `target_accepted_event_index`
    (0 = initial state; None = final state after all accepted events).
    """
    st_npz = np.load(base_dir / "states" / f"{run_id}_initial_final.npz")
    modes = st_npz["initial_modes"].astype(np.float64, copy=True)
    anchors = st_npz["initial_anchors"].astype(np.float64, copy=True)
    transports = st_npz["initial_transports"].astype(np.uint8, copy=True)

    if target_accepted_event_index == 0:
        return {
            "run_id": run_id,
            "accepted_event_index": 0,
            "proposal_index": 0,
            "modes": modes,
            "anchors": anchors,
            "transports": transports,
            "state_sha256": canonical_state_sha256(modes, anchors, transports),
        }

    ledger_path = base_dir / "ledgers" / f"{run_id}_events.jsonl.gz"
    current_acc = 0
    last_prop = 0
    with gzip.open(ledger_path, "rt", encoding="utf-8") as gz:
        for line in gz:
            rec = json.loads(line)
            if not rec["accepted"]:
                assert rec["delta"] == {}, "Rejected event has non-empty delta!"
                continue
            current_acc = int(rec["accepted_event_index"])
            last_prop = int(rec["proposal_index"])
            apply_event_delta_inplace(modes, anchors, transports, rec["delta"], verify_prev=True)
            if target_accepted_event_index is not None and current_acc == target_accepted_event_index:
                break

    if target_accepted_event_index is not None and current_acc != target_accepted_event_index:
        raise ValueError(
            f"Requested accepted_event_index={target_accepted_event_index}, "
            f"but run {run_id} only has {current_acc} accepted events."
        )

    return {
        "run_id": run_id,
        "accepted_event_index": current_acc,
        "proposal_index": last_prop,
        "modes": modes,
        "anchors": anchors,
        "transports": transports,
        "state_sha256": canonical_state_sha256(modes, anchors, transports),
    }


def verify_run_replay(run_id: str, base_dir: Path = PACKAGE_DIR) -> dict[str, Any]:
    """Stream the ledger once and verify ALL saved checkpoints and final state bit-for-bit."""
    st_npz = np.load(base_dir / "states" / f"{run_id}_initial_final.npz")
    ck_npz = np.load(base_dir / "checkpoints" / f"{run_id}_checkpoints.npz")

    modes = st_npz["initial_modes"].astype(np.float64, copy=True)
    anchors = st_npz["initial_anchors"].astype(np.float64, copy=True)
    transports = st_npz["initial_transports"].astype(np.uint8, copy=True)

    ck_acc_indices = ck_npz["accepted_event_indices"].tolist()
    ck_prop_indices = ck_npz["proposal_indices"].tolist()
    ck_modes = ck_npz["modes"]
    ck_anchors = ck_npz["anchors"]
    ck_transports = ck_npz["transports"]
    ck_hashes = [str(h) for h in ck_npz["state_hashes"]]

    # Index checkpoints by proposal_index (since sweep checkpoints occur at proposal multiples of 1560
    # and periodic accepted-event checkpoints occur at exact proposal steps)
    ck_by_prop: dict[int, list[int]] = {}
    for idx, p_i in enumerate(ck_prop_indices):
        ck_by_prop.setdefault(int(p_i), []).append(idx)

    verified_checkpoints = 0
    if 0 in ck_by_prop:
        for ci in ck_by_prop[0]:
            assert ck_acc_indices[ci] == 0
            assert np.array_equal(modes, ck_modes[ci])
            assert np.array_equal(anchors, ck_anchors[ci])
            assert np.array_equal(transports, ck_transports[ci])
            assert canonical_state_sha256(modes, anchors, transports) == ck_hashes[ci]
            verified_checkpoints += 1

    ledger_path = base_dir / "ledgers" / f"{run_id}_events.jsonl.gz"
    total_props = 0
    total_acc = 0
    with gzip.open(ledger_path, "rt", encoding="utf-8") as gz:
        for line in gz:
            rec = json.loads(line)
            total_props += 1
            p_i = int(rec["proposal_index"])
            assert p_i == total_props
            if rec["accepted"]:
                total_acc += 1
                assert int(rec["accepted_event_index"]) == total_acc
                apply_event_delta_inplace(modes, anchors, transports, rec["delta"], verify_prev=True)
            else:
                assert rec["accepted_event_index"] is None and rec["delta"] == {}

            if p_i in ck_by_prop:
                cur_h = canonical_state_sha256(modes, anchors, transports)
                for ci in ck_by_prop[p_i]:
                    assert int(ck_acc_indices[ci]) == total_acc
                    assert np.array_equal(modes, ck_modes[ci])
                    assert np.array_equal(anchors, ck_anchors[ci])
                    assert np.array_equal(transports, ck_transports[ci])
                    assert cur_h == ck_hashes[ci]
                    verified_checkpoints += 1

    assert verified_checkpoints == len(ck_acc_indices)
    final_expected_hash = str(st_npz["final_state_sha256"])
    final_replay_hash = canonical_state_sha256(modes, anchors, transports)
    assert np.array_equal(modes, st_npz["final_modes"])
    assert np.array_equal(anchors, st_npz["final_anchors"])
    assert np.array_equal(transports, st_npz["final_transports"])
    assert final_replay_hash == final_expected_hash

    return {
        "run_id": run_id,
        "proposals_replayed": total_props,
        "accepted_events_replayed": total_acc,
        "checkpoints_verified": verified_checkpoints,
        "final_state_sha256": final_replay_hash,
        "bit_exact_match": True,
    }


def verify_all_runs(base_dir: Path = PACKAGE_DIR) -> dict[str, Any]:
    run_ids = ["B1_C_fixed", "B1_W_fixed", "B1_C_adaptive", "B1_W_adaptive"]
    results = [verify_run_replay(rid, base_dir=base_dir) for rid in run_ids]
    # Also test random-access reconstruction at intermediate accepted event index
    spot_checks = []
    for res in results:
        rid = res["run_id"]
        mid_ev = max(1, res["accepted_events_replayed"] // 2) if res["accepted_events_replayed"] > 0 else 0
        snap = reconstruct_state_at_accepted_event(rid, mid_ev, base_dir=base_dir)
        assert snap["accepted_event_index"] == mid_ev
        spot_checks.append({
            "run_id": rid,
            "tested_accepted_event_index": mid_ev,
            "reconstructed_state_sha256": snap["state_sha256"],
        })

    out = {
        "all_runs_bit_exact": all(r["bit_exact_match"] for r in results),
        "runs": results,
        "random_access_spot_checks": spot_checks,
    }
    (base_dir / "diagnostics").mkdir(parents=True, exist_ok=True)
    with open(base_dir / "diagnostics" / "replay_verification_results.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description="Phase B1 Replay & Checkpoint Verifier")
    parser.add_argument("--verify-all", action="store_true", help="Verify all 4 baseline runs against checkpoints")
    parser.add_argument("--run-id", type=str, default=None, help="Run ID to reconstruct")
    parser.add_argument("--event-index", type=int, default=None, help="Target accepted event index")
    args = parser.parse_args()

    if args.verify_all or args.run_id is None:
        res = verify_all_runs(PACKAGE_DIR)
        print(json.dumps(res, indent=2))
        return 0

    snap = reconstruct_state_at_accepted_event(args.run_id, args.event_index, PACKAGE_DIR)
    print(json.dumps({
        "run_id": snap["run_id"],
        "accepted_event_index": snap["accepted_event_index"],
        "proposal_index": snap["proposal_index"],
        "state_sha256": snap["state_sha256"],
        "negative_transport_count": int(snap["transports"].sum()),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
