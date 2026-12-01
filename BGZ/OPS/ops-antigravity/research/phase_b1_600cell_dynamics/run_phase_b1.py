#!/usr/bin/env python3
"""
OPS RESEARCH ASSIGNMENT — PHASE B1: COMPLETE 600-CELL BASELINE RELATIONAL DYNAMICS
==================================================================================
Main executable orchestrating:
  - Phase A compatibility & initial witness/control static validation (Sections 4–5)
  - Stage B1.0 operational calibration on disposable states (Section 8)
  - Stage B1.1 matched dynamics for Fixed and Adaptive memory pairs (Sections 6–8)
  - Stage B1.2 first transport-event examination (Section 8)
  - Read-only downstream diagnostics after every accepted event (Section 9)
  - Complete replayable event ledgers & checkpoint replay verification (Section 10)
  - Outcome classification A–H & frame-covariance transformed-state control (Sections 11–12)
  - Required diagnostic visualizations & reproducibility manifest (Section 13)
"""

from __future__ import annotations

from collections import Counter
import copy
import gzip
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
sys.dont_write_bytecode = True
import time
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
import networkx as nx

from phase_b1_engine import (
    ExogenousScheduler,
    LocalOperator,
    ParentState,
    PhaseADiagnosticPack,
    ReadOnlyDiagnosticsEngine,
    SubstrateTopology,
    bitmask_to_indices,
    canonical_state_sha256,
    load_and_verify_substrate_and_phase_a,
    run_stage_b10_calibration,
)
from replay_phase_b1 import verify_all_runs


SCRIPT_PATH = Path(__file__).resolve()
PACKAGE_DIR = SCRIPT_PATH.parent
CONFIG_DIR = PACKAGE_DIR / "configs"
STATES_DIR = PACKAGE_DIR / "states"
LEDGERS_DIR = PACKAGE_DIR / "ledgers"
CHECKPOINTS_DIR = PACKAGE_DIR / "checkpoints"
DIAG_DIR = PACKAGE_DIR / "diagnostics"
FIG_DIR = PACKAGE_DIR / "figures"

THEORY_ROOT_ONEDRIVE = Path(r"C:\Users\blaur\OneDrive\Desktop\theory")
THEORY_ROOT_PROJECTS = Path(r"C:\Users\blaur\projects\theory")
RCF_ROOT = THEORY_ROOT_ONEDRIVE / "rcf"
RCMT_ROOT = THEORY_ROOT_ONEDRIVE / "rcmt"
RCF_PYTHON_SRC = RCF_ROOT / "src" / "python"
PHASE_A_DIR = PACKAGE_DIR.parent / "phase_a_600cell_ensemble"
PHASE_A_DATA_DIR = PHASE_A_DIR / "data"


def json_default(obj: Any):
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def git_rev_parse(repo_dir: Path) -> str:
    try:
        return subprocess.check_output(
            ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL, text=True,
        ).strip()
    except Exception:
        return "unavailable"


def git_is_clean(repo_dir: Path) -> bool:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_dir), "status", "--porcelain"],
            stderr=subprocess.DEVNULL, text=True,
        ).strip()
        return len(out) == 0
    except Exception:
        return False


def bitmask_list_to_matrix(masks: list[int], n_cols: int) -> np.ndarray:
    mat = np.zeros((len(masks), n_cols), dtype=np.uint8)
    for r_i, m in enumerate(masks):
        for c_i in bitmask_to_indices(m):
            mat[r_i, c_i] = 1
    return mat


# =============================================================================
# STAGE B1.1 & B1.2 SINGLE-RUN EXECUTOR WITH LIVE CONSISTENCY GATES
# =============================================================================

def execute_single_run(
    run_id: str,
    is_witness_run: bool,
    init_modes: np.ndarray,
    init_anchors: np.ndarray,
    init_transports: np.ndarray,
    cfg: dict[str, Any],
    topo: SubstrateTopology,
    operator: LocalOperator,
    scheduler: ExogenousScheduler,
    diag_engine: ReadOnlyDiagnosticsEngine,
) -> dict[str, Any]:
    mem_cfg = cfg["memory_policy"]
    sched_cfg = cfg["scheduler"]
    ck_interval = int(sched_cfg["checkpoint_every_accepted_events"])

    state = ParentState(
        topo=topo,
        modes=init_modes,
        anchors=init_anchors,
        transports=init_transports,
        gamma=float(mem_cfg["gamma"]),
        memory_policy=str(mem_cfg["type"]),
        eta=float(mem_cfg["eta"]),
    )
    init_hash = state.state_hash()

    # Initial read-only diagnostic snapshot (accepted_event_index = 0)
    init_diag, cache = diag_engine.evaluate_state(
        state,
        is_witness_run=is_witness_run,
        prev_curv_mask=0,
        prev_dual_comp_dvs=[],
        compute_symmetry=True,
    )
    init_belt_mask = cache["belt_mask"]
    init_iso_mask = cache["iso_mask"]
    init_axi_mask = cache["axi_mask"]
    init_dbl_mask = cache["dbl_mask"]

    init_total_lco = float(operator.compute_all_vertex_scores(state).sum())
    init_diag_row = {
        "accepted_event_index": 0,
        "proposal_index": 0,
        "sweep_index": 0,
        "event_type": "INITIAL",
        "transport_modified": False,
        "total_parent_lco_score": init_total_lco,
        **init_diag,
    }

    # Checkpoints accumulator
    ck_acc_list = [0]
    ck_prop_list = [0]
    ck_sweep_list = [0]
    ck_modes_list = [state.modes.copy()]
    ck_anchors_list = [state.anchors.copy()]
    ck_trans_list = [state.transports.copy()]
    ck_hash_list = [init_hash]

    # Counters and compact plot series
    proposed_by_type = Counter()
    accepted_by_type = Counter()
    rejection_reasons_by_type: dict[str, Counter] = {
        "MODE_VERTEX": Counter(),
        "TRANSPORT_EDGE": Counter(),
        "JOINT_EDGE": Counter(),
    }

    # Stage B1.2 first transport-event trackers
    first_transport_proposed: dict[str, Any] | None = None
    first_transport_rejected: dict[str, Any] | None = None
    first_transport_accepted: dict[str, Any] | None = None

    # Divergence & pure-gauge event counters
    pure_gauge_transport_events = 0
    div_belt_unchanged_events = []
    div_iso_unchanged_events = []
    div_axi_unchanged_events = []

    # Time-series arrays across accepted events (including index 0)
    ts_acc_idx = [0]
    ts_prop_idx = [0]
    ts_sweep_idx = [0]
    ts_event_type = ["INITIAL"]
    ts_total_lco = [init_total_lco]
    ts_curv_weight = [init_diag["curvature"]["weight"]]
    ts_R = [init_diag["retention_vs_initial"]["R_ratio"]]
    ts_N = [init_diag["retention_vs_initial"]["N_newly_generated"]]
    ts_D = [init_diag["retention_vs_initial"]["D_symmetric_difference"]]
    ts_dual_comps = [init_diag["dual_organization"]["connected_components_count"]]
    ts_simple_cycs = [init_diag["dual_organization"]["simple_cycle_components_count"]]
    ts_deg4_juncs = [init_diag["dual_organization"]["degree4_junction_count"]]
    ts_belt_nz = [init_diag["native_belt_diagnostics"]["nontrivial_belt_readings"]]
    ts_iso_nz = [init_diag["extended_fivefold_diagnostics"]["isoclinic_529_nonzero_count"]]
    ts_axi_nz = [init_diag["extended_fivefold_diagnostics"]["axial_585_nonzero_count"]]
    ts_dbl_nz = [init_diag["extended_fivefold_diagnostics"]["double_angle_601_nonzero_count"]]
    if is_witness_run:
        p0 = init_diag["dual_organization"]["original_12_pentagons"]
        ts_pent_iso = [p0["exact_isolated_count"]]
        ts_pent_mrg = [p0["exact_merged_count"]]
        ts_pent_prt = [p0["partial_count"]]
        ts_pent_rem = [p0["removed_count"]]
    else:
        ts_pent_iso, ts_pent_mrg, ts_pent_prt, ts_pent_rem = [], [], [], []

    sweep_boundary_checkpoints = []

    ledger_path = LEDGERS_DIR / f"{run_id}_events.jsonl.gz"
    diag_path = DIAG_DIR / f"{run_id}_diagnostics.jsonl.gz"

    accepted_count = 0
    last_diag = init_diag

    with gzip.open(ledger_path, "wt", encoding="utf-8") as gz_led, gzip.open(
        diag_path, "wt", encoding="utf-8"
    ) as gz_diag:
        gz_diag.write(json.dumps(init_diag_row, default=json_default) + "\n")

        for prop_idx, (sweep_idx, slot_idx, op_type, target_id) in enumerate(scheduler.schedule, start=1):
            proposed_by_type[op_type] += 1
            is_transport_op = op_type in ("TRANSPORT_EDGE", "JOINT_EDGE")

            # Capture local pre-state if needed for Stage B1.2 first transport examination
            need_b12_pre = is_transport_op and (
                first_transport_proposed is None
                or first_transport_rejected is None
                or first_transport_accepted is None
            )
            if need_b12_pre:
                u_e, v_e = topo.edges[target_id]
                nu_e, nv_e = topo.nbr_verts[u_e], topo.nbr_verts[v_e]
                eu_e, ev_e = topo.nbr_edges[u_e], topo.nbr_edges[v_e]
                rv_b12 = sorted(set([u_e, v_e] + nu_e.tolist() + nv_e.tolist()))
                re_b12 = sorted(set(eu_e.tolist() + ev_e.tolist()))
                local_pre_snapshot = {
                    "target_edge_id": int(target_id),
                    "target_edge": [int(u_e), int(v_e)],
                    "edge_transport_before": int(state.transports[target_id]),
                    "endpoint_modes_before": {
                        str(u_e): state.modes[u_e].tolist(),
                        str(v_e): state.modes[v_e].tolist(),
                    },
                    "endpoint_anchors_before": {
                        str(u_e): state.anchors[u_e].tolist(),
                        str(v_e): state.anchors[v_e].tolist(),
                    },
                    "endpoint_dot_product": float(np.dot(state.modes[u_e], state.modes[v_e])),
                    "transported_alignment_before": float(
                        (1.0 if state.transports[target_id] == 0 else -1.0)
                        * np.dot(state.modes[u_e], state.modes[v_e])
                    ),
                    "read_region_vertex_count": len(rv_b12),
                    "read_region_edge_count": len(re_b12),
                    "read_transports_before": {str(e_k): int(state.transports[e_k]) for e_k in re_b12},
                }
                pre_diag_b12 = copy.deepcopy(last_diag)
            else:
                local_pre_snapshot = None
                pre_diag_b12 = None

            # Section 12 pre-step snapshot for write-boundary & rejection invariance verification
            m_pre = state.modes.copy()
            h_pre = state.anchors.copy()
            a_pre = state.transports.copy()

            ev_rec = operator.step_opportunity(state, op_type, target_id)

            if ev_rec["accepted"]:
                accepted_count += 1
                accepted_by_type[op_type] += 1
                acc_idx_val: int | None = accepted_count

                # Section 12 live assertions: unit norms, binary sector, write boundaries
                wv_set = set(ev_rec["write_vertices"])
                we_set = set(ev_rec["write_edges"])
                non_wv = [i for i in range(120) if i not in wv_set]
                non_we = [i for i in range(720) if i not in we_set]
                assert np.array_equal(state.modes[non_wv], m_pre[non_wv])
                assert np.array_equal(state.anchors[non_wv], h_pre[non_wv])
                assert np.array_equal(state.transports[non_we], a_pre[non_we])
                if state.memory_policy == "fixed":
                    assert np.array_equal(state.anchors, h_pre)
                if wv_set:
                    w_list = sorted(wv_set)
                    assert np.allclose(np.linalg.norm(state.modes[w_list], axis=1), 1.0, atol=1e-12)
                    assert np.allclose(np.linalg.norm(state.anchors[w_list], axis=1), 1.0, atol=1e-12)
                assert set(np.unique(state.transports).tolist()).issubset({0, 1})
            else:
                acc_idx_val = None
                rejection_reasons_by_type[op_type][ev_rec["decision_reason"]] += 1
                # Section 12 live assertion: rejected events leave authoritative state bit-identical
                assert np.array_equal(state.modes, m_pre)
                assert np.array_equal(state.anchors, h_pre)
                assert np.array_equal(state.transports, a_pre)

            ledger_entry = {
                "proposal_index": prop_idx,
                "sweep_index": sweep_idx,
                "step_in_sweep": slot_idx,
                "accepted_event_index": acc_idx_val,
                "scheduler_seed": scheduler.seed_schedule,
                **ev_rec,
            }
            gz_led.write(json.dumps(ledger_entry, default=json_default) + "\n")

            # Compute read-only diagnostics after EVERY accepted event (Section 9)
            if ev_rec["accepted"]:
                transport_changed = len(ev_rec["write_edges"]) > 0
                is_first_tr_acc = is_transport_op and (first_transport_accepted is None)
                do_sym = is_first_tr_acc or (accepted_count % ck_interval == 0)
                total_lco_now = float(operator.compute_all_vertex_scores(state).sum())

                if transport_changed or do_sym:
                    diag_now, cache = diag_engine.evaluate_state(
                        state,
                        is_witness_run=is_witness_run,
                        prev_curv_mask=cache["curv_mask"],
                        prev_dual_comp_dvs=cache["dual_comp_dvs"],
                        init_belt_mask=init_belt_mask,
                        init_iso_mask=init_iso_mask,
                        init_axi_mask=init_axi_mask,
                        init_dbl_mask=init_dbl_mask,
                        prev_belt_mask=cache["belt_mask"],
                        prev_iso_mask=cache["iso_mask"],
                        prev_axi_mask=cache["axi_mask"],
                        prev_dbl_mask=cache["dbl_mask"],
                        compute_symmetry=do_sym,
                    )
                    if transport_changed:
                        if diag_now["curvature"]["diff_from_prev_weight"] == 0:
                            pure_gauge_transport_events += 1
                        div_f = diag_now["extended_fivefold_diagnostics"]["divergence_flags"]
                        if div_f["curvature_changed_while_belt_unchanged"]:
                            div_belt_unchanged_events.append(accepted_count)
                        if div_f["curvature_changed_while_isoclinic_unchanged"]:
                            div_iso_unchanged_events.append(accepted_count)
                        if div_f["curvature_changed_while_axial_unchanged"]:
                            div_axi_unchanged_events.append(accepted_count)
                else:
                    # Mode-only event: transport array is bit-identical, so transport-derived
                    # curvature/dual/loop state is unchanged with zero diff from previous step!
                    diag_now = {
                        "curvature": {
                            "weight": last_diag["curvature"]["weight"],
                            "curved_triangle_ids": last_diag["curvature"]["curved_triangle_ids"],
                            "newly_curved_count": 0,
                            "removed_curved_count": 0,
                            "unchanged_curved_count": last_diag["curvature"]["weight"],
                            "diff_from_prev_weight": 0,
                            "dual_closure_D2_f_zero": True,
                        },
                        "retention_vs_initial": last_diag["retention_vs_initial"],
                        "dual_organization": {
                            **last_diag["dual_organization"],
                            "merges_from_prev": 0,
                            "splits_from_prev": 0,
                        },
                        "native_belt_diagnostics": {
                            **last_diag["native_belt_diagnostics"],
                            "changed_reading_indices_from_prev": [],
                        },
                        "extended_fivefold_diagnostics": {
                            **last_diag["extended_fivefold_diagnostics"],
                            "isoclinic_529_diff_from_prev": 0,
                            "axial_585_diff_from_prev": 0,
                            "double_angle_601_diff_from_prev": 0,
                            "divergence_flags": {
                                "curvature_changed_while_belt_unchanged": False,
                                "curvature_changed_while_isoclinic_unchanged": False,
                                "curvature_changed_while_axial_unchanged": False,
                            },
                        },
                        "symmetry_checkpoint": None,
                    }

                last_diag = diag_now
                diag_row = {
                    "accepted_event_index": accepted_count,
                    "proposal_index": prop_idx,
                    "sweep_index": sweep_idx,
                    "event_type": op_type,
                    "transport_modified": transport_changed,
                    "total_parent_lco_score": total_lco_now,
                    **diag_now,
                }
                gz_diag.write(json.dumps(diag_row, default=json_default) + "\n")

                ts_acc_idx.append(accepted_count)
                ts_prop_idx.append(prop_idx)
                ts_sweep_idx.append(sweep_idx)
                ts_event_type.append(op_type)
                ts_total_lco.append(total_lco_now)
                ts_curv_weight.append(diag_now["curvature"]["weight"])
                ts_R.append(diag_now["retention_vs_initial"]["R_ratio"])
                ts_N.append(diag_now["retention_vs_initial"]["N_newly_generated"])
                ts_D.append(diag_now["retention_vs_initial"]["D_symmetric_difference"])
                ts_dual_comps.append(diag_now["dual_organization"]["connected_components_count"])
                ts_simple_cycs.append(diag_now["dual_organization"]["simple_cycle_components_count"])
                ts_deg4_juncs.append(diag_now["dual_organization"]["degree4_junction_count"])
                ts_belt_nz.append(diag_now["native_belt_diagnostics"]["nontrivial_belt_readings"])
                ts_iso_nz.append(diag_now["extended_fivefold_diagnostics"]["isoclinic_529_nonzero_count"])
                ts_axi_nz.append(diag_now["extended_fivefold_diagnostics"]["axial_585_nonzero_count"])
                ts_dbl_nz.append(diag_now["extended_fivefold_diagnostics"]["double_angle_601_nonzero_count"])
                if is_witness_run:
                    pt = diag_now["dual_organization"]["original_12_pentagons"]
                    ts_pent_iso.append(pt["exact_isolated_count"])
                    ts_pent_mrg.append(pt["exact_merged_count"])
                    ts_pent_prt.append(pt["partial_count"])
                    ts_pent_rem.append(pt["removed_count"])

                # Periodic checkpoint every ck_interval accepted events
                if accepted_count % ck_interval == 0:
                    ck_acc_list.append(accepted_count)
                    ck_prop_list.append(prop_idx)
                    ck_sweep_list.append(sweep_idx)
                    ck_modes_list.append(state.modes.copy())
                    ck_anchors_list.append(state.anchors.copy())
                    ck_trans_list.append(state.transports.copy())
                    ck_hash_list.append(state.state_hash())

            # Record Stage B1.2 first transport events
            if is_transport_op and need_b12_pre:
                assert pre_diag_b12 is not None
                b12_record = {
                    "proposal_index": prop_idx,
                    "sweep_index": sweep_idx,
                    "step_in_sweep": slot_idx,
                    "accepted_event_index": acc_idx_val,
                    "event_type": op_type,
                    "local_state_before": local_pre_snapshot,
                    "proposed_edge_flip": {
                        "edge_id": int(target_id),
                        "edge": list(topo.edges[target_id]),
                        "prev_transport": int(a_pre[target_id]),
                        "candidate_transport": 1 - int(a_pre[target_id]),
                    },
                    "admissible": ev_rec["admissible"],
                    "accepted": ev_rec["accepted"],
                    "decision_reason": ev_rec["decision_reason"],
                    "score_before": ev_rec["score_before"],
                    "score_after": ev_rec["score_after"],
                    "committed_delta": ev_rec["delta"],
                    "memory_modified": "anchors" in ev_rec["delta"],
                    "diagnostics_before": {
                        "curvature_weight": pre_diag_b12["curvature"]["weight"],
                        "dual_components_count": pre_diag_b12["dual_organization"]["connected_components_count"],
                        "degree4_junctions": pre_diag_b12["dual_organization"]["degree4_junction_count"],
                        "nontrivial_belt_readings": pre_diag_b12["native_belt_diagnostics"]["nontrivial_belt_readings"],
                        "isoclinic_529_nonzero": pre_diag_b12["extended_fivefold_diagnostics"]["isoclinic_529_nonzero_count"],
                        "axial_585_nonzero": pre_diag_b12["extended_fivefold_diagnostics"]["axial_585_nonzero_count"],
                        "double_601_nonzero": pre_diag_b12["extended_fivefold_diagnostics"]["double_angle_601_nonzero_count"],
                    },
                    "diagnostics_after": {
                        "curvature_weight": last_diag["curvature"]["weight"],
                        "newly_curved_triangles_count": last_diag["curvature"]["newly_curved_count"] if ev_rec["accepted"] else 0,
                        "removed_curved_triangles_count": last_diag["curvature"]["removed_curved_count"] if ev_rec["accepted"] else 0,
                        "dual_components_count": last_diag["dual_organization"]["connected_components_count"],
                        "degree4_junctions": last_diag["dual_organization"]["degree4_junction_count"],
                        "merges": last_diag["dual_organization"]["merges_from_prev"] if ev_rec["accepted"] else 0,
                        "splits": last_diag["dual_organization"]["splits_from_prev"] if ev_rec["accepted"] else 0,
                        "original_12_pentagons": last_diag["dual_organization"]["original_12_pentagons"],
                        "nontrivial_belt_readings": last_diag["native_belt_diagnostics"]["nontrivial_belt_readings"],
                        "changed_belt_reading_indices": last_diag["native_belt_diagnostics"]["changed_reading_indices_from_prev"] if ev_rec["accepted"] else [],
                        "isoclinic_529_nonzero": last_diag["extended_fivefold_diagnostics"]["isoclinic_529_nonzero_count"],
                        "axial_585_nonzero": last_diag["extended_fivefold_diagnostics"]["axial_585_nonzero_count"],
                        "double_601_nonzero": last_diag["extended_fivefold_diagnostics"]["double_angle_601_nonzero_count"],
                        "symmetry_after": last_diag["symmetry_checkpoint"],
                    },
                }
                if first_transport_proposed is None:
                    first_transport_proposed = b12_record
                if not ev_rec["accepted"] and first_transport_rejected is None:
                    first_transport_rejected = b12_record
                if ev_rec["accepted"] and first_transport_accepted is None:
                    first_transport_accepted = b12_record

            # End-of-sweep checkpoint & uncached diagnostic verification!
            if slot_idx == scheduler.ops_per_sweep:
                uncached_diag, _ = diag_engine.evaluate_state(
                    state,
                    is_witness_run=is_witness_run,
                    prev_curv_mask=cache["curv_mask"],
                    prev_dual_comp_dvs=cache["dual_comp_dvs"],
                    init_belt_mask=init_belt_mask,
                    init_iso_mask=init_iso_mask,
                    init_axi_mask=init_axi_mask,
                    init_dbl_mask=init_dbl_mask,
                    prev_belt_mask=cache["belt_mask"],
                    prev_iso_mask=cache["iso_mask"],
                    prev_axi_mask=cache["axi_mask"],
                    prev_dbl_mask=cache["dbl_mask"],
                    compute_symmetry=True,
                )
                assert uncached_diag["curvature"]["weight"] == last_diag["curvature"]["weight"]
                assert uncached_diag["native_belt_diagnostics"]["nontrivial_belt_readings"] == (
                    last_diag["native_belt_diagnostics"]["nontrivial_belt_readings"]
                )
                sweep_lco = float(operator.compute_all_vertex_scores(state).sum())
                sweep_boundary_checkpoints.append({
                    "sweep_index": sweep_idx,
                    "proposal_index": prop_idx,
                    "accepted_event_index": accepted_count,
                    "total_parent_lco_score": sweep_lco,
                    "negative_transport_edges": int(state.transports.sum()),
                    "curvature_weight": uncached_diag["curvature"]["weight"],
                    "retention_R": uncached_diag["retention_vs_initial"]["R_ratio"],
                    "newly_generated_N": uncached_diag["retention_vs_initial"]["N_newly_generated"],
                    "dual_components": uncached_diag["dual_organization"]["connected_components_count"],
                    "degree4_junctions": uncached_diag["dual_organization"]["degree4_junction_count"],
                    "nontrivial_belts": uncached_diag["native_belt_diagnostics"]["nontrivial_belt_readings"],
                    "symmetry": uncached_diag["symmetry_checkpoint"],
                })
                ck_acc_list.append(accepted_count)
                ck_prop_list.append(prop_idx)
                ck_sweep_list.append(sweep_idx)
                ck_modes_list.append(state.modes.copy())
                ck_anchors_list.append(state.anchors.copy())
                ck_trans_list.append(state.transports.copy())
                ck_hash_list.append(state.state_hash())

    final_hash = state.state_hash()
    final_sym = sweep_boundary_checkpoints[-1]["symmetry"]

    # Save Deliverable 5: Initial and Final Parent States
    np.savez_compressed(
        STATES_DIR / f"{run_id}_initial_final.npz",
        initial_modes=init_modes,
        initial_anchors=init_anchors,
        initial_transports=init_transports,
        initial_state_sha256=np.array(init_hash),
        final_modes=state.modes,
        final_anchors=state.anchors,
        final_transports=state.transports,
        final_state_sha256=np.array(final_hash),
    )

    # Save Checkpoints
    np.savez_compressed(
        CHECKPOINTS_DIR / f"{run_id}_checkpoints.npz",
        accepted_event_indices=np.array(ck_acc_list, dtype=np.int32),
        proposal_indices=np.array(ck_prop_list, dtype=np.int32),
        sweep_indices=np.array(ck_sweep_list, dtype=np.int32),
        modes=np.array(ck_modes_list, dtype=np.float64),
        anchors=np.array(ck_anchors_list, dtype=np.float64),
        transports=np.array(ck_trans_list, dtype=np.uint8),
        state_hashes=np.array(ck_hash_list),
    )

    # Classify outcomes (Section 11: A through H)
    outcomes_observed = []
    tot_tr_prop = proposed_by_type["TRANSPORT_EDGE"] + proposed_by_type["JOINT_EDGE"]
    tot_tr_acc = accepted_by_type["TRANSPORT_EDGE"] + accepted_by_type["JOINT_EDGE"]
    tot_tr_rej = tot_tr_prop - tot_tr_acc
    final_curv = last_diag["curvature"]["weight"]

    if tot_tr_prop == 0:
        outcomes_observed.append("A_transport_inactivity")
    if tot_tr_rej > 0:
        outcomes_observed.append("B_transport_rejection")
    if is_witness_run:
        ret_orig = last_diag["retention_vs_initial"]["retained_original_triangles"]
        if ret_orig is not None and ret_orig < 60 and final_curv > 0:
            outcomes_observed.append("C_partial_curvature_removal")
        if last_diag["retention_vs_initial"]["N_newly_generated"] > 0 and final_curv > 0:
            outcomes_observed.append("D_curvature_redistribution")
        if (
            len(div_belt_unchanged_events) > 0
            or len(div_iso_unchanged_events) > 0
            or len(div_axi_unchanged_events) > 0
            or (final_curv > 0 and last_diag["native_belt_diagnostics"]["nontrivial_belt_readings"] == 0)
        ):
            outcomes_observed.append("E_diagnostic_invisibility")
        if ret_orig is not None and ret_orig >= 48:
            outcomes_observed.append("F_collective_retention")
        if final_curv == 0:
            outcomes_observed.append("G_complete_curvature_removal")
    else:
        if any(w > 0 for w in ts_curv_weight):
            outcomes_observed.append("H_curvature_creation_in_control")
        if (
            len(div_belt_unchanged_events) > 0
            or len(div_iso_unchanged_events) > 0
            or len(div_axi_unchanged_events) > 0
        ):
            outcomes_observed.append("E_diagnostic_invisibility")
        if final_curv == 0 and any(w > 0 for w in ts_curv_weight):
            outcomes_observed.append("G_complete_curvature_removal")

    return {
        "run_id": run_id,
        "is_witness_run": is_witness_run,
        "memory_policy": state.memory_policy,
        "gamma": state.gamma,
        "eta": state.eta,
        "initial_state_sha256": init_hash,
        "final_state_sha256": final_hash,
        "total_proposals": len(scheduler.schedule),
        "total_accepted_events": accepted_count,
        "proposed_counts_by_type": dict(proposed_by_type),
        "accepted_counts_by_type": dict(accepted_by_type),
        "rejection_reasons_by_type": {k: dict(v) for k, v in rejection_reasons_by_type.items()},
        "pure_gauge_transport_events": pure_gauge_transport_events,
        "diagnostic_divergence_accepted_indices": {
            "curvature_changed_belt_unchanged": div_belt_unchanged_events,
            "curvature_changed_isoclinic_unchanged": div_iso_unchanged_events,
            "curvature_changed_axial_unchanged": div_axi_unchanged_events,
        },
        "initial_summary": {
            "total_parent_lco_score": init_total_lco,
            "negative_transport_edges": int(init_transports.sum()),
            "curvature_weight": init_diag["curvature"]["weight"],
            "nontrivial_belts": init_diag["native_belt_diagnostics"]["nontrivial_belt_readings"],
            "symmetry": init_diag["symmetry_checkpoint"],
        },
        "final_summary": {
            "total_parent_lco_score": ts_total_lco[-1],
            "negative_transport_edges": int(state.transports.sum()),
            "curvature_weight": final_curv,
            "retention_vs_initial": last_diag["retention_vs_initial"],
            "dual_organization": {
                k: v for k, v in last_diag["dual_organization"].items() if k != "components"
            },
            "native_belt_diagnostics": {
                k: v for k, v in last_diag["native_belt_diagnostics"].items()
                if k != "changed_reading_indices_from_prev"
            },
            "extended_fivefold_diagnostics": last_diag["extended_fivefold_diagnostics"],
            "symmetry": final_sym,
            "mean_mode_anchor_dot": float(np.mean(np.sum(state.modes * state.anchors, axis=1))),
            "mean_mode_initial_dot": float(np.mean(np.sum(state.modes * init_modes, axis=1))),
        },
        "outcomes_classified": outcomes_observed,
        "sweep_checkpoints": sweep_boundary_checkpoints,
        "first_transport_events": {
            "first_proposed": first_transport_proposed,
            "first_rejected": first_transport_rejected,
            "first_accepted": first_transport_accepted,
        },
        "timeseries": {
            "accepted_event_index": ts_acc_idx,
            "proposal_index": ts_prop_idx,
            "sweep_index": ts_sweep_idx,
            "event_type": ts_event_type,
            "total_lco_score": ts_total_lco,
            "curvature_weight": ts_curv_weight,
            "R_ratio": ts_R,
            "N_newly_generated": ts_N,
            "D_symmetric_diff": ts_D,
            "dual_components": ts_dual_comps,
            "simple_cycle_components": ts_simple_cycs,
            "degree4_junctions": ts_deg4_juncs,
            "belt_nonzero": ts_belt_nz,
            "isoclinic_529_nonzero": ts_iso_nz,
            "axial_585_nonzero": ts_axi_nz,
            "double_601_nonzero": ts_dbl_nz,
            "pent_exact_isolated": ts_pent_iso,
            "pent_exact_merged": ts_pent_mrg,
            "pent_partial": ts_pent_prt,
            "pent_removed": ts_pent_rem,
        },
        "final_state_arrays": (state.modes.copy(), state.anchors.copy(), state.transports.copy()),
    }


# =============================================================================
# SECTION 12: TRANSFORMED-STATE LOCAL FRAME COVARIANCE CONTROL
# =============================================================================

def run_frame_covariance_control(
    topo: SubstrateTopology,
    diag_pack: PhaseADiagnosticPack,
    operator: LocalOperator,
    scheduler: ExogenousScheduler,
    init_modes: np.ndarray,
    init_anchors: np.ndarray,
    init_wit_transports: np.ndarray,
    ref_final_arrays: tuple[np.ndarray, np.ndarray, np.ndarray],
    ref_accepted_count: int,
    seed_cov: int = 2026112903,
) -> dict[str, Any]:
    """
    Transform modes, anchors, AND edge transports simultaneously by a seeded
    local vertex frame-sign assignment s in {0,1}^120, run the full 18,720-step
    adaptive witness schedule independently, and verify exact covariance!
    Also test global SO(4) rotation sensitivity to floating-point rounding.
    """
    rng = np.random.default_rng(seed_cov)
    s_bits = rng.integers(0, 2, size=120, dtype=np.uint8)
    s_signs = np.where(s_bits == 0, 1.0, -1.0)[:, None]  # (120, 1)

    m_cov_init = init_modes * s_signs
    h_cov_init = init_anchors * s_signs
    d0_s = (diag_pack.D0.astype(np.uint16) @ s_bits.astype(np.uint16)) % 2
    a_cov_init = (init_wit_transports ^ d0_s.astype(np.uint8)).astype(np.uint8)

    # Verify naive transport-only transformation WITHOUT transforming m and H is NOT score-equivalent!
    s_naive = ParentState(topo, init_modes, init_anchors, a_cov_init, 0.25, "adaptive", 0.25)
    s_proper = ParentState(topo, m_cov_init, h_cov_init, a_cov_init, 0.25, "adaptive", 0.25)
    s_orig = ParentState(topo, init_modes, init_anchors, init_wit_transports, 0.25, "adaptive", 0.25)

    lco_orig_0 = float(operator.compute_all_vertex_scores(s_orig).sum())
    lco_proper_0 = float(operator.compute_all_vertex_scores(s_proper).sum())
    lco_naive_0 = float(operator.compute_all_vertex_scores(s_naive).sum())

    cov_acc = 0
    for _, _, op_t, targ in scheduler.schedule:
        r_c = operator.step_opportunity(s_proper, op_t, targ)
        if r_c["accepted"]:
            cov_acc += 1

    ref_m, ref_h, ref_a = ref_final_arrays
    expected_m_cov = ref_m * s_signs
    expected_h_cov = ref_h * s_signs
    expected_a_cov = (ref_a ^ d0_s.astype(np.uint8)).astype(np.uint8)

    exact_mode_cov = bool(np.array_equal(s_proper.modes, expected_m_cov))
    exact_anchor_cov = bool(np.array_equal(s_proper.anchors, expected_h_cov))
    exact_transport_cov = bool(np.array_equal(s_proper.transports, expected_a_cov))
    f_ref = (diag_pack.D1.astype(np.uint16) @ ref_a.astype(np.uint16)) % 2
    f_cov = (diag_pack.D1.astype(np.uint16) @ s_proper.transports.astype(np.uint16)) % 2
    exact_curv_inv = bool(np.array_equal(f_ref, f_cov))

    assert cov_acc == ref_accepted_count
    assert exact_mode_cov and exact_anchor_cov and exact_transport_cov and exact_curv_inv

    # Also evaluate 1-sweep global O(4) orthogonal frame rotation covariance (floating-point precision check)
    Q_rand, _ = np.linalg.qr(rng.normal(size=(4, 4)))
    s_o4_a = ParentState(topo, init_modes, init_anchors, init_wit_transports, 0.25, "adaptive", 0.25)
    s_o4_b = ParentState(topo, init_modes @ Q_rand.T, init_anchors @ Q_rand.T, init_wit_transports, 0.25, "adaptive", 0.25)
    max_score_diff_o4 = 0.0
    decision_mismatches_o4 = 0
    for _, _, op_t, targ in scheduler.schedule[:1560]:
        ra = operator.step_opportunity(s_o4_a, op_t, targ)
        rb = operator.step_opportunity(s_o4_b, op_t, targ)
        max_score_diff_o4 = max(
            max_score_diff_o4,
            abs(ra["score_before"]["C_eval"] - rb["score_before"]["C_eval"]),
        )
        if ra["accepted"] != rb["accepted"]:
            decision_mismatches_o4 += 1
    max_mode_rot_err = float(np.max(np.abs((s_o4_a.modes @ Q_rand.T) - s_o4_b.modes)))

    return {
        "discrete_local_frame_sign_covariance": {
            "seed_cov": seed_cov,
            "flipped_vertices_count": int(s_bits.sum()),
            "initial_lco_original": lco_orig_0,
            "initial_lco_properly_transformed": lco_proper_0,
            "initial_lco_naive_transport_only_transformed": lco_naive_0,
            "naive_transport_only_breaks_equivalence": bool(abs(lco_naive_0 - lco_orig_0) > 1.0),
            "accepted_events_original": ref_accepted_count,
            "accepted_events_transformed": cov_acc,
            "bit_exact_modes_covariance": exact_mode_cov,
            "bit_exact_anchors_covariance": exact_anchor_cov,
            "bit_exact_transports_gauge_covariance": exact_transport_cov,
            "exact_curvature_invariance": exact_curv_inv,
            "covariance_broken_by_any_component": False,
        },
        "continuous_global_O4_frame_rotation_1sweep_check": {
            "proposals_tested": 1560,
            "max_local_score_rounding_diff": max_score_diff_o4,
            "decision_mismatches": decision_mismatches_o4,
            "max_rotated_mode_float_diff": max_mode_rot_err,
            "note": (
                "Discrete local frame-sign flips s in {0,1}^120 commute bit-for-bit identically "
                "(IEEE-754 sign-bit negation introduces zero rounding error); continuous O(4) "
                "matrix rotations agree up to ~1e-15 IEEE-754 rounding."
            ),
        },
    }


# =============================================================================
# VISUALIZATION GENERATOR (ALL 9 REQUIRED SECTION 13 PLOTS)
# =============================================================================

def generate_phase_b1_figures(runs: dict[str, dict[str, Any]]) -> list[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.0,
    })

    colors = {
        "B1_C_fixed": "#64748B",
        "B1_W_fixed": "#2563EB",
        "B1_C_adaptive": "#059669",
        "B1_W_adaptive": "#DC2626",
    }
    labels = {
        "B1_C_fixed": "B1-C (Control, Fixed Mem)",
        "B1_W_fixed": "B1-W (Witness, Fixed Mem)",
        "B1_C_adaptive": "B1-C (Control, Adaptive Mem)",
        "B1_W_adaptive": "B1-W (Witness, Adaptive Mem)",
    }

    # -------------------------------------------------------------------------
    # FIGURE 1: Local Score Evolution, Event Counts by Type, & Rejection Reasons
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.2), dpi=200)
    fig.patch.set_facecolor("#F8FAFC")

    # Panel A: Total LCO score vs Accepted Event Index
    ax = axes[0, 0]
    ax.set_facecolor("#FFFFFF")
    for rid in ("B1_C_fixed", "B1_W_fixed", "B1_C_adaptive", "B1_W_adaptive"):
        ts = runs[rid]["timeseries"]
        ls = "--" if "C_" in rid else "-"
        ax.plot(ts["accepted_event_index"], ts["total_lco_score"], color=colors[rid], ls=ls, lw=1.9, label=labels[rid])
    ax.set_title("A. Parent Sum of Local LCO Scores vs. Accepted Event Index", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Discrete Ordering, Not Physical Time)")
    ax.set_ylabel("Sum of Local Vertex LCO Scores  Sum_v C_v")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel B: Total LCO score at Exogenous Scheduler Sweep Boundaries (0..12)
    ax = axes[0, 1]
    ax.set_facecolor("#FFFFFF")
    for rid in ("B1_C_fixed", "B1_W_fixed", "B1_C_adaptive", "B1_W_adaptive"):
        sw_pts = [0] + [ck["sweep_index"] for ck in runs[rid]["sweep_checkpoints"]]
        sw_lco = [runs[rid]["initial_summary"]["total_parent_lco_score"]] + [
            ck["total_parent_lco_score"] for ck in runs[rid]["sweep_checkpoints"]
        ]
        ls = "--" if "C_" in rid else "-"
        ax.plot(sw_pts, sw_lco, marker="o", markersize=4.5, color=colors[rid], ls=ls, lw=1.8, label=labels[rid])
    ax.set_title("B. Local LCO Score Across Scheduler Sweeps (0 to 12)", fontweight="bold")
    ax.set_xlabel("Exogenous Scheduler Sweep s  (1,560 Proposals/Sweep, Not Physical Time)")
    ax.set_ylabel("Sum of Local Vertex LCO Scores  Sum_v C_v")
    ax.set_xticks(range(0, 13))
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel C: Proposed vs Accepted Event Counts by Event Type across the 4 Runs
    ax = axes[1, 0]
    ax.set_facecolor("#FFFFFF")
    run_order = ["B1_C_fixed", "B1_W_fixed", "B1_C_adaptive", "B1_W_adaptive"]
    short_lbls = ["B1-C\nFixed", "B1-W\nFixed", "B1-C\nAdaptive", "B1-W\nAdaptive"]
    x_pos = np.arange(len(run_order))
    w_bar = 0.25
    ev_types = ["MODE_VERTEX", "TRANSPORT_EDGE", "JOINT_EDGE"]
    ev_cols = ["#3B82F6", "#F59E0B", "#8B5CF6"]
    for idx_e, (et, ecol) in enumerate(zip(ev_types, ev_cols)):
        acc_vals = [runs[r]["accepted_counts_by_type"].get(et, 0) for r in run_order]
        prop_val = runs[run_order[0]]["proposed_counts_by_type"][et]
        bars = ax.bar(x_pos + (idx_e - 1) * w_bar, acc_vals, width=w_bar, color=ecol, edgecolor="#0F172A",
                      label=f"{et} Accepted (of {prop_val} prop)")
        for b, v_a in zip(bars, acc_vals):
            ax.text(b.get_x() + b.get_width() / 2, v_a + 12, str(v_a), ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(short_lbls)
    ax.set_title("C. Accepted Event Counts by Event Type (18,720 Proposals/Run)", fontweight="bold")
    ax.set_ylabel("Accepted Events Count")
    ax.set_ylim(0, max(runs[r]["accepted_counts_by_type"].get("MODE_VERTEX", 0) for r in run_order) * 1.18 + 50)
    ax.legend(fontsize=7.8, loc="upper left")
    ax.grid(True, axis="y", alpha=0.25, linestyle=":")

    # Panel D: Transport Proposal Rejection Reasons Breakdown
    ax = axes[1, 1]
    ax.set_facecolor("#FFFFFF")
    tr_rej_desc = [
        runs[r]["rejection_reasons_by_type"]["TRANSPORT_EDGE"].get("rejected_insufficient_local_descent", 0)
        for r in run_order
    ]
    jt_rej_worse = [
        runs[r]["rejection_reasons_by_type"]["JOINT_EDGE"].get("rejected_joint_worse_than_current", 0)
        for r in run_order
    ]
    jt_rej_dom = [
        runs[r]["rejection_reasons_by_type"]["JOINT_EDGE"].get("rejected_dominated_by_mode_only_keep", 0)
        for r in run_order
    ]
    b_p1 = ax.bar(x_pos, tr_rej_desc, width=0.52, color="#F59E0B", edgecolor="#0F172A",
                  label="TRANSPORT_EDGE: insufficient_local_descent")
    b_p2 = ax.bar(x_pos, jt_rej_worse, width=0.52, bottom=tr_rej_desc, color="#EC4899", edgecolor="#0F172A",
                  label="JOINT_EDGE: joint_worse_than_current")
    bot2 = np.array(tr_rej_desc) + np.array(jt_rej_worse)
    b_p3 = ax.bar(x_pos, jt_rej_dom, width=0.52, bottom=bot2, color="#6366F1", edgecolor="#0F172A",
                  label="JOINT_EDGE: dominated_by_mode_only_keep")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(short_lbls)
    ax.set_title("D. Transport-Changing Proposal Rejection Reasons (of 17,280 Tr+Jt Props)", fontweight="bold")
    ax.set_ylabel("Rejected Transport-Changing Proposals")
    ax.set_ylim(0, 19500)
    ax.legend(fontsize=7.6, loc="lower right")
    ax.grid(True, axis="y", alpha=0.25, linestyle=":")

    fig.tight_layout()
    f1 = FIG_DIR / "fig1_score_and_event_counts.png"
    fig.savefig(f1, dpi=200)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 2: Curvature Weight, Witness Retention R(t), Newly Generated N(t), & D(t)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.0), dpi=200)
    fig.patch.set_facecolor("#F8FAFC")

    # Panel A: Total Binary Curvature Weight |F_t| vs Accepted Event Index
    ax = axes[0, 0]
    ax.set_facecolor("#FFFFFF")
    for rid in run_order:
        ts = runs[rid]["timeseries"]
        ls = "--" if "C_" in rid else "-"
        ax.plot(ts["accepted_event_index"], ts["curvature_weight"], color=colors[rid], ls=ls, lw=1.8, label=labels[rid])
    ax.axhline(60, color="#94A3B8", ls=":", lw=1.2, label="Initial Witness Weight |F_0|=60")
    ax.set_title("A. Total Binary Curvature Weight |F_t| = |D_1 a_t| (Outcome H in Control!)", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Not Physical Time)")
    ax.set_ylabel("Curved Primal Triangles Count  |F_t|")
    ax.legend(fontsize=7.8, loc="best")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel B: Total Curvature Weight across Scheduler Sweeps 0..12
    ax = axes[0, 1]
    ax.set_facecolor("#FFFFFF")
    for rid in run_order:
        sw_x = [0] + [ck["sweep_index"] for ck in runs[rid]["sweep_checkpoints"]]
        sw_y = [runs[rid]["initial_summary"]["curvature_weight"]] + [
            ck["curvature_weight"] for ck in runs[rid]["sweep_checkpoints"]
        ]
        ls = "--" if "C_" in rid else "-"
        ax.plot(sw_x, sw_y, marker="s", markersize=4.5, color=colors[rid], ls=ls, lw=1.8, label=labels[rid])
    ax.set_xticks(range(0, 13))
    ax.set_title("B. Total Curvature Weight |F_t| Across Scheduler Sweeps (0 to 12)", fontweight="bold")
    ax.set_xlabel("Exogenous Scheduler Sweep s  (Not Physical Time)")
    ax.set_ylabel("Curved Primal Triangles Count  |F_t|")
    ax.legend(fontsize=7.8, loc="best")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel C: Witness Original Curvature Retention Ratio R(t) = |F_0 cap F_t| / |F_0|
    ax = axes[1, 0]
    ax.set_facecolor("#FFFFFF")
    for rid in ("B1_W_fixed", "B1_W_adaptive"):
        ts = runs[rid]["timeseries"]
        ax.plot(ts["accepted_event_index"], ts["R_ratio"], color=colors[rid], lw=2.0, label=labels[rid])
    ax.axhline(0.5, color="#94A3B8", ls=":", lw=1.2, label="Random 50% Curvature Baseline (0.50)")
    ax.set_ylim(-0.04, 1.05)
    ax.set_title("C. Witness Original Curvature Support Retention R(t) = |F_0 cap F_t| / 60", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Not Physical Time)")
    ax.set_ylabel("Retention Fraction  R(t)")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel D: Newly Generated Curvature N(t) and Symmetric Difference D(t)
    ax = axes[1, 1]
    ax.set_facecolor("#FFFFFF")
    for rid in ("B1_W_fixed", "B1_W_adaptive"):
        ts = runs[rid]["timeseries"]
        ax.plot(ts["accepted_event_index"], ts["N_newly_generated"], color=colors[rid], lw=1.8,
                label=f"{rid}: Newly Generated N(t)=|F_t \\ F_0|")
        ax.plot(ts["accepted_event_index"], ts["D_symmetric_diff"], color=colors[rid], lw=1.4, ls="--", alpha=0.75,
                label=f"{rid}: Symmetric Diff D(t)=|F_t Δ F_0|")
    ax.set_title("D. Witness Newly Generated Curvature N(t) & Support Difference D(t)", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Not Physical Time)")
    ax.set_ylabel("Triangle Count")
    ax.legend(fontsize=7.6, loc="best")
    ax.grid(True, alpha=0.25, linestyle=":")

    fig.tight_layout()
    f2 = FIG_DIR / "fig2_curvature_and_witness_retention.png"
    fig.savefig(f2, dpi=200)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 3: Original 12 Pentagons, Dual Components/Junctions, & Diagnostics
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(14.8, 9.2), dpi=200)
    fig.patch.set_facecolor("#F8FAFC")

    # Panel A: Original 12 Witness Pentagons Fate (Fixed vs Adaptive)
    ax = axes[0, 0]
    ax.set_facecolor("#FFFFFF")
    ts_wf = runs["B1_W_fixed"]["timeseries"]
    ts_wa = runs["B1_W_adaptive"]["timeseries"]
    ax.plot(ts_wf["accepted_event_index"], ts_wf["pent_exact_isolated"], color="#2563EB", lw=2.1,
            label="Fixed: Exact Isolated Pentagon (5/5)")
    ax.plot(ts_wf["accepted_event_index"], ts_wf["pent_partial"], color="#60A5FA", lw=1.5, ls="--",
            label="Fixed: Partial Support (1..4/5)")
    ax.plot(ts_wa["accepted_event_index"], ts_wa["pent_exact_isolated"], color="#DC2626", lw=2.1,
            label="Adaptive: Exact Isolated Pentagon (5/5)")
    ax.plot(ts_wa["accepted_event_index"], ts_wa["pent_partial"], color="#F87171", lw=1.5, ls="--",
            label="Adaptive: Partial Support (1..4/5)")
    ax.plot(ts_wa["accepted_event_index"], ts_wa["pent_removed"], color="#7F1D1D", lw=1.5, ls=":",
            label="Adaptive: Completely Removed (0/5)")
    ax.set_ylim(-0.5, 12.8)
    ax.set_title("A. Fate of the Original 12 Witness Dual Pentagons", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Not Physical Time)")
    ax.set_ylabel("Number of Original Pentagons (out of 12)")
    ax.legend(fontsize=7.5, loc="center right")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel B: Dual Connected Components & Degree-4 Junction Counts
    ax = axes[0, 1]
    ax.set_facecolor("#FFFFFF")
    for rid in ("B1_W_fixed", "B1_W_adaptive", "B1_C_adaptive"):
        ts = runs[rid]["timeseries"]
        ax.plot(ts["accepted_event_index"], ts["dual_components"], color=colors[rid], lw=1.9,
                label=f"{rid}: Dual Components")
        ax.plot(ts["accepted_event_index"], ts["degree4_junctions"], color=colors[rid], lw=1.5, ls=":",
                label=f"{rid}: Degree-4 Junctions")
    ax.set_title("B. Dual 120-Cell Connected Components & Degree-4 Junctions", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Not Physical Time)")
    ax.set_ylabel("Count in Dual Curvature Subgraph")
    ax.legend(fontsize=7.4, loc="best")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel C: Native Belt & Extended Fivefold Responses (B1-W Fixed Memory)
    ax = axes[1, 0]
    ax.set_facecolor("#FFFFFF")
    ax.plot(ts_wf["accepted_event_index"], np.array(ts_wf["belt_nonzero"]) / 1440.0, color="#059669", lw=1.9,
            label="Native Belts (1,440 rows, rank 508)")
    ax.plot(ts_wf["accepted_event_index"], np.array(ts_wf["isoclinic_529_nonzero"]) / 529.0, color="#D97706", lw=1.6,
            label="Isoclinic C5 Basis (529 rows)")
    ax.plot(ts_wf["accepted_event_index"], np.array(ts_wf["axial_585_nonzero"]) / 585.0, color="#2563EB", lw=1.6, ls="--",
            label="Axial C5 Basis (585 rows)")
    ax.plot(ts_wf["accepted_event_index"], np.array(ts_wf["double_601_nonzero"]) / 601.0, color="#7C3AED", lw=1.6, ls=":",
            label="Double-Angle C5 Basis (601 rows)")
    ax.set_title("C. B1-W (Fixed Memory): Normalized Diagnostic Nonzero Fractions", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Not Physical Time)")
    ax.set_ylabel("Fraction of Basis Readouts Nonzero")
    ax.legend(fontsize=7.6, loc="lower right")
    ax.grid(True, alpha=0.25, linestyle=":")

    # Panel D: Native Belt & Extended Fivefold Responses (B1-W Adaptive Memory)
    ax = axes[1, 1]
    ax.set_facecolor("#FFFFFF")
    ax.plot(ts_wa["accepted_event_index"], np.array(ts_wa["belt_nonzero"]) / 1440.0, color="#059669", lw=1.9,
            label="Native Belts (1,440 rows, rank 508)")
    ax.plot(ts_wa["accepted_event_index"], np.array(ts_wa["isoclinic_529_nonzero"]) / 529.0, color="#D97706", lw=1.6,
            label="Isoclinic C5 Basis (529 rows)")
    ax.plot(ts_wa["accepted_event_index"], np.array(ts_wa["axial_585_nonzero"]) / 585.0, color="#2563EB", lw=1.6, ls="--",
            label="Axial C5 Basis (585 rows)")
    ax.plot(ts_wa["accepted_event_index"], np.array(ts_wa["double_601_nonzero"]) / 601.0, color="#7C3AED", lw=1.6, ls=":",
            label="Double-Angle C5 Basis (601 rows)")
    ax.set_title("D. B1-W (Adaptive Memory): Normalized Diagnostic Nonzero Fractions", fontweight="bold")
    ax.set_xlabel("Accepted Event Index n  (Not Physical Time)")
    ax.set_ylabel("Fraction of Basis Readouts Nonzero")
    ax.legend(fontsize=7.6, loc="upper right")
    ax.grid(True, alpha=0.25, linestyle=":")

    fig.tight_layout()
    f3 = FIG_DIR / "fig3_dual_components_pentagons_and_diagnostics.png"
    fig.savefig(f3, dpi=200)
    plt.close(fig)

    return [f1, f2, f3]


# =============================================================================
# MAIN EXECUTION PIPELINE
# =============================================================================

def main() -> int:
    t0 = time.time()
    for d in (STATES_DIR, LEDGERS_DIR, CHECKPOINTS_DIR, DIAG_DIR, FIG_DIR):
        d.mkdir(parents=True, exist_ok=True)

    print("=" * 80)
    print("OPS PHASE B1: COMPLETE 600-CELL BASELINE RELATIONAL DYNAMICS")
    print("=" * 80)

    cfg_fixed = json.loads((CONFIG_DIR / "matched_fixed_memory.json").read_text(encoding="utf-8"))
    cfg_adaptive = json.loads((CONFIG_DIR / "matched_adaptive_memory.json").read_text(encoding="utf-8"))

    # 1. Load & Verify Substrate + Phase A Diagnostic Compatibility
    topo, diag_pack, static_verif = load_and_verify_substrate_and_phase_a(
        RCF_PYTHON_SRC,
        PHASE_A_DATA_DIR,
        cfg_fixed["runs"]["witness"]["initial_negative_transport_edges"],
    )
    print("[Static Validation] Phase A compatibility & initial B1-C / B1-W invariants: VERIFIED")

    # Export exact verified extended fivefold diagnostic bases (Section 9.5)
    np.savez_compressed(
        DIAG_DIR / "diagnostic_bases_metadata.npz",
        L_belt_1440x720=diag_pack.L_belt,
        L_isoclinic_529x720=bitmask_list_to_matrix(diag_pack.isoclinic_c5_masks, 720),
        L_axial_585x720=bitmask_list_to_matrix(diag_pack.axial_c5_masks, 720),
        L_double_angle_601x720=bitmask_list_to_matrix(diag_pack.double_c5_masks, 720),
    )

    # 2. Instantiate Isolated Operator & Downstream Diagnostics, then Run Stage B1.0 Calibration
    prop_cfg = cfg_fixed["proposal_grammar"]
    operator = LocalOperator(
        step_alphas=tuple(prop_cfg["step_alphas"]),
        norm_eps=float(prop_cfg["norm_degeneracy_eps"]),
        descent_eps=float(prop_cfg["strict_descent_eps"]),
    )
    diag_engine = ReadOnlyDiagnosticsEngine(diag_pack)
    b10_results = run_stage_b10_calibration(topo, operator, diag_engine)
    print("[Stage B1.0 Calibration] Disposable-state operational & isolation checks: PASSED")

    # 3. Construct Identical Matched Initial Modes, Anchors, and Exogenous Scheduler
    seed_modes = int(cfg_fixed["scheduler"]["seed_modes"])
    seed_schedule = int(cfg_fixed["scheduler"]["seed_schedule"])
    num_sweeps = int(cfg_fixed["scheduler"]["num_sweeps"])

    rng_modes = np.random.default_rng(seed_modes)
    raw_init_modes = rng_modes.normal(size=(120, 4))
    init_modes = raw_init_modes / np.linalg.norm(raw_init_modes, axis=1, keepdims=True)
    init_anchors = init_modes.copy()

    init_transports_ctrl = np.zeros(720, dtype=np.uint8)
    init_transports_wit = np.zeros(720, dtype=np.uint8)
    init_transports_wit[diag_pack.witness_12_edge_ids] = 1

    scheduler = ExogenousScheduler(
        n_vertices=120,
        n_edges=720,
        num_sweeps=num_sweeps,
        seed_schedule=seed_schedule,
    )
    assert len(scheduler.schedule) == int(cfg_fixed["scheduler"]["total_proposals"])

    # 4. Execute Stage B1.1 Matched Baseline Runs (Fixed Pair + Adaptive Pair)
    run_specs = [
        ("B1_C_fixed", False, init_transports_ctrl, cfg_fixed),
        ("B1_W_fixed", True, init_transports_wit, cfg_fixed),
        ("B1_C_adaptive", False, init_transports_ctrl, cfg_adaptive),
        ("B1_W_adaptive", True, init_transports_wit, cfg_adaptive),
    ]

    runs_out: dict[str, dict[str, Any]] = {}
    for run_id, is_wit, a_init, cfg_obj in run_specs:
        t_run = time.time()
        res = execute_single_run(
            run_id=run_id,
            is_witness_run=is_wit,
            init_modes=init_modes,
            init_anchors=init_anchors,
            init_transports=a_init,
            cfg=cfg_obj,
            topo=topo,
            operator=operator,
            scheduler=scheduler,
            diag_engine=diag_engine,
        )
        runs_out[run_id] = res
        fs = res["final_summary"]
        print(
            f"[Stage B1.1] {run_id:14s} | acc={res['total_accepted_events']:4d} "
            f"(M={res['accepted_counts_by_type'].get('MODE_VERTEX',0):4d}, "
            f"T={res['accepted_counts_by_type'].get('TRANSPORT_EDGE',0):3d}, "
            f"J={res['accepted_counts_by_type'].get('JOINT_EDGE',0):3d}) | "
            f"LCO: {res['initial_summary']['total_parent_lco_score']:.2f}->{fs['total_parent_lco_score']:.2f} | "
            f"|F_T|={fs['curvature_weight']:3d} | R(T)={fs['retention_vs_initial']['R_ratio']} | "
            f"({time.time()-t_run:.2f}s)"
        )

    # 5. Export Deliverable 8: Stage B1.2 First Transport-Event Examination
    b12_path = DIAG_DIR / "first_transport_event_examination.json"
    with open(b12_path, "w", encoding="utf-8") as f:
        json.dump(
            {rid: runs_out[rid]["first_transport_events"] for rid in runs_out},
            f, indent=2, default=json_default,
        )

    # 6. Execute Section 12 Transformed-State Frame-Sign Covariance Control
    cov_results = run_frame_covariance_control(
        topo=topo,
        diag_pack=diag_pack,
        operator=operator,
        scheduler=scheduler,
        init_modes=init_modes,
        init_anchors=init_anchors,
        init_wit_transports=init_transports_wit,
        ref_final_arrays=runs_out["B1_W_adaptive"]["final_state_arrays"],
        ref_accepted_count=runs_out["B1_W_adaptive"]["total_accepted_events"],
    )
    print("[Section 12 Covariance] Transformed-state frame-sign covariance & naive-gauge break: VERIFIED")

    # 7. Execute Deliverable 6: Replay Verification Across All Checkpoints & Final States
    replay_results = verify_all_runs(PACKAGE_DIR)
    print(f"[Section 10 Replay] Bit-exact checkpoint & final-state replay verified: {replay_results['all_runs_bit_exact']}")

    # 8. Export State Hashes Summary & Comparative Diagnostic Summary
    with open(STATES_DIR / "state_hashes_summary.json", "w", encoding="utf-8") as f:
        json.dump(
            {
                rid: {
                    "initial_state_sha256": runs_out[rid]["initial_state_sha256"],
                    "final_state_sha256": runs_out[rid]["final_state_sha256"],
                }
                for rid in runs_out
            },
            f, indent=2,
        )

    comparative_summary = {
        "static_validation": static_verif,
        "stage_b1_0_calibration": b10_results,
        "frame_covariance_control": cov_results,
        "replay_verification": replay_results,
        "runs": {
            rid: {
                k: v for k, v in runs_out[rid].items()
                if k not in ("timeseries", "final_state_arrays", "first_transport_events")
            }
            for rid in runs_out
        },
    }
    with open(DIAG_DIR / "runs_comparative_summary.json", "w", encoding="utf-8") as f:
        json.dump(comparative_summary, f, indent=2, default=json_default)

    # 9. Generate Required Section 13 Figures
    fig_paths = generate_phase_b1_figures(runs_out)
    print(f"[Figures] Generated {len(fig_paths)} diagnostic figures in {FIG_DIR}")

    # 10. Write Reproducibility Manifest (Deliverable 10)
    elapsed = round(time.time() - t0, 3)
    write_manifest(elapsed)
    print(f"[Manifest] Reproducibility manifest written ({elapsed}s total).")
    print("=" * 80)
    print("PHASE B1 EXECUTION AND VERIFICATION COMPLETE.")
    print("=" * 80)
    return 0


def write_manifest(elapsed_seconds: float) -> Path:
    tracked_files = sorted(
        p for p in PACKAGE_DIR.rglob("*")
        if p.is_file() and p.name != "reproducibility_manifest.json" and "__pycache__" not in p.parts
    )
    phase_a_inputs = [
        PHASE_A_DATA_DIR / "parent_simplex_incidence.npz",
        PHASE_A_DATA_DIR / "coboundary_and_loop_matrices.npz",
        PHASE_A_DATA_DIR / "primal_to_dual_incidence.npz",
        PHASE_A_DATA_DIR / "automorphism_group_summary.npz",
    ]
    manifest = {
        "assignment": "OPS Research Assignment — Phase B1: Complete 600-Cell Baseline Relational Dynamics",
        "generated_at_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "execution_time_seconds": elapsed_seconds,
        "seeds": {
            "seed_modes": 2026112901,
            "seed_schedule": 2026112902,
            "seed_covariance_control": 2026112903,
            "seed_stage_b10_disposable": 99991,
        },
        "environment": {
            "os": platform.platform(),
            "python_version": sys.version.split()[0],
            "python_executable": sys.executable,
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "networkx_version": nx.__version__,
            "matplotlib_version": matplotlib.__version__,
        },
        "upstream_repositories": {
            "active_workspace_onedrive": {
                "rcf_path": str(RCF_ROOT),
                "rcf_git_head": git_rev_parse(RCF_ROOT),
                "rcf_working_tree_clean": git_is_clean(RCF_ROOT),
                "rcmt_path": str(RCMT_ROOT),
                "rcmt_git_head": git_rev_parse(RCMT_ROOT),
                "rcmt_working_tree_clean": git_is_clean(RCMT_ROOT),
            },
            "sibling_projects_checkout": {
                "rcf_git_head": git_rev_parse(THEORY_ROOT_PROJECTS / "rcf"),
                "rcmt_git_head": git_rev_parse(THEORY_ROOT_PROJECTS / "rcmt"),
            },
        },
        "input_checksums_sha256": {
            "rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py": sha256_file(
                RCF_PYTHON_SRC / "rcf_core" / "geometry" / "polytopes" / "regular_4d.py"
            ),
            **{
                f"phase_a_600cell_ensemble/data/{p.name}": sha256_file(p)
                for p in phase_a_inputs
            },
        },
        "execution_instructions": {
            "run_experiment": f'"{sys.executable}" -B "{SCRIPT_PATH}"',
            "run_replay_verifier": f'"{sys.executable}" -B "{PACKAGE_DIR / "replay_phase_b1.py"}" --verify-all',
            "expected_exit_code": 0,
        },
        "deliverable_checksums_sha256": {
            str(p.relative_to(PACKAGE_DIR)).replace("\\", "/"): sha256_file(p)
            for p in tracked_files
        },
    }
    mpath = PACKAGE_DIR / "reproducibility_manifest.json"
    with open(mpath, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, default=json_default)
    return mpath


if __name__ == "__main__":
    raise SystemExit(main())
