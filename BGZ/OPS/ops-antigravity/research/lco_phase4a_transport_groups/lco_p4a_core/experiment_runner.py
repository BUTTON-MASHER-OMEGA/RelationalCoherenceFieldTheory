"""
Checkpointed Phase 4A Experiment & Frozen-Census Runner (`lco_p4a_core/experiment_runner.py`).

Bridges the strictly group-blind LCO execution engine (`lco_operators.py`) with the
read-only GCO-style loop-holonomy and bounded-walk diagnostics (`holonomy_diagnostics.py`),
recomputing group diagnostics ONLY on transport changes and frozen censuses.
"""

from __future__ import annotations

from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .holonomy_diagnostics import (
    build_carrier_state,
    evaluate_closed_walk_accessibility,
    evaluate_state_loop_group,
)
from .lco_operators import (
    DEFAULT_STRICT_TOL,
    REVERSIBLE_DRIVE_SCHEDULE_DEG,
    WitnessTraceRecorder,
    commit_proposal_with_ema,
    compute_covariant_boundary_drive_modes,
    evaluate_lco_proposal,
    generate_mode_proposals_for_vertex,
    generate_transport_proposals_for_edge,
    replay_witness_trace,
)
from .quat_algebra import SEEDED_GROUP_FAMILIES
from .state import QuatMemoryRecord, QuatRelationalState


@dataclass(frozen=True)
class Phase4AArmSpec:
    arm_id: str
    cohort: str  # 'primary_grid' | 'k4_layout_control' | 'move_and_blind_control' | 'memory_policy_mode_control' | 'mode_prerelaxed_control'
    carrier_name: str
    group_family: str
    seed_id: int
    driven: bool
    policy: str = "R2"  # 'R2' | 'R1' | 'P2' | 'diagnostic_blind_transport'
    mode_bank: str = "M_fine"  # 'M_fine' | 'M_coarse'
    transport_bank: str = "T_full"  # 'T_full' | 'T_sign_only' | 'T_none'
    memory_gamma: float = 0.0
    memory_eta: float = 0.0
    memory_tag: str = "none"
    prerelax_sweeps: int = 0
    n_sweeps: int = 12
    record_witness: bool = False

    def to_dict(self) -> dict[str, Any]:
        return dict(self.__dict__)


def _strip_heavy_arrays(grp_diag: dict[str, Any]) -> dict[str, Any]:
    return {
        k: v
        for k, v in grp_diag.items()
        if k not in ("ordinary_elements", "enlarged_elements", "ordinary_indices", "enlarged_indices")
    }


def _group_retained(
    cur_diag: dict[str, Any],
    init_diag: dict[str, Any],
    use_enlarged: bool = False,
) -> bool:
    key = "enlarged_order" if use_enlarged else "ordinary_order"
    if init_diag["is_closed"]:
        return bool(cur_diag["is_closed"] and cur_diag[key] == init_diag[key])
    # For generic infinite group (`is_closed == False`), retained means STILL unclosed/infinite!
    return bool(not cur_diag["is_closed"])


def _transport_signature(state: QuatRelationalState) -> bytes:
    return b"".join(
        np.ascontiguousarray(np.round(state.edge(c).u_to_v, 11), dtype="<f8").tobytes()
        for c in state.internal_edge_ids
    )


def run_frozen_transport_census(
    state: QuatRelationalState,
    group_family: str,
    root: Any,
    preferred_tree_cids: list[Any],
    init_group_diag: dict[str, Any],
    cur_group_diag: dict[str, Any],
    tol: float = DEFAULT_STRICT_TOL,
    group_cache: dict[bytes, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """
    Section 3.1 Frozen Elementary Transport Census:
    Evaluates every elementary transport candidate (`CENTRAL_SIGN_FLIP` and `WEDGE_SYNC`,
    including duplicates/no-ops) on independent frozen clones.
    """
    rows: list[dict[str, Any]] = []
    for cid in state.internal_edge_ids:
        old_e = state.edge(cid)
        cands = generate_transport_proposals_for_edge(
            state, cid, transport_bank="T_full", include_noops_for_census=True
        )
        for prop in cands:
            ev = evaluate_lco_proposal(state, prop, tol=tol)
            new_e = prop.transport_updates[cid]
            is_sign = (prop.family == "CENTRAL_SIGN_FLIP") or (
                float(np.linalg.norm(new_e.u_to_v + old_e.u_to_v)) <= 1e-10
            )
            is_noncentral = bool((not ev.is_noop) and (not is_sign))

            if ev.is_noop:
                hyp_diag = cur_group_diag
            else:
                cl = state.clone()
                cl.commit_update_atomic(transport_updates=prop.transport_updates)
                sig = _transport_signature(cl)
                if group_cache is not None and sig in group_cache:
                    hyp_diag = group_cache[sig]
                else:
                    hyp_diag = evaluate_state_loop_group(
                        cl, group_family, root=root, preferred_tree_cids=preferred_tree_cids
                    )
                    if group_cache is not None:
                        group_cache[sig] = hyp_diag

            retains_init_ord = _group_retained(hyp_diag, init_group_diag, use_enlarged=False)
            retains_init_enl = _group_retained(hyp_diag, init_group_diag, use_enlarged=True)
            breaks_cur_ord = (
                (hyp_diag["ordinary_order"] or 9999) < (cur_group_diag["ordinary_order"] or 9999)
                if cur_group_diag["is_closed"]
                else bool(hyp_diag["is_closed"])
            )
            breaks_cur_enl = (
                (hyp_diag["enlarged_order"] or 9999) < (cur_group_diag["enlarged_order"] or 9999)
                if cur_group_diag["is_closed"]
                else bool(hyp_diag["is_closed"])
            )

            rows.append(
                {
                    "label": prop.label,
                    "family": prop.family,
                    "edge_cid": cid,
                    "mediator": prop.mediator_vertex,
                    "is_noop": ev.is_noop,
                    "is_noncentral_edit": is_noncentral,
                    "numerically_valid": ev.numerically_valid,
                    "endpoint_score_deltas": {str(k): round(val, 10) for k, val in ev.endpoint_score_deltas.items()},
                    "r1_sum_delta": round(ev.r1_sum_delta, 10),
                    "p2_affected_sum_delta": round(ev.p2_affected_sum_delta, 10),
                    "B": round(ev.resolved_benefit_B, 10),
                    "R": round(ev.generated_mismatch_R, 10),
                    "delta_L": round(ev.net_mismatch_delta_L, 10),
                    "r2_accepted": ev.r2_accepted,
                    "r1_would_accept": ev.r1_would_accept,
                    "p2_would_accept": ev.p2_would_accept,
                    "r1_r2_disagree": ev.r1_r2_disagree,
                    "hypothetical_ordinary_order": hyp_diag["ordinary_order"],
                    "hypothetical_enlarged_order": hyp_diag["enlarged_order"],
                    "hypothetical_quotient_order": hyp_diag["central_quotient_order"],
                    "hypothetical_is_closed": hyp_diag["is_closed"],
                    "retains_initial_ordinary_group": retains_init_ord,
                    "retains_initial_enlarged_group": retains_init_enl,
                    "breaks_current_ordinary_group": breaks_cur_ord,
                    "breaks_current_enlarged_group": breaks_cur_enl,
                }
            )

    return {
        "n_elementary_candidates": len(rows),
        "n_noop_duplicates": sum(1 for r in rows if r["is_noop"]),
        "n_r2_admissible": sum(1 for r in rows if r["r2_accepted"]),
        "n_r1_admissible": sum(1 for r in rows if r["r1_would_accept"]),
        "n_group_breaking_candidates": sum(1 for r in rows if r["breaks_current_enlarged_group"]),
        "n_group_breaking_r2_admissible": sum(
            1 for r in rows if r["breaks_current_enlarged_group"] and r["r2_accepted"]
        ),
        "n_noncentral_preserving_candidates": sum(
            1 for r in rows if r["is_noncentral_edit"] and r["retains_initial_ordinary_group"]
        ),
        "n_noncentral_preserving_r2_admissible": sum(
            1 for r in rows if r["is_noncentral_edit"] and r["retains_initial_ordinary_group"] and r["r2_accepted"]
        ),
        "candidates": rows,
    }


def execute_phase4a_arm(spec: Phase4AArmSpec) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """
    Execute a single Phase 4A trajectory arm (`12` sweeps) with paired random stream,
    recomputing group diagnostics ONLY on transport changes and frozen censuses.
    """
    st0, meta0 = build_carrier_state(
        carrier_name=spec.carrier_name,
        group_family=spec.group_family,
        seed_id=spec.seed_id,
        memory_gamma=0.0 if spec.prerelax_sweeps > 0 else spec.memory_gamma,
        fixed_or_adaptive_tag="none" if spec.prerelax_sweeps > 0 else spec.memory_tag,
    )
    if spec.prerelax_sweeps > 0:
        pre_rng_base = 1000 if spec.carrier_name == "Butterfly_5V" else 2000
        pre_rng = np.random.default_rng(50000 + pre_rng_base + int(spec.seed_id))
        pre_verts = st0.internal_vertices
        for _ in range(int(spec.prerelax_sweeps)):
            for idx in pre_rng.permutation(len(pre_verts)).tolist():
                vid = pre_verts[idx]
                for mp in generate_mode_proposals_for_vertex(st0, vid, mode_bank="M_fine"):
                    ev_p = evaluate_lco_proposal(st0, mp)
                    if ev_p.r2_accepted:
                        commit_proposal_with_ema(st0, mp, memory_eta=0.0)
                        break
        if float(spec.memory_gamma) > 0.0:
            mem_init = {
                v: QuatMemoryRecord(anchor=st0.mode(v), gamma=float(spec.memory_gamma), provenance=spec.memory_tag)
                for v in st0.internal_vertices
            }
            st0.commit_update_atomic(memory_updates=mem_init)
        ells_post = [st0.edge_mismatch(c) for c in st0.internal_edge_ids]
        meta0 = {
            **meta0,
            "prerelax_sweeps": int(spec.prerelax_sweeps),
            "pre_equilibration_internal_mismatch_mean": meta0["initial_internal_mismatch_mean"],
            "initial_internal_mismatch_mean": round(float(np.mean(ells_post)), 6),
            "initial_internal_mismatch_max": round(float(np.max(ells_post)), 6),
        }
    root = meta0["default_root"]
    tree_cids = meta0["default_tree_edges"]

    # Attach external boundary contacts in BOTH driven and undriven twins so vertex degrees
    # in `B1` are 100% matched across driven/undriven pairs!
    st = st0.attach_external_contacts(meta0["contact_specs"])
    base_ext_modes = {ev: st.mode(ev).copy() for ev in st.external_vertices}

    grp_cache: dict[bytes, dict[str, Any]] = {}
    init_grp = evaluate_state_loop_group(st, spec.group_family, root=root, preferred_tree_cids=tree_cids)
    grp_cache[_transport_signature(st)] = init_grp
    cur_grp = init_grp
    walk_acc_init = evaluate_closed_walk_accessibility(st, spec.group_family, root=root)
    initial_census = run_frozen_transport_census(
        st, spec.group_family, root, tree_cids, init_grp, cur_grp, group_cache=grp_cache
    )

    recorder = WitnessTraceRecorder(spec.arm_id, st, metadata={**meta0, **spec.to_dict()}) if spec.record_witness else None

    # Pair RNG stream strictly by (carrier_base, seed_id) so all groups, policies, and
    # driven/undriven twins share the EXACT SAME local opportunity permutation order!
    carrier_rng_base = 1000 if spec.carrier_name == "Butterfly_5V" else 2000
    rng = np.random.default_rng(60000 + carrier_rng_base + int(spec.seed_id))

    int_verts = st.internal_vertices
    int_edges = st.internal_edge_ids
    n_v = len(int_verts)
    n_opps = n_v + len(int_edges)

    counts = {
        "mode_opportunities": 0,
        "mode_candidates_offered": 0,
        "mode_accepted": 0,
        "mode_rejected": 0,
        "transport_opportunities": 0,
        "transport_candidates_offered": 0,
        "transport_noop_skipped": 0,
        "transport_accepted_total": 0,
        "transport_accepted_sign_flips": 0,
        "transport_accepted_noncentral_wedge_syncs": 0,
        "transport_rejected_total": 0,
        "group_breaking_offered": 0,
        "group_breaking_accepted": 0,
        "group_breaking_rejected_by_score": 0,
        "noncentral_preserving_offered": 0,
        "noncentral_preserving_accepted": 0,
        "noncentral_preserving_rejected_by_score": 0,
        "r1_r2_disagreements": 0,
        "p2_r2_disagreements": 0,
        "same_state_blind_would_commit_when_r2_rejected": 0,
        "same_state_blind_would_break_group_when_r2_rejected": 0,
    }

    transport_change_log: list[dict[str, Any]] = []
    sweep_trace: list[dict[str, Any]] = []
    critical_census: dict[str, Any] | None = None
    critical_census_reason: str | None = None
    first_r2_vs_blind_divergence_on_state: dict[str, Any] | None = None
    step_counter = 0

    for sw in range(spec.n_sweeps):
        ang_deg = float(REVERSIBLE_DRIVE_SCHEDULE_DEG[sw]) if spec.driven else 0.0
        ext_upd = compute_covariant_boundary_drive_modes(st, base_ext_modes, ang_deg)
        st.commit_update_atomic(mode_updates=ext_upd)
        if recorder is not None:
            recorder.record_boundary_drive(sw + 1, ang_deg, ext_upd)

        perm = rng.permutation(n_opps).tolist()
        for opp_idx, opp in enumerate(perm):
            step_counter += 1
            if opp < n_v:
                counts["mode_opportunities"] += 1
                vid = int_verts[opp]
                m_cands = generate_mode_proposals_for_vertex(st, vid, mode_bank=spec.mode_bank)
                for mp in m_cands:
                    ev = evaluate_lco_proposal(st, mp)
                    counts["mode_candidates_offered"] += 1
                    if ev.r1_r2_disagree:
                        counts["r1_r2_disagreements"] += 1
                    if ev.p2_r2_disagree:
                        counts["p2_r2_disagreements"] += 1
                    if ev.accepted_under(spec.policy):
                        mem_u = commit_proposal_with_ema(st, mp, memory_eta=spec.memory_eta)
                        counts["mode_accepted"] += 1
                        if recorder is not None:
                            recorder.record_lco_commit(
                                sw + 1,
                                mp,
                                mem_u,
                                diag={"r1_sum": round(ev.r1_sum_delta, 8), "p2_sum": round(ev.p2_affected_sum_delta, 8)},
                            )
                        break
                    else:
                        counts["mode_rejected"] += 1
            else:
                counts["transport_opportunities"] += 1
                cid = int_edges[opp - n_v]
                old_e = st.edge(cid)
                t_cands_raw = generate_transport_proposals_for_edge(
                    st, cid, transport_bank=spec.transport_bank, include_noops_for_census=True
                )
                # Paired fair permutation over elementary transport candidates at `(sw, opp)`
                # so neither CENTRAL_SIGN_FLIP nor a fixed wedge mediator gets index-0 priority,
                # and `R2` vs `diagnostic_blind_transport` receive identical paired candidate streams.
                if len(t_cands_raw) > 1:
                    t_rng = np.random.default_rng(
                        700000 + carrier_rng_base * 100 + int(spec.seed_id) * 1000 + sw * 31 + opp
                    )
                    t_cands = [t_cands_raw[i] for i in t_rng.permutation(len(t_cands_raw)).tolist()]
                else:
                    t_cands = t_cands_raw
                for tp in t_cands:
                    ev = evaluate_lco_proposal(st, tp)
                    if ev.is_noop:
                        counts["transport_noop_skipped"] += 1
                        continue
                    counts["transport_candidates_offered"] += 1
                    if ev.r1_r2_disagree:
                        counts["r1_r2_disagreements"] += 1
                    if ev.p2_r2_disagree:
                        counts["p2_r2_disagreements"] += 1

                    # Read-only counterfactual check on a clone to classify breaking vs preserving
                    new_e = tp.transport_updates[cid]
                    is_sign = (tp.family == "CENTRAL_SIGN_FLIP") or (
                        float(np.linalg.norm(new_e.u_to_v + old_e.u_to_v)) <= 1e-10
                    )
                    is_noncentral = not is_sign

                    cl_hyp = st.clone()
                    cl_hyp.commit_update_atomic(transport_updates=tp.transport_updates)
                    sig_hyp = _transport_signature(cl_hyp)
                    if sig_hyp in grp_cache:
                        hyp_grp = grp_cache[sig_hyp]
                    else:
                        hyp_grp = evaluate_state_loop_group(
                            cl_hyp, spec.group_family, root=root, preferred_tree_cids=tree_cids
                        )
                        grp_cache[sig_hyp] = hyp_grp
                    retains_init_enl = _group_retained(hyp_grp, init_grp, use_enlarged=True)
                    retains_init_ord = _group_retained(hyp_grp, init_grp, use_enlarged=False)
                    breaks_cur_enl = (
                        (hyp_grp["enlarged_order"] or 9999) < (cur_grp["enlarged_order"] or 9999)
                        if cur_grp["is_closed"]
                        else bool(hyp_grp["is_closed"])
                    )
                    breaks_cur_ord = (
                        (hyp_grp["ordinary_order"] or 9999) < (cur_grp["ordinary_order"] or 9999)
                        if cur_grp["is_closed"]
                        else bool(hyp_grp["is_closed"])
                    )
                    is_breaking = bool(breaks_cur_enl or breaks_cur_ord)

                    if is_breaking:
                        counts["group_breaking_offered"] += 1
                    if is_noncentral and retains_init_ord:
                        counts["noncentral_preserving_offered"] += 1

                    # Same-state comparison between R2 and diagnostic-blind transport
                    if (not ev.r2_accepted) and ev.numerically_valid:
                        counts["same_state_blind_would_commit_when_r2_rejected"] += 1
                        if is_breaking:
                            counts["same_state_blind_would_break_group_when_r2_rejected"] += 1
                        if first_r2_vs_blind_divergence_on_state is None:
                            first_r2_vs_blind_divergence_on_state = {
                                "sweep": sw + 1,
                                "opportunity_index": opp_idx,
                                "proposal_label": tp.label,
                                "family": tp.family,
                                "edge_cid": cid,
                                "endpoint_score_deltas": {
                                    str(k): round(val, 10) for k, val in ev.endpoint_score_deltas.items()
                                },
                                "r2_accepted": False,
                                "blind_would_accept": True,
                                "would_break_group": is_breaking,
                                "hypothetical_ordinary_order": hyp_grp["ordinary_order"],
                                "hypothetical_enlarged_order": hyp_grp["enlarged_order"],
                            }

                    will_accept = ev.accepted_under(spec.policy)

                    # Capture critical frozen census immediately BEFORE first accepted loss,
                    # OR at first rejected group-breaking proposal if none yet captured!
                    if will_accept and is_breaking and (
                        critical_census is None or critical_census_reason == "first_rejected_group_breaking_proposal"
                    ):
                        critical_census = run_frozen_transport_census(
                            st, spec.group_family, root, tree_cids, init_grp, cur_grp, group_cache=grp_cache
                        )
                        critical_census_reason = f"pre_first_accepted_group_loss_sweep_{sw+1}_{tp.label}"
                    elif (not will_accept) and is_breaking and critical_census is None:
                        critical_census = run_frozen_transport_census(
                            st, spec.group_family, root, tree_cids, init_grp, cur_grp, group_cache=grp_cache
                        )
                        critical_census_reason = "first_rejected_group_breaking_proposal"

                    if will_accept:
                        mem_u = commit_proposal_with_ema(st, tp, memory_eta=spec.memory_eta)
                        counts["transport_accepted_total"] += 1
                        if is_sign:
                            counts["transport_accepted_sign_flips"] += 1
                        else:
                            counts["transport_accepted_noncentral_wedge_syncs"] += 1
                        if is_breaking:
                            counts["group_breaking_accepted"] += 1
                        if is_noncentral and retains_init_ord:
                            counts["noncentral_preserving_accepted"] += 1

                        # Recompute group diagnostic ONLY because a transport changed!
                        prev_ord = cur_grp["ordinary_order"]
                        prev_enl = cur_grp["enlarged_order"]
                        cur_grp = hyp_grp
                        transport_change_log.append(
                            {
                                "sweep": sw + 1,
                                "step": step_counter,
                                "label": tp.label,
                                "family": tp.family,
                                "edge_cid": cid,
                                "mediator": tp.mediator_vertex,
                                "is_noncentral": is_noncentral,
                                "endpoint_score_deltas": {
                                    str(k): round(val, 10) for k, val in ev.endpoint_score_deltas.items()
                                },
                                "ordinary_order_before": prev_ord,
                                "ordinary_order_after": cur_grp["ordinary_order"],
                                "enlarged_order_before": prev_enl,
                                "enlarged_order_after": cur_grp["enlarged_order"],
                                "quotient_order_after": cur_grp["central_quotient_order"],
                                "is_closed_after": cur_grp["is_closed"],
                            }
                        )
                        if recorder is not None:
                            recorder.record_lco_commit(
                                sw + 1,
                                tp,
                                mem_u,
                                diag={
                                    "ord_after": cur_grp["ordinary_order"],
                                    "enl_after": cur_grp["enlarged_order"],
                                },
                            )
                        break  # First accepted transport edit at this edge opportunity commits
                    else:
                        counts["transport_rejected_total"] += 1
                        if is_breaking:
                            counts["group_breaking_rejected_by_score"] += 1
                        if is_noncentral and retains_init_ord:
                            counts["noncentral_preserving_rejected_by_score"] += 1

        int_ells = [st.edge_mismatch(c) for c in st.internal_edge_ids]
        ext_ells = [st.edge_mismatch(c) for c in st.external_contact_ids]
        sweep_trace.append(
            {
                "sweep": sw + 1,
                "drive_angle_deg": ang_deg,
                "internal_mismatch_mean": round(float(np.mean(int_ells)), 6),
                "boundary_mismatch_mean": round(float(np.mean(ext_ells)), 6) if ext_ells else 0.0,
                "ordinary_order": cur_grp["ordinary_order"],
                "enlarged_order": cur_grp["enlarged_order"],
                "quotient_order": cur_grp["central_quotient_order"],
                "is_closed": cur_grp["is_closed"],
            }
        )

    final_census = run_frozen_transport_census(
        st, spec.group_family, root, tree_cids, init_grp, cur_grp, group_cache=grp_cache
    )
    walk_acc_final = evaluate_closed_walk_accessibility(st, spec.group_family, root=root)

    retained_ordinary = _group_retained(cur_grp, init_grp, use_enlarged=False)
    retained_enlarged = _group_retained(cur_grp, init_grp, use_enlarged=True)

    # Explicit Section 3.4 survival mechanism taxonomy
    if not retained_ordinary:
        survival_mechanism = "lost_initial_ordinary_subgroup"
    elif spec.transport_bank == "T_none":
        survival_mechanism = "survived_frozen_by_T_none_control"
    elif counts["transport_accepted_total"] == 0:
        if counts["group_breaking_rejected_by_score"] > 0:
            survival_mechanism = "survived_zero_transport_accepts_via_score_rejection"
        else:
            survival_mechanism = "survived_zero_transport_accepts_no_breaking_offered"
    elif counts["transport_accepted_noncentral_wedge_syncs"] == 0:
        if counts["group_breaking_rejected_by_score"] > 0:
            survival_mechanism = "survived_sign_flips_only_with_breaking_wedge_rejected_by_score"
        else:
            survival_mechanism = "survived_sign_flips_only"
    else:
        if counts["group_breaking_rejected_by_score"] > 0:
            survival_mechanism = "survived_with_noncentral_edits_AND_score_rejection_of_breaking_edits"
        else:
            survival_mechanism = "survived_with_noncentral_edits_via_cycle_redundancy"

    # Recovery metrics: peak drive (sweep 4), return to 0 deg (sweep 8), end of hold (sweep 12)
    peak_sw4 = sweep_trace[3]
    ret_sw8 = sweep_trace[7]
    end_sw12 = sweep_trace[-1]

    witness_payload = recorder.finalize(st) if recorder is not None else None
    if witness_payload is not None:
        rep_chk = replay_witness_trace(witness_payload)
        if not (rep_chk["initial_sha_verified"] and rep_chk["final_sha_verified"]):
            raise RuntimeError(f"Witness replay verification failed on arm {spec.arm_id}!")

    result = {
        "arm_id": spec.arm_id,
        "spec": spec.to_dict(),
        "carrier_meta": meta0,
        "initial_group": _strip_heavy_arrays(init_grp),
        "final_group": _strip_heavy_arrays(cur_grp),
        "retained_initial_ordinary_group": retained_ordinary,
        "retained_initial_enlarged_group": retained_enlarged,
        "survival_mechanism": survival_mechanism,
        "responded_to_drive": bool(
            spec.driven and (peak_sw4["boundary_mismatch_mean"] > 0.01 or counts["mode_accepted"] > 0)
        ),
        "opportunity_and_decision_counts": counts,
        "drive_and_recovery_summary": {
            "initial_internal_mismatch": meta0["initial_internal_mismatch_mean"],
            "peak_drive_sw4_internal_mismatch": peak_sw4["internal_mismatch_mean"],
            "peak_drive_sw4_boundary_mismatch": peak_sw4["boundary_mismatch_mean"],
            "return_sw8_internal_mismatch": ret_sw8["internal_mismatch_mean"],
            "return_sw8_boundary_mismatch": ret_sw8["boundary_mismatch_mean"],
            "final_sw12_internal_mismatch": end_sw12["internal_mismatch_mean"],
            "final_sw12_boundary_mismatch": end_sw12["boundary_mismatch_mean"],
        },
        "transport_change_log": transport_change_log,
        "first_same_state_r2_vs_blind_divergence": first_r2_vs_blind_divergence_on_state,
        "walk_accessibility_initial": walk_acc_init,
        "walk_accessibility_final": walk_acc_final,
        "frozen_censuses": {
            "initial": initial_census,
            "critical_reason": critical_census_reason,
            "critical": critical_census,
            "final": final_census,
        },
        "sweep_trace": sweep_trace,
        "final_state_sha256": st.canonical_sha256(),
    }
    return result, witness_payload


# =============================================================================
# BOUNDED PHASE 4A ARM MANIFEST, CHECKPOINTING, & RESUME EXECUTION
# =============================================================================

def build_all_phase4a_arm_specs() -> list[Phase4AArmSpec]:
    specs: list[Phase4AArmSpec] = []

    # 1. Primary Grid (84 arms): 2 carriers x 7 groups x 3 seeds x 2 drive states, gamma=0, R2, M_fine, T_full
    for car in ("Butterfly_5V", "K4_4V"):
        for gfam in SEEDED_GROUP_FAMILIES:
            for sd in (101, 102, 103):
                for drv in (False, True):
                    d_tag = "driven" if drv else "undriven"
                    aid = f"prim_{car}_{gfam}_s{sd}_{d_tag}"
                    rec_w = bool(gfam in ("G5_binary_icosahedral_2I", "G1_cyclic_C5") and sd in (101, 103))
                    specs.append(
                        Phase4AArmSpec(
                            arm_id=aid,
                            cohort="primary_grid",
                            carrier_name=car,
                            group_family=gfam,
                            seed_id=sd,
                            driven=drv,
                            record_witness=rec_w,
                        )
                    )

    # 2. Control Set A — Alternative K4 Loop Layout `K4_alt_BA` (`g3 = g2 * g1`, 24 arms)
    for gfam in ("G2_dicyclic_2D5", "G3_binary_tetrahedral_2T", "G4_binary_octahedral_2O", "G5_binary_icosahedral_2I"):
        for sd in (101, 102, 103):
            for drv in (False, True):
                d_tag = "driven" if drv else "undriven"
                aid = f"ctrl_layout_K4_alt_BA_{gfam}_s{sd}_{d_tag}"
                rec_w = bool(gfam == "G5_binary_icosahedral_2I" and sd == 101)
                specs.append(
                    Phase4AArmSpec(
                        arm_id=aid,
                        cohort="k4_layout_control",
                        carrier_name="K4_alt_BA",
                        group_family=gfam,
                        seed_id=sd,
                        driven=drv,
                        record_witness=rec_w,
                    )
                )

    # 3. Control Set B — Move-Family (`T_none`, `T_sign_only`) & Diagnostic-Blind Transport (`54` arms)
    ctrl_b_pairs = (
        ("G5_binary_icosahedral_2I", 101, False),
        ("G5_binary_icosahedral_2I", 101, True),
        ("G5_binary_icosahedral_2I", 102, False),
        ("G5_binary_icosahedral_2I", 102, True),
        ("G1_cyclic_C5", 101, True),
        ("G3_binary_tetrahedral_2T", 101, True),
    )
    for ctrl_name, pol, t_bank in (
        ("T_none", "R2", "T_none"),
        ("T_sign_only", "R2", "T_sign_only"),
        ("blind_transport", "diagnostic_blind_transport", "T_full"),
    ):
        for car in ("Butterfly_5V", "K4_4V", "K4_alt_BA"):
            for gfam, sd, drv in ctrl_b_pairs:
                d_tag = "driven" if drv else "undriven"
                aid = f"ctrl_{ctrl_name}_{car}_{gfam}_s{sd}_{d_tag}"
                rec_w = bool(ctrl_name == "blind_transport" and gfam == "G5_binary_icosahedral_2I" and sd == 101 and drv)
                specs.append(
                    Phase4AArmSpec(
                        arm_id=aid,
                        cohort="move_and_blind_control",
                        carrier_name=car,
                        group_family=gfam,
                        seed_id=sd,
                        driven=drv,
                        policy=pol,
                        transport_bank=t_bank,
                        record_witness=rec_w,
                    )
                )

    # 4. Control Set C — Memory (`fixed_g04`, `ema_g04`), `R1` Endpoint Sum, & `M_coarse` Locking on `2I` (`36` arms)
    for sub_tag, pol, mbank, gam, eta, mtag in (
        ("mem_fixed_g04", "R2", "M_fine", 0.4, 0.0, "fixed_aligned"),
        ("mem_ema_g04", "R2", "M_fine", 0.4, 0.25, "adaptive_ema"),
        ("policy_R1_sum", "R1", "M_fine", 0.0, 0.0, "none"),
        ("mode_M_coarse", "R2", "M_coarse", 0.0, 0.0, "none"),
    ):
        for car in ("Butterfly_5V", "K4_4V", "K4_alt_BA"):
            for sd in (101, 102, 103):
                aid = f"ctrl_{sub_tag}_{car}_2I_s{sd}_driven"
                specs.append(
                    Phase4AArmSpec(
                        arm_id=aid,
                        cohort="memory_policy_mode_control",
                        carrier_name=car,
                        group_family="G5_binary_icosahedral_2I",
                        seed_id=sd,
                        driven=True,
                        policy=pol,
                        mode_bank=mbank,
                        memory_gamma=gam,
                        memory_eta=eta,
                        memory_tag=mtag,
                        record_witness=bool(sd == 101 and sub_tag == "policy_R1_sum"),
                    )
                )

    # 5. Control Set D — Mode-Prerelaxed / Strain-Equipartitioned Starting Control (`20` arms)
    for car in ("Butterfly_5V", "K4_alt_BA"):
        for gfam in (
            "G1_cyclic_C5",
            "G3_binary_tetrahedral_2T",
            "G4_binary_octahedral_2O",
            "G5_binary_icosahedral_2I",
            "G6_generic_quaternionic",
        ):
            for drv in (False, True):
                d_tag = "driven" if drv else "undriven"
                aid = f"ctrl_prerelax_{car}_{gfam}_s101_{d_tag}"
                rec_w = bool(car == "Butterfly_5V" and gfam == "G5_binary_icosahedral_2I")
                specs.append(
                    Phase4AArmSpec(
                        arm_id=aid,
                        cohort="mode_prerelaxed_control",
                        carrier_name=car,
                        group_family=gfam,
                        seed_id=101,
                        driven=drv,
                        prerelax_sweeps=24,
                        record_witness=rec_w,
                    )
                )

    return specs


def run_all_phase4a_arms_with_checkpoints(
    package_root: Path,
    resume: bool = True,
) -> dict[str, Any]:
    ckpt_dir = package_root / "checkpoints"
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    results_dir = package_root / "results"
    results_dir.mkdir(parents=True, exist_ok=True)

    specs = build_all_phase4a_arm_specs()
    arm_results: list[dict[str, Any]] = []
    witness_traces: list[dict[str, Any]] = []
    resumed_count = 0
    executed_count = 0

    for spec in specs:
        c_path = ckpt_dir / f"{spec.arm_id}.json"
        if resume and c_path.is_file():
            saved = json.loads(c_path.read_text(encoding="utf-8"))
            arm_results.append(saved["result"])
            if saved.get("witness") is not None:
                witness_traces.append(saved["witness"])
            resumed_count += 1
        else:
            res, wit = execute_phase4a_arm(spec)
            c_path.write_text(json.dumps({"result": res, "witness": wit}, indent=2), encoding="utf-8")
            arm_results.append(res)
            if wit is not None:
                witness_traces.append(wit)
            executed_count += 1

    # Save replayable witness traces to compressed `.jsonl.gz` with deterministic `mtime=0`
    # so `--resume` and `pytest` runs produce byte-identical SHA-256 hashes!
    wit_gz = results_dir / "phase4a_witness_traces.jsonl.gz"
    raw_lines = "".join(json.dumps(wt, separators=(",", ":")) + "\n" for wt in witness_traces).encode("utf-8")
    with wit_gz.open("wb") as raw_f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=0) as gz:
            gz.write(raw_lines)

    # Compute paired R2 vs diagnostic-blind trajectory first-divergence table
    by_id = {r["arm_id"]: r for r in arm_results}
    paired_blind_comparisons: list[dict[str, Any]] = []
    for r in arm_results:
        sp = r["spec"]
        if sp["cohort"] == "move_and_blind_control" and sp["policy"] == "diagnostic_blind_transport":
            d_tag = "driven" if sp["driven"] else "undriven"
            if sp["carrier_name"] == "K4_alt_BA":
                r2_id = f"ctrl_layout_K4_alt_BA_{sp['group_family']}_s{sp['seed_id']}_{d_tag}"
            else:
                r2_id = f"prim_{sp['carrier_name']}_{sp['group_family']}_s{sp['seed_id']}_{d_tag}"
            r2_arm = by_id.get(r2_id)
            if r2_arm is None:
                continue
            paired_blind_comparisons.append(
                {
                    "carrier": sp["carrier_name"],
                    "group_family": sp["group_family"],
                    "seed_id": sp["seed_id"],
                    "driven": sp["driven"],
                    "r2_retained_ordinary": r2_arm["retained_initial_ordinary_group"],
                    "r2_final_ordinary_order": r2_arm["final_group"]["ordinary_order"],
                    "r2_accepted_wedge_syncs": r2_arm["opportunity_and_decision_counts"]["transport_accepted_noncentral_wedge_syncs"],
                    "r2_rejected_breaking": r2_arm["opportunity_and_decision_counts"]["group_breaking_rejected_by_score"],
                    "blind_retained_ordinary": r["retained_initial_ordinary_group"],
                    "blind_final_ordinary_order": r["final_group"]["ordinary_order"],
                    "blind_accepted_wedge_syncs": r["opportunity_and_decision_counts"]["transport_accepted_noncentral_wedge_syncs"],
                    "first_same_state_divergence": r2_arm["first_same_state_r2_vs_blind_divergence"],
                }
            )

    summary = summarize_phase4a_results(arm_results, paired_blind_comparisons)
    summary["checkpoint_execution"] = {
        "total_arms": len(specs),
        "executed_this_run": executed_count,
        "loaded_from_checkpoints": resumed_count,
        "witness_traces_recorded": len(witness_traces),
    }
    return {
        "summary": summary,
        "arms": arm_results,
        "witness_traces": witness_traces,
    }


def summarize_phase4a_results(
    arm_results: list[dict[str, Any]],
    paired_blind_comparisons: list[dict[str, Any]],
) -> dict[str, Any]:
    prim = [r for r in arm_results if r["spec"]["cohort"] == "primary_grid"]

    # 1. Primary grid by (carrier, group_family, driven)
    by_carrier_group: dict[str, Any] = {}
    for car in ("Butterfly_5V", "K4_4V"):
        for gfam in SEEDED_GROUP_FAMILIES:
            sub = [r for r in prim if r["spec"]["carrier_name"] == car and r["spec"]["group_family"] == gfam]
            und = [r for r in sub if not r["spec"]["driven"]]
            drv = [r for r in sub if r["spec"]["driven"]]
            key = f"{car}|{gfam}"
            by_carrier_group[key] = {
                "n_arms": len(sub),
                "generator_half_angles_deg": sub[0]["carrier_meta"]["generator_half_angles_deg"],
                "mean_initial_internal_mismatch": round(
                    float(np.mean([r["carrier_meta"]["initial_internal_mismatch_mean"] for r in sub])), 6
                ),
                "undriven_retained_ordinary_count": sum(1 for r in und if r["retained_initial_ordinary_group"]),
                "driven_retained_ordinary_count": sum(1 for r in drv if r["retained_initial_ordinary_group"]),
                "undriven_retained_enlarged_count": sum(1 for r in und if r["retained_initial_enlarged_group"]),
                "driven_retained_enlarged_count": sum(1 for r in drv if r["retained_initial_enlarged_group"]),
                "final_ordinary_orders_undriven": [r["final_group"]["ordinary_order"] for r in und],
                "final_ordinary_orders_driven": [r["final_group"]["ordinary_order"] for r in drv],
                "accepted_noncentral_wedge_syncs_total": sum(
                    r["opportunity_and_decision_counts"]["transport_accepted_noncentral_wedge_syncs"] for r in sub
                ),
                "accepted_sign_flips_total": sum(
                    r["opportunity_and_decision_counts"]["transport_accepted_sign_flips"] for r in sub
                ),
                "breaking_offered_total": sum(
                    r["opportunity_and_decision_counts"]["group_breaking_offered"] for r in sub
                ),
                "breaking_rejected_by_score_total": sum(
                    r["opportunity_and_decision_counts"]["group_breaking_rejected_by_score"] for r in sub
                ),
                "survival_mechanisms": [r["survival_mechanism"] for r in sub],
            }

    # 2. All 2I arms across primary + controls, broken down by survival mechanism & carrier
    all_2i = [r for r in arm_results if r["spec"]["group_family"] == "G5_binary_icosahedral_2I"]
    mech_counts_2i: dict[str, int] = {}
    surviving_2i_with_noncentral_and_drive: list[dict[str, Any]] = []
    for r in all_2i:
        m = r["survival_mechanism"]
        mech_counts_2i[m] = mech_counts_2i.get(m, 0) + 1
        cnt = r["opportunity_and_decision_counts"]
        if (
            r["retained_initial_ordinary_group"]
            and r["spec"]["policy"] in ("R2", "R1")
            and r["spec"]["driven"]
            and cnt["transport_accepted_noncentral_wedge_syncs"] >= 1
        ):
            surviving_2i_with_noncentral_and_drive.append(
                {
                    "arm_id": r["arm_id"],
                    "carrier": r["spec"]["carrier_name"],
                    "seed_id": r["spec"]["seed_id"],
                    "policy": r["spec"]["policy"],
                    "memory_tag": r["spec"]["memory_tag"],
                    "accepted_noncentral_wedge_syncs": cnt["transport_accepted_noncentral_wedge_syncs"],
                    "accepted_sign_flips": cnt["transport_accepted_sign_flips"],
                    "accepted_mode_moves": cnt["mode_accepted"],
                    "breaking_rejected_by_score": cnt["group_breaking_rejected_by_score"],
                    "survival_mechanism": m,
                    "final_internal_mismatch": r["drive_and_recovery_summary"]["final_sw12_internal_mismatch"],
                }
            )

    # 3. K4_4V (`g3=AB`) vs `K4_alt_BA` (`g3=BA`) matched layout comparison
    layout_comp: dict[str, Any] = {}
    for gfam in ("G2_dicyclic_2D5", "G3_binary_tetrahedral_2T", "G4_binary_octahedral_2O", "G5_binary_icosahedral_2I"):
        ab_sub = [r for r in prim if r["spec"]["carrier_name"] == "K4_4V" and r["spec"]["group_family"] == gfam]
        ba_sub = [
            r for r in arm_results
            if r["spec"]["cohort"] == "k4_layout_control" and r["spec"]["group_family"] == gfam
        ]
        layout_comp[gfam] = {
            "K4_noncomm_AB_retained_count_of_6": sum(1 for r in ab_sub if r["retained_initial_ordinary_group"]),
            "K4_alt_BA_retained_count_of_6": sum(1 for r in ba_sub if r["retained_initial_ordinary_group"]),
            "K4_noncomm_AB_final_orders": [r["final_group"]["ordinary_order"] for r in ab_sub],
            "K4_alt_BA_final_orders": [r["final_group"]["ordinary_order"] for r in ba_sub],
            "K4_noncomm_AB_noncentral_accepts": sum(
                r["opportunity_and_decision_counts"]["transport_accepted_noncentral_wedge_syncs"] for r in ab_sub
            ),
            "K4_alt_BA_noncentral_accepts": sum(
                r["opportunity_and_decision_counts"]["transport_accepted_noncentral_wedge_syncs"] for r in ba_sub
            ),
        }

    # 4. Control cohorts summary (`move_and_blind_control`, `memory_policy_mode_control`, & `mode_prerelaxed_control`)
    ctrl_cohorts: dict[str, Any] = {}
    prerelax_comp: list[dict[str, Any]] = []
    for r in arm_results:
        sp = r["spec"]
        if sp["cohort"] in ("move_and_blind_control", "memory_policy_mode_control", "mode_prerelaxed_control"):
            tag = f"{sp['cohort']}|{sp['carrier_name']}|{sp['policy']}|{sp['transport_bank']}|{sp['mode_bank']}|{sp['memory_tag']}"
            b = ctrl_cohorts.setdefault(
                tag,
                {
                    "n_arms": 0,
                    "retained_ordinary_count": 0,
                    "accepted_noncentral_syncs": 0,
                    "accepted_sign_flips": 0,
                    "breaking_rejected_by_score": 0,
                },
            )
            b["n_arms"] += 1
            if r["retained_initial_ordinary_group"]:
                b["retained_ordinary_count"] += 1
            b["accepted_noncentral_syncs"] += r["opportunity_and_decision_counts"]["transport_accepted_noncentral_wedge_syncs"]
            b["accepted_sign_flips"] += r["opportunity_and_decision_counts"]["transport_accepted_sign_flips"]
            b["breaking_rejected_by_score"] += r["opportunity_and_decision_counts"]["group_breaking_rejected_by_score"]
        if sp["cohort"] == "mode_prerelaxed_control":
            cnt = r["opportunity_and_decision_counts"]
            prerelax_comp.append(
                {
                    "arm_id": r["arm_id"],
                    "carrier": sp["carrier_name"],
                    "group_family": sp["group_family"],
                    "driven": sp["driven"],
                    "initial_internal_mismatch": r["carrier_meta"]["initial_internal_mismatch_mean"],
                    "retained_ordinary": r["retained_initial_ordinary_group"],
                    "final_ordinary_order": r["final_group"]["ordinary_order"],
                    "accepted_noncentral_syncs": cnt["transport_accepted_noncentral_wedge_syncs"],
                    "breaking_offered": cnt["group_breaking_offered"],
                    "breaking_rejected_by_score": cnt["group_breaking_rejected_by_score"],
                    "survival_mechanism": r["survival_mechanism"],
                }
            )

    return {
        "n_total_arms": len(arm_results),
        "n_primary_grid_arms": len(prim),
        "primary_by_carrier_and_group": by_carrier_group,
        "k4_same_subgroup_different_layout_comparison": layout_comp,
        "all_2I_survival_mechanism_counts": mech_counts_2i,
        "surviving_2I_with_noncentral_edits_and_drive": surviving_2i_with_noncentral_and_drive,
        "paired_r2_vs_diagnostic_blind_comparisons": paired_blind_comparisons,
        "mode_prerelaxed_comparison": prerelax_comp,
        "control_cohort_summaries": ctrl_cohorts,
    }
