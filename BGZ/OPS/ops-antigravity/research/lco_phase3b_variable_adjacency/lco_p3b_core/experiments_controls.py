"""
Phase 3B Policy Continuations, Coarse-Bank Locking Controls, Connected Two-Write D1
Decomposition Arm, Independent Capacity/Gamma/Anchor Sweep, and Threshold/Persistence/
Rebirth/Schedule Sensitivity Brackets (`lco_p3b_core/experiments_controls.py`).
"""

from __future__ import annotations

import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .experiments_main import (
    build_initial_condition,
    run_paired_formation_and_four_branch_retention,
)
from .operators import MacroCycleConfig, run_macro_cycle
from .postrun_taxonomy import check_finer_or_two_write_unlocking


def _extract_compact_arm_metrics(run_res: dict[str, Any]) -> dict[str, Any]:
    s1 = run_res["stage1_formation"]
    ft = s1["funnel_totals"]
    ld = run_res["stage2_branches"]["Live_Driven"]
    fp = run_res["stage2_branches"]["Frozen_PostForm_Driven"]
    tf = run_res["stage2_branches"]["Twin_InitFixed_Driven"]

    fin_ld = ld["final_recovery_p12"]
    fin_fp = fp["final_recovery_p12"]
    fin_tf = tf["final_recovery_p12"]
    s2_ft = ld["stage2_funnel_totals"]

    return {
        "run_id": run_res["run_id"],
        "post_form_edges": s1["post_formation_edges"],
        "stage1_births": ft.get("births_committed", 0),
        "stage1_elims": ft.get("eliminations_committed", 0),
        "stage1_r1_r2_divergences": ft.get("refinement_r1_r2_divergences", 0),
        "stage2_r1_r2_divergences": s2_ft.get("refinement_r1_r2_divergences", 0),
        "total_r1_r2_divergences": ft.get("refinement_r1_r2_divergences", 0) + s2_ft.get("refinement_r1_r2_divergences", 0),
        "stage1_two_write_accepts": ft.get("two_write_accepts", 0),
        "stage1_two_write_d1_irreducible": ft.get("two_write_d1_irreducible_accepts", 0),
        "stage2_two_write_accepts": s2_ft.get("two_write_accepts", 0),
        "stage2_two_write_d1_irreducible": s2_ft.get("two_write_d1_irreducible_accepts", 0),
        "coherence_degree_r_post_form": s1["coherence_degree_var"]["pearson_r_degree_vs_coherence"],
        "birth_candidates_exhausted_post_form": s1["candidate_exhaustion"]["birth_candidates_exhausted"],
        "live_driven_edge_retention_p12": fin_ld["registered_edge_retention"],
        "live_driven_loss_penalized_mismatch_p12": fin_ld["loss_penalized_registered_mismatch"],
        "live_driven_live_mismatch_p12": fin_ld["live_mean_mismatch"],
        "live_driven_gram_rms_p12": fin_ld["transported_gram_rms_on_lcc"],
        "live_driven_dissolved": fin_ld["dissolved"],
        "live_driven_taxonomy": fin_ld["survivor_taxonomy"]["taxonomy_class"],
        "frozen_postform_loss_penalized_mismatch_p12": fin_fp["loss_penalized_registered_mismatch"],
        "twin_initfixed_loss_penalized_mismatch_p12": fin_tf["loss_penalized_registered_mismatch"],
        "finer_moves_available_at_end": ld["finer_moves_available_at_end"],
    }


def _aggregate_metric_list(items: list[dict[str, Any]]) -> dict[str, Any]:
    n = len(items)
    grams = [x["live_driven_gram_rms_p12"] for x in items if x["live_driven_gram_rms_p12"] is not None]
    live_ells = [x["live_driven_live_mismatch_p12"] for x in items if x["live_driven_live_mismatch_p12"] is not None]
    locked_coarse = sum(
        1
        for x in items
        if x["finer_moves_available_at_end"]["admissible_in_B_coarse"] == 0
        and x["finer_moves_available_at_end"]["admissible_in_B_default"] > 0
    )
    return {
        "n_runs": n,
        "dissolved_count": sum(1 for x in items if x["live_driven_dissolved"]),
        "mean_post_form_edges": round(float(np.mean([x["post_form_edges"] for x in items])), 4),
        "mean_stage1_births": round(float(np.mean([x["stage1_births"] for x in items])), 4),
        "mean_stage1_elims": round(float(np.mean([x["stage1_elims"] for x in items])), 4),
        "total_r1_r2_divergences": int(sum(x["total_r1_r2_divergences"] for x in items)),
        "total_two_write_accepts": int(sum(x["stage1_two_write_accepts"] + x["stage2_two_write_accepts"] for x in items)),
        "total_two_write_d1_irreducible": int(
            sum(x["stage1_two_write_d1_irreducible"] + x["stage2_two_write_d1_irreducible"] for x in items)
        ),
        "mean_coherence_degree_r": round(float(np.mean([x["coherence_degree_r_post_form"] for x in items])), 6),
        "exhausted_fraction": round(float(np.mean([1.0 if x["birth_candidates_exhausted_post_form"] else 0.0 for x in items])), 4),
        "mean_edge_retention_p12": round(float(np.mean([x["live_driven_edge_retention_p12"] for x in items])), 6),
        "mean_loss_penalized_mismatch_p12": round(float(np.mean([x["live_driven_loss_penalized_mismatch_p12"] for x in items])), 6),
        "mean_live_mismatch_p12": (round(float(np.mean(live_ells)), 6) if live_ells else None),
        "mean_gram_rms_p12": (round(float(np.mean(grams)), 6) if grams else None),
        "mean_frozen_postform_mismatch_p12": round(
            float(np.mean([x["frozen_postform_loss_penalized_mismatch_p12"] for x in items])), 6
        ),
        "mean_twin_initfixed_mismatch_p12": round(
            float(np.mean([x["twin_initfixed_loss_penalized_mismatch_p12"] for x in items])), 6
        ),
        "coarse_locked_with_finer_available_count": locked_coarse,
    }


def run_policy_and_bank_arms() -> dict[str, Any]:
    """
    Decision 1 & Decision 2 Controls across 12 representative matched conditions
    (`sparse_start` & `dense_start` x `tight_modes` & `loose_modes` x `none`,
    `fixed_aligned`, `adaptive_ema`, seed `101`):
      - `R2_B_default` (baseline)
      - `R1_continuation` (matched continuation under sum-of-participants `R1`)
      - `R2_plus_BirthR2Gate` (`birth_requires_r2_descent=True`)
      - `B_coarse_locking_control` (`NEIGHBOR_MIX` `alphas = (0.5, 1.0)` only)
      - `B_two_write_d1_arm` (`B_default` + connected two-write moves with sequential
        `A -> B` and `B -> A` + EMA `D1` irreducibility tests)
    """
    arm_configs = {
        "R2_B_default": MacroCycleConfig(bank_name="B_default", refinement_policy="R2", birth_requires_r2_descent=False),
        "R1_continuation": MacroCycleConfig(bank_name="B_default", refinement_policy="R1", birth_requires_r2_descent=False),
        "R2_plus_BirthR2Gate": MacroCycleConfig(bank_name="B_default", refinement_policy="R2", birth_requires_r2_descent=True),
        "B_coarse_locking_control": MacroCycleConfig(bank_name="B_coarse", refinement_policy="R2", birth_requires_r2_descent=False),
        "B_two_write_d1_arm": MacroCycleConfig(bank_name="B_two_write", refinement_policy="R2", birth_requires_r2_descent=False),
        "R1_two_write_continuation": MacroCycleConfig(bank_name="B_two_write", refinement_policy="R1", birth_requires_r2_descent=False),
    }

    per_arm_runs: dict[str, list[dict[str, Any]]] = {k: [] for k in arm_configs}
    resting_coarse_checks: list[dict[str, Any]] = []

    for dens in ("sparse_start", "dense_start"):
        for mprep in ("tight_modes", "loose_modes"):
            for mem_r in ("none", "fixed_aligned", "adaptive_ema"):
                st0, meta0 = build_initial_condition(
                    density_class=dens,
                    rewired_twin=False,
                    mode_prep=mprep,
                    memory_regime=mem_r,
                    cap_regime="moderate_cap",
                    seed=101,
                )
                for arm_name, cfg in arm_configs.items():
                    res = run_paired_formation_and_four_branch_retention(
                        initial_state=st0,
                        init_meta=meta0,
                        base_cfg=cfg,
                        t_form=10,
                        record_ledger=False,
                        run_id_prefix=f"arm_{arm_name}_{dens}_{mprep}_{mem_r}",
                    )
                    per_arm_runs[arm_name].append(_extract_compact_arm_metrics(res))

                # Relax initial state under fixed-topology B_coarse to exact coarse rest (`0` coarse moves left)
                st_lock = st0.clone()
                rng_lock = np.random.default_rng(91000)
                cfg_lock = MacroCycleConfig(
                    enable_topology_changes=False,
                    bank_name="B_coarse",
                    refinement_policy="R2",
                    memory_eta=float(meta0["memory_eta"]),
                )
                passes = 0
                for cyc_l in range(40):
                    c_l = run_macro_cycle(st_lock, rng_lock, cyc_l, cfg_lock)
                    passes = cyc_l + 1
                    if c_l["refinement_accepts"] == 0:
                        break
                rem_unlock = check_finer_or_two_write_unlocking(st_lock, policy="R2")
                resting_coarse_checks.append(
                    {
                        "condition": f"{dens}_{mprep}_{mem_r}",
                        "passes_to_coarse_rest": passes,
                        "admissible_in_B_coarse": rem_unlock["admissible_in_B_coarse"],
                        "admissible_in_B_default": rem_unlock["admissible_in_B_default"],
                        "admissible_connected_two_writes": rem_unlock["admissible_connected_two_writes"],
                        "coarse_locked_but_unlocked_by_fine": bool(
                            rem_unlock["admissible_in_B_coarse"] == 0 and rem_unlock["admissible_in_B_default"] > 0
                        ),
                    }
                )

    # Compare R1 vs R2 directly on divergent two-write & single-transport continuations!
    r2_tw_list = per_arm_runs["B_two_write_d1_arm"]
    r1_tw_list = per_arm_runs["R1_two_write_continuation"]
    divergent_pairs = []
    for r2_m, r1_m in zip(r2_tw_list, r1_tw_list):
        if r2_m["total_r1_r2_divergences"] > 0 or r1_m["total_r1_r2_divergences"] > 0:
            divergent_pairs.append(
                {
                    "condition": r2_m["run_id"].replace("arm_B_two_write_d1_arm_", ""),
                    "r2_divergences_seen": r2_m["total_r1_r2_divergences"],
                    "r1_divergences_seen": r1_m["total_r1_r2_divergences"],
                    "r2_post_form_edges": r2_m["post_form_edges"],
                    "r1_post_form_edges": r1_m["post_form_edges"],
                    "r2_two_write_accepts": r2_m["stage1_two_write_accepts"] + r2_m["stage2_two_write_accepts"],
                    "r1_two_write_accepts": r1_m["stage1_two_write_accepts"] + r1_m["stage2_two_write_accepts"],
                    "r2_d1_irreducible": r2_m["stage1_two_write_d1_irreducible"] + r2_m["stage2_two_write_d1_irreducible"],
                    "r1_d1_irreducible": r1_m["stage1_two_write_d1_irreducible"] + r1_m["stage2_two_write_d1_irreducible"],
                    "r2_loss_penalized_mismatch_p12": r2_m["live_driven_loss_penalized_mismatch_p12"],
                    "r1_loss_penalized_mismatch_p12": r1_m["live_driven_loss_penalized_mismatch_p12"],
                    "r2_gram_rms_p12": r2_m["live_driven_gram_rms_p12"],
                    "r1_gram_rms_p12": r1_m["live_driven_gram_rms_p12"],
                }
            )

    return {
        "arm_summaries": {k: _aggregate_metric_list(v) for k, v in per_arm_runs.items()},
        "r1_vs_r2_divergent_continuations": divergent_pairs,
        "resting_coarse_locking_verification": {
            "n_conditions": len(resting_coarse_checks),
            "coarse_locked_but_unlocked_by_fine_count": sum(
                1 for x in resting_coarse_checks if x["coarse_locked_but_unlocked_by_fine"]
            ),
            "details": resting_coarse_checks,
        },
        "per_arm_runs": per_arm_runs,
    }


def run_capacity_gamma_anchor_sweep() -> dict[str, Any]:
    """
    Decision 4 Sweep: Independent slot capacity (`tight_cap`, `moderate_cap`, `ample_cap`,
    `heterogeneous_independent`) x anchor orientation (`fixed_aligned`,
    `fixed_independent_random`, `adaptive_ema`) x `gamma in {0.0, 0.4, 0.8}` on
    `sparse_start`, `loose_modes`, seeds `101, 102`.
    """
    base_cfg = MacroCycleConfig(bank_name="B_default", refinement_policy="R2")

    by_capacity: dict[str, list[dict[str, Any]]] = {}
    for cap_r in ("tight_cap", "moderate_cap", "ample_cap", "heterogeneous_independent"):
        items = []
        for mem_r in ("none", "fixed_aligned", "fixed_independent_random", "adaptive_ema"):
            for sd in (101, 102):
                st0, meta0 = build_initial_condition(
                    density_class="sparse_start",
                    rewired_twin=False,
                    mode_prep="loose_modes",
                    memory_regime=mem_r,
                    cap_regime=cap_r,
                    seed=sd,
                )
                res = run_paired_formation_and_four_branch_retention(
                    st0, meta0, base_cfg, t_form=10, run_id_prefix=f"cap_{cap_r}_{mem_r}_s{sd}"
                )
                items.append(_extract_compact_arm_metrics(res))
        by_capacity[cap_r] = items

    by_gamma_and_anchor: dict[str, list[dict[str, Any]]] = {}
    for mem_r in ("fixed_aligned", "fixed_independent_random", "adaptive_ema"):
        for g_val in (0.0, 0.4, 0.8):
            key = f"{mem_r}|gamma={g_val:.1f}"
            items = []
            for sd in (101, 102):
                st0, meta0 = build_initial_condition(
                    density_class="sparse_start",
                    rewired_twin=False,
                    mode_prep="loose_modes",
                    memory_regime=mem_r,
                    cap_regime="moderate_cap",
                    seed=sd,
                    gamma_override=g_val,
                )
                res = run_paired_formation_and_four_branch_retention(
                    st0, meta0, base_cfg, t_form=10, run_id_prefix=f"gam_{mem_r}_{g_val:.1f}_s{sd}"
                )
                items.append(_extract_compact_arm_metrics(res))
            by_gamma_and_anchor[key] = items

    return {
        "by_capacity_regime": {k: _aggregate_metric_list(v) for k, v in by_capacity.items()},
        "by_anchor_and_gamma": {k: _aggregate_metric_list(v) for k, v in by_gamma_and_anchor.items()},
    }


def run_threshold_persistence_rebirth_and_order_sensitivity() -> dict[str, Any]:
    """
    Decision 3 Sensitivity Bracket across matched (`sparse_start` & `dense_start`,
    `loose_modes`, `adaptive_ema`, seeds `101, 102` -> 4 matched seeds per bracket point):
      - `theta_birth in {0.15, 0.25, 0.40}`
      - `theta_elim in {0.55, 0.75, 1.00}`
      - `k_persist in {1, 2, 3}`
      - `forbid_rebirth in {True, False}`
      - `reverse_opportunity_order in {False, True}`
    """
    specs: list[tuple[str, MacroCycleConfig]] = [
        ("theta_birth=0.15", MacroCycleConfig(theta_birth=0.15, theta_elim=0.75, k_persist=2)),
        ("theta_birth=0.25_baseline", MacroCycleConfig(theta_birth=0.25, theta_elim=0.75, k_persist=2)),
        ("theta_birth=0.40", MacroCycleConfig(theta_birth=0.40, theta_elim=0.75, k_persist=2)),
        ("theta_elim=0.55", MacroCycleConfig(theta_birth=0.25, theta_elim=0.55, k_persist=2)),
        ("theta_elim=0.75_baseline", MacroCycleConfig(theta_birth=0.25, theta_elim=0.75, k_persist=2)),
        ("theta_elim=1.00", MacroCycleConfig(theta_birth=0.25, theta_elim=1.00, k_persist=2)),
        ("k_persist=1", MacroCycleConfig(theta_birth=0.25, theta_elim=0.75, k_persist=1)),
        ("k_persist=2_baseline", MacroCycleConfig(theta_birth=0.25, theta_elim=0.75, k_persist=2)),
        ("k_persist=3", MacroCycleConfig(theta_birth=0.25, theta_elim=0.75, k_persist=3)),
        ("forbid_rebirth=True_baseline", MacroCycleConfig(forbid_rebirth=True)),
        ("forbid_rebirth=False_allow", MacroCycleConfig(forbid_rebirth=False)),
        ("schedule_order=forward_baseline", MacroCycleConfig(reverse_opportunity_order=False)),
        ("schedule_order=reversed", MacroCycleConfig(reverse_opportunity_order=True)),
    ]

    bracket_summaries: dict[str, Any] = {}
    for label, cfg in specs:
        items: list[dict[str, Any]] = []
        for dens in ("sparse_start", "dense_start"):
            for sd in (101, 102):
                st0, meta0 = build_initial_condition(
                    density_class=dens,
                    rewired_twin=False,
                    mode_prep="loose_modes",
                    memory_regime="adaptive_ema",
                    cap_regime="moderate_cap",
                    seed=sd,
                )
                res = run_paired_formation_and_four_branch_retention(
                    st0, meta0, cfg, t_form=10, run_id_prefix=f"sens_{label}_{dens}_s{sd}"
                )
                items.append(_extract_compact_arm_metrics(res))
        bracket_summaries[label] = _aggregate_metric_list(items)

    items_stress: list[dict[str, Any]] = []
    stress_cfg = MacroCycleConfig(theta_birth=0.05, theta_elim=0.18, k_persist=1, forbid_rebirth=True)
    for dens in ("sparse_start", "dense_start"):
        for sd in (101, 102):
            st_s, meta_s = build_initial_condition(
                density_class=dens,
                rewired_twin=False,
                mode_prep="loose_modes",
                memory_regime="fixed_independent_random",
                cap_regime="tight_cap",
                seed=sd,
                gamma_override=0.90,
            )
            res_s = run_paired_formation_and_four_branch_retention(
                st_s, meta_s, stress_cfg, t_form=10, run_id_prefix=f"sens_attrition_stress_{dens}_s{sd}"
            )
            items_stress.append(_extract_compact_arm_metrics(res_s))
    bracket_summaries["attrition_dissolution_stress"] = _aggregate_metric_list(items_stress)

    return {"sensitivity_brackets": bracket_summaries}


def run_all_controls_and_sensitivity_arms() -> dict[str, Any]:
    return {
        "policy_and_bank_arms": run_policy_and_bank_arms(),
        "capacity_gamma_anchor_sweep": run_capacity_gamma_anchor_sweep(),
        "threshold_persistence_rebirth_order": run_threshold_persistence_rebirth_and_order_sensitivity(),
    }
