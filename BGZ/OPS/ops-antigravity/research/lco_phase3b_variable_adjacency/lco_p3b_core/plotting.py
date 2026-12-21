"""
Publication-grade diagnostic visualizations for LCO Phase 3B (`lco_p3b_core/plotting.py`).
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.dont_write_bytecode = True
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def generate_all_phase3b_figures(
    preflight_res: dict[str, Any],
    main_res: dict[str, Any],
    controls_res: dict[str, Any],
    figures_dir: Path,
) -> list[str]:
    figures_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "legend.fontsize": 8.5,
            "figure.dpi": 160,
        }
    )
    created: list[str] = []

    # -------------------------------------------------------------------------
    # Figure 1: Non-Flat Multipath Wedge Preflight & Stage-I Encounter Funnel
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))
    wc = preflight_res["wedge_covariance_and_nonflat_multipath"]
    ax = axes[0]
    bars = ax.bar(
        ["Mediator v1\n(Flat Path)", "Mediator v2\n(90-deg Holonomy Path)"],
        [wc["path1_prospective_mismatch"], wc["path2_prospective_mismatch"]],
        color=["#2b7bba", "#c94a38"],
        width=0.52,
    )
    ax.axhline(0.25, color="#222222", linestyle="--", linewidth=1.3, label=r"Birth threshold $\theta_{\mathrm{birth}} = 0.25$")
    for b in bars:
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2.0, h + 0.025, f"{h:.4f}", ha="center", va="bottom", fontsize=8.5)
    ax.set_ylim(0.0, 0.92)
    ax.set_ylabel(r"Prospective composed mismatch $\ell_{\mathrm{prosp}}(u, w)$")
    ax.set_title("A. Non-Flat Multipath Wedge Selection (O(3) Drift < 1e-15)")
    ax.legend(loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    ax2 = axes[1]
    stages = ["Draws", "2-Hop\nWalks", "Open\nWedges", "Cap+Ledger\nEligible", "Pass\nThreshold", "Accepted\nBirths"]
    runs = main_res["runs"]
    groups = [
        ("Sparse + Tight", lambda r: r["init_meta"]["density_class"] == "sparse_start" and r["init_meta"]["mode_prep"] == "tight_modes", "#1f77b4"),
        ("Sparse + Loose", lambda r: r["init_meta"]["density_class"] == "sparse_start" and r["init_meta"]["mode_prep"] == "loose_modes", "#ff7f0e"),
        ("Dense + Tight", lambda r: r["init_meta"]["density_class"] == "dense_start" and r["init_meta"]["mode_prep"] == "tight_modes", "#2ca02c"),
        ("Dense + Loose", lambda r: r["init_meta"]["density_class"] == "dense_start" and r["init_meta"]["mode_prep"] == "loose_modes", "#d62728"),
    ]
    x = np.arange(len(stages))
    w_bar = 0.19
    for idx_g, (lbl, pred, col) in enumerate(groups):
        sub = [r["stage1_formation"]["funnel_totals"] for r in runs if pred(r)]
        vals = [
            float(np.mean([s.get("encounter_draws", 0) for s in sub])),
            float(np.mean([s.get("two_hop_walks_valid", 0) for s in sub])),
            float(np.mean([s.get("open_wedges_found", 0) for s in sub])),
            float(np.mean([s.get("capacity_and_ledger_eligible", 0) for s in sub])),
            float(np.mean([s.get("prospective_threshold_proposals", 0) for s in sub])),
            float(np.mean([s.get("births_committed", 0) for s in sub])),
        ]
        ax2.bar(x + (idx_g - 1.5) * w_bar, vals, width=w_bar, label=lbl, color=col, alpha=0.88)
    ax2.set_xticks(x)
    ax2.set_xticklabels(stages)
    ax2.set_ylabel("Mean Count per Stage-I Formation Run (10 Cycles)")
    ax2.set_title("B. Stage-I Encounter vs. Eligibility vs. Admission Funnel")
    ax2.legend(loc="upper right")
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    p1 = figures_dir / "fig1_preflight_and_encounter_funnel.png"
    fig.savefig(p1)
    plt.close(fig)
    created.append(p1.name)

    # -------------------------------------------------------------------------
    # Figure 2: Stage-I Endogenous Formation vs. Fixed-Adjacency Twins
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))
    ax = axes[0]
    t_axis = np.arange(0, 11)
    for lbl, pred, col, ls in [
        ("Sparse Tight (Var)", lambda r: r["init_meta"]["density_class"] == "sparse_start" and r["init_meta"]["mode_prep"] == "tight_modes", "#1f77b4", "-"),
        ("Sparse Loose (Var)", lambda r: r["init_meta"]["density_class"] == "sparse_start" and r["init_meta"]["mode_prep"] == "loose_modes", "#ff7f0e", "-"),
        ("Sparse Twin_InitFixed", lambda r: r["init_meta"]["density_class"] == "sparse_start", "#666666", "--"),
        ("Dense Tight (Var)", lambda r: r["init_meta"]["density_class"] == "dense_start" and r["init_meta"]["mode_prep"] == "tight_modes", "#2ca02c", "-"),
        ("Dense Loose (Var)", lambda r: r["init_meta"]["density_class"] == "dense_start" and r["init_meta"]["mode_prep"] == "loose_modes", "#d62728", "-"),
        ("Dense Twin_InitFixed", lambda r: r["init_meta"]["density_class"] == "dense_start", "#222222", ":"),
    ]:
        if "Twin_InitFixed" in lbl:
            sub_y = [r["stage1_formation"]["initial_edges"] for r in runs if pred(r)]
            mean_trace = np.full(11, float(np.mean(sub_y)))
        else:
            traces = np.asarray([r["stage1_formation"]["edge_count_trace"] for r in runs if pred(r)], dtype=np.float64)
            mean_trace = np.mean(traces, axis=0)
        ax.plot(t_axis, mean_trace, label=lbl, color=col, linestyle=ls, linewidth=2.0)
    ax.set_xlabel("Stage-I Formation Macro-Cycle")
    ax.set_ylabel("Live Internal Edge Count |E(t)|")
    ax.set_title("A. Endogenous Edge Formation & Pruning vs. Fixed Twins")
    ax.legend(loc="best", ncol=2)
    ax.grid(alpha=0.25)

    ax2 = axes[1]
    mem_order = ["none", "fixed_aligned", "fixed_independent_random", "adaptive_ema"]
    mem_labels = ["None\n(g=0)", "Fixed\nAligned", "Fixed\nRandom", "Adaptive\nEMA"]
    xm = np.arange(len(mem_order))
    lam_var = [
        float(np.mean([r["stage1_formation"]["registration_var"]["primary_lambda2"] for r in runs if r["init_meta"]["memory_regime"] == m]))
        for m in mem_order
    ]
    lam_fix = [
        float(np.mean([r["stage1_formation"]["registration_fixed_twin"]["primary_lambda2"] for r in runs if r["init_meta"]["memory_regime"] == m]))
        for m in mem_order
    ]
    ax2.bar(xm - 0.17, lam_var, width=0.34, label="Variable Adjacency (Post-Form)", color="#2b7bba")
    ax2.bar(xm + 0.17, lam_fix, width=0.34, label="Twin_InitFixed (Same Modes/RNG)", color="#999999")
    ax2.set_xticks(xm)
    ax2.set_xticklabels(mem_labels)
    ax2.set_ylabel(r"Mean Algebraic Connectivity $\lambda_2(T_{\mathrm{form}})$")
    ax2.set_title("B. Post-Formation Structural Connectivity by Memory Regime")
    ax2.legend(loc="upper right")
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    p2 = figures_dir / "fig2_formation_vs_fixed_twins.png"
    fig.savefig(p2)
    plt.close(fig)
    created.append(p2.name)

    # -------------------------------------------------------------------------
    # Figure 3: Four-Branch Stage-II Rotational Disturbance & Recovery
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.7))
    ax = axes[0]
    p_axis = np.arange(1, 13)
    branch_styles = [
        ("Live_Driven", "#1f77b4", "-", "o"),
        ("Live_Undriven", "#2ca02c", "--", "s"),
        ("Frozen_PostForm_Driven", "#ff7f0e", "-.", "^"),
        ("Twin_InitFixed_Driven", "#d62728", ":", "d"),
    ]
    for b_name, col, ls, mk in branch_styles:
        mat = np.asarray(
            [
                [pt["loss_penalized_registered_mismatch"] for pt in r["stage2_branches"][b_name]["period_trace"]]
                for r in runs
            ],
            dtype=np.float64,
        )
        ax.plot(p_axis, np.mean(mat, axis=0), label=b_name, color=col, linestyle=ls, marker=mk, markersize=4.5, linewidth=1.9)
    ax.axvspan(1, 4, color="#f4cccc", alpha=0.22, label="Forward Turn (+25 to +100 deg)")
    ax.axvspan(4, 8, color="#fff2cc", alpha=0.25, label="Reverse Turn (75 to 0 deg)")
    ax.set_xlabel("Stage-II Disturbance / Recovery Period (1..12)")
    ax.set_ylabel("Loss-Penalized Registered Mismatch")
    ax.set_title("A. Rotational Disturbance Trajectory (Explicit Lost-Edge Denominator)")
    ax.legend(loc="upper right", fontsize=7.8)
    ax.grid(alpha=0.25)

    ax2 = axes[1]
    b_names = [b[0] for b in branch_styles]
    ov = main_res["aggregate_summary"]["overall_four_branches"]
    xb = np.arange(len(b_names))
    pen_vals = [ov[b]["mean_loss_penalized_mismatch_p12"] for b in b_names]
    gram_vals = [ov[b]["mean_gram_rms_p12"] or 0.0 for b in b_names]
    lam_vals = [ov[b]["mean_lambda2_p12"] for b in b_names]

    ax2.bar(xb - 0.18, pen_vals, width=0.34, label="Loss-Penalized Mismatch (P12)", color="#e07b39")
    ax2.bar(xb + 0.18, gram_vals, width=0.34, label="Internal Gram RMS on LCC (P12)", color="#6a51a3")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(["Live\nDriven", "Live\nUndriven", "Frozen\nPostForm", "Twin\nInitFixed"])
    ax2.set_ylabel("Mismatch / Internal Gram RMS (Period 12)")
    ax2_r = ax2.twinx()
    ax2_r.plot(xb, lam_vals, color="#1f77b4", marker="o", linewidth=2.0, label=r"Mean $\lambda_2$ (Right Axis)")
    ax2_r.set_ylabel(r"Mean Algebraic Connectivity $\lambda_2$ (P12)", color="#1f77b4")
    ax2.set_title("B. Period-12 Mismatch, Gram Distortion & Connectivity")
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.8)
    ax2.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    p3 = figures_dir / "fig3_rotational_retention_four_branches.png"
    fig.savefig(p3)
    plt.close(fig)
    created.append(p3.name)

    # -------------------------------------------------------------------------
    # Figure 4: Policy/Bank Controls, Capacity Sweep, & Threshold Brackets
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7))

    arms = controls_res["policy_and_bank_arms"]["arm_summaries"]
    arm_keys = [
        "R2_B_default",
        "R1_continuation",
        "R2_plus_BirthR2Gate",
        "B_coarse_locking_control",
        "B_two_write_d1_arm",
        "R1_two_write_continuation",
    ]
    arm_lbls = ["R2\nDefault", "R1\nDefault", "R2 +\nBirthR2", "B_coarse\nControl", "R2\n2-Write", "R1\n2-Write"]
    xa = np.arange(len(arm_keys))
    axes[0].bar(xa - 0.17, [arms[k]["mean_loss_penalized_mismatch_p12"] for k in arm_keys], width=0.34, label="Live_Driven Pen. Mismatch", color="#c94a38")
    axes[0].bar(xa + 0.17, [arms[k]["mean_twin_initfixed_mismatch_p12"] for k in arm_keys], width=0.34, label="Twin_InitFixed Mismatch", color="#888888")
    axes[0].set_xticks(xa)
    axes[0].set_xticklabels(arm_lbls, fontsize=8.0)
    axes[0].set_ylabel("Mean Loss-Penalized Mismatch (P12)")
    axes[0].set_title("A. Policy & Proposal-Bank Controls")
    axes[0].legend(loc="upper right", fontsize=7.8)
    axes[0].grid(axis="y", alpha=0.25)

    caps = controls_res["capacity_gamma_anchor_sweep"]["by_capacity_regime"]
    cap_keys = ["tight_cap", "moderate_cap", "ample_cap", "heterogeneous_independent"]
    cap_lbls = ["Tight\nCap", "Moderate\n(Default)", "Ample\nCap", "Heterog.\nIndep."]
    xc = np.arange(len(cap_keys))
    axes[1].bar(xc - 0.17, [caps[k]["mean_loss_penalized_mismatch_p12"] for k in cap_keys], width=0.34, label="Loss-Penalized Mismatch (L)", color="#e07b39")
    axes[1].set_ylabel("Loss-Penalized Mismatch (P12)", color="#b3541a")
    ax1_r = axes[1].twinx()
    ax1_r.bar(xc + 0.17, [caps[k]["mean_post_form_edges"] for k in cap_keys], width=0.34, label="Post-Form |E| (R)", color="#2ca02c", alpha=0.85)
    ax1_r.set_ylabel("Mean Post-Formation Edges |E|", color="#1d701d")
    axes[1].set_xticks(xc)
    axes[1].set_xticklabels(cap_lbls, fontsize=8.4)
    axes[1].set_title("B. Independent Slot-Capacity Regimes")
    hc1, lc1 = axes[1].get_legend_handles_labels()
    hc2, lc2 = ax1_r.get_legend_handles_labels()
    axes[1].legend(hc1 + hc2, lc1 + lc2, loc="upper left", fontsize=7.6)
    axes[1].grid(axis="y", alpha=0.25)

    sens = controls_res["threshold_persistence_rebirth_order"]["sensitivity_brackets"]
    s_keys = [
        "theta_birth=0.15",
        "theta_birth=0.25_baseline",
        "theta_birth=0.40",
        "theta_elim=0.55",
        "theta_elim=1.00",
        "k_persist=1",
        "k_persist=3",
        "forbid_rebirth=False_allow",
        "schedule_order=reversed",
        "attrition_dissolution_stress",
    ]
    s_lbls = ["tb=0.15", "Baseline", "tb=0.40", "te=0.55", "te=1.00", "K=1", "K=3", "Rebirth\nOn", "Order\nRev", "Attrition\nStress"]
    xs = np.arange(len(s_keys))
    axes[2].bar(xs, [sens[k]["mean_loss_penalized_mismatch_p12"] for k in s_keys], width=0.52, label="Loss-Penalized Mismatch (L)", color="#d62728")
    axes[2].set_ylabel("Loss-Penalized Mismatch (P12)", color="#a61c1c")
    ax2_sr = axes[2].twinx()
    ax2_sr.plot(xs, [sens[k]["mean_edge_retention_p12"] for k in s_keys], color="#1f77b4", marker="s", linewidth=1.8, label="Edge Retention (R)")
    ax2_sr.set_ylim(0.88, 1.02)
    ax2_sr.set_ylabel("Registered Edge Retention (P12)", color="#1f77b4")
    axes[2].set_xticks(xs)
    axes[2].set_xticklabels(s_lbls, rotation=32, ha="right", fontsize=7.8)
    axes[2].set_title("C. Threshold, Persistence, Rebirth & Stress")
    hs1, ls1 = axes[2].get_legend_handles_labels()
    hs2, ls2 = ax2_sr.get_legend_handles_labels()
    axes[2].legend(hs1 + hs2, ls1 + ls2, loc="upper left", fontsize=7.6)
    axes[2].grid(axis="y", alpha=0.25)

    fig.tight_layout()
    p4 = figures_dir / "fig4_sensitivity_brackets_and_policy_arms.png"
    fig.savefig(p4)
    plt.close(fig)
    created.append(p4.name)

    # -------------------------------------------------------------------------
    # Figure 5: Post-Run Combinatorial Survivor Taxonomy (Including Dissolutions)
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9.6, 4.5))
    t1_map = main_res["aggregate_summary"]["taxonomy_counts_post_formation"]
    t2_map = main_res["aggregate_summary"]["taxonomy_counts_final_live_driven"]
    all_cats = sorted(set(t1_map.keys()) | set(t2_map.keys()))
    xt = np.arange(len(all_cats))
    b1 = ax.bar(xt - 0.18, [t1_map.get(c, 0) for c in all_cats], width=0.36, label="Post-Formation (t = T_form)", color="#2b7bba")
    b2 = ax.bar(xt + 0.18, [t2_map.get(c, 0) for c in all_cats], width=0.36, label="Post-Disturbance Live_Driven (Period 12)", color="#e07b39")
    for bars_grp in (b1, b2):
        for b in bars_grp:
            val = int(b.get_height())
            if val > 0:
                ax.text(b.get_x() + b.get_width() / 2.0, val + 0.6, str(val), ha="center", va="bottom", fontsize=8.5)
    ax.set_xticks(xt)
    ax.set_xticklabels([c.replace("_", "\n") for c in all_cats], fontsize=8.5)
    ax.set_ylabel("Run Count out of 96 Baseline Trajectories")
    ax.set_title("Post-Run Combinatorial Survivor & Dissolution Taxonomy (Exact Incidence Criteria)")
    ax.set_ylim(0, max(max(t1_map.values(), default=1), max(t2_map.values(), default=1)) + 8)
    ax.legend(loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    p5 = figures_dir / "fig5_postrun_survivor_taxonomy_and_dissolution.png"
    fig.savefig(p5)
    plt.close(fig)
    created.append(p5.name)

    return created
