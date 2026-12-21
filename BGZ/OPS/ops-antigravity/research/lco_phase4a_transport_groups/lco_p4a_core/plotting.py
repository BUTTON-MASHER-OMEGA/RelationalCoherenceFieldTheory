"""
Diagnostic Figure Renderer for LCO Phase 4A (`lco_p4a_core/plotting.py`).

Generates 4 audit-grade figures summarizing:
  1. Single-step wedge-sync carrier/layout anatomy & exact closed-walk accessibility (`2I`).
  2. Primary-grid subgroup retention across all 7 groups & initial-mismatch confounders.
  3. Reversible boundary-drive mismatch trajectories & paired R2 vs diagnostic-blind controls.
  4. Binary icosahedral (`2I`) survival mechanism breakdown & control cohorts (A-D).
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

from .quat_algebra import SEEDED_GROUP_FAMILIES


SHORT_GROUP_LABELS = {
    "G0_trivial": "G0: {1}\n(|H|=1)",
    "G1_cyclic_C5": "G1: C5\n(|H|=5)",
    "G2_dicyclic_2D5": "G2: 2D5\n(|H|=20)",
    "G3_binary_tetrahedral_2T": "G3: 2T\n(|H|=24)",
    "G4_binary_octahedral_2O": "G4: 2O\n(|H|=48)",
    "G5_binary_icosahedral_2I": "G5: 2I\n(|H|=120)",
    "G6_generic_quaternionic": "G6: Gen\n(inf, 36.9°)",
}


def render_all_phase4a_figures(
    preflight_data: dict[str, Any],
    run_bundle: dict[str, Any],
    figures_dir: Path,
) -> list[str]:
    figures_dir.mkdir(parents=True, exist_ok=True)
    arms = run_bundle["arms"]
    summary = run_bundle["summary"]
    by_id = {r["arm_id"]: r for r in arms}

    out_paths: list[str] = []

    # =========================================================================
    # FIGURE 1: Single-step wedge sync anatomy & closed-walk accessibility (2I)
    # =========================================================================
    fig1, (ax1a, ax1b) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=160)
    s2 = preflight_data["section2_operator_theorems_and_redundancy"]

    carriers_s2 = [
        ("Butterfly_5V\n(disjoint, b1=2)", 0, 6),
        ("K4_4V\n(g3 = A*B, b1=3)", s2["k4_noncomm_AB_2I_single_wedge_syncs"]["retaining_2I_count"], s2["k4_noncomm_AB_2I_single_wedge_syncs"]["breaking_2I_count"]),
        ("K4_alt_BA\n(g3 = B*A, b1=3)", s2["k4_alt_BA_2I_single_wedge_syncs"]["retaining_2I_count"], s2["k4_alt_BA_2I_single_wedge_syncs"]["breaking_2I_count"]),
        ("K4_dup_A\n(g3 = A, b1=3)", s2["k4_dup_A_2I_single_wedge_syncs"]["retaining_2I_count"], s2["k4_dup_A_2I_single_wedge_syncs"]["breaking_2I_count"]),
    ]
    x_c = np.arange(len(carriers_s2))
    ret_vals = [c[1] for c in carriers_s2]
    brk_vals = [c[2] for c in carriers_s2]
    ax1a.bar(x_c - 0.17, ret_vals, width=0.34, color="#1f77b4", label="Retains full 2I (order 120)")
    ax1a.bar(x_c + 0.17, brk_vals, width=0.34, color="#d62728", label="Collapses 2I to cyclic (<=10)")
    for idx, (rv, bv) in enumerate(zip(ret_vals, brk_vals)):
        ax1a.text(idx - 0.17, rv + 0.25, str(rv), ha="center", va="bottom", fontsize=9, fontweight="bold")
        ax1a.text(idx + 0.17, bv + 0.25, str(bv), ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax1a.set_xticks(x_c)
    ax1a.set_xticklabels([c[0] for c in carriers_s2], fontsize=9)
    ax1a.set_ylim(0, 14)
    ax1a.set_ylabel("Elementary single-edge WEDGE_SYNC count")
    ax1a.set_title("A. Single-Step Wedge Sync Anatomy on Seeded 2I", fontsize=11, fontweight="bold")
    ax1a.grid(axis="y", alpha=0.25)
    ax1a.legend(loc="upper left", fontsize=8.5)

    # Panel B: Closed-walk accessibility curves on initial 2I states
    bf_2i = by_id["prim_Butterfly_5V_G5_binary_icosahedral_2I_s101_undriven"]["walk_accessibility_initial"]["distinct_closed_walk_holonomies_up_to_budget"]
    k4_2i = by_id["prim_K4_4V_G5_binary_icosahedral_2I_s101_undriven"]["walk_accessibility_initial"]["distinct_closed_walk_holonomies_up_to_budget"]
    k4ba_2i = by_id["ctrl_layout_K4_alt_BA_G5_binary_icosahedral_2I_s101_undriven"]["walk_accessibility_initial"]["distinct_closed_walk_holonomies_up_to_budget"]
    budgets = sorted(int(k) for k in bf_2i.keys())
    ax1b.plot(budgets, [bf_2i[str(b)] for b in budgets], "o-", color="#ff7f0e", lw=2.2, label="Butterfly_5V (full 120 at L=18)")
    ax1b.plot(budgets, [k4_2i[str(b)] for b in budgets], "s-", color="#1f77b4", lw=2.2, label="K4_4V g3=AB (full 120 at L=12)")
    ax1b.plot(budgets, [k4ba_2i[str(b)] for b in budgets], "^--", color="#2ca02c", lw=1.8, label="K4_alt_BA g3=BA (full 120 at L=15)")
    ax1b.axhline(120, color="#444444", ls=":", lw=1.2, label="Algebraic closure |2I| = 120")
    ax1b.set_xlabel("Closed-walk edge-step budget L (inverse steps counted +1)")
    ax1b.set_ylabel("Distinct root closed-walk elements in 2I")
    ax1b.set_title("B. Exact Closed-Walk Accessibility of 600-Cell Spinors", fontsize=11, fontweight="bold")
    ax1b.set_ylim(0, 130)
    ax1b.grid(alpha=0.25)
    ax1b.legend(loc="lower right", fontsize=8.5)

    fig1.tight_layout()
    p1 = figures_dir / "fig1_carrier_wedge_anatomy_and_walk_accessibility.png"
    fig1.savefig(p1)
    plt.close(fig1)
    out_paths.append(str(p1))

    # =========================================================================
    # FIGURE 2: Primary grid retention by group/carrier & initial mismatch
    # =========================================================================
    fig2, (ax2a, ax2b) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=160)
    gfams = list(SEEDED_GROUP_FAMILIES.keys())
    xg = np.arange(len(gfams))
    p_map = summary["primary_by_carrier_and_group"]

    bf_und = [p_map[f"Butterfly_5V|{g}"]["undriven_retained_ordinary_count"] for g in gfams]
    bf_drv = [p_map[f"Butterfly_5V|{g}"]["driven_retained_ordinary_count"] for g in gfams]
    k4_und = [p_map[f"K4_4V|{g}"]["undriven_retained_ordinary_count"] for g in gfams]
    k4_drv = [p_map[f"K4_4V|{g}"]["driven_retained_ordinary_count"] for g in gfams]

    w = 0.19
    ax2a.bar(xg - 1.5 * w, bf_und, width=w, color="#fdae6b", edgecolor="#c65911", label="Butterfly_5V undriven")
    ax2a.bar(xg - 0.5 * w, bf_drv, width=w, color="#e6550d", label="Butterfly_5V driven")
    ax2a.bar(xg + 0.5 * w, k4_und, width=w, color="#9ecae1", edgecolor="#2171b5", label="K4_4V (g3=AB) undriven")
    ax2a.bar(xg + 1.5 * w, k4_drv, width=w, color="#08519c", label="K4_4V (g3=AB) driven")
    ax2a.set_xticks(xg)
    ax2a.set_xticklabels([SHORT_GROUP_LABELS[g] for g in gfams], fontsize=8.2)
    ax2a.set_yticks([0, 1, 2, 3])
    ax2a.set_ylim(0, 3.55)
    ax2a.set_ylabel("Retained initial ordinary subgroup (of 3 seeds)")
    ax2a.set_title("A. Primary Grid Ordinary Subgroup Survival (R2, T_full)", fontsize=11, fontweight="bold")
    ax2a.grid(axis="y", alpha=0.25)
    ax2a.legend(loc="upper left", fontsize=8.2, ncol=2)

    # Panel B: Initial internal mismatch confounder across seeds on Butterfly_5V
    s101_m = [by_id[f"prim_Butterfly_5V_{g}_s101_undriven"]["carrier_meta"]["initial_internal_mismatch_mean"] for g in gfams]
    s102_m = [by_id[f"prim_Butterfly_5V_{g}_s102_undriven"]["carrier_meta"]["initial_internal_mismatch_mean"] for g in gfams]
    s103_m = [by_id[f"prim_Butterfly_5V_{g}_s103_undriven"]["carrier_meta"]["initial_internal_mismatch_mean"] for g in gfams]
    max_ang = [max(p_map[f"Butterfly_5V|{g}"]["generator_half_angles_deg"]) for g in gfams]

    ax2b.plot(xg, s101_m, "o-", color="#1f77b4", lw=2.0, label="seed_101 (10° cone around 1)")
    ax2b.plot(xg, s102_m, "s-", color="#2ca02c", lw=2.0, label="seed_102 (40° cone around 1)")
    ax2b.plot(xg, s103_m, "^-", color="#9467bd", lw=2.0, label="seed_103 (Haar S^3, unbiased)")
    for idx, ang_v in enumerate(max_ang):
        ax2b.text(idx, s101_m[idx] + 0.04, f"{ang_v:.0f}°", ha="center", fontsize=8, color="#1f77b4")
    ax2b.set_xticks(xg)
    ax2b.set_xticklabels([SHORT_GROUP_LABELS[g] for g in gfams], fontsize=8.2)
    ax2b.set_ylabel("Initial mean internal edge mismatch (t=0)")
    ax2b.set_title("B. Initial Mismatch & Generator Half-Angle Confounders", fontsize=11, fontweight="bold")
    ax2b.grid(alpha=0.25)
    ax2b.legend(loc="center right", fontsize=8.3)

    fig2.tight_layout()
    p2 = figures_dir / "fig2_primary_grid_survival_by_group_and_carrier.png"
    fig2.savefig(p2)
    plt.close(fig2)
    out_paths.append(str(p2))

    # =========================================================================
    # FIGURE 3: Reversible drive trajectories & paired R2 vs diagnostic-blind
    # =========================================================================
    fig3, (ax3a, ax3b) = plt.subplots(1, 2, figsize=(13.6, 5.3), dpi=160)
    sweeps = list(range(1, 13))
    for aid, lbl, col, ls in (
        ("prim_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven", "Butterfly_5V s101 (internal)", "#e6550d", "-"),
        ("prim_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven", "Butterfly_5V s101 (boundary)", "#e6550d", "--"),
        ("prim_K4_4V_G5_binary_icosahedral_2I_s101_driven", "K4_4V g3=AB s101 (internal)", "#08519c", "-"),
        ("prim_K4_4V_G5_binary_icosahedral_2I_s101_driven", "K4_4V g3=AB s101 (boundary)", "#08519c", "--"),
        ("ctrl_prerelax_Butterfly_5V_G5_binary_icosahedral_2I_s101_driven", "Butterfly_5V prerelaxed (internal)", "#2ca02c", "-"),
    ):
        tr = by_id[aid]["sweep_trace"]
        key = "boundary_mismatch_mean" if "(boundary)" in lbl else "internal_mismatch_mean"
        ax3a.plot(sweeps, [row[key] for row in tr], ls=ls, lw=2.0, marker="o", ms=4, color=col, label=lbl)
    ax3a.axvspan(1, 4, color="#fee0d2", alpha=0.25, label="Drive ramp 20°->80°")
    ax3a.axvspan(5, 8, color="#deebf7", alpha=0.25, label="Return 60°->0°")
    ax3a.set_xlabel("Sweep index (1..12)")
    ax3a.set_ylabel("Mean edge mismatch")
    ax3a.set_title("A. Driven 2I Internal & Boundary Mismatch Trajectories", fontsize=11, fontweight="bold")
    ax3a.grid(alpha=0.25)
    ax3a.legend(loc="upper right", fontsize=7.8)

    # Panel B: Paired R2 vs Diagnostic-Blind score-gate rejections & prerelaxed survival
    paired = summary["paired_r2_vs_diagnostic_blind_comparisons"]
    carriers_b = ["Butterfly_5V", "K4_4V", "K4_alt_BA"]
    r2_brk_rej = []
    bl_brk_rej = []
    r2_wedge_acc = []
    bl_wedge_acc = []
    for car in carriers_b:
        sub = [p for p in paired if p["carrier"] == car and p["group_family"] == "G5_binary_icosahedral_2I"]
        r2_brk_rej.append(sum(int(p["r2_rejected_breaking"]) for p in sub))
        bl_brk_rej.append(0)
        r2_wedge_acc.append(sum(int(p["r2_accepted_wedge_syncs"]) for p in sub))
        bl_wedge_acc.append(sum(int(p["blind_accepted_wedge_syncs"]) for p in sub))

    xb = np.arange(len(carriers_b))
    ax3b.bar(xb - 0.18, r2_brk_rej, width=0.34, color="#1f77b4", label="R2 rejected breaking proposals (score gate)")
    ax3b.bar(xb + 0.18, bl_wedge_acc, width=0.34, color="#d62728", label="Diagnostic-blind accepted wedge syncs (0 rejected)")
    for idx, (rj, ra, ba) in enumerate(zip(r2_brk_rej, r2_wedge_acc, bl_wedge_acc)):
        ax3b.text(idx - 0.18, rj + 1.5, f"{rj} rej\n({ra} acc)", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#1f77b4")
        ax3b.text(idx + 0.18, ba + 1.5, f"{ba} acc\n(0 rej)", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#b30000")
    ax3b.set_xticks(xb)
    ax3b.set_xticklabels(carriers_b, fontsize=9.5)
    ax3b.set_ylim(0, max(max(r2_brk_rej), max(bl_wedge_acc)) * 1.28 + 10)
    ax3b.set_ylabel("Transport proposal count across 4 paired 2I arms")
    ax3b.set_title("B. Paired Same-Stream R2 Score Gate vs Diagnostic-Blind (2I)", fontsize=11, fontweight="bold")
    ax3b.grid(axis="y", alpha=0.25)
    ax3b.legend(loc="upper right", fontsize=8.3)

    fig3.tight_layout()
    p3 = figures_dir / "fig3_driven_response_and_diagnostic_blind_control.png"
    fig3.savefig(p3)
    plt.close(fig3)
    out_paths.append(str(p3))

    # =========================================================================
    # FIGURE 4: 2I Survival Mechanisms & Control Sets (Layout, Memory, Prerelax)
    # =========================================================================
    fig4, (ax4a, ax4b) = plt.subplots(1, 2, figsize=(14.2, 5.5), dpi=160)
    mechs = summary["all_2I_survival_mechanism_counts"]
    mech_order = [
        ("lost_initial_ordinary_subgroup", "Lost 2I (<120)\n(T_full wedge sync)"),
        ("survived_frozen_by_T_none_control", "Retained 120\n(T_none frozen)"),
        ("survived_zero_transport_accepts_no_breaking_offered", "Retained 120\n(T_sign_only, 0 flips)"),
        ("survived_sign_flips_only", "Retained 120\n(T_sign_only, flips)"),
        ("survived_zero_transport_accepts_via_score_rejection", "Retained 120\n(0 T-edits, score rej.)"),
        ("survived_sign_flips_only_with_breaking_wedge_rejected_by_score", "Retained 120\n(sign + wedge rej.)"),
        ("survived_with_noncentral_edits_via_cycle_redundancy", "Retained 120\n(noncentral redund.)"),
        ("survived_with_noncentral_edits_AND_score_rejection_of_breaking_edits", "Retained 120\n(noncentral + rej.)"),
    ]
    m_labels = [lbl for k, lbl in mech_order if mechs.get(k, 0) > 0]
    m_counts = [mechs[k] for k, _ in mech_order if mechs.get(k, 0) > 0]
    m_colors = ["#d62728" if "Lost" in lbl else "#1f77b4" for lbl in m_labels]
    xm = np.arange(len(m_labels))
    ax4a.bar(xm, m_counts, color=m_colors, width=0.52)
    for idx, cnt in enumerate(m_counts):
        ax4a.text(idx, cnt + 1.0, str(cnt), ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax4a.set_xticks(xm)
    ax4a.set_xticklabels(m_labels, fontsize=8.8)
    ax4a.set_ylim(0, max(m_counts) * 1.18 + 3)
    ax4a.set_ylabel("Number of 2I arms (94 total across study)")
    ax4a.set_title("A. Complete Outcome Taxonomy of All 94 Seeded-2I Arms", fontsize=11, fontweight="bold")
    ax4a.grid(axis="y", alpha=0.25)

    # Panel B: Final ordinary group order retention across move controls, prerelaxed groups, & K4 layouts
    cohort_bars = [
        ("2I\nT_none", [r for r in arms if r["spec"]["group_family"] == "G5_binary_icosahedral_2I" and r["spec"]["transport_bank"] == "T_none"]),
        ("2I\nT_sign", [r for r in arms if r["spec"]["group_family"] == "G5_binary_icosahedral_2I" and r["spec"]["transport_bank"] == "T_sign_only"]),
        ("2I\nBF prim", [r for r in arms if r["spec"]["cohort"] == "primary_grid" and r["spec"]["carrier_name"] == "Butterfly_5V" and r["spec"]["group_family"] == "G5_binary_icosahedral_2I"]),
        ("2I\nK4(AB)", [r for r in arms if r["spec"]["cohort"] == "primary_grid" and r["spec"]["carrier_name"] == "K4_4V" and r["spec"]["group_family"] == "G5_binary_icosahedral_2I"]),
        ("2I\nK4(BA)", [r for r in arms if r["spec"]["cohort"] == "k4_layout_control" and r["spec"]["group_family"] == "G5_binary_icosahedral_2I"]),
        ("2I\nBF prerel", [r for r in arms if r["spec"]["cohort"] == "mode_prerelaxed_control" and r["spec"]["carrier_name"] == "Butterfly_5V" and r["spec"]["group_family"] == "G5_binary_icosahedral_2I"]),
        ("2T(24)\nBF prerel", [r for r in arms if r["spec"]["cohort"] == "mode_prerelaxed_control" and r["spec"]["carrier_name"] == "Butterfly_5V" and r["spec"]["group_family"] == "G3_binary_tetrahedral_2T"]),
        ("2O(48)\nBF prerel", [r for r in arms if r["spec"]["cohort"] == "mode_prerelaxed_control" and r["spec"]["carrier_name"] == "Butterfly_5V" and r["spec"]["group_family"] == "G4_binary_octahedral_2O"]),
    ]
    xc = np.arange(len(cohort_bars))
    full_fracs = [sum(1 for r in sub if r["retained_initial_ordinary_group"]) / max(1, len(sub)) for _, sub in cohort_bars]
    part_fracs = [
        sum(1 for r in sub if (not r["retained_initial_ordinary_group"]) and (r["final_group"]["ordinary_order"] or 0) >= 3) / max(1, len(sub))
        for _, sub in cohort_bars
    ]
    raw_txt = [f"{sum(1 for r in sub if r['retained_initial_ordinary_group'])}/{len(sub)}" for _, sub in cohort_bars]
    ax4b.bar(xc, full_fracs, color="#2171b5", width=0.56, label="Retained full non-abelian group")
    ax4b.bar(xc, part_fracs, bottom=full_fracs, color="#fdae6b", width=0.56, label="Collapsed to non-trivial cyclic (C10/C3)")
    for idx, (fv, pv, rt) in enumerate(zip(full_fracs, part_fracs, raw_txt)):
        ax4b.text(idx, fv + pv + 0.03, rt, ha="center", va="bottom", fontsize=8.6, fontweight="bold")
    ax4b.set_xticks(xc)
    ax4b.set_xticklabels([c[0] for c in cohort_bars], fontsize=8.1)
    ax4b.set_ylim(0, 1.18)
    ax4b.set_ylabel("Fraction of arms in cohort")
    ax4b.set_title("B. Full vs Partial Cyclic Retention Across Controls & Prerelaxed Groups", fontsize=10.8, fontweight="bold")
    ax4b.grid(axis="y", alpha=0.25)
    ax4b.legend(loc="upper center", fontsize=8.2)

    fig4.tight_layout()
    p4 = figures_dir / "fig4_2I_survival_mechanisms_and_controls.png"
    fig4.savefig(p4)
    plt.close(fig4)
    out_paths.append(str(p4))

    return out_paths
