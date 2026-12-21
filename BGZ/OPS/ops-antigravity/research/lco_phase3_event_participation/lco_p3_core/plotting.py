"""
Publication-grade Matplotlib visualizations for LCO Phase 3 (`lco_p3_core/plotting.py`).
Uses `\\leq` and `\\geq` exclusively in Matplotlib mathtext.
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


plt.rcParams.update({
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "legend.fontsize": 8.0,
    "figure.dpi": 160,
})


def generate_all_phase3_figures(
    exp_a: dict[str, Any],
    exp_b: dict[str, Any],
    exp_c: dict[str, Any],
    exp_d: dict[str, Any],
    exp_e: dict[str, Any],
    exp_f: dict[str, Any],
    exp_g: dict[str, Any],
    exp_h: dict[str, Any],
    out_dir: Path,
) -> list[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    created: list[str] = []

    # -------------------------------------------------------------------------
    # FIG 1: Event Anatomy, Comparative Acceptance Semantics, & Composition
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))

    # Panel A: Complete per-vertex B1 score delta vector for `A1_original_amplifying_s1_90deg` vs `A2_local_resultant`
    rec_a1 = exp_a["candidates"][0]["per_vertex_score_vector"]
    rec_a2 = exp_a["candidates"][1]["per_vertex_score_vector"]
    v_keys = list(rec_a1.keys())
    xv = np.arange(len(v_keys))
    d_a1 = [rec_a1[v]["b1_score_delta"] for v in v_keys]
    d_a2 = [rec_a2[v]["b1_score_delta"] for v in v_keys]
    axes[0].bar(xv - 0.18, d_a1, width=0.35, color="#c0392b", label="Original 90-deg jump ($\\Delta L=+1$)")
    axes[0].bar(xv + 0.18, d_a2, width=0.35, color="#2980b9", label="Local resultant 33.7-deg ($\\Delta L=-0.61$)")
    axes[0].axhline(0.0, color="black", lw=0.9)
    axes[0].set_xticks(xv)
    axes[0].set_xticklabels(v_keys, rotation=35, ha="right")
    axes[0].set_title("Exp A: Per-Vertex $\\Delta C_{\\mathrm{B1}}$ Vector at BW3 Stage 1")
    axes[0].set_ylabel("Local Score Change $\\Delta C_{\\mathrm{B1}}(v)$")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(loc="upper left")

    # Panel B: Policy Separation Matrix across SW1..SW5
    sw_keys = [
        "SW1_partner_gain_masks_partner_loss",
        "SW2_written_improves_nonparticipants_worsen",
        "SW3_pareto_nonincrease_vs_strict_unanimous",
        "SW4_complete_b1_improves_while_L_increases",
        "SW5_caller_omits_transport_endpoint",
    ]
    sw_lbls = ["SW1: Partner\nLoss Masked", "SW2: Passive\nNbrs Worsen", "SW3: Neutral\nPartner", "SW4: B1<0\nwhile dL>0", "SW5: Caller\nOmits Endpt"]
    pol_cols = [
        ("P1_initiating_B1", "P1"),
        ("R1_natural_written_sum_B1", "R1_sum"),
        ("R2_natural_written_veto_B1", "R2_veto"),
        ("R2s_natural_strict_unanimous_B1", "R2s_uni"),
        ("P2_complete_B1", "P2_aff"),
        ("R5_complete_affected_veto_B1", "R5_affV"),
        ("P3_total_relational", "P3_dL"),
    ]
    mat_b = np.zeros((len(sw_keys), len(pol_cols)))
    for i, sk in enumerate(sw_keys):
        pdec = exp_b["separation_witnesses"][sk]["policy_decisions"]
        for j, (pk, _) in enumerate(pol_cols):
            mat_b[i, j] = 1.0 if pdec[pk]["accepted"] else 0.0
    axes[1].imshow(mat_b, cmap="RdYlGn", aspect="auto", vmin=0.0, vmax=1.0)
    axes[1].set_xticks(range(len(pol_cols)))
    axes[1].set_xticklabels([lbl for _, lbl in pol_cols], rotation=30, ha="right")
    axes[1].set_yticks(range(len(sw_keys)))
    axes[1].set_yticklabels(sw_lbls)
    for i in range(len(sw_keys)):
        for j in range(len(pol_cols)):
            axes[1].text(j, i, "ACC" if mat_b[i, j] > 0.5 else "REJ", ha="center", va="center", fontsize=8, fontweight="bold")
    axes[1].set_title("Exp B: Acceptance Semantics Separation Matrix")

    # Panel C: Atomic vs Sequential Composition Matrix (`CW1a..CW4` under R1 vs R2)
    cw_keys = [
        ("CW1a_two_mode_synergistic_barrier", "CW1a: 2-Mode\nBarrier"),
        ("CW1b_mode_and_transport_synergy", "CW1b: Mode+\nTransport"),
        ("CW2_order_dependent_and_veto_divergent", "CW2: Order &\nVeto Split"),
        ("CW3_admissible_constituents_inadmissible_joint", "CW3: Mutual\nOvershoot"),
        ("CW4_disjoint_subsidy_bundle", "CW4: Disjoint\nSubsidy"),
    ]
    col_c = ["A alone", "B alone", "A->B", "B->A", "Joint (R1)", "Joint (R2)"]
    mat_c = np.zeros((len(cw_keys), len(col_c)))
    for i, (ck, _) in enumerate(cw_keys):
        r1d = exp_c["composition_cases"][ck]["by_policy"]["R1_natural_written_sum_B1"]
        r2d = exp_c["composition_cases"][ck]["by_policy"]["R2_natural_written_veto_B1"]
        vals = [r1d["A_independent"], r1d["B_independent"], r1d["seq_A_then_B_complete"], r1d["seq_B_then_A_complete"], r1d["joint_atomic"], r2d["joint_atomic"]]
        mat_c[i, :] = [1.0 if x else 0.0 for x in vals]
    axes[2].imshow(mat_c, cmap="Blues", aspect="auto", vmin=0.0, vmax=1.0)
    axes[2].set_xticks(range(len(col_c)))
    axes[2].set_xticklabels(col_c, rotation=30, ha="right")
    axes[2].set_yticks(range(len(cw_keys)))
    axes[2].set_yticklabels([lbl for _, lbl in cw_keys])
    for i in range(len(cw_keys)):
        for j in range(len(col_c)):
            axes[2].text(j, i, "Yes" if mat_c[i, j] > 0.5 else "No", ha="center", va="center", fontsize=8, color="white" if mat_c[i, j] > 0.5 else "black", fontweight="bold")
    axes[2].set_title("Exp C: Atomic vs. Sequential Event Composition")

    fig.tight_layout()
    f1 = out_dir / "fig1_event_anatomy_and_acceptance_semantics.png"
    fig.savefig(f1)
    plt.close(fig)
    created.append(f1.name)

    # -------------------------------------------------------------------------
    # FIG 2: Proposal Grammar vs. Admissibility (Experiment D)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))

    # Panel A: Outward shell depth under R1 vs P2 across 5 grammars (original_first vs accommodation_first, memory=none)
    g_list = [
        ("G1_restricted_original", "G1: Orig"),
        ("G2_neighbor_mix_coarse", "G2: Coarse"),
        ("G3_resultant_plus_guide", "G3: Resultant"),
        ("G4_fine_angular_neighbor", "G4: Fine"),
        ("G5_supported_joint_proposals", "G5: Joint"),
    ]
    fr_map = {(r["grammar"], r["policy"], r["order"], r["memory"]): r for r in exp_d["factorial_runs"]}
    xg = np.arange(len(g_list))
    r1_orig = [fr_map[(gk, "R1_natural_written_sum_B1", "original_first", "none")]["seed_dependent_shell_excess"] for gk, _ in g_list]
    r1_acc = [fr_map[(gk, "R1_natural_written_sum_B1", "accommodation_first", "none")]["seed_dependent_shell_excess"] for gk, _ in g_list]
    p2_orig = [fr_map[(gk, "P2_complete_B1", "original_first", "none")]["seed_dependent_shell_excess"] for gk, _ in g_list]

    axes[0].bar(xg - 0.25, r1_orig, width=0.24, color="#c0392b", label="R1 / Orig-First")
    axes[0].bar(xg, r1_acc, width=0.24, color="#e67e22", label="R1 / Accom-First")
    axes[0].bar(xg + 0.25, p2_orig, width=0.24, color="#2980b9", label="P2 Complete / Orig-First")
    axes[0].set_xticks(xg)
    axes[0].set_xticklabels([lbl for _, lbl in g_list], rotation=20)
    axes[0].set_title("Exp D: Seed-Dependent Cascade Depth (Grammar $\\times$ Scope)")
    axes[0].set_ylabel("Seed-Dependent Outward Shell Excess ($C - S$)")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(loc="upper right")

    # Panel B: 64-Sequence Bounded Continuation Domain Breakdown
    dom = exp_d["exhaustive_64_sequence_domain"]
    dp_keys = ["R1_natural_written_sum_B1", "R2_natural_written_veto_B1", "P2_complete_B1", "P3_total_relational", "R5_complete_affected_veto_B1"]
    dp_lbls = ["R1 Sum", "R2 Veto", "P2 AffSum", "P3 Rel-dL", "R5 AffVeto"]
    xdp = np.arange(len(dp_keys))
    out_cnt = [dom[k]["sequences_with_seed_enabled_outward_generation"] for k in dp_keys]
    acc_cnt = [dom[k]["sequences_net_accommodating_post_seed"] for k in dp_keys]
    axes[1].bar(xdp - 0.18, out_cnt, width=0.35, color="#8e44ad", label="Seed-Enabled Outward Gen")
    axes[1].bar(xdp + 0.18, acc_cnt, width=0.35, color="#27ae60", label="Net Accommodating ($\\Delta L < 0$)")
    axes[1].axhline(64, color="gray", ls=":", lw=1.0, label="Total Sequences (64)")
    axes[1].set_xticks(xdp)
    axes[1].set_xticklabels(dp_lbls, rotation=20)
    axes[1].set_title("Exp D: Exhaustive 64-Sequence Domain Outcomes")
    axes[1].set_ylabel("Sequence Count (out of 64)")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(loc="center right")

    # Panel C: Memory Tension Causality Split (`none` vs `initial_gamma05` vs `tension135_gamma075` on G1)
    mem_modes = ["none", "initial_gamma05", "tension135_gamma075"]
    mem_lbls = ["No Memory", "Initial $\\gamma=0.5$", "135-deg Tension\n$\\gamma=0.75$"]
    xm = np.arange(3)
    c_sh_r1 = [fr_map[("G1_restricted_original", "R1_natural_written_sum_B1", "original_first", m)]["max_outward_shell_C"] for m in mem_modes]
    ex_sh_r1 = [fr_map[("G1_restricted_original", "R1_natural_written_sum_B1", "original_first", m)]["seed_dependent_shell_excess"] for m in mem_modes]
    ex_sh_p5 = [fr_map[("G1_restricted_original", "P5_initiating_mean", "original_first", m)]["seed_dependent_shell_excess"] for m in mem_modes]
    axes[2].bar(xm - 0.25, c_sh_r1, width=0.24, color="#95a5a6", label="R1 Raw Commit Shell")
    axes[2].bar(xm, ex_sh_r1, width=0.24, color="#c0392b", label="R1 True Seed-Dep Excess ($C-S$)")
    axes[2].bar(xm + 0.25, ex_sh_p5, width=0.24, color="#16a085", label="P5 Mean Seed-Dep Excess ($C-S$)")
    axes[2].set_xticks(xm)
    axes[2].set_xticklabels(mem_lbls)
    axes[2].set_title("Exp D: Memory Non-Suppression & Causality Control")
    axes[2].set_ylabel("Outward Shell Depth")
    axes[2].grid(axis="y", alpha=0.25)
    axes[2].legend(loc="upper right")

    fig.tight_layout()
    f2 = out_dir / "fig2_proposal_grammar_vs_admissibility.png"
    fig.savefig(f2)
    plt.close(fig)
    created.append(f2.name)

    # -------------------------------------------------------------------------
    # FIG 3: Repeated Relational Disturbances & Separate Intervention Accounting (Exp E)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))

    e_map = {(r["topology"], r["protocol"]): r for r in exp_e["topology_x_protocol_runs"] if "period_trace" in r}

    # Panel A: Internal Gram Deformation Trajectories under Monotone Disturbance (`[3]*8` iso-degree pair + C8 + K8!)
    for tname, lbl, col in [
        ("ring_C8_8e", "Ring C8 (8E, $\\lambda_2=0.59$)", "#e67e22"),
        ("clustered_two_K4_bridge_12e", "2-K4 Bridge (12E, [3]*8, $\\lambda_2=0.76$)", "#c0392b"),
        ("cubic_ladder_12e", "Cubic Ladder (12E, [3]*8, $\\lambda_2=2.00$)", "#2980b9"),
        ("complete_K8_28e", "Complete K8 (28E, $\\lambda_2=8.00$)", "#27ae60"),
    ]:
        tr = e_map[(tname, "monotone_same_direction")]["period_trace"]
        axes[0].plot([p["period"] for p in tr], [p["gram_shape_deformation_rms"] for p in tr], marker="o", ms=3.5, lw=1.9, color=col, label=lbl)
    axes[0].set_title("Exp E: Internal Shape Deformation ($16$ Monotone Periods)")
    axes[0].set_xlabel("Disturbance Period $t$")
    axes[0].set_ylabel("Pairwise Gram Deformation RMS")
    axes[0].grid(alpha=0.25)
    axes[0].legend(loc="upper left")

    # Panel B: Separate External Intervention R vs LCO Internal/Boundary/Probe R across Topologies
    all_mono = {r["topology"]: r for r in exp_e["topology_x_protocol_runs"] if r["protocol"] == "monotone_same_direction"}
    t_ord = ["ring_C8_8e", "irregular_core_leaves_8e", "clustered_two_K4_bridge_12e", "cubic_ladder_12e", "chorded_ring_16e", "bipartite_K44_16e", "complete_K8_28e"]
    t_short = ["C8", "Irreg8", "2K4-Br", "CubLad", "Chrd16", "K4,4", "K8"]
    xt = np.arange(len(t_ord))
    int_R = [all_mono[k]["cumulative_intervention_R"] for k in t_ord]
    lco_bnd_B = [all_mono[k]["cumulative_lco_boundary_B"] for k in t_ord]
    lco_int_R = [all_mono[k]["cumulative_lco_internal_R"] for k in t_ord]
    axes[1].bar(xt - 0.25, int_R, width=0.24, color="#e74c3c", label="External Intervention $R$")
    axes[1].bar(xt, lco_bnd_B, width=0.24, color="#2ecc71", label="LCO Boundary Resolved $B$")
    axes[1].bar(xt + 0.25, lco_int_R, width=0.24, color="#8e44ad", label="LCO Internal Generated $R$")
    axes[1].set_xticks(xt)
    axes[1].set_xticklabels(t_short, rotation=25)
    axes[1].set_title("Exp E: Intervention vs. LCO Mismatch Ledger")
    axes[1].set_ylabel("Cumulative Mismatch Sum")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(loc="upper left")

    # Panel C: Alternating Disturbance Boundary & Internal Response (`cubic_ladder_12e` vs `clustered_two_K4_bridge_12e`)
    for tname, lbl, col in [
        ("clustered_two_K4_bridge_12e", "2-K4 Bridge ([3]*8)", "#c0392b"),
        ("cubic_ladder_12e", "Cubic Ladder ([3]*8)", "#2980b9"),
    ]:
        tr_alt = e_map[(tname, "alternating_sign")]["period_trace"]
        axes[2].plot([p["period"] for p in tr_alt], [p["internal_mean_ell"] for p in tr_alt], lw=1.9, marker="s", ms=3.5, color=col, label=f"{lbl} Int $\\bar{{\\ell}}$")
        axes[2].plot([p["period"] for p in tr_alt], [p["boundary_mean_ell_after_lco"] for p in tr_alt], lw=1.4, ls="--", color=col, alpha=0.75, label=f"{lbl} Bnd $\\bar{{\\ell}}$")
    axes[2].set_title("Exp E: Iso-Degree $[3]^8$ Alternating Response")
    axes[2].set_xlabel("Alternating Period $t$ ($\\pm 25^\\circ$)")
    axes[2].set_ylabel("Mean Mismatch $\\bar{\\ell}$")
    axes[2].grid(alpha=0.25)
    axes[2].legend(loc="upper right")

    fig.tight_layout()
    f3 = out_dir / "fig3_repeated_disturbance_and_accommodation.png"
    fig.savefig(f3)
    plt.close(fig)
    created.append(f3.name)

    # -------------------------------------------------------------------------
    # FIG 4: Density, Connectivity, & Gamma Response Maps (Experiment F)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))

    dg_map = {(r["topology"], r["gamma"], r["adaptive_eta"]): r for r in exp_f["density_x_gamma_response_map"]}
    topos_f = ["ring_C8_8e", "clustered_two_K4_bridge_12e", "cubic_ladder_12e", "complete_K8_28e"]
    topos_fl = ["C8 (8E)", "2K4-Br (12E)", "CubLad (12E)", "K8 (28E)"]
    gammas = [0.0, 0.25, 0.50, 0.75, 1.0]

    # Panel A: Heatmap of Reorientation from Initial Boundary Reference (`fixed anchor eta=0`)
    mat_reor = np.zeros((len(topos_f), len(gammas)))
    for i, tn in enumerate(topos_f):
        for j, g in enumerate(gammas):
            mat_reor[i, j] = dg_map[(tn, g, 0.0)]["final_diagnostics"]["reorientation_from_initial_boundary_ref_ell"]
    im4 = axes[0].imshow(mat_reor, cmap="viridis", aspect="auto")
    axes[0].set_xticks(range(len(gammas)))
    axes[0].set_xticklabels([f"{g:.2f}" for g in gammas])
    axes[0].set_yticks(range(len(topos_f)))
    axes[0].set_yticklabels(topos_fl)
    for i in range(len(topos_f)):
        for j in range(len(gammas)):
            axes[0].text(j, i, f"{mat_reor[i, j]:.2f}", ha="center", va="center", color="white" if mat_reor[i, j] < 0.35 else "black", fontsize=8)
    fig.colorbar(im4, ax=axes[0], fraction=0.046, pad=0.04, label="Reorientation $\\ell_{\\mathrm{ref}}$")
    axes[0].set_xlabel("Fixed Memory Weight $\\gamma$")
    axes[0].set_title("Exp F: Fixed-$\\gamma$ Reorientation Response Map")

    # Panel B: Fixed vs Adaptive EMA (`eta=0.25`) Boundary Mismatch Retention on `cubic_ladder_12e` & `complete_K8_28e`
    xg_nz = np.arange(len(gammas))
    for tn, lbl, col in [("cubic_ladder_12e", "CubLad", "#2980b9"), ("complete_K8_28e", "K8", "#c0392b")]:
        fix_bnd = [dg_map[(tn, g, 0.0)]["final_diagnostics"]["boundary_mean_mismatch"] for g in gammas]
        ema_bnd = [dg_map[(tn, g, 0.0 if g == 0.0 else 0.25)]["final_diagnostics"]["boundary_mean_mismatch"] for g in gammas]
        axes[1].plot(xg_nz, fix_bnd, marker="o", lw=1.9, color=col, label=f"{lbl} Fixed $\\eta=0$")
        axes[1].plot(xg_nz, ema_bnd, marker="^", lw=1.9, ls="--", color=col, label=f"{lbl} EMA $\\eta=0.25$")
    axes[1].set_xticks(xg_nz)
    axes[1].set_xticklabels([f"{g:.2f}" for g in gammas])
    axes[1].set_xlabel("Historical Memory Weight $\\gamma$")
    axes[1].set_ylabel("Final Boundary Mean Mismatch $\\bar{\\ell}_{\\mathrm{bnd}}$")
    axes[1].set_title("Exp F: Fixed vs. Adaptive Memory Boundary Stress")
    axes[1].grid(alpha=0.25)
    axes[1].legend(loc="upper left")

    # Panel C: External Pins vs Free Internal Density (`ring_C8_8e` vs `complete_K8_28e`)
    p_map = {(r["topology"], r["external_pins_count"]): r for r in exp_f["external_pins_vs_internal_density"]}
    pins_x = [0, 2, 4]
    xp = np.arange(len(pins_x))
    for tn, lbl, col in [("ring_C8_8e", "Sparse C8", "#e67e22"), ("complete_K8_28e", "Dense K8", "#27ae60")]:
        g_vals = [p_map[(tn, p)]["peak_transported_gram_rms"] for p in pins_x]
        r_vals = [p_map[(tn, p)]["final_diagnostics"]["reorientation_from_initial_boundary_ref_ell"] for p in pins_x]
        axes[2].plot(xp, g_vals, marker="s", lw=2.0, color=col, label=f"{lbl} Peak Gram Deform")
        axes[2].plot(xp, r_vals, marker="o", lw=1.6, ls=":", color=col, label=lbl + r" Reorientation $\ell_{\mathrm{ref}}$")
    axes[2].set_xticks(xp)
    axes[2].set_xticklabels(["0 Pins\n(Free)", "2 East Pins", "4 East Pins"])
    axes[2].set_title("Exp F: External Anchoring Pins vs. Internal Density")
    axes[2].set_ylabel("Observables (Gram RMS / Reorientation)")
    axes[2].grid(alpha=0.25)
    axes[2].legend(loc="best")

    fig.tight_layout()
    f4 = out_dir / "fig4_density_connectivity_gamma_maps.png"
    fig.savefig(f4)
    plt.close(fig)
    created.append(f4.name)

    # -------------------------------------------------------------------------
    # FIG 5: Geometry-Independent Persistence Diagnostics & Recovery (Exp G)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))

    atr = exp_g["archetype_traces"]
    arch_meta = [
        ("A_pinned_static_retention", "A: Pinned Static ($\\gamma=1$)", "#7f8c8d"),
        ("B_collective_dynamic_accommodation", "B: Collective Dynamic (K8)", "#27ae60"),
        ("C_transient_split_then_recovery", "C: Split & Recovery (2K4-Br)", "#2980b9"),
        ("D_irreversible_internal_reorganization", "D: Irrev. Reorg (Loose K8)", "#c0392b"),
    ]

    # Panel A: Transported Pairwise Gram Deformation Trajectories across the 4 Archetypes
    for ak, albl, acol in arch_meta:
        tr = atr[ak]
        axes[0].plot([x["step"] for x in tr], [x["transported_gram_rms_vs_init"] for x in tr], marker="o", ms=3.5, lw=1.9, color=acol, label=albl)
    axes[0].set_title("Exp G: Gauge-Invariant Shape Retention (Gram RMS)")
    axes[0].set_xlabel("Trajectory Period")
    axes[0].set_ylabel("Transported Gram RMS vs. $t=0$")
    axes[0].grid(alpha=0.25)
    axes[0].legend(loc="center right")

    # Panel B: Archetype C Transient Disruption & Recovery Detail
    tr_c = atr["C_transient_split_then_recovery"]
    xs_c = [x["step"] for x in tr_c]
    axes[1].plot(xs_c, [x["transported_gram_rms_vs_init"] for x in tr_c], marker="o", lw=2.1, color="#2980b9", label="Transported Gram RMS")
    axes[1].plot(xs_c, [x["internal_mean_mismatch"] for x in tr_c], marker="s", lw=1.9, color="#e67e22", label="Internal Mean $\\bar{\\ell}_{\\mathrm{int}}$")
    axes[1].axvspan(1, 2, color="#e74c3c", alpha=0.14, label="85-deg Shock Pulse ($t=1..2$)")
    axes[1].set_title("Exp G: Post-Shock Recovery on 2-K4 Sparse Bridge")
    axes[1].set_xlabel("Period $t$ ($t \\geq 3$: Recovery Hold)")
    axes[1].set_ylabel("Relational Deformation / Mismatch")
    axes[1].grid(alpha=0.25)
    axes[1].legend(loc="upper right")

    # Panel C: Separation of Persistence Types 1, 2, 3 across Archetypes A, B, D
    asum = exp_g["archetype_summaries"]
    a_keys = ["A_pinned_static_retention", "B_collective_dynamic_accommodation", "C_transient_split_then_recovery", "D_irreversible_internal_reorganization"]
    a_short = ["A: Pinned", "B: Collective", "C: Recovered", "D: Reorg."]
    xa = np.arange(len(a_keys))
    v_int = [asum[k]["continuous_metrics"]["final_internal_mean_ell"] for k in a_keys]
    v_bnd = [asum[k]["continuous_metrics"]["final_boundary_mean_ell"] for k in a_keys]
    v_reo = [asum[k]["continuous_metrics"]["reorientation_from_init_ref_ell"] for k in a_keys]
    axes[2].bar(xa - 0.25, v_int, width=0.24, color="#2ecc71", label="Final Internal $\\bar{\\ell}_{\\mathrm{int}}$")
    axes[2].bar(xa, v_bnd, width=0.24, color="#e74c3c", label="Final Boundary $\\bar{\\ell}_{\\mathrm{bnd}}$")
    axes[2].bar(xa + 0.25, v_reo, width=0.24, color="#34495e", label="Reorientation $\\ell_{\\mathrm{ref}}$")
    axes[2].set_xticks(xa)
    axes[2].set_xticklabels(a_short)
    axes[2].set_title("Exp G: Non-Equivalence of Persistence Criteria")
    axes[2].set_ylabel("Relational Mismatch / Shift")
    axes[2].grid(axis="y", alpha=0.25)
    axes[2].legend(loc="upper right")

    fig.tight_layout()
    f5 = out_dir / "fig5_persistence_diagnostics_and_recovery.png"
    fig.savefig(f5)
    plt.close(fig)
    created.append(f5.name)

    # -------------------------------------------------------------------------
    # FIG 6: Rotational Accommodation Foundations (Experiment H)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))

    # Panel A: Out-and-Back (`0 -> 180 -> 0 deg`) Reorientation Trajectory across Topologies
    for item, col in zip(
        [x for x in exp_h["structure_out_and_back"] if "trace" in x],
        ["#e67e22", "#2980b9", "#c0392b", "#27ae60"],
    ):
        tr = item["trace"]
        axes[0].plot(
            [x["step"] for x in tr],
            [x["reorientation_from_initial_boundary_ref_ell"] for x in tr],
            marker="o",
            ms=3.5,
            lw=1.9,
            color=col,
            label=item["topology"].replace("_", " "),
        )
    axes[0].axvline(6, color="gray", ls=":", lw=1.2, label="180-deg Turnaround ($t=6$)")
    axes[0].set_title("Exp H: $0^\\circ \\to 180^\\circ \\to 0^\\circ$ Rotational Tracking")
    axes[0].set_xlabel("Sweep Step ($1..6$ Outward, $7..12$ Return)")
    axes[0].set_ylabel("Reorientation vs. Initial Ref $\\ell_{\\mathrm{ref}}$")
    axes[0].grid(alpha=0.25)
    axes[0].legend(loc="upper right")

    # Panel B: Memory Hysteresis on Out-and-Back Sweep (`no_memory` vs `fixed_gamma05` vs `adaptive_ema_gamma05`)
    for item, col in zip(exp_h["memory_out_and_back"], ["#27ae60", "#c0392b", "#8e44ad"]):
        tr = item["trace"]
        axes[1].plot(
            [x["step"] for x in tr],
            [x["boundary_mean_mismatch"] for x in tr],
            marker="s",
            ms=3.5,
            lw=1.9,
            color=col,
            label=item["label"].replace("mem_", ""),
        )
    axes[1].axvline(6, color="gray", ls=":", lw=1.2)
    axes[1].set_title("Exp H: Boundary Accommodation vs. Memory Regime")
    axes[1].set_xlabel("Sweep Step ($0^\\circ \\to 180^\\circ \\to 0^\\circ$)")
    axes[1].set_ylabel("Boundary Mean Mismatch $\\bar{\\ell}_{\\mathrm{bnd}}$")
    axes[1].grid(alpha=0.25)
    axes[1].legend(loc="upper right")

    # Panel C: Coarse Proposal-Bank Locking vs Fine/Resultant Resolution across Step Sizes
    rr = exp_h["proposal_resolution_vs_disturbance_rate"]
    rmap = {(r["step_deg"], r["bank"]): r for r in rr}
    steps_d = [15.0, 40.0, 80.0]
    xs_d = np.arange(len(steps_d))
    c_comm = [rmap[(s, "coarse_neighbor_05_10_only")]["commits"] for s in steps_d]
    f_comm = [rmap[(s, "fine_neighbor_plus_resultant")]["commits"] for s in steps_d]
    axes[2].bar(xs_d - 0.18, c_comm, width=0.35, color="#e74c3c", label="Coarse Bank ($\\alpha \\in \\{0.5, 1\\}$)")
    axes[2].bar(xs_d + 0.18, f_comm, width=0.35, color="#2980b9", label="Fine + Resultant Bank")
    axes[2].set_xticks(xs_d)
    axes[2].set_xticklabels([f"$\\Delta\\theta={int(s)}^\\circ$" for s in steps_d])
    axes[2].set_title("Exp H: Coarse Proposal-Bank Locking vs. Resolution")
    axes[2].set_ylabel("Accepted Local LCO Events")
    axes[2].grid(axis="y", alpha=0.25)
    axes[2].legend(loc="upper right")

    fig.tight_layout()
    f6 = out_dir / "fig6_rotational_accommodation_and_resolution.png"
    fig.savefig(f6)
    plt.close(fig)
    created.append(f6.name)

    return created
