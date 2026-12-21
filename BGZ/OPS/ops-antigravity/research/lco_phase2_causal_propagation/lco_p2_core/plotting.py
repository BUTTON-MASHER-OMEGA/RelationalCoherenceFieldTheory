"""
Publication-grade Matplotlib visualizations for LCO Phase 2 (`lco_p2_core/plotting.py`).
Note: Uses `\\leq` and `\\geq` exclusively in Matplotlib mathtext.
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
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "figure.dpi": 160,
})


def generate_all_phase2_figures(
    exp_a: dict[str, Any],
    exp_b: dict[str, Any],
    exp_c: dict[str, Any],
    exp_d: dict[str, Any],
    exp_e: dict[str, Any],
    exp_f: dict[str, Any],
    exp_g: dict[str, Any],
    out_dir: Path,
) -> list[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    created: list[str] = []

    # -------------------------------------------------------------------------
    # FIGURE 1: Experiment A (W3 Matched Branch Trajectory) & Experiment B Witnesses
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    # Panel A: W3 Branch C vs Branch S step-by-step relational mismatch L
    tr_c = exp_a["matched_trajectory_uv_first"]["traces_C"]
    tr_s = exp_a["matched_trajectory_uv_first"]["traces_S"]
    xs = list(range(len(tr_c) + 1))
    Lc_0 = exp_a["matched_trajectory_uv_first"]["summary"]["post_seed_relational_L_in_C"]
    Ls_0 = exp_a["matched_trajectory_uv_first"]["summary"]["pre_seed_relational_L"]
    Lc_series = [Lc_0] + list(
        Lc_0 + np.cumsum([r.get("delta_L", 0.0) if r.get("committed") else 0.0 for r in tr_c])
    )
    Ls_series = [Ls_0] + list(
        Ls_0 + np.cumsum([r.get("delta_L", 0.0) if r.get("committed") else 0.0 for r in tr_s])
    )
    axes[0].plot(xs, Lc_series, color="#c0392b", lw=2.0, label="Branch C (seed committed)")
    axes[0].plot(xs, Ls_series, color="#2980b9", lw=2.0, ls="--", label="Branch S (seed skipped)")
    axes[0].axvline(14, color="#8e44ad", ls=":", lw=1.4, label="Step 13: newly admissible outside-seed gen")
    axes[0].set_title("Exp A: W3 Matched Counterfactual Fork")
    axes[0].set_xlabel("Scheduled Proposal Opportunity Index")
    axes[0].set_ylabel("Total Relational Mismatch $L$")
    axes[0].grid(alpha=0.25)
    axes[0].legend(loc="upper right")

    # Panel B: Minimal Witness Catalog (Seed vs Next Step Delta L & B/R)
    w_keys = [
        ("BW0_K3_minimal_graph", "BW0-K3\n(3V, 3E)"),
        ("BW0_P4_minimal_tree", "BW0-P4\n(4V, 3E)"),
        ("BW1_minimal_5node_redistributive", "BW1\n(5V, 4E)"),
        ("BW3_covariant_net_amplifying_1stage", "BW3-1stg\n(14V, 13E)"),
    ]
    x_pos = np.arange(len(w_keys))
    seed_dls = [exp_b[k]["seed_delta_L"] for k, _ in w_keys]
    next_dls = [exp_b[k]["profiles"]["P1_initiating_B1"]["next_delta_L_in_C"] for k, _ in w_keys]
    out_rs = [exp_b[k]["profiles"]["P1_initiating_B1"]["outside_seed_generated_R_in_C"] for k, _ in w_keys]

    w_bar = 0.26
    axes[1].bar(x_pos - w_bar, seed_dls, width=w_bar, color="#e67e22", label="Seed $\\Delta L_1 > 0$")
    axes[1].bar(x_pos, out_rs, width=w_bar, color="#8e44ad", label="Step-2 Outside-Seed $R_2 > 0$")
    axes[1].bar(x_pos + w_bar, next_dls, width=w_bar, color="#16a085", label="Step-2 Net $\\Delta L_2$")
    axes[1].axhline(0.0, color="black", lw=0.9)
    axes[1].set_xticks(x_pos)
    axes[1].set_xticklabels([lbl for _, lbl in w_keys])
    axes[1].set_title("Exp B: Minimal Secondary Generation Witnesses")
    axes[1].set_ylabel("Mismatch Change ($R$, $\\Delta L$)")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(loc="upper left")

    # Panel C: Pure 90-deg 4-Cardinal Small-Graph Exhaustive Search vs BW3
    s_names = ["P3\n(2E)", "K3\n(3E)", "P4\n(3E)", "K1,3\n(3E)", "Paw4\n(4E)", "K1,3+t\n(4E)"]
    s_keys = [
        "path3_3nodes_2edges",
        "triangle_K3_3nodes_3edges",
        "path4_4nodes_3edges",
        "star4_4nodes_3edges",
        "paw4_4nodes_4edges",
        "star4_plus_tail_5nodes_4edges",
    ]
    gen_seeds = [
        exp_b["exhaustive_4cardinal_small_graph_search"][k]["admissible_generating_seeds_with_unaffected_edges_P1"]
        for k in s_keys
    ]
    sec_wits = [
        exp_b["exhaustive_4cardinal_small_graph_search"][k]["positive_secondary_witness_pairs_P1"]
        for k in s_keys
    ]
    xp3 = np.arange(len(s_keys))
    axes[2].bar(xp3 - 0.18, gen_seeds, width=0.35, color="#3498db", label="Admissible $\\Delta L_1 > 0$ seeds")
    axes[2].bar(xp3 + 0.18, sec_wits, width=0.35, color="#e74c3c", label="2-step 90-deg cardinal witnesses")
    axes[2].set_xticks(xp3)
    axes[2].set_xticklabels(s_names)
    axes[2].set_title("Exp B: Exhaustive 4-Cardinal Bank Small-Graph Bound")
    axes[2].set_ylabel("Count across Symmetry-Reduced States")
    axes[2].grid(axis="y", alpha=0.25)
    axes[2].legend(loc="upper left")

    fig.tight_layout()
    p1_path = out_dir / "fig1_exp_ab_counterfactual_and_witnesses.png"
    fig.savefig(p1_path)
    plt.close(fig)
    created.append(p1_path.name)

    # -------------------------------------------------------------------------
    # FIGURE 2: Experiment C — Multi-Hop Causal Chains & Intermediate Skip Forks
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    # Panel A: C2 4-Stage Domino Cascade Mismatch Growth (Branch C vs Branch S)
    c2 = exp_c["C2_BW3_domino_4stage"]
    c2_steps = [0, 1] + [e["causal_event_depth"] + 1 for e in c2["accepted_event_trace_C"]]
    c2_L = [c2["pre_seed_L"], c2["post_seed_L_C"]] + [
        e["total_relational_L_after"] for e in c2["accepted_event_trace_C"]
    ]
    axes[0].plot(c2_steps, c2_L, marker="o", lw=2.2, color="#c0392b", label="Branch C (4-stage domino)")
    axes[0].axhline(c2["final_L_S"], ls="--", lw=1.8, color="#2980b9", label="Branch S (stationary at $L=17$)")
    axes[0].set_title("Exp C: Net-Amplifying 4-Hop Domino Cascade (BW3)")
    axes[0].set_xlabel("Accepted Event Index (0=Pre-seed, 1=Seed, 2..5=Stages 1..4)")
    axes[0].set_ylabel("Total Relational Mismatch $L$")
    axes[0].grid(alpha=0.25)
    axes[0].legend(loc="upper left")

    # Panel B: Intermediate Counterfactual Skip Forks on C1 (attenuating) & C2 (amplifying)
    fk_labels = ["Baseline\n(No skip)", "Skip\nHop 1", "Skip\nHop 2", "Skip\nHop 3", "Skip\nHop 4"]
    c1_hops = [exp_c["C1_1pass_baseline_for_skip_forks"]["max_edge_distance_secondary_generation_C"]] + [
        exp_c["C1_intermediate_skip_forks"][f"skip_accepted_event_{k}"]["max_edge_distance_secondary_generation_C"]
        for k in (1, 2, 3, 4)
    ]
    c2_hops = [c2["max_edge_distance_secondary_generation_C"]] + [
        exp_c["C2_intermediate_skip_forks"][f"skip_stage_{k}"]["max_edge_distance_secondary_generation_C"]
        for k in (1, 2, 3, 4)
    ]
    xfk = np.arange(len(fk_labels))
    axes[1].bar(xfk - 0.18, c1_hops, width=0.35, color="#16a085", label="C1 Attenuating Chain")
    axes[1].bar(xfk + 0.18, c2_hops, width=0.35, color="#d35400", label="C2 Net-Amplifying Domino")
    axes[1].set_xticks(xfk)
    axes[1].set_xticklabels(fk_labels)
    axes[1].set_title("Exp C: Intermediate Skip-Fork Causal Necessity")
    axes[1].set_ylabel("Max Edge Hop Distance Reached")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(loc="upper right")

    # Panel C: C1 Attenuating Chain — Cumulative Outside-Seed R vs Subsequently Resolved Mismatch
    c1_tr = exp_c["C1_BW1_attenuating_chain"]["accepted_event_trace_C"][:25]
    idx_c1 = [e["causal_event_depth"] for e in c1_tr]
    cum_out_r = np.cumsum([e["outside_seed_generated_R"] for e in c1_tr])
    cum_prev_res = np.cumsum([e["previously_generated_mismatch_resolved"] for e in c1_tr])
    cur_L_c1 = [e["total_relational_L_after"] for e in c1_tr]
    axes[2].plot(idx_c1, cum_out_r, lw=2.0, color="#8e44ad", label="Cum. Outside-Seed Generated $R$")
    axes[2].plot(idx_c1, cum_prev_res, lw=2.0, color="#27ae60", label="Cum. Prev.-Generated Resolved")
    axes[2].plot(idx_c1, cur_L_c1, lw=1.8, ls=":", color="#2c3e50", label="Standing Graph $L$")
    axes[2].set_title("Exp C: Generation Followed by Accommodation (C1)")
    axes[2].set_xlabel("Accepted Post-Seed Event Depth (First 25 Events)")
    axes[2].set_ylabel("Mismatch Magnitude")
    axes[2].grid(alpha=0.25)
    axes[2].legend(loc="best")

    fig.tight_layout()
    p2_path = out_dir / "fig2_exp_c_causal_chains_and_skip_forks.png"
    fig.savefig(p2_path)
    plt.close(fig)
    created.append(p2_path.name)

    # -------------------------------------------------------------------------
    # FIGURE 3: Experiment D & Section 12 — Receiving Structure & Collective Rotation
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))
    dcases = exp_d["cases"]

    d_keys_c12 = [
        ("D1_sparse_loose", "Sparse C8\nLoose"),
        ("D2_sparse_tight", "Sparse C8\nTight"),
        ("D3_dense_loose", "Dense K8\nLoose"),
        ("D4_dense_tight", "Dense K8\nTight"),
    ]
    xd = np.arange(len(d_keys_c12))

    # Panel A: Collective Mean Resultant Rotation Angle (deg) for c=1 vs c=2
    rot_c1 = [dcases[f"{k}_c1"]["orientation_C"]["mean_resultant_rotation_deg"] for k, _ in d_keys_c12]
    rot_c2 = [dcases[f"{k}_c2"]["orientation_C"]["mean_resultant_rotation_deg"] for k, _ in d_keys_c12]
    axes[0].bar(xd - 0.18, rot_c1, width=0.35, color="#3498db", label="1 Interface Contact ($c=1$)")
    axes[0].bar(xd + 0.18, rot_c2, width=0.35, color="#2c3e50", label="2 Interface Contacts ($c=2$)")
    axes[0].set_xticks(xd)
    axes[0].set_xticklabels([lbl for _, lbl in d_keys_c12])
    axes[0].set_title("Exp D: Collective Rotation vs Density ($1/K$ Stiffness)")
    axes[0].set_ylabel("Receiving Mean Resultant Rotation (deg)")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(loc="upper right")

    # Panel B: Rigid Collective Reorientation Fraction (Procrustes Q_recv vs Deformation)
    rig_c1 = [dcases[f"{k}_c1"]["orientation_C"]["rigid_collective_reorientation_fraction"] for k, _ in d_keys_c12]
    rig_c2 = [dcases[f"{k}_c2"]["orientation_C"]["rigid_collective_reorientation_fraction"] for k, _ in d_keys_c12]
    axes[1].bar(xd - 0.18, rig_c1, width=0.35, color="#1abc9c", label="$c=1$ Rigid Fraction")
    axes[1].bar(xd + 0.18, rig_c2, width=0.35, color="#16a085", label="$c=2$ Rigid Fraction")
    axes[1].set_ylim(0.0, 1.05)
    axes[1].set_xticks(xd)
    axes[1].set_xticklabels([lbl for _, lbl in d_keys_c12])
    axes[1].set_title("Sec 12: Rigid Collective Reorientation vs Deformation")
    axes[1].set_ylabel("Procrustes Rigid Rotation Fraction $\\in [0, 1]$")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(loc="lower right")

    # Panel C: Seed-Induced Internal Generated R across Contacts c=1, 2, 4 (Tight C8 vs Tight K8)
    cs_list = [1, 2, 4]
    xc = np.arange(len(cs_list))
    sp_tight_r = [dcases[f"D2_sparse_tight_c{c}"]["net_seed_induced_internal_generated_R"] for c in cs_list]
    dn_tight_r = [dcases[f"D4_dense_tight_c{c}"]["net_seed_induced_internal_generated_R"] for c in cs_list]
    axes[2].plot(xc, sp_tight_r, marker="o", lw=2.0, color="#e67e22", label="Sparse C8 Tight (8 edges)")
    axes[2].plot(xc, dn_tight_r, marker="s", lw=2.0, color="#c0392b", label="Dense K8 Tight (28 edges)")
    axes[2].set_xticks(xc)
    axes[2].set_xticklabels(["$c=1$", "$c=2$", "$c=4$"])
    axes[2].set_title("Exp D: Boundary Coupling Multiplicity vs Internal $R$")
    axes[2].set_xlabel("Interface Contact Multiplicity $c$")
    axes[2].set_ylabel("Seed-Induced Internal Generated $R$ ($C - S$)")
    axes[2].grid(alpha=0.25)
    axes[2].legend(loc="upper left")

    fig.tight_layout()
    p3_path = out_dir / "fig3_exp_d_receiving_structure_and_reorientation.png"
    fig.savefig(p3_path)
    plt.close(fig)
    created.append(p3_path.name)

    # -------------------------------------------------------------------------
    # FIGURE 4: Experiment E (Profile x Memory Heatmap) & Experiment F (Shells)
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.5))

    # Panel A: Heatmap of Max Secondary Edge Distance on BW1_4hop_chain across 7 Profiles x 3 Memory Regimes
    profs = [
        "P1_initiating_B1",
        "P2_complete_B1",
        "P3_total_relational",
        "P4_P1_and_B_positive",
        "P5_initiating_mean",
        "P6_initiating_pure",
        "P3_total_with_memory",
    ]
    short_p = ["P1", "P2", "P3_rel", "P4_B>0", "P5_mean", "P6_pure", "P3_mem"]
    mregs = ["none", "fixed_gamma05", "EMA025_gamma05"]
    mat = np.zeros((len(profs), len(mregs)))
    for i, pn in enumerate(profs):
        for j, mr in enumerate(mregs):
            mat[i, j] = exp_e["profile_memory_grid"]["BW1_4hop_chain"][pn][mr]["max_edge_distance_secondary_gen"]

    im = axes[0].imshow(mat, cmap="YlOrRd", aspect="auto", vmin=0, vmax=4)
    axes[0].set_xticks(range(len(mregs)))
    axes[0].set_xticklabels(["No Mem", "Fixed $\\gamma=0.5$", "EMA $\\eta=0.25$"])
    axes[0].set_yticks(range(len(profs)))
    axes[0].set_yticklabels(short_p)
    for i in range(len(profs)):
        for j in range(len(mregs)):
            sd_ok = exp_e["profile_memory_grid"]["BW1_4hop_chain"][profs[i]][mregs[j]]["seed_accepted"]
            txt = f"{int(mat[i, j])}" if sd_ok else "Rej"
            axes[0].text(j, i, txt, ha="center", va="center", color="black", fontsize=8.5, fontweight="bold")
    fig.colorbar(im, ax=axes[0], fraction=0.046, pad=0.04, label="Max Secondary Hop")
    axes[0].set_title("Exp E: BW1-Chain Secondary Hop Depth")

    # Panel B: F1 Coexistence of Global Mismatch Descent with Outer-Shell Mismatch Generation
    f1_snaps = exp_f["F1_compact_global_descent_with_outer_generation"]["snapshots"]
    ev_x = [s["event_index"] for s in f1_snaps]
    glob_l = [s["global_relational_L"] for s in f1_snaps]
    s0_l = [s["disjoint_edge_shells"]["S_0"]["total_L"] for s in f1_snaps]
    outer_l = [
        sum(v["total_L"] for k, v in s["disjoint_edge_shells"].items() if k != "S_0")
        for s in f1_snaps
    ]
    axes[1].plot(ev_x, glob_l, marker="o", lw=2.0, color="#2c3e50", label="Global $L$ ($2.0 \\to 1.41$, net $< 0$)")
    axes[1].plot(ev_x, s0_l, marker="s", lw=1.8, ls="--", color="#2980b9", label="Seed Shell $S_0$")
    axes[1].plot(ev_x, outer_l, marker="^", lw=2.0, color="#c0392b", label="Outer Shells $S_{\\geq 1}$ ($0 \\to +0.11 > 0$)")
    axes[1].axhline(glob_l[0], color="gray", ls=":", lw=1.0)
    axes[1].set_title("Exp F: Global Descent + Outward Secondary Gen (F1)")
    axes[1].set_xlabel("Event Index")
    axes[1].set_ylabel("Disjoint Shell Mismatch $L$")
    axes[1].grid(alpha=0.25)
    axes[1].legend(loc="best")

    # Panel C: F2 4-Stage Domino Outward Disjoint Shell Wave (S_0..S_4)
    f2_snaps = exp_f["F2_domino_4stage_outward_shell_amplification"]["snapshots"]
    ev2_x = [s["event_index"] for s in f2_snaps]
    colors_sh = ["#2c3e50", "#e74c3c", "#e67e22", "#27ae60", "#8e44ad"]
    for d_sh in range(5):
        vals = [s["disjoint_edge_shells"][f"S_{d_sh}"]["total_L"] for s in f2_snaps]
        axes[2].plot(ev2_x, vals, marker="o", lw=1.8, color=colors_sh[d_sh], label=f"Shell $S_{d_sh}$")
    axes[2].set_title("Exp F: Outward Shell Wave on 4-Stage Domino (F2)")
    axes[2].set_xlabel("Event Index (0=Pre, 1=Seed, 2..5=Stages 1..4)")
    axes[2].set_ylabel("Disjoint Shell Total Mismatch $L(S_d)$")
    axes[2].grid(alpha=0.25)
    axes[2].legend(loc="upper left", ncol=2)

    fig.tight_layout()
    p4_path = out_dir / "fig4_exp_ef_profiles_memory_and_regional_shells.png"
    fig.savefig(p4_path)
    plt.close(fig)
    created.append(p4_path.name)

    # -------------------------------------------------------------------------
    # FIGURE 5: Experiment G — Schedule Orders, Random Seeds, & Continuation Trees
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    # Panel A: Domino 1-Pass vs 5-Pass Max Hop by Schedule Order
    ord_lbls = ["Forward\nOutward", "Reverse\nInward", "Interleaved\nOdd-Even"]
    xo = np.arange(3)
    p1_hops = [
        exp_g["domino_schedule_order_1pass_max_hop"]["forward_1pass"],
        exp_g["domino_schedule_order_1pass_max_hop"]["reverse_1pass"],
        exp_g["domino_schedule_order_1pass_max_hop"]["interleaved_1pass"],
    ]
    p5_hops = [
        exp_g["domino_schedule_order_5pass_max_hop"]["forward_5pass"],
        exp_g["domino_schedule_order_5pass_max_hop"]["reverse_5pass"],
        exp_g["domino_schedule_order_5pass_max_hop"]["interleaved_5pass"],
    ]
    axes[0].bar(xo - 0.18, p1_hops, width=0.35, color="#f39c12", label="1-Pass Budget")
    axes[0].bar(xo + 0.18, p5_hops, width=0.35, color="#27ae60", label="5-Pass Budget")
    axes[0].set_xticks(xo)
    axes[0].set_xticklabels(ord_lbls)
    axes[0].set_title("Exp G: Schedule Order Speed vs Attractor Invariance")
    axes[0].set_ylabel("Max Secondary Edge Hop Reached")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(loc="lower right")

    # Panel B: 10 Random Seed Schedule Permutations (Final L on C1 & C2)
    rseeds = exp_g["ten_random_seed_permutations"]
    sx = np.arange(1, len(rseeds) + 1)
    c1_fl = [r["C1_final_L"] for r in rseeds]
    c2_fl = [r["C2_final_L"] for r in rseeds]
    ax2_twin = axes[1].twinx()
    l1 = axes[1].plot(sx, c1_fl, marker="o", lw=1.8, color="#2980b9", label="C1 Final $L$ (8 passes)")
    l2 = ax2_twin.plot(sx, c2_fl, marker="s", lw=1.8, color="#c0392b", label="C2 Domino Final $L$ (5 passes)")
    axes[1].set_xlabel("Random Permutation Seed Index (1..10)")
    axes[1].set_ylabel("C1 Final $L$", color="#2980b9")
    ax2_twin.set_ylabel("C2 Domino Final $L$", color="#c0392b")
    ax2_twin.set_ylim(20.0, 24.0)
    axes[1].set_title("Exp G: 10 Random Schedule Permutations")
    axes[1].grid(alpha=0.25)
    lines_all = l1 + l2
    axes[1].legend(lines_all, [l.get_label() for l in lines_all], loc="center right")

    # Panel C: Continuation Tree Path Counts (Branch C vs Branch S)
    trees = exp_g["continuation_trees_depth4"]
    t_names = ["BW3 Domino\nBranch C", "BW3 Domino\nBranch S", "BW1 Chain\nBranch C", "BW1 Chain\nBranch S"]
    t_keys = ["BW3_domino_Branch_C", "BW3_domino_Branch_S", "BW1_chain_Branch_C", "BW1_chain_Branch_S"]
    tot_paths = [trees[k]["maximal_continuation_paths"] for k in t_keys]
    gen_paths = [trees[k]["paths_with_outside_seed_generation"] for k in t_keys]
    xt = np.arange(len(t_keys))
    axes[2].bar(xt - 0.18, tot_paths, width=0.35, color="#34495e", label="Maximal Admissible Paths")
    axes[2].bar(xt + 0.18, gen_paths, width=0.35, color="#e74c3c", label="Paths w/ Outside-Seed Gen")
    axes[2].set_xticks(xt)
    axes[2].set_xticklabels(t_names)
    axes[2].set_title("Exp G: Short-Horizon Continuation Trees")
    axes[2].set_ylabel("Path Count")
    axes[2].grid(axis="y", alpha=0.25)
    axes[2].legend(loc="upper left")

    fig.tight_layout()
    p5_path = out_dir / "fig5_exp_g_scheduling_trees_and_recurrence.png"
    fig.savefig(p5_path)
    plt.close(fig)
    created.append(p5_path.name)

    return created
