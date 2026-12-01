#!/usr/bin/env python3
"""
Master deterministic execution script for LCO Implementation Research — Phase 1.

Runs:
  1. Fixtures A, B, C, D, E, F (Sections 7–12)
  2. Section 14 Phase B1 Frozen Proposal Comparisons
  3. Section 15 Pluggable Acceptance Policy Experiments
  4. Event-level / proposal-level replay ledger export for independent peer audit
  5. Diagnostic multi-panel figures (Deliverable #16)
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
sys.dont_write_bytecode = True
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

from lco_foundations.fixtures_ab import (
    run_fixture_a_constraint_count,
    run_fixture_b_coherence_fixed_degree,
)
from lco_foundations.fixtures_cd import (
    run_fixture_c_connected_dependencies,
    run_fixture_d_memory_types,
)
from lco_foundations.fixtures_ef import (
    run_fixture_e_asymmetric_alignment,
    run_fixture_f_effective_gamma,
)
from lco_foundations.policy_experiments import (
    run_section14_phase_b1_frozen_comparisons,
    run_section15_acceptance_policy_experiments,
)


def _write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, sort_keys=False)


def _generate_figures(
    fig_dir: Path,
    res_a: dict[str, Any],
    res_b: dict[str, Any],
    res_c: dict[str, Any],
    res_d: dict[str, Any],
    res_e: dict[str, Any],
    res_f: dict[str, Any],
    res_s14: dict[str, Any],
    res_s15: dict[str, Any],
) -> list[str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "figure.dpi": 150,
    })
    saved: list[str] = []

    # -------------------------------------------------------------------------
    # Figure 1: Fixture A — Constraint Count Scaling vs Averaging Dilution
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    ks = [r["k"] for r in res_a["summary_at_theta_90deg"]]

    # Panel A: Angular curves of Total Delta L vs Mean Delta Lbar across k
    ax = axes[0]
    for k_show in [1, 4, 12, 24, 48]:
        rows = res_a["curves_by_k"][str(k_show)]["all_angles"]
        ax.plot([r["theta_deg"] for r in rows], [r["delta_L_total"] for r in rows], lw=1.8, label=f"Total $\\Delta L$ ($k={k_show}$)")
    ax.set_xlabel("Central perturbation angle $\\theta$ (deg)")
    ax.set_ylabel("Resolved total mismatch $\\Delta L = k(1-\\cos\\theta)$")
    ax.set_title("A1. Extensive Total Resistance Scales Linearly With $k$")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left")

    # Panel B: Response at theta = 90 deg across aggregations vs k
    ax = axes[1]
    s90 = res_a["summary_at_theta_90deg"]
    ax.plot(ks, [r["delta_L_total"] for r in s90], "o-", lw=2.0, label="Resolved total $\\Delta L = k$")
    ax.plot(ks, [r["delta_b1_affected_star_leaves_deg1"] for r in s90], "s--", lw=1.6, label="Affected B1 (deg-1 leaves)")
    ax.plot(ks, [r["delta_b1_affected_leaves_deg_k"] for r in s90], "d-.", lw=1.8, label="Affected B1 ($k$-reg leaves $\\to 2$)")
    ax.plot(ks, [r["delta_b1_initiating_gamma0"] for r in s90], "^-", lw=1.8, label="Initiating B1 ($\\gamma=0 \\to 1$)")
    ax.plot(ks, [r["delta_L_mean_rel"] for r in s90], "k:", lw=1.8, label="Pure mean $\\Delta\\bar{L} = 1$")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(ks)
    ax.set_xticklabels([str(k) for k in ks])
    ax.set_xlabel("Resolved constraint count $k$")
    ax.set_ylabel("Score / mismatch increase at $\\theta = 90^\\circ$ (log)")
    ax.set_title("A2. Which Aggregations Preserve vs Erase $k$?")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="upper left")

    # Panel C: Artificial (k+1)-slot dummy dispersion in upstream LCO at gamma = 0
    ax = axes[2]
    ax.plot(ks, [r["delta_b1_combined_disp_gamma0"] for r in s90], "ro-", lw=2.0, label="Upstream $(k+1)$-slot $\\mathrm{Disp}$ ($\\gamma=0$)")
    ax.plot(ks, [r["delta_disp_rel"] for r in s90], "b--", lw=1.8, label="Pure $k$-slot $\\mathrm{Disp}_{\\mathrm{rel}} = 0$")
    ax.plot(ks, [r["delta_explicit_mem_gamma025"] / (k + 1.0) for r, k in zip(s90, ks)], "g^-", lw=1.6, label="Explicit memory share $\\gamma/(k+1)$ ($\\gamma=0.25$)")
    ax.set_xscale("log", base=2)
    ax.set_xticks(ks)
    ax.set_xticklabels([str(k) for k in ks])
    ax.set_xlabel("Resolved constraint count $k$")
    ax.set_ylabel("Dispersion / memory contribution at $\\theta = 90^\\circ$")
    ax.set_title("A3. $(k+1)$-Slot Dilution & Dummy Dispersion Artifact")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right")

    fig.tight_layout()
    p1 = fig_dir / "fig1_fixture_a_constraint_scaling.png"
    fig.savefig(p1)
    plt.close(fig)
    saved.append(str(p1))

    # -------------------------------------------------------------------------
    # Figure 2: Fixture B — Fixed Degree (k=12) Organization & Resultant Loss
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    cfgs = res_b["configurations"]

    # Panel A: Matched-resultant pair ||r|| = 6.0 (B3 wide cone vs B4 opposing 9v3)
    ax = axes[0]
    for key, lbl, col, ls in [
        ("B3_wide_cone_60deg", "B3 Wide Cone ($\\|r\\|=6$)", "#1f77b4", "-"),
        ("B4_opposing_9_vs_3", "B4 Opposing 9v3 ($\\|r\\|=6$)", "#d62728", "--"),
    ]:
        rows = cfgs[key]["plane_curves"]["in_spread_e1"]
        ths = [r["theta_deg"] for r in rows]
        ax.plot(ths, [r["delta_L"] for r in rows], color=col, ls=ls, lw=2.2, label=f"{lbl}: $\\Delta L$")
        ax.plot(ths, [r["R"] for r in rows], color=col, ls=":", lw=1.8, label=f"{lbl}: $R$ (collateral)")
    ax.set_xlabel("Rotation angle $\\theta$ in $e_1$ plane (deg)")
    ax.set_ylabel("Mismatch response")
    ax.set_title("B1. Identical $\\Delta L$, Distinct Collateral Resistance $R$")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left")

    # Panel B: Matched zero-resultant pair ||r|| = 0 (B5 bipolar 6v6 vs B6 octahedral)
    ax = axes[1]
    for key, plane, lbl in [
        ("B5_bipolar_6_vs_6", "in_spread_e1", "B5 Bipolar 6v6 ($e_1$ plane)"),
        ("B6_octahedral_frustrated", "in_spread_e1", "B6 Octahedral ($e_1$ in-axis)"),
        ("B6_octahedral_frustrated", "out_of_spread_e3", "B6 Octahedral ($e_3$ orthogonal)"),
    ]:
        rows = cfgs[key]["plane_curves"][plane]
        ax.plot([r["theta_deg"] for r in rows], [r["delta_disp_rel"] for r in rows], lw=2.0, label=f"{lbl}: $\\Delta\\mathrm{{Disp}}$")
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.set_xlabel("Rotation angle $\\theta$ (deg)")
    ax.set_ylabel("$\\Delta\\mathrm{Disp}_{\\mathrm{rel}}$ (while $\\Delta L \\equiv 0$)")
    ax.set_title("B2. Zero Resultant ($\\Delta L=0$) Hides Anisotropic $\\Delta\\mathrm{Disp}$")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower left")

    # Panel C: Initial vs post-sign-flip curable mismatch across B1..B7
    ax = axes[2]
    b_names = ["B1_coh", "B2_c30", "B3_c60", "B4_9v3", "B5_6v6", "B6_oct", "B7_tr6v6"]
    full_keys = [
        "B1_fully_coherent", "B2_mild_cone_30deg", "B3_wide_cone_60deg",
        "B4_opposing_9_vs_3", "B5_bipolar_6_vs_6", "B6_octahedral_frustrated", "B7_transport_frustrated_6_vs_6",
    ]
    x = np.arange(len(full_keys))
    init_Ls = [cfgs[k]["initial"]["total_L"] for k in full_keys]
    cured_Ls = [cfgs[k]["min_mismatch_after_beneficial_sign_flips"] for k in full_keys]
    ax.bar(x - 0.18, init_Ls, width=0.35, label="Initial $L_0$")
    ax.bar(x + 0.18, cured_Ls, width=0.35, label="After beneficial sign flips")
    ax.set_xticks(x)
    ax.set_xticklabels(b_names, rotation=25)
    ax.set_ylabel("Total neighborhood mismatch $L$")
    ax.set_title("B3. Collinear Sign Frustration vs Transverse Spread")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend()

    fig.tight_layout()
    p2 = fig_dir / "fig2_fixture_b_coherence_organization.png"
    fig.savefig(p2)
    plt.close(fig)
    saved.append(str(p2))

    # -------------------------------------------------------------------------
    # Figure 3: Fixtures C & D — Connected Scope Relaxation & Memory Separation
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: Scope 1 vs Scope 2 vs Scope 3a (free) vs Scope 3b (1 pinned node)
    ax = axes[0]
    g_keys = [
        "chain_P7_center_v3",
        "tree_binary_7",
        "matched_3reg_prism_clustered",
        "matched_3reg_K33_triangle_free",
        "clique_K5",
    ]
    g_lbls = ["Chain $P_7$", "Tree $T_7$", "Prism (3-reg)", "$K_{3,3}$ (3-reg)", "Clique $K_5$"]
    xg = np.arange(len(g_keys))
    w = 0.20
    ax.bar(xg - 1.5 * w, [res_c["graphs"][k]["scope_1_focal_only"]["delta_L"] for k in g_keys], w, label="Scope 1: Focal only")
    ax.bar(xg - 0.5 * w, [res_c["graphs"][k]["scope_2_1hop_patch"]["delta_L"] for k in g_keys], w, label="Scope 2: 1-hop patch")
    ax.bar(xg + 0.5 * w, [res_c["graphs"][k]["scope_3a_2hop_free_boundary"]["delta_L"] for k in g_keys], w, label="Scope 3a: 2-hop free")
    ax.bar(xg + 1.5 * w, [res_c["graphs"][k]["scope_3b_full_patch_with_1_pinned_boundary"]["delta_L"] for k in g_keys], w, label="Scope 3b: 1 pin")
    ax.set_xticks(xg)
    ax.set_xticklabels(g_lbls, rotation=20)
    ax.set_ylabel("Net $\\Delta L$ for $90^\\circ$ focal rotation")
    ax.set_title("C1. Patch Scope, Boundary Pinning, & Clustering")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend()

    # Panel B: D1 Structural Memory Restoration vs Contagion Cost in Cliques K_n
    ax = axes[1]
    d1_rows = res_d["D1_structural_memory"]["clique_scaling"]
    ks_d1 = [r["degree_k"] for r in d1_rows]
    ax.plot(ks_d1, [r["restore_v0_to_cluster"]["delta_L"] for r in d1_rows], "go-", lw=2.0, label="Restore perturbed $v_0$ ($\\Delta L < 0$)")
    ax.plot(ks_d1, [r["neighbor_v1_conforms_to_perturbed_v0"]["delta_L"] for r in d1_rows], "rs-", lw=2.0, label="Neighbor contagion ($\\Delta L > 0$ for $k\\geq 2$)")
    ax.plot(ks_d1, [r["collective_rigid_rotation_delta_L"] for r in d1_rows], "k--", lw=1.6, label="Collective rigid rotation ($\\Delta L = 0$)")
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xlabel("Internal clique degree $k = n - 1$")
    ax.set_ylabel("Net mismatch change $\\Delta L$ ($60^\\circ$ perturbation)")
    ax.set_title("D1. Structural Memory Restores Local Outliers Only")
    ax.grid(True, alpha=0.3)
    ax.legend()

    # Panel C: D3 Hidden Substructure (Clique vs Dangling Leaves)
    ax = axes[2]
    d3_rows = res_d["D3_hidden_relational_structure"]
    mh = [r["hidden_node_count"] for r in d3_rows]
    ax.plot(mh, [r["coarse_apparent_delta_L"] for r in d3_rows], "k:", lw=2.0, label="Coarse visible $\\Delta L$ (= 2)")
    ax.plot(mh, [r["full_frozen_delta_L_hidden_clique"] for r in d3_rows], "bo-", lw=2.0, label="Full frozen $\\Delta L$ ($2+m$)")
    ax.plot(mh, [r["full_relaxed_delta_L_bridged_hidden_clique"] for r in d3_rows], "md-", lw=2.0, label="Relaxed bridged hidden $K_m$")
    ax.plot(mh, [r["full_relaxed_delta_L_floating_hidden_clique"] for r in d3_rows], "gs--", lw=1.8, label="Relaxed floating $K_m$ ($\\to 2$!)")
    ax.set_xlabel("Unresolved hidden neighbor count $m$")
    ax.set_ylabel("Net $\\Delta L$ for $90^\\circ$ focal rotation")
    ax.set_title("D3. Hidden Resistance Requires Anchored Substructure")
    ax.grid(True, alpha=0.3)
    ax.legend()

    fig.tight_layout()
    p3 = fig_dir / "fig3_fixture_cd_connected_and_memory.png"
    fig.savefig(p3)
    plt.close(fig)
    saved.append(str(p3))

    # -------------------------------------------------------------------------
    # Figure 4: Fixtures E & F — Asymmetric Alignment & Coarse-Grained Gamma
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: Fixture E mean angular shifts of A vs B across scenarios (Resolved Total Policy)
    ax = axes[0]
    e_keys = [
        "E1_symmetric_control_K6_vs_K6",
        "E2_size_asymmetry_K8_vs_K2",
        "E3_size_asymmetry_K8_vs_K4",
        "E4_coherence_asymmetry_cohK6_vs_dispK6",
        "E5_connectivity_cliqueK8_vs_starLeafS8",
        "E6_counterexample_starHubS10_vs_cliqueK5",
        "E7_counterexample_antipodal_standoff_K10_vs_K4",
    ]
    e_short = ["E1:K6/K6", "E2:K8/K2", "E3:K8/K4", "E4:Coh/Disp", "E5:K8/S8lf", "E6:S10hub/K5", "E7:Antipod"]
    xe = np.arange(len(e_keys))
    sh_a = [res_e["scenarios"][k]["refinement_resolved_total_policy"]["mean_shift_A_deg"] for k in e_keys]
    sh_b = [res_e["scenarios"][k]["refinement_resolved_total_policy"]["mean_shift_B_deg"] for k in e_keys]
    ax.bar(xe - 0.18, sh_a, 0.35, label="Mean shift of $A$ (deg)")
    ax.bar(xe + 0.18, sh_b, 0.35, label="Mean shift of $B$ (deg)")
    ax.set_xticks(xe)
    ax.set_xticklabels(e_short, rotation=25)
    ax.set_ylabel("Mean angular reconfiguration (deg)")
    ax.set_title("E. Asymmetric Alignment & Counterexamples")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend()

    # Panel B: Fixture F1 — Exact gamma_eff = k_omit vs double-counting error across resolutions
    ax = axes[1]
    f1 = res_f["F1_aligned_fixed_resolution_sweep"]
    k_rets = [r["k_retained"] for r in f1]
    ax.plot(k_rets, [r["calibrated_gamma_eff_total"] for r in f1], "bo-", lw=2.0, label="Calibrated $\\gamma_{\\mathrm{eff}}^{\\mathrm{tot}} = k_{\\mathrm{omit}}$")
    ax.plot(k_rets, [r["heldout_max_abs_error_total_delta_L"] for r in f1], "g^-", lw=1.8, label="Held-out max $|\\mathrm{err}|$ (partitioned)")
    ax.plot(k_rets, [r["double_counting_heldout_mean_overprediction"] for r in f1], "rs--", lw=1.8, label="Double-counted overprediction")
    ax.axhline(1.0, color="gray", ls=":", label="Upstream $\\gamma \\leq 1$ bound")
    ax.set_xlabel("Coarse retained constraints $k_{\\mathrm{ret}}$ ($k_{\\mathrm{full}}=24$)")
    ax.set_ylabel("$\\gamma_{\\mathrm{eff}}$ / Held-out $\\Delta L$ error")
    ax.set_title("F1. Exact Omitted Drag & Double-Counting Error")
    ax.grid(True, alpha=0.3)
    ax.legend()

    # Panel C: Fixture F3 — Compliant omitted substructure breaks (1 - cos theta) shape!
    ax = axes[2]
    f3_rows = res_f["F3_compliant_omitted_substructure"]["angle_sweep_comparison"]
    degs = [r["theta_deg"] for r in f3_rows]
    ax.plot(degs, [r["frozen_omitted_delta_L"] for r in f3_rows], "k:", lw=1.8, label="Frozen omitted $6(1-\\cos\\theta)$")
    ax.plot(degs, [r["true_relaxed_omitted_delta_L"] for r in f3_rows], "bo-", lw=2.2, label="True compliant $12(1-\\cos(\\theta/2))$")
    ax.plot(degs, [r["scalar_gamma_pred_delta_L"] for r in f3_rows], "r--", lw=2.0, label="Best scalar $\\gamma_{\\mathrm{eff}}(1-\\cos\\theta)$")
    ax.set_xlabel("Perturbation angle $\\theta$ (deg)")
    ax.set_ylabel("Omitted substructure $\\Delta L$")
    ax.set_title("F3. Compliant Omitted Substructure Nonlinearity")
    ax.grid(True, alpha=0.3)
    ax.legend()

    fig.tight_layout()
    p4 = fig_dir / "fig4_fixture_ef_alignment_and_gamma.png"
    fig.savefig(p4)
    plt.close(fig)
    saved.append(str(p4))

    # -------------------------------------------------------------------------
    # Figure 5: Sections 14 & 15 — Frozen Metric Divergences & Policy Trajectories
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.6))

    # Panel A: Frozen Witness W1..W5 normalized deltas across metrics
    ax = axes[0]
    w_keys = list(res_s14["frozen_witness_catalog"].keys())
    w_short = ["W1:Unan", "W2:DispMode", "W3:DispFlip", "W4:DegAsym", "W5:MemComp"]
    xw = np.arange(len(w_keys))
    bw = 0.24
    d_b1_init = [res_s14["frozen_witness_catalog"][k]["metrics"]["1_phase_b1_initiating_score_delta"] for k in w_keys]
    d_b1_aff = [res_s14["frozen_witness_catalog"][k]["metrics"]["6a_complete_affected_b1_score_delta"] for k in w_keys]
    d_tot_L = [res_s14["frozen_witness_catalog"][k]["metrics"]["2_resolved_total_mismatch_delta_L"] for k in w_keys]
    ax.bar(xw - bw, d_b1_init, bw, label="$\\Delta C_{\\mathrm{B1, init}}$")
    ax.bar(xw, d_b1_aff, bw, label="$\\Delta C_{\\mathrm{B1, affected}}$")
    ax.bar(xw + bw, d_tot_L, bw, label="Resolved $\\Delta L$")
    ax.axhline(0.0, color="k", lw=1.0)
    ax.set_xticks(xw)
    ax.set_xticklabels(w_short, rotation=15)
    ax.set_ylabel("Score / mismatch change ($<0$ improves, $>0$ worsens)")
    ax.set_title("S14. Constructive Divergence Witnesses (Sign Inversions!)")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend()

    # Panel B: Section 15 Final Total Mismatch & Accepted Event Counts Across 5 Policies
    ax = axes[1]
    tb1 = res_s15["testbeds"]["M1_irregular_16node_no_explicit_memory"]["policy_trajectories"]
    tb2 = res_s15["testbeds"]["M2_irregular_16node_fixed_memory_gamma025"]["policy_trajectories"]
    p_names_1 = list(tb1.keys())
    p_names_2 = list(tb2.keys())
    p_short = ["B1 Init", "B1 Affected", "Resolved $\\Delta L$", "Pure Mean+Disp", "Zero-$R$ Pareto"]
    xp = np.arange(len(p_short))
    ax.bar(xp - 0.18, [tb1[k]["final_total_L"] for k in p_names_1], 0.35, label="M1 ($\\gamma=0$) Final $L_T$")
    ax.bar(xp + 0.18, [tb2[k]["final_total_L"] for k in p_names_2], 0.35, label="M2 ($\\gamma=0.25$) Final $L_T$")
    ax.set_xticks(xp)
    ax.set_xticklabels(p_short, rotation=20)
    ax.set_ylabel("Final resolved relational mismatch $L_T$")
    ax.set_title("S15. Policy Outcomes on Matched Irregular Network")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend()

    fig.tight_layout()
    p5 = fig_dir / "fig5_phase_b1_vs_policies.png"
    fig.savefig(p5)
    plt.close(fig)
    saved.append(str(p5))

    return saved


def build_reproducibility_manifest(pkg_dir: Path, extra_notes: dict[str, Any]) -> Path:
    files_hashed: dict[str, str] = {}
    for p in sorted(pkg_dir.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "reproducibility_manifest.json":
            rel = p.relative_to(pkg_dir).as_posix()
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            files_hashed[rel] = h

    manifest = {
        "package": "lco_phase1_foundations",
        "phase": "LCO Implementation Research — Phase 1",
        "python_version": sys.version,
        "numpy_version": np.__version__,
        "matplotlib_version": matplotlib.__version__,
        "upstream_revisions": {
            "projects_theory_rcf": "57af06b5ac7c73b66839f70ebba3293399a1c880",
            "projects_theory_rcmt": "666ed97aaa1d11f82d0a9881e99bb0c9cae2d225",
            "workspace_rcf": "c419353214ee83d83376747064912544aee257b9",
            "workspace_rcmt": "842669de01485ab018bbc910939cdb988ae3f6df",
        },
        "deterministic_seeds": {
            "fixture_f_calibration": 20261201,
            "fixture_f_heldout_test": 20261202,
            "section15_testbed_init": 20261501,
            "section15_exogenous_schedule": 20261599,
        },
        "summary_checks": extra_notes,
        "file_sha256": files_hashed,
    }
    mpath = pkg_dir / "reproducibility_manifest.json"
    _write_json(mpath, manifest)
    return mpath


def main() -> None:
    results_dir = PKG_DIR / "results"
    figures_dir = PKG_DIR / "figures"
    results_dir.mkdir(parents=True, exist_ok=True)

    res_a = run_fixture_a_constraint_count()
    res_b = run_fixture_b_coherence_fixed_degree()
    res_c = run_fixture_c_connected_dependencies()
    res_d = run_fixture_d_memory_types()
    res_e = run_fixture_e_asymmetric_alignment()
    res_f = run_fixture_f_effective_gamma()
    res_s14 = run_section14_phase_b1_frozen_comparisons()
    res_s15 = run_section15_acceptance_policy_experiments()

    _write_json(results_dir / "fixture_a_constraint_count.json", res_a)
    _write_json(results_dir / "fixture_b_coherence_fixed_degree.json", res_b)
    _write_json(results_dir / "fixture_c_connected_dependencies.json", res_c)
    _write_json(results_dir / "fixture_d_memory_experiments.json", res_d)
    _write_json(results_dir / "fixture_e_asymmetric_alignment.json", res_e)
    _write_json(results_dir / "fixture_f_effective_gamma.json", res_f)
    _write_json(results_dir / "section14_phase_b1_comparisons.json", res_s14)
    _write_json(results_dir / "section15_policy_experiments.json", res_s15)

    # Export compact event-level / witness-level JSONL.gz replay bundle
    ledger_path = results_dir / "reproducible_evaluations_ledger.jsonl.gz"
    with gzip.open(ledger_path, "wt", encoding="utf-8") as gz:
        for w_name, w_rec in res_s14["frozen_witness_catalog"].items():
            gz.write(json.dumps({"record_type": "section14_witness", "id": w_name, **w_rec}) + "\n")
        for tb_name, tb_rec in res_s15["testbeds"].items():
            gz.write(json.dumps({"record_type": "section15_testbed", "id": tb_name, **tb_rec}) + "\n")
        for s_name, s_rec in res_e["scenarios"].items():
            gz.write(json.dumps({"record_type": "fixture_e_scenario", "id": s_name, **s_rec}) + "\n")

    figs = _generate_figures(figures_dir, res_a, res_b, res_c, res_d, res_e, res_f, res_s14, res_s15)

    summary_checks = {
        "fixture_a_max_total_err": res_a["max_total_mismatch_identity_error"],
        "fixture_a_max_mean_err": res_a["max_mean_mismatch_identity_error"],
        "fixture_b_max_resultant_err": res_b["max_resultant_identity_error"],
        "fixture_d2_history_indep_bit_exact": res_d["D2_historical_memory"]["history_independent_evaluator_bit_identical"],
        "figures_generated": len(figs),
    }
    build_reproducibility_manifest(PKG_DIR, summary_checks)
    print(json.dumps(summary_checks, indent=2))


if __name__ == "__main__":
    main()
