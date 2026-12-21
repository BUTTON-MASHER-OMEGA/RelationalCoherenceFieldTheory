"""Pre-registered statistical analysis for Phase 4E paired experiment.

Computes:
1. Gate 0: Disconnected-twin zero-leakage verification across 12/12 environments.
2. Test 1 (Paired sensitivity): Signed paired differences (exact 2^12 sign-flip permutation
   test + 10,000-resample paired bootstrap 95% CI) and unsigned O(4)-invariant spectral
   divergences normalized by between-environment dispersion.
3. Test 2 (New-background bit decoding): Fixed zero-parameter witness (sign of chi) and
   Leave-One-Environment-Out (LOEO) 1D & multivariate ridge-linear classifiers evaluated
   strictly on single runs without twin centering, tested against the exact 2^12 = 4,096
   environment-level label-swap permutation null plus an explicit null control and
   cluster-bootstrap 95% CI.
4. Schedule memory (hysteresis) vs. initial-state bit comparison.
"""
import os
import sys

sys.dont_write_bytecode = True
for _k in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_k] = "1"

import csv
import json
from itertools import product
from pathlib import Path
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
ALL_SIGN_FLIPS = np.array(list(product([1.0, -1.0], repeat=12)), dtype=np.float64)  # (4096, 12)
ALL_BIT_SWAPS = np.array(list(product([0, 1], repeat=12)), dtype=int)  # (4096, 12)


def load_trials() -> list[dict]:
    with (OUT_DIR / "trials.csv").open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def exact_paired_signflip_pvalue(diffs: np.ndarray) -> float:
    """Exact two-sided paired sign-flip p-value across all 2^12 = 4,096 flips."""
    assert len(diffs) == 12
    obs = abs(float(np.mean(diffs)))
    null_means = np.abs((ALL_SIGN_FLIPS @ diffs) / 12.0)
    return float(np.mean(null_means >= obs - 1e-15))


def paired_bootstrap_ci(diffs: np.ndarray, n_boot: int = 10000, seed: int = 40501) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(diffs), size=(n_boot, len(diffs)))
    means = diffs[idx].mean(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return float(lo), float(hi)


def fixed_witness_accuracy(y0: np.ndarray, y1: np.ndarray) -> dict:
    """Zero-parameter fixed witness: predict B=0 if chi > 0, B=1 if chi < 0 (ties = 0.5)."""
    def score_vec(v_b0: np.ndarray, v_b1: np.ndarray) -> float:
        c0 = np.where(v_b0 > 0, 1.0, np.where(v_b0 < 0, 0.0, 0.5))
        c1 = np.where(v_b1 < 0, 1.0, np.where(v_b1 > 0, 0.0, 0.5))
        return float(np.sum(c0) + np.sum(c1))

    correct_24 = score_vec(y0, y1)
    acc = correct_24 / 24.0

    # Exact two-sided permutation p-value over all 4,096 environment-level bit swaps
    # Under swap s_e in {0, 1}, if s_e == 1 we swap (y0[e], y1[e])
    null_correct = np.zeros(len(ALL_BIT_SWAPS), dtype=np.float64)
    c0_orig = np.where(y0 > 0, 1.0, np.where(y0 < 0, 0.0, 0.5)) + np.where(
        y1 < 0, 1.0, np.where(y1 > 0, 0.0, 0.5)
    )
    c0_swap = np.where(y1 > 0, 1.0, np.where(y1 < 0, 0.0, 0.5)) + np.where(
        y0 < 0, 1.0, np.where(y0 > 0, 0.0, 0.5)
    )
    for k_idx, sw in enumerate(ALL_BIT_SWAPS):
        null_correct[k_idx] = np.sum(np.where(sw == 0, c0_orig, c0_swap))
    obs_dev = abs(correct_24 - 12.0)
    pval = float(np.mean(np.abs(null_correct - 12.0) >= obs_dev - 1e-12))

    # Environment-cluster bootstrap 95% CI on accuracy
    per_env_acc = 0.5 * c0_orig
    lo, hi = paired_bootstrap_ci(per_env_acc, seed=40502)
    return {
        "correct_out_of_24": correct_24,
        "denominator": 24,
        "accuracy": acc,
        "exact_perm_p_two_sided": pval,
        "cluster_boot_95ci": [lo, hi],
    }


def loeo_1d_threshold_decoder(y0: np.ndarray, y1: np.ndarray) -> dict:
    """Leave-One-Environment-Out 1D midpoint/polarity classifier on single held-out runs."""
    def eval_assignment(v0: np.ndarray, v1: np.ndarray) -> float:
        total_corr = 0.0
        for hold in range(12):
            mask = np.arange(12) != hold
            m0 = float(np.mean(v0[mask]))
            m1 = float(np.mean(v1[mask]))
            thr = 0.5 * (m0 + m1)
            polarity = 1.0 if m1 >= m0 else -1.0
            for true_b, val in ((0, v0[hold]), (1, v1[hold])):
                diff = polarity * (val - thr)
                if abs(diff) < 1e-15:
                    total_corr += 0.5
                else:
                    pred = 1 if diff > 0 else 0
                    total_corr += float(pred == true_b)
        return total_corr

    obs_corr = eval_assignment(y0, y1)
    null_corr = np.zeros(len(ALL_BIT_SWAPS), dtype=np.float64)
    for k_idx, sw in enumerate(ALL_BIT_SWAPS):
        v0 = np.where(sw == 0, y0, y1)
        v1 = np.where(sw == 0, y1, y0)
        null_corr[k_idx] = eval_assignment(v0, v1)

    # One-sided enrichment above null distribution (since LOEO learns polarity)
    pval = float(np.mean(null_corr >= obs_corr - 1e-12))

    # Per-environment accuracy vector for cluster bootstrap CI
    env_accs = np.zeros(12, dtype=np.float64)
    for hold in range(12):
        mask = np.arange(12) != hold
        m0, m1 = float(np.mean(y0[mask])), float(np.mean(y1[mask]))
        thr = 0.5 * (m0 + m1)
        pol = 1.0 if m1 >= m0 else -1.0
        c = 0.0
        for true_b, val in ((0, y0[hold]), (1, y1[hold])):
            diff = pol * (val - thr)
            c += 0.5 if abs(diff) < 1e-15 else float((1 if diff > 0 else 0) == true_b)
        env_accs[hold] = 0.5 * c
    lo, hi = paired_bootstrap_ci(env_accs, seed=40503)

    return {
        "correct_out_of_24": obs_corr,
        "denominator": 24,
        "accuracy": obs_corr / 24.0,
        "exact_perm_p": pval,
        "null_mean_accuracy": float(np.mean(null_corr) / 24.0),
        "cluster_boot_95ci": [lo, hi],
    }


def loeo_multifeature_ridge_decoder(X0: np.ndarray, X1: np.ndarray, reg: float = 1.0) -> dict:
    """LOEO standardized ridge-linear classifier on single runs (no twin centering!)."""
    # X0, X1: shape (12, F)
    def eval_assignment(A0: np.ndarray, A1: np.ndarray) -> tuple[float, np.ndarray]:
        env_accs = np.zeros(12, dtype=np.float64)
        for hold in range(12):
            mask = np.arange(12) != hold
            X_tr = np.vstack([A0[mask], A1[mask]])  # (22, F)
            y_tr = np.concatenate([-np.ones(11), np.ones(11)])
            mu = X_tr.mean(axis=0)
            sd = X_tr.std(axis=0)
            sd[sd < 1e-12] = 1.0
            Z_tr = (X_tr - mu) / sd
            f_dim = Z_tr.shape[1]
            w = np.linalg.solve(Z_tr.T @ Z_tr + reg * np.eye(f_dim), Z_tr.T @ y_tr)
            c = 0.0
            for true_b, x_te in ((0, A0[hold]), (1, A1[hold])):
                z_te = (x_te - mu) / sd
                val = float(z_te @ w)
                c += 0.5 if abs(val) < 1e-15 else float((1 if val > 0 else 0) == true_b)
            env_accs[hold] = 0.5 * c
        return float(env_accs.sum() * 2.0), env_accs

    obs_corr, env_accs = eval_assignment(X0, X1)
    null_corr = np.zeros(len(ALL_BIT_SWAPS), dtype=np.float64)
    for k_idx, sw in enumerate(ALL_BIT_SWAPS):
        sw_col = sw[:, None]
        A0 = np.where(sw_col == 0, X0, X1)
        A1 = np.where(sw_col == 0, X1, X0)
        null_corr[k_idx], _ = eval_assignment(A0, A1)

    pval = float(np.mean(null_corr >= obs_corr - 1e-12))
    lo, hi = paired_bootstrap_ci(env_accs, seed=40504)
    return {
        "correct_out_of_24": obs_corr,
        "denominator": 24,
        "accuracy": obs_corr / 24.0,
        "exact_perm_p": pval,
        "null_mean_accuracy": float(np.mean(null_corr) / 24.0),
        "cluster_boot_95ci": [lo, hi],
    }


def get_arm_arrays(rows: list[dict], arm: str, col: str) -> tuple[np.ndarray, np.ndarray]:
    sub0 = sorted(
        [r for r in rows if r["arm"] == arm and int(r["bit"]) == 0],
        key=lambda x: int(x["env_idx"]),
    )
    sub1 = sorted(
        [r for r in rows if r["arm"] == arm and int(r["bit"]) == 1],
        key=lambda x: int(x["env_idx"]),
    )
    assert len(sub0) == 12 and len(sub1) == 12
    return (
        np.array([float(r[col]) for r in sub0], dtype=np.float64),
        np.array([float(r[col]) for r in sub1], dtype=np.float64),
    )


def main() -> None:
    rows = load_trials()
    snaps = np.load(OUT_DIR / "snapshots.npz")
    seeds = sorted({int(r["seed"]) for r in rows})
    assert len(seeds) == 12

    summary = {"n_environments": 12, "seeds": seeds}

    # 1. Gate 0: Disconnected leakage check
    max_ext_leak = 0.0
    for s in seeds:
        for cp in (56, 112, 192):
            p0 = snaps[f"s{s}_disconnected_b0_p{cp}"][5:]
            p1 = snaps[f"s{s}_disconnected_b1_p{cp}"][5:]
            max_ext_leak = max(max_ext_leak, float(np.max(np.abs(p1 - p0))))
    disc_e0, disc_e1 = get_arm_arrays(rows, "disconnected", "ext_chi_192")
    max_readout_leak = float(np.max(np.abs(disc_e1 - disc_e0)))
    assert max_ext_leak == 0.0 and max_readout_leak == 0.0
    summary["gate0_disconnected_leakage"] = {
        "passed": True,
        "max_exterior_state_abs_diff": max_ext_leak,
        "max_exterior_chi_abs_diff": max_readout_leak,
        "n_environments_checked": "12/12",
    }

    # 2. Channel analyses across arms
    channels = {
        "ramp_core_final_chi": ("ramp_both", "core_chi_192"),
        "ramp_core_peak_chi": ("ramp_both", "core_chi_56"),
        "ramp_ext_final_chi": ("ramp_both", "ext_chi_192"),
        "ramp_ext_ring_final_chi": ("ramp_both", "ext_ring_chi_192"),
        "ramp_ext_final_ov_O4": ("ramp_both", "ext_ov_mean_192"),
        "ramp_bnd_early_chi": ("ramp_both", "bnd_chi_early"),
        "ramp_bnd_peak_chi": ("ramp_both", "bnd_chi_peak"),
        "ramp_bnd_late_chi": ("ramp_both", "bnd_chi_late"),
        "ramp_bnd_early_ov_O4": ("ramp_both", "bnd_ov_early"),
        "late_swap_core_final_chi": ("late_from_peak", "core_chi_192"),
        "late_swap_ext_final_chi": ("late_from_peak", "ext_chi_192"),
        "late_swap_ext_ring_final_chi": ("late_from_peak", "ext_ring_chi_192"),
        "late_swap_bnd_late_chi": ("late_from_peak", "bnd_chi_late"),
        "disconnected_core_final_chi": ("disconnected", "core_chi_192"),
        "disconnected_ext_final_chi": ("disconnected", "ext_chi_192"),
    }

    chan_results = {}
    for label, (arm, col) in channels.items():
        y0, y1 = get_arm_arrays(rows, arm, col)
        diffs = y1 - y0
        nonzero_pairs = int(np.sum(np.abs(diffs) > 1e-12))
        neg_pairs = int(np.sum(diffs < -1e-12))
        pos_pairs = int(np.sum(diffs > 1e-12))
        p_sign = exact_paired_signflip_pvalue(diffs)
        ci_lo, ci_hi = paired_bootstrap_ci(diffs)

        entry = {
            "arm": arm,
            "column": col,
            "mean_b0": float(np.mean(y0)),
            "mean_b1": float(np.mean(y1)),
            "mean_paired_diff_b1_minus_b0": float(np.mean(diffs)),
            "sd_paired_diff": float(np.std(diffs, ddof=1)),
            "paired_boot_95ci": [ci_lo, ci_hi],
            "exact_paired_signflip_p": p_sign,
            "nonzero_pairs_out_of_12": nonzero_pairs,
            "sign_split_neg_pos": [neg_pairs, pos_pairs],
            "loeo_1d_decoder": loeo_1d_threshold_decoder(y0, y1),
        }
        if "chi" in col:
            entry["fixed_witness_decoder"] = fixed_witness_accuracy(y0, y1)
        chan_results[label] = entry

    summary["channels"] = chan_results

    # 3. Multivariate LOEO checks (exterior-only SO(4)+O(4) vs exterior-only pure O(4))
    ext_so4_cols = ["ext_chi_192", "ext_ring_chi_192", "ext_ov_mean_192", "ext_ov_var_192"]
    ext_o4_cols = ["ext_ov_mean_192", "ext_ov_var_192"]
    bnd_all_cols = ["bnd_chi_early", "bnd_chi_peak", "bnd_chi_late"]

    multivar = {}
    for m_name, arm, cols in (
        ("ramp_ext_multifeature_SO4", "ramp_both", ext_so4_cols),
        ("ramp_ext_multifeature_pure_O4", "ramp_both", ext_o4_cols),
        ("late_swap_ext_multifeature_SO4", "late_from_peak", ext_so4_cols),
        ("ramp_bnd_multifeature_SO4", "ramp_both", bnd_all_cols),
    ):
        X0 = np.column_stack([get_arm_arrays(rows, arm, c)[0] for c in cols])
        X1 = np.column_stack([get_arm_arrays(rows, arm, c)[1] for c in cols])
        multivar[m_name] = loeo_multifeature_ridge_decoder(X0, X1)

    # Null controls on exterior: (a) disconnected empirical zero-coupling null, and
    # (b) orthogonal balanced bit-swap null (exact 6/12 swapped, zero correlation with true bit)
    X0_disc = np.column_stack([get_arm_arrays(rows, "disconnected", c)[0] for c in ext_so4_cols])
    X1_disc = np.column_stack([get_arm_arrays(rows, "disconnected", c)[1] for c in ext_so4_cols])
    multivar["disconnected_empirical_null_control_ext"] = loeo_multifeature_ridge_decoder(
        X0_disc, X1_disc
    )
    balanced_swap = np.array([0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1], dtype=int)
    X0_raw = np.column_stack([get_arm_arrays(rows, "ramp_both", c)[0] for c in ext_so4_cols])
    X1_raw = np.column_stack([get_arm_arrays(rows, "ramp_both", c)[1] for c in ext_so4_cols])
    X0_bal = np.where(balanced_swap[:, None] == 0, X0_raw, X1_raw)
    X1_bal = np.where(balanced_swap[:, None] == 0, X1_raw, X0_raw)
    multivar["balanced_alternating_null_control_ext"] = loeo_multifeature_ridge_decoder(
        X0_bal, X1_bal
    )
    summary["multivariate_decoders"] = multivar

    # 4. Unsigned O(4)-invariant geometric divergence (within-pair B=0 vs B=1 vs between-env scale)
    spec_div = {}
    for arm in ("disconnected", "ramp_both", "late_from_peak"):
        for spec_key in ("core_pair_angles_192", "ext_pair_angles_192", "ext_edge_overlaps_192"):
            arr0 = np.array([snaps[f"s{s}_{arm}_b0_{spec_key}"] for s in seeds])
            arr1 = np.array([snaps[f"s{s}_{arm}_b1_{spec_key}"] for s in seeds])
            paired_l2 = np.linalg.norm(arr1 - arr0, axis=1)
            between_dists = [
                float(np.linalg.norm(arr0[i] - arr0[j]))
                for i in range(12)
                for j in range(i + 1, 12)
            ]
            med_between = float(np.median(between_dists))
            spec_div[f"{arm}_{spec_key}"] = {
                "nonzero_pairs_out_of_12": int(np.sum(paired_l2 > 1e-9)),
                "mean_paired_l2": float(np.mean(paired_l2)),
                "median_paired_l2": float(np.median(paired_l2)),
                "median_between_env_l2": med_between,
                "ratio_paired_to_between_median": (
                    float(np.median(paired_l2) / med_between) if med_between > 1e-12 else None
                ),
            }
    summary["unsigned_O4_spectral_divergence"] = spec_div

    # 5. Core geometry survival outcomes (600-cell vs 3+2 vs other, and chirality retention)
    core_outcomes = {}
    for arm in ("disconnected", "ramp_both", "late_from_peak"):
        sub = [r for r in rows if r["arm"] == arm]
        n_tot = len(sub)
        n_600 = sum(int(r["core_is600_192"]) for r in sub)
        n_3p2 = sum(int(r["core_is3p2_192"]) for r in sub)
        n_peak_600 = sum(int(r["core_is600_56"]) for r in sub)
        # Among recovered 600-cells, how many kept initial chirality vs flipped chirality!
        kept_hand = 0
        flipped_hand = 0
        for r in sub:
            if int(r["core_is600_192"]) == 1:
                b = int(r["bit"])
                chi_end = float(r["core_chi_192"])
                if (b == 0 and chi_end > 0.1) or (b == 1 and chi_end < -0.1):
                    kept_hand += 1
                elif (b == 0 and chi_end < -0.1) or (b == 1 and chi_end > 0.1):
                    flipped_hand += 1
        core_outcomes[arm] = {
            "n_runs": n_tot,
            "peak_t56_600cell": f"{n_peak_600}/{n_tot}",
            "final_t192_600cell": f"{n_600}/{n_tot}",
            "final_t192_3plus2": f"{n_3p2}/{n_tot}",
            "final_t192_other": f"{n_tot - n_600 - n_3p2}/{n_tot}",
            "recovered_600_kept_initial_chirality": f"{kept_hand}/{n_600}" if n_600 else "0/0",
            "recovered_600_flipped_chirality": f"{flipped_hand}/{n_600}" if n_600 else "0/0",
        }
    summary["core_basin_outcomes"] = core_outcomes

    # 6. Schedule memory (hysteresis: ramp_both vs disconnected at fixed bit & env) vs initial-bit effect
    hyst_ext_ov = []
    bit_ext_ov = []
    hyst_core_shell = []
    bit_core_shell = []
    for bit in (0, 1):
        r_ov = get_arm_arrays(rows, "ramp_both", "ext_ov_mean_192")[bit]
        d_ov = get_arm_arrays(rows, "disconnected", "ext_ov_mean_192")[bit]
        hyst_ext_ov.extend(np.abs(r_ov - d_ov).tolist())
        r_sh = get_arm_arrays(rows, "ramp_both", "core_shell_192")[bit]
        d_sh = get_arm_arrays(rows, "disconnected", "core_shell_192")[bit]
        hyst_core_shell.extend(np.abs(r_sh - d_sh).tolist())

    r_ov0, r_ov1 = get_arm_arrays(rows, "ramp_both", "ext_ov_mean_192")
    bit_ext_ov = np.abs(r_ov1 - r_ov0).tolist()
    r_sh0, r_sh1 = get_arm_arrays(rows, "ramp_both", "core_shell_192")
    bit_core_shell = np.abs(r_sh1 - r_sh0).tolist()

    summary["schedule_memory_vs_initial_bit"] = {
        "ext_ov_mean_abs_schedule_shift_ramp_vs_disc_n24": float(np.mean(hyst_ext_ov)),
        "ext_ov_mean_abs_initial_bit_diff_within_ramp_n12": float(np.mean(bit_ext_ov)),
        "core_shell_mean_abs_schedule_shift_ramp_vs_disc_n24": float(np.mean(hyst_core_shell)),
        "core_shell_mean_abs_initial_bit_diff_within_ramp_n12": float(np.mean(bit_core_shell)),
    }

    with (OUT_DIR / "analysis_summary.json").open("w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # Print concise digest
    print("=== PHASE 4E PRE-REGISTERED ANALYSIS DIGEST ===")
    print("Gate 0 (disconnected leakage):", summary["gate0_disconnected_leakage"])
    print("\nCore basin outcomes:", json.dumps(core_outcomes, indent=2))
    print("\nKey channel decoders (out of 24):")
    for k in (
        "ramp_core_final_chi",
        "ramp_core_peak_chi",
        "ramp_ext_final_chi",
        "ramp_ext_ring_final_chi",
        "ramp_bnd_early_chi",
        "ramp_bnd_peak_chi",
        "ramp_bnd_late_chi",
        "late_swap_core_final_chi",
        "late_swap_ext_final_chi",
        "late_swap_bnd_late_chi",
    ):
        c = chan_results[k]
        fw = c.get("fixed_witness_decoder", {})
        l1 = c["loeo_1d_decoder"]
        print(
            f"  {k:30s} | paired_diff={c['mean_paired_diff_b1_minus_b0']:+.6f} "
            f"(p={c['exact_paired_signflip_p']:.4f}, nz={c['nonzero_pairs_out_of_12']}/12) | "
            f"fixed={fw.get('correct_out_of_24')}/24 (p={fw.get('exact_perm_p_two_sided'):.4f}) | "
            f"LOEO={l1['correct_out_of_24']}/24 (p={l1['exact_perm_p']:.4f})"
        )
    print("\nMultivariate decoders:", json.dumps(multivar, indent=2))
    print("\nUnsigned O(4) spectral divergence:", json.dumps(spec_div, indent=2))
    print("\nSchedule memory vs initial bit:", json.dumps(summary["schedule_memory_vs_initial_bit"], indent=2))


if __name__ == "__main__":
    main()
