"""Investigation B: Preparation Duration (0, 1, 4, 8, 16, 32, 64, 128) vs. Ordinary Relaxation.

Seeds: 2100..2111 (12 fresh paired environments, zero overlap with Codex).
Reuses a single 128-sweep isolated trajectory prefix per seed.
Pairs each T in {0, 1, 4, 8, 16, 32, 64, 128} against T_ref = 32 (reversed roles averaged),
under both:
  (1) Inherited Phase 4E/4L Armijo stepper (steps reset to 0.1 at contact), and
  (2) Unnormalized gradient flow (lr=2.0, 8 sweeps).
Measures full pre-contact relaxation state (grad_L_rms, score_sum, mismatch, dispersion,
K_port, hess_min_eig_nz, last isolated accepted step) and tests whether preparation duration T
retains predictive value after controlling for current-state residual gradient grad_L_rms.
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
import time
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits

from core_engine import (
    H,
    connect_bridges,
    make_side_ring_graph,
    measure_side_vs_twin,
    mul,
    right_sector_hessian_metrics,
    roll_armijo,
    roll_unnormalized,
    side_state_observables,
    unit,
)

OUT_DIR = Path(__file__).resolve().parent
SEEDS = list(range(2100, 2112))
DURATIONS = [0, 1, 4, 8, 16, 32, 64, 128]
T_REF = 32


def build_seed_128(seed: int) -> tuple[np.ndarray, list[np.ndarray], np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    q = unit(rng.normal(size=(16, 1, 4)))
    r = unit(rng.normal(size=(2, 1, 4)))
    x = mul(mul(q, H), np.repeat(r, 8, axis=0))
    perm = [rng.permutation(8), rng.permutation(8) + 8]
    prep_orders = np.stack([rng.permutation(16) for _ in range(128)])
    enc_orders = np.stack([rng.permutation(16) for _ in range(32)])  # 8 contact + 24 recovery
    return x, perm, prep_orders, enc_orders


def main() -> None:
    t0 = time.perf_counter()
    with threadpool_limits(limits=1):
        rows = []
        for seed in SEEDS:
            x, perm, prep_ord, enc_ord = build_seed_128(seed)
            nb = make_side_ring_graph(perm, [4, 4])
            links = connect_bridges(nb)
            nb_local = [
                [nb[i] for i in range(8)],
                [[j - 8 for j in nb[i]] for i in range(8, 16)],
            ]

            # Single 128-sweep isolated trajectory prefix
            _, iso_steps_log, frames, _ = roll_armijo(x, nb, prep_ord)
            starts = {T: H @ frames[T] for T in DURATIONS}

            # Pre-contact state observables at each duration T for both sides
            pre_obs = {}
            for T in DURATIONS:
                for side in (0, 1):
                    s = slice(8 * side, 8 * side + 8)
                    obs = side_state_observables(starts[T][s], nb_local[side])
                    hess = right_sector_hessian_metrics(starts[T][s], nb_local[side])
                    last_step = float(iso_steps_log[T - 1, s].mean()) if T > 0 else 0.1
                    pre_obs[(T, side)] = {**obs, **hess, "last_iso_step": last_step}

            # Disconnected twins for Armijo (8 contact + 24 recovery) and unnormalized (8 contact)
            twins_arm = {}
            twins_un = {}
            for T in DURATIONS:
                m_a, _, _, _ = roll_armijo(starts[T], nb, enc_ord[:8])
                e_a, _, _, _ = roll_armijo(m_a, nb, enc_ord[8:])
                twins_arm[T] = (m_a, e_a)
                m_u, _, _ = roll_unnormalized(starts[T], nb, enc_ord[:8], lr=2.0)
                twins_un[T] = m_u

            # Pair every T against T_REF = 32 with both role assignments
            for T in DURATIONS:
                for side_T in (0, 1):
                    p_init = starts[T_REF].copy()
                    sT = slice(8 * side_T, 8 * side_T + 8)
                    p_init[sT] = starts[T][sT]

                    # Armijo
                    mid_a, steps_c, _, _ = roll_armijo(p_init, links, enc_ord[:8])
                    end_a, _, _, _ = roll_armijo(mid_a, nb, enc_ord[8:])
                    # Unnormalized
                    mid_u, _, _ = roll_unnormalized(p_init, links, enc_ord[:8], lr=2.0)

                    for side in (0, 1):
                        s = slice(8 * side, 8 * side + 8)
                        is_T = int(side == side_T)
                        dur_self = T if is_T else T_REF
                        dur_partner = T_REF if is_T else T
                        m8_a = measure_side_vs_twin(mid_a[s], twins_arm[dur_self][0][s])
                        m32_a = measure_side_vs_twin(end_a[s], twins_arm[dur_self][1][s])
                        m8_u = measure_side_vs_twin(mid_u[s], twins_un[dur_self][s])
                        po = pre_obs[(dur_self, side)]

                        rows.append(
                            {
                                "seed": seed,
                                "pair_T": T,
                                "side_T": side_T,
                                "side": side,
                                "is_T_side": is_T,
                                "dur_self": dur_self,
                                "dur_partner": dur_partner,
                                "grad_L_rms": po["grad_L_rms"],
                                "grad_L_ports": po["grad_L_ports"],
                                "score_sum": po["score_sum"],
                                "mismatch_mean": po["mismatch_mean"],
                                "dispersion_mean": po["dispersion_mean"],
                                "K_port": po["K_port"],
                                "hess_min_eig_nz": po["hess_min_eig_nz"],
                                "hess_eff_port_rel_stiff": po["hess_eff_port_rel_stiff"],
                                "edge_angle_mean": po["edge_angle_mean"],
                                "last_iso_step": po["last_iso_step"],
                                "contact_step_mean_all": float(steps_c[:, s].mean()),
                                "contact_step_mean_ports": float(steps_c[:, [8 * side, 8 * side + 4]].mean()),
                                "contact_step_mean_nonports": float(
                                    steps_c[:, [8 * side + k for k in (1, 2, 3, 5, 6, 7)]].mean()
                                ),
                                "arm_drift8": m8_a["drift"],
                                "arm_port_drift8": m8_a["port_drift"],
                                "arm_nonport_drift8": m8_a["nonport_drift"],
                                "arm_warp8": m8_a["warp"],
                                "arm_warp_pnp8": m8_a["warp_port_nonport"],
                                "arm_warp_np8": m8_a["warp_nonport_only"],
                                "arm_geom8": m8_a["geom"],
                                "arm_drift32": m32_a["drift"],
                                "unnorm_drift8": m8_u["drift"],
                                "unnorm_warp8": m8_u["warp"],
                            }
                        )
            print(f"Exp B seed {seed} done", flush=True)

        with (OUT_DIR / "exp_b_relaxation.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        # Summarize per duration T vs T_ref=32 (averaging reversed roles within seed)
        summary = {"n_seeds": len(SEEDS), "T_ref": T_REF, "by_duration": {}, "elapsed_seconds": round(time.perf_counter() - t0, 2)}
        all_T_vals, all_grad_vals, all_K_vals, all_drift_arm, all_drift_un = [], [], [], [], []

        for T in DURATIONS:
            sub = [r for r in rows if r["pair_T"] == T]
            wins_T_less_arm = 0
            wins_T_less_un = 0
            dT_arm, dR_arm, wT_arm, wR_arm, dT_un, dR_un = [], [], [], [], [], []
            g_list, s_list, k_list, h_list, st_np_list = [], [], [], [], []
            for seed in SEEDS:
                s_T = [r for r in sub if r["seed"] == seed and r["is_T_side"] == 1]
                s_R = [r for r in sub if r["seed"] == seed and r["is_T_side"] == 0]
                m_dT_a = float(np.mean([r["arm_drift8"] for r in s_T]))
                m_dR_a = float(np.mean([r["arm_drift8"] for r in s_R]))
                m_wT_a = float(np.mean([r["arm_warp8"] for r in s_T]))
                m_wR_a = float(np.mean([r["arm_warp8"] for r in s_R]))
                m_dT_u = float(np.mean([r["unnorm_drift8"] for r in s_T]))
                m_dR_u = float(np.mean([r["unnorm_drift8"] for r in s_R]))
                dT_arm.append(m_dT_a); dR_arm.append(m_dR_a)
                wT_arm.append(m_wT_a); wR_arm.append(m_wR_a)
                dT_un.append(m_dT_u); dR_un.append(m_dR_u)
                if m_dT_a < m_dR_a - 1e-8:
                    wins_T_less_arm += 1
                if m_dT_u < m_dR_u - 1e-8:
                    wins_T_less_un += 1
                g_val = float(np.mean([r["grad_L_rms"] for r in s_T]))
                k_val = float(np.mean([r["K_port"] for r in s_T]))
                g_list.append(g_val)
                s_list.append(float(np.mean([r["score_sum"] for r in s_T])))
                k_list.append(k_val)
                h_list.append(float(np.mean([r["hess_min_eig_nz"] for r in s_T])))
                st_np_list.append(float(np.mean([r["contact_step_mean_nonports"] for r in s_T])))
                all_T_vals.append(T); all_grad_vals.append(g_val); all_K_vals.append(k_val)
                all_drift_arm.append(m_dT_a); all_drift_un.append(m_dT_u)

            summary["by_duration"][str(T)] = {
                "median_grad_L_rms": round(float(np.median(g_list)), 7),
                "median_score_sum": round(float(np.median(s_list)), 6),
                "median_K_port": round(float(np.median(k_list)), 5),
                "median_hess_min_eig_nz": round(float(np.median(h_list)), 5),
                "median_nonport_contact_step": round(float(np.median(st_np_list)), 5),
                "arm_T_less_drift8_vs_32": f"{wins_T_less_arm}/12",
                "arm_median_drift8_T": round(float(np.median(dT_arm)), 5),
                "arm_median_drift8_ref32": round(float(np.median(dR_arm)), 5),
                "arm_median_warp8_T": round(float(np.median(wT_arm)), 5),
                "unnorm_T_less_drift8_vs_32": f"{wins_T_less_un}/12",
                "unnorm_median_drift8_T": round(float(np.median(dT_un)), 5),
                "unnorm_median_drift8_ref32": round(float(np.median(dR_un)), 5),
            }

        # Partial regression of log(arm_drift8) on log(grad_L_rms) vs log(1+T)
        log_g = np.log10(np.maximum(1e-12, np.array(all_grad_vals)))
        log_T = np.log10(1.0 + np.array(all_T_vals))
        log_d = np.log10(np.maximum(1e-12, np.array(all_drift_arm)))
        # R^2 of log_g alone vs log_g + log_T
        X1 = np.column_stack([np.ones_like(log_g), log_g])
        b1 = np.linalg.lstsq(X1, log_d, rcond=None)[0]
        r2_g = 1.0 - float(np.sum((log_d - X1 @ b1) ** 2) / np.sum((log_d - log_d.mean()) ** 2))
        X2 = np.column_stack([np.ones_like(log_g), log_g, log_T])
        b2 = np.linalg.lstsq(X2, log_d, rcond=None)[0]
        r2_gT = 1.0 - float(np.sum((log_d - X2 @ b2) ** 2) / np.sum((log_d - log_d.mean()) ** 2))

        summary["regression_log_arm_drift8"] = {
            "spearman_grad_L_vs_arm_drift8": round(float(spearmanr(all_grad_vals, all_drift_arm).statistic), 4),
            "spearman_T_vs_arm_drift8": round(float(spearmanr(all_T_vals, all_drift_arm).statistic), 4),
            "spearman_grad_L_vs_unnorm_drift8": round(float(spearmanr(all_grad_vals, all_drift_un).statistic), 4),
            "r2_log_grad_L_alone": round(r2_g, 4),
            "r2_log_grad_L_plus_log_T": round(r2_gT, 4),
            "delta_r2_adding_duration_T": round(r2_gT - r2_g, 4),
        }

        with (OUT_DIR / "exp_b_summary.json").open("w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
