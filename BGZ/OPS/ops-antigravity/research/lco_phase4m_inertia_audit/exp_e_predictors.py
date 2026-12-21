"""Investigation E: Candidate Relational Inertia Predictors on Held-Out Environments.

Evaluates candidate predictors (zero fitted memory weights) on strictly held-out fresh
seeds 2400..2411 (12 environments) across THREE regimes:
  1. Mixed preparation (4 vs 32 sweeps, equal degree 4)
  2. Equal settled preparation (32 vs 32 sweeps, equal degree 4)
  3. Unequal connectivity (degree 2 vs 6 after 32 sweeps)

Compares baselines (grad_L_rms, K_port, score_sum, prep_duration) against new structural
candidates derived from local relational dependencies:
  - hess_min_eig_nz: softest collective right-sector internal mode (rigid zero modes removed)
  - hess_eff_port_rel_stiff: Schur-complement relaxed port stiffness (non-ports accommodate)
  - hess_accommodation_ratio: ratio of relaxed port stiffness to bare local port stiffness
  - probe_nonport_drift: actual nonlinear non-port right-stabilizer shift after a 0.08-rad
    right turn of both ports + 8 isolated relaxation sweeps (inverse susceptibility!)
  - probe_port_recovery_frac: fraction of a 0.08-rad port right turn restored by neighbors
    after 8 isolated sweeps (direct operational restoring force!)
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
from scipy.stats import binomtest, spearmanr
from threadpoolctl import threadpool_limits

from core_engine import (
    H,
    build_phase4l_seed,
    connect_bridges,
    make_side_ring_graph,
    measure_side_vs_twin,
    quat_set_dist,
    right_sector_hessian_metrics,
    roll_armijo,
    roll_unnormalized,
    rotate,
    side_state_observables,
    stabilizers,
    unit,
)

OUT_DIR = Path(__file__).resolve().parent
HELD_OUT_SEEDS = list(range(2400, 2412))


def nonlinear_port_probe(
    p_side: np.ndarray,
    nb_local: list[list[int]],
    probe_orders8: np.ndarray,
    axis_vec: np.ndarray,
    angle: float = 0.08,
) -> dict:
    """Apply standardized right turn (angle * axis_vec) to ports (0, 4) and relax 8 isolated sweeps.

    Measures:
      - probe_nonport_drift: how far the 6 non-ports are dragged by the port turn (susceptibility; LOWER -> stiffer)
      - probe_port_retention: residual port shift after 8 sweeps (LOWER -> stronger internal restoring pull)
      - probe_total_shift: mean right-stabilizer shift of all 8 modules relative to unperturbed twin
    """
    p_pert = p_side.copy()
    turn6 = np.zeros((2, 6), dtype=np.float64)
    turn6[:, 3:] = axis_vec * angle
    p_pert[[0, 4]] = rotate(p_side[[0, 4]], turn6)

    p_end_pert, _, _, _ = roll_armijo(p_pert, nb_local, probe_orders8)
    p_end_base, _, _, _ = roll_armijo(p_side, nb_local, probe_orders8)
    m = measure_side_vs_twin(p_end_pert, p_end_base)
    return {
        "probe_nonport_drift": m["nonport_drift"],
        "probe_port_residual": m["port_drift"],
        "probe_total_shift": m["drift"],
    }


def main() -> None:
    t0 = time.perf_counter()
    with threadpool_limits(limits=1):
        rows = []
        for seed in HELD_OUT_SEEDS:
            x, perm, orders, axis = build_phase4l_seed(seed)
            rng_p = np.random.default_rng(seed + 90000)
            probe_ord8 = np.stack([rng_p.permutation(8) for _ in range(8)])

            regimes = [
                ("mixed_4vs32", [4, 4], [4, 32]),
                ("equal_32vs32", [4, 4], [32, 32]),
                ("degree_2vs6", [2, 6] if seed % 2 else [6, 2], [32, 32]),
            ]

            for reg_name, degrees, durs in regimes:
                nb = make_side_ring_graph(perm, degrees)
                links = connect_bridges(nb)
                nb_loc = [[nb[i] for i in range(8)], [[j - 8 for j in nb[i]] for i in range(8, 16)]]

                # Prepare up to max(durs)
                _, _, fr_prep, _ = roll_armijo(x, nb, orders[: max(durs)])
                p_init = np.vstack([H @ fr_prep[durs[0], :8], H @ fr_prep[durs[1], 8:]])

                # Compute all predictors BEFORE contact (never fed into updates!)
                preds = []
                for side in (0, 1):
                    s = slice(8 * side, 8 * side + 8)
                    obs = side_state_observables(p_init[s], nb_loc[side])
                    hess = right_sector_hessian_metrics(p_init[s], nb_loc[side])
                    prb = nonlinear_port_probe(p_init[s], nb_loc[side], probe_ord8, axis)
                    preds.append({**obs, **hess, **prb, "degree": degrees[side], "prep_dur": durs[side]})

                # Run contact (Armijo & unnormalized) + disconnected twins
                mid_a, _, _, _ = roll_armijo(p_init, links, orders[44:52])
                end_a, _, _, _ = roll_armijo(mid_a, nb, orders[52:76])
                iso_ma, _, _, _ = roll_armijo(p_init, nb, orders[44:52])
                iso_ea, _, _, _ = roll_armijo(iso_ma, nb, orders[52:76])

                mid_u, _, _ = roll_unnormalized(p_init, links, orders[44:52], lr=2.0)
                iso_mu, _, _ = roll_unnormalized(p_init, nb, orders[44:52], lr=2.0)

                for side in (0, 1):
                    s = slice(8 * side, 8 * side + 8)
                    m8 = measure_side_vs_twin(mid_a[s], iso_ma[s])
                    m32 = measure_side_vs_twin(end_a[s], iso_ea[s])
                    m8_u = measure_side_vs_twin(mid_u[s], iso_mu[s])
                    rows.append(
                        {
                            "seed": seed,
                            "regime": reg_name,
                            "side": side,
                            **preds[side],
                            "arm_drift8": m8["drift"],
                            "arm_drift32": m32["drift"],
                            "arm_warp8": m8["warp"],
                            "unnorm_drift8": m8_u["drift"],
                        }
                    )
            print(f"Exp E held-out seed {seed} done", flush=True)

        with (OUT_DIR / "exp_e_predictors.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        # Evaluate each predictor: expected direction of correlation with drift8
        # Higher stiffness / lower grad_L / lower probe susceptibility -> LESS drift8
        predictor_specs = [
            # (column_name, expected_sign_with_drift8: -1 means higher predictor -> less drift)
            ("grad_L_rms", +1),
            ("score_sum", +1),
            ("K_port", -1),
            ("hess_min_eig_nz", -1),
            ("hess_eff_port_rel_stiff", -1),
            ("hess_accommodation_ratio", -1),
            ("probe_nonport_drift", +1),
            ("probe_port_residual", +1),
            ("probe_total_shift", +1),
            ("degree", -1),
            ("prep_dur", -1),
        ]

        summary = {"n_held_out_seeds": len(HELD_OUT_SEEDS), "regimes": {}, "elapsed_seconds": round(time.perf_counter() - t0, 2)}
        for reg_name in ("mixed_4vs32", "equal_32vs32", "degree_2vs6"):
            sub = [r for r in rows if r["regime"] == reg_name]
            reg_out = {}
            for col, exp_sign in predictor_specs:
                hits_arm = 0
                valid_arm = 0
                hits_un = 0
                valid_un = 0
                xs, ys_a, ys_u = [], [], []
                for seed in HELD_OUT_SEEDS:
                    r0 = [r for r in sub if r["seed"] == seed and r["side"] == 0][0]
                    r1 = [r for r in sub if r["seed"] == seed and r["side"] == 1][0]
                    v0, v1 = float(r0[col]), float(r1[col])
                    if np.isnan(v0) or np.isnan(v1):
                        continue
                    xs.extend([v0, v1])
                    ys_a.extend([float(r0["arm_drift8"]), float(r1["arm_drift8"])])
                    ys_u.extend([float(r0["unnorm_drift8"]), float(r1["unnorm_drift8"])])
                    dv = v0 - v1
                    if abs(dv) > 1e-10:
                        valid_arm += 1
                        if dv * (float(r0["arm_drift8"]) - float(r1["arm_drift8"])) * exp_sign > 0:
                            hits_arm += 1
                        valid_un += 1
                        if dv * (float(r0["unnorm_drift8"]) - float(r1["unnorm_drift8"])) * exp_sign > 0:
                            hits_un += 1
                if valid_arm == 0:
                    continue
                ci_a = binomtest(hits_arm, valid_arm).proportion_ci()
                rho_a = float(spearmanr(xs, ys_a).statistic) if len(set(xs)) > 1 else 0.0
                rho_u = float(spearmanr(xs, ys_u).statistic) if len(set(xs)) > 1 else 0.0
                reg_out[col] = {
                    "expected_corr_sign": exp_sign,
                    "arm_hits": f"{hits_arm}/{valid_arm}",
                    "arm_95ci": [round(ci_a.low, 3), round(ci_a.high, 3)],
                    "arm_spearman_rho": round(rho_a, 4),
                    "unnorm_hits": f"{hits_un}/{valid_un}",
                    "unnorm_spearman_rho": round(rho_u, 4),
                }
            summary["regimes"][reg_name] = reg_out

        with (OUT_DIR / "exp_e_summary.json").open("w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
