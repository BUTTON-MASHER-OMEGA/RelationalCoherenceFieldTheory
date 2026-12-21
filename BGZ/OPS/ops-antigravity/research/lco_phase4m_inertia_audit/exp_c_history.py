"""Investigation C: History Dependence at Comparable Present-State Coherence.

Seeds: 2200..2211 (12 fresh paired environments).
Constructs 6 distinct histories on Side A (and reversed on Side B) before identical
8-sweep contact + 24-sweep recovery against a common 32-sweep isolated partner:
  1. iso_32:          32 sweeps ordinary isolated relaxation at deg 4
  2. iso_128:         128 sweeps deep isolated relaxation at deg 4
  3. gradual_comp:    deg 4 (4sw) -> deg 6 (8sw) -> deg 4 (20sw) (total 32sw)
  4. abrupt_comp:     deg 6 (8sw) -> deg 4 (24sw) (total 32sw)
  5. perturb_recover: 16sw iso + 3x (0.15-rad left kick + 12sw recovery) (total 52sw)
  6. prior_partner:   16sw iso + 8sw contact with incompatible 3rd 8-module side + 24sw recovery

Tests whether history label adds predictive power for drift8 beyond current-state observables
(grad_L_rms, score_sum, K_port, hess_min_eig_nz, r_warp) under both Armijo and unnormalized flow.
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
    rotate,
    side_state_observables,
    unit,
)

OUT_DIR = Path(__file__).resolve().parent
SEEDS = list(range(2200, 2212))
HISTORIES = [
    "iso_32",
    "iso_128",
    "gradual_comp",
    "abrupt_comp",
    "perturb_recover",
    "prior_partner",
]


def roll_single_side(p8: np.ndarray, nb8: list[list[int]], orders8: np.ndarray) -> np.ndarray:
    p_end, _, _, _ = roll_armijo(p8, nb8, orders8)
    return p_end


def prepare_history(
    p8_init: np.ndarray,
    nb4_local: list[list[int]],
    nb6_local: list[list[int]],
    rng: np.random.Generator,
    hist: str,
) -> np.ndarray:
    """Apply declared preparation history to an 8-module side, returning final orientation state."""
    p = p8_init.copy()
    if hist == "iso_32":
        ord32 = np.stack([rng.permutation(8) for _ in range(32)])
        return roll_single_side(p, nb4_local, ord32)
    if hist == "iso_128":
        ord128 = np.stack([rng.permutation(8) for _ in range(128)])
        return roll_single_side(p, nb4_local, ord128)
    if hist == "gradual_comp":
        # 4sw deg4 -> 8sw deg6 -> 20sw deg4
        p = roll_single_side(p, nb4_local, np.stack([rng.permutation(8) for _ in range(4)]))
        p = roll_single_side(p, nb6_local, np.stack([rng.permutation(8) for _ in range(8)]))
        p = roll_single_side(p, nb4_local, np.stack([rng.permutation(8) for _ in range(20)]))
        return p
    if hist == "abrupt_comp":
        p = roll_single_side(p, nb6_local, np.stack([rng.permutation(8) for _ in range(8)]))
        p = roll_single_side(p, nb4_local, np.stack([rng.permutation(8) for _ in range(24)]))
        return p
    if hist == "perturb_recover":
        p = roll_single_side(p, nb4_local, np.stack([rng.permutation(8) for _ in range(16)]))
        for _ in range(3):
            kick_L = 0.15 * unit(rng.normal(size=(8, 3)))
            kick6 = np.column_stack([kick_L, np.zeros((8, 3))])
            p = unit(rotate(p, kick6))
            p = roll_single_side(p, nb4_local, np.stack([rng.permutation(8) for _ in range(12)]))
        return p
    if hist == "prior_partner":
        p = roll_single_side(p, nb4_local, np.stack([rng.permutation(8) for _ in range(16)]))
        # Build an independent incompatible 3rd 8-module side with distinct right stabilizer
        q3 = unit(rng.normal(size=(8, 1, 4)))
        r3 = unit(rng.normal(size=(1, 1, 4)))
        p3 = mul(mul(q3, H), np.repeat(r3, 8, axis=0))
        p3 = roll_single_side(p3, nb4_local, np.stack([rng.permutation(8) for _ in range(32)]))
        # Couple p (0..7) with p3 (8..15) for 8 sweeps via bridges (0,8) and (4,12)
        nb16 = [list(v) for v in nb4_local] + [[j + 8 for j in v] for v in nb4_local]
        links16 = connect_bridges(nb16)
        p16 = np.vstack([p, p3])
        p16_mid, _, _, _ = roll_armijo(p16, links16, np.stack([rng.permutation(16) for _ in range(8)]))
        # Recover p alone for 24 sweeps
        return roll_single_side(p16_mid[:8], nb4_local, np.stack([rng.permutation(8) for _ in range(24)]))
    raise ValueError(hist)


def main() -> None:
    t0 = time.perf_counter()
    with threadpool_limits(limits=1):
        rows = []
        for seed in SEEDS:
            rng_env = np.random.default_rng(seed)
            q = unit(rng_env.normal(size=(16, 1, 4)))
            r = unit(rng_env.normal(size=(2, 1, 4)))
            x = mul(mul(q, H), np.repeat(r, 8, axis=0))
            perm = [rng_env.permutation(8), rng_env.permutation(8) + 8]
            enc_ord = np.stack([rng_env.permutation(16) for _ in range(32)])

            nb4 = make_side_ring_graph(perm, [4, 4])
            nb6 = make_side_ring_graph(perm, [6, 6])
            links = connect_bridges(nb4)
            nb4_loc = [[nb4[i] for i in range(8)], [[j - 8 for j in nb4[i]] for i in range(8, 16)]]
            nb6_loc = [[nb6[i] for i in range(8)], [[j - 8 for j in nb6[i]] for i in range(8, 16)]]

            # Prepare all 6 histories on both sides using isolated deterministic sub-seeds
            prepared = {}
            pre_obs = {}
            twins_arm = {}
            twins_un = {}
            for h_idx, hist in enumerate(HISTORIES):
                for side in (0, 1):
                    s = slice(8 * side, 8 * side + 8)
                    sub_rng = np.random.default_rng(seed * 100 + h_idx * 10 + side)
                    p_h = prepare_history(x[s], nb4_loc[side], nb6_loc[side], sub_rng, hist)
                    prepared[(hist, side)] = p_h
                    obs = side_state_observables(p_h, nb4_loc[side])
                    hess = right_sector_hessian_metrics(p_h, nb4_loc[side])
                    pre_obs[(hist, side)] = {**obs, **hess}

                # Twins for this history (both sides isolated in 16-module container with shared enc_ord)
                p_pair = np.vstack([prepared[(hist, 0)], prepared[(hist, 1)]])
                m_a, _, _, _ = roll_armijo(p_pair, nb4, enc_ord[:8])
                e_a, _, _, _ = roll_armijo(m_a, nb4, enc_ord[8:])
                twins_arm[hist] = (m_a, e_a)
                m_u, _, _ = roll_unnormalized(p_pair, nb4, enc_ord[:8], lr=2.0)
                twins_un[hist] = m_u

            # Pair each history against the baseline iso_32 partner (both roles!)
            for hist in HISTORIES:
                for side_h in (0, 1):
                    p_init = np.vstack([prepared[("iso_32", 0)], prepared[("iso_32", 1)]])
                    s_h = slice(8 * side_h, 8 * side_h + 8)
                    p_init[s_h] = prepared[(hist, side_h)]

                    mid_a, _, _, _ = roll_armijo(p_init, links, enc_ord[:8])
                    end_a, _, _, _ = roll_armijo(mid_a, nb4, enc_ord[8:])
                    mid_u, _, _ = roll_unnormalized(p_init, links, enc_ord[:8], lr=2.0)

                    # Measure both the history side and the iso_32 partner
                    s_p = slice(8 * (1 - side_h), 8 * (1 - side_h) + 8)
                    m8_h = measure_side_vs_twin(mid_a[s_h], twins_arm[hist][0][s_h])
                    m32_h = measure_side_vs_twin(end_a[s_h], twins_arm[hist][1][s_h])
                    m8_p = measure_side_vs_twin(mid_a[s_p], twins_arm["iso_32"][0][s_p])
                    m8_hu = measure_side_vs_twin(mid_u[s_h], twins_un[hist][s_h])
                    m8_pu = measure_side_vs_twin(mid_u[s_p], twins_un["iso_32"][s_p])
                    po = pre_obs[(hist, side_h)]

                    rows.append(
                        {
                            "seed": seed,
                            "history": hist,
                            "side_h": side_h,
                            "grad_L_rms": po["grad_L_rms"],
                            "score_sum": po["score_sum"],
                            "K_port": po["K_port"],
                            "hess_min_eig_nz": po["hess_min_eig_nz"],
                            "r_warp_pre": po["r_warp"],
                            "arm_drift8_hist": m8_h["drift"],
                            "arm_drift8_ref32": m8_p["drift"],
                            "arm_drift32_hist": m32_h["drift"],
                            "arm_warp8_hist": m8_h["warp"],
                            "unnorm_drift8_hist": m8_hu["drift"],
                            "unnorm_drift8_ref32": m8_pu["drift"],
                        }
                    )
            print(f"Exp C seed {seed} done", flush=True)

        with (OUT_DIR / "exp_c_history.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        # Aggregate per-seed (averaging reversed roles)
        summary = {"n_seeds": len(SEEDS), "by_history": {}, "elapsed_seconds": round(time.perf_counter() - t0, 2)}
        for hist in HISTORIES:
            sub = [r for r in rows if r["history"] == hist]
            wins_arm = 0
            wins_un = 0
            dh_a, dr_a, dh_u, dr_u, g_l, sc_l, k_l, h_l, rw_l = [], [], [], [], [], [], [], [], []
            for seed in SEEDS:
                ss = [r for r in sub if r["seed"] == seed]
                ma = float(np.mean([r["arm_drift8_hist"] for r in ss]))
                mr = float(np.mean([r["arm_drift8_ref32"] for r in ss]))
                mu = float(np.mean([r["unnorm_drift8_hist"] for r in ss]))
                mru = float(np.mean([r["unnorm_drift8_ref32"] for r in ss]))
                dh_a.append(ma); dr_a.append(mr); dh_u.append(mu); dr_u.append(mru)
                if ma < mr - 1e-8:
                    wins_arm += 1
                if mu < mru - 1e-8:
                    wins_un += 1
                g_l.append(float(np.mean([r["grad_L_rms"] for r in ss])))
                sc_l.append(float(np.mean([r["score_sum"] for r in ss])))
                k_l.append(float(np.mean([r["K_port"] for r in ss])))
                h_l.append(float(np.mean([r["hess_min_eig_nz"] for r in ss])))
                rw_l.append(float(np.mean([r["r_warp_pre"] for r in ss])))
            summary["by_history"][hist] = {
                "median_grad_L_rms": round(float(np.median(g_l)), 7),
                "median_score_sum": round(float(np.median(sc_l)), 6),
                "median_K_port": round(float(np.median(k_l)), 5),
                "median_hess_min_eig_nz": round(float(np.median(h_l)), 5),
                "median_r_warp_pre": round(float(np.median(rw_l)), 7),
                "arm_hist_less_drift8_vs_iso32": f"{wins_arm}/12",
                "arm_median_drift8_hist": round(float(np.median(dh_a)), 5),
                "arm_median_drift8_ref32": round(float(np.median(dr_a)), 5),
                "unnorm_hist_less_drift8_vs_iso32": f"{wins_un}/12",
                "unnorm_median_drift8_hist": round(float(np.median(dh_u)), 5),
            }

        # Nested linear model test: does history indicator add R^2 for log(arm_drift8_hist)
        # beyond current-state observables [log(grad_L_rms), score_sum, K_port, hess_min_eig_nz, r_warp_pre]?
        y = np.log10(np.maximum(1e-12, np.array([r["arm_drift8_hist"] for r in rows])))
        X_state = np.column_stack(
            [
                np.ones(len(rows)),
                np.log10(np.maximum(1e-12, np.array([r["grad_L_rms"] for r in rows]))),
                np.array([r["score_sum"] for r in rows]),
                np.array([r["K_port"] for r in rows]),
                np.array([r["hess_min_eig_nz"] for r in rows]),
                np.array([r["r_warp_pre"] for r in rows]),
            ]
        )
        # Dummy indicators for 5 non-baseline histories
        H_dummies = np.column_stack(
            [np.array([1.0 if r["history"] == h else 0.0 for r in rows]) for h in HISTORIES[1:]]
        )
        X_full = np.column_stack([X_state, H_dummies])
        b_st = np.linalg.lstsq(X_state, y, rcond=None)[0]
        b_fl = np.linalg.lstsq(X_full, y, rcond=None)[0]
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        ss_st = float(np.sum((y - X_state @ b_st) ** 2))
        ss_fl = float(np.sum((y - X_full @ b_fl) ** 2))
        r2_st = 1.0 - ss_st / ss_tot
        r2_fl = 1.0 - ss_fl / ss_tot
        # Permutation test for delta R^2 (shuffling history labels within seed)
        rng_p = np.random.default_rng(4242)
        obs_dr2 = r2_fl - r2_st
        exceed = 0
        n_perm = 2000
        for _ in range(n_perm):
            idx_shuf = rng_p.permutation(len(rows))
            Xp = np.column_stack([X_state, H_dummies[idx_shuf]])
            bp = np.linalg.lstsq(Xp, y, rcond=None)[0]
            r2_p = 1.0 - float(np.sum((y - Xp @ bp) ** 2)) / ss_tot
            if r2_p - r2_st >= obs_dr2 - 1e-12:
                exceed += 1
        summary["history_beyond_current_state_test"] = {
            "r2_current_state_observables": round(r2_st, 4),
            "r2_current_state_plus_history_labels": round(r2_fl, 4),
            "delta_r2_history_labels": round(obs_dr2, 4),
            "perm_p_value_2000": round((exceed + 1) / (n_perm + 1), 4),
        }

        with (OUT_DIR / "exp_c_summary.json").open("w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
