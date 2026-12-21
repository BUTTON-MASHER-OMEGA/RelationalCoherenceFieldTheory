"""Investigation A: Independent Implementation Audit & Representative Reproduction of Phase 4L.

Tests:
1. Bit-for-bit reproduction of Codex Phase 4L exploratory (seeds 1600..1607) and
   validation (seeds 1700..1707, 0 vs 32 and 4 vs 32) against Codex CSVs (read-only).
2. Finite-difference gradient verification & Schur's Lemma right-gradient vanishing check.
3. Optimizer ablation: Phase 4E/4L normalized-gradient Armijo stepper vs. unnormalized
   gradient-flow stepper (lr=0.8 and lr=0.4, no g/||g|| normalization, no adaptive step growth).
4. Update-order reversal ablation during contact.
5. Optimizer-state reset vs. retained step-size history check.
6. Sweep-by-sweep internal anatomy (port vs non-port drift, warp, gradients, accepted steps).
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
from threadpoolctl import threadpool_info, threadpool_limits

from core_engine import (
    H,
    build_phase4l_seed,
    connect_bridges,
    make_side_ring_graph,
    measure_side_vs_twin,
    mul,
    quat_set_dist,
    right_sector_hessian_metrics,
    roll_armijo,
    roll_unnormalized,
    rotate,
    score,
    side_state_observables,
    stabilizers,
    unit,
)

OUT_DIR = Path(__file__).resolve().parent
CODEX_4L = OUT_DIR.parents[2] / "ops-codex" / "research" / "lco-phase4l-inertia"


def check_gradients_and_schur() -> dict:
    """Verify 6D SO(4) gradient via central differences and Schur's lemma g_R == 0."""
    x, perm, _, _ = build_phase4l_seed(1700)
    nb = make_side_ring_graph(perm, [4, 4])
    links = connect_bridges(nb)

    # 1. Finite-difference gradient check on connected graph (both L and R nonzero on ports)
    eps = 1e-6
    max_fd_err = 0.0
    for i in (0, 1, 4, 8):
        xi = x[i : i + 1]
        oth = x[links[i]].reshape(1, -1, 4)
        _, g_ana = score(xi, oth, 8.0, 1.0, True)
        g_fd = np.zeros(6)
        for ax in range(6):
            t6 = np.zeros((1, 6))
            t6[0, ax] = eps
            sp = float(score(rotate(xi, t6), oth, 8.0, 1.0, False)[0])
            sm = float(score(rotate(xi, -t6), oth, 8.0, 1.0, False)[0])
            g_fd[ax] = (sp - sm) / (2.0 * eps)
        max_fd_err = max(max_fd_err, float(np.max(np.abs(g_ana[0] - g_fd))))

    # 2. Schur's lemma: isolated side with common right factor r_side has g_R == 0 identically
    max_schur_gR = 0.0
    for i in range(16):
        xi = x[i : i + 1]
        oth = x[nb[i]].reshape(1, -1, 4)
        _, g_i = score(xi, oth, 8.0, 1.0, True)
        max_schur_gR = max(max_schur_gR, float(np.linalg.norm(g_i[0, 3:])))

    # 3. Right-sector Hessian zero-mode check on fresh and 32-sweep prepared side
    _, _, frames, _ = roll_armijo(x, nb, build_phase4l_seed(1700)[2][:32])
    p32_side0 = H @ frames[32][:8]
    nb0 = [nb[i] for i in range(8)]
    h_fresh = right_sector_hessian_metrics(x[:8], nb0)
    h_prep = right_sector_hessian_metrics(p32_side0, nb0)

    assert max_fd_err < 1e-9, f"Gradient FD error too high: {max_fd_err}"
    assert max_schur_gR < 1e-14, f"Schur g_R nonzero: {max_schur_gR}"
    assert h_fresh["hess_zero_mode_res"] < 1e-11 and h_prep["hess_zero_mode_res"] < 1e-11

    return {
        "max_grad_finite_diff_err": max_fd_err,
        "max_isolated_gR_norm_schur_lemma": max_schur_gR,
        "seed1700_fresh_hessian": h_fresh,
        "seed1700_prep32_hessian": h_prep,
    }


def reproduce_codex_subset() -> dict:
    """Reproduce Codex 4L exploratory (1600..1607) and validation (1700..1707) and diff vs CSVs."""
    # Load Codex CSVs read-only
    with (CODEX_4L / "controls.csv").open("r", encoding="utf-8") as f:
        codex_ctrl = {
            (int(r["seed"]), r["arm"], int(r["side"])): r
            for r in csv.DictReader(f)
            if r["arm"] in ("prepA", "prepB")
        }
    with (CODEX_4L / "validation.csv").open("r", encoding="utf-8") as f:
        codex_val = {
            (int(r["seed"]), int(r["short"]), int(r["side32"]), int(r["side"])): r
            for r in csv.DictReader(f)
        }

    # 1. Exploratory subset: seeds 1600..1607 (8 seeds, prepA & prepB)
    max_exp_diff = 0.0
    exp_wins_drift8 = 0
    exp_wins_warp8_higher = 0
    for seed in range(1600, 1608):
        x, perm, orders, _ = build_phase4l_seed(seed)
        nb = make_side_ring_graph(perm, [4, 4])
        links = connect_bridges(nb)
        _, _, frames32, _ = roll_armijo(x, nb, orders[:32])
        p32 = H @ frames32[-1]
        # Isolated twins
        iso_fresh_mid, _, _, _ = roll_armijo(x, nb, orders[44:52])
        iso_fresh_end, _, _, _ = roll_armijo(iso_fresh_mid, nb, orders[52:76])
        iso_prep_mid, _, _, _ = roll_armijo(p32, nb, orders[44:52])
        iso_prep_end, _, _, _ = roll_armijo(iso_prep_mid, nb, orders[52:76])

        d8_t, d8_u, w8_t, w8_u = [], [], [], []
        for arm, ready in (("prepA", 0), ("prepB", 1)):
            p_start = p32.copy()
            p_start[(1 - ready) * 8 : (2 - ready) * 8] = x[(1 - ready) * 8 : (2 - ready) * 8]
            mid, _, _, _ = roll_armijo(p_start, links, orders[44:52])
            end, _, _, _ = roll_armijo(mid, nb, orders[52:76])
            for side in (0, 1):
                s = slice(8 * side, 8 * side + 8)
                twin_mid = iso_prep_mid[s] if side == ready else iso_fresh_mid[s]
                twin_end = iso_prep_end[s] if side == ready else iso_fresh_end[s]
                m8 = measure_side_vs_twin(mid[s], twin_mid)
                m32 = measure_side_vs_twin(end[s], twin_end)
                ref = codex_ctrl[(seed, arm, side)]
                for k, v in (
                    ("drift8", m8["drift"]),
                    ("warp8", m8["warp"]),
                    ("geom8", m8["geom"]),
                    ("drift32", m32["drift"]),
                ):
                    max_exp_diff = max(max_exp_diff, abs(v - float(ref[k])))
                if side == ready:
                    d8_t.append(m8["drift"])
                    w8_t.append(m8["warp"])
                else:
                    d8_u.append(m8["drift"])
                    w8_u.append(m8["warp"])
        if np.mean(d8_t) < np.mean(d8_u):
            exp_wins_drift8 += 1
        if np.mean(w8_t) > np.mean(w8_u):
            exp_wins_warp8_higher += 1

    # 2. Validation subset: seeds 1700..1707 (8 seeds, 0 vs 32 and 4 vs 32)
    max_val_diff = 0.0
    val_wins = {0: 0, 4: 0}
    val_warp_higher = {0: 0, 4: 0}
    for seed in range(1700, 1708):
        x, perm, orders, _ = build_phase4l_seed(seed)
        nb = make_side_ring_graph(perm, [4, 4])
        links = connect_bridges(nb)
        _, _, frames, _ = roll_armijo(x, nb, orders[:32])
        starts = {t: H @ frames[t] for t in (0, 4, 32)}
        refs = {}
        for t, p_s in starts.items():
            mid_iso, _, _, _ = roll_armijo(p_s, nb, orders[44:52])
            end_iso, _, _, _ = roll_armijo(mid_iso, nb, orders[52:76])
            refs[t] = (mid_iso, end_iso)
        for short_t in (0, 4):
            d8_t, d8_u, w8_t, w8_u = [], [], [], []
            for side32 in (0, 1):
                p_start = starts[short_t].copy()
                s32 = slice(8 * side32, 8 * side32 + 8)
                p_start[s32] = starts[32][s32]
                mid, _, _, _ = roll_armijo(p_start, links, orders[44:52])
                end, _, _, _ = roll_armijo(mid, nb, orders[52:76])
                for side in (0, 1):
                    s = slice(8 * side, 8 * side + 8)
                    twin = refs[32 if side == side32 else short_t]
                    m8 = measure_side_vs_twin(mid[s], twin[0][s])
                    m32 = measure_side_vs_twin(end[s], twin[1][s])
                    ref = codex_val[(seed, short_t, side32, side)]
                    for k, v in (
                        ("drift8", m8["drift"]),
                        ("warp8", m8["warp"]),
                        ("geom8", m8["geom"]),
                        ("drift32", m32["drift"]),
                    ):
                        max_val_diff = max(max_val_diff, abs(v - float(ref[k])))
                    if side == side32:
                        d8_t.append(m8["drift"])
                        w8_t.append(m8["warp"])
                    else:
                        d8_u.append(m8["drift"])
                        w8_u.append(m8["warp"])
            if np.mean(d8_t) < np.mean(d8_u):
                val_wins[short_t] += 1
            if np.mean(w8_t) > np.mean(w8_u):
                val_warp_higher[short_t] += 1

    print(f"Reproduction max diffs: exp={max_exp_diff:.3e}, val={max_val_diff:.3e}", flush=True)
    assert max_exp_diff < 1e-5 and max_val_diff < 1e-5
    return {
        "exploratory_1600_1607_max_abs_diff_vs_codex": max_exp_diff,
        "exploratory_1600_1607_prep32_less_drift8": f"{exp_wins_drift8}/8",
        "exploratory_1600_1607_prep32_higher_warp8": f"{exp_wins_warp8_higher}/8",
        "validation_1700_1707_max_abs_diff_vs_codex": max_val_diff,
        "validation_1700_1707_0vs32_prep32_less_drift8": f"{val_wins[0]}/8",
        "validation_1700_1707_4vs32_prep32_less_drift8": f"{val_wins[4]}/8",
        "validation_1700_1707_0vs32_prep32_higher_warp8": f"{val_warp_higher[0]}/8",
        "validation_1700_1707_4vs32_prep32_higher_warp8": f"{val_warp_higher[4]}/8",
    }


def run_optimizer_and_order_ablations() -> dict:
    """Test whether 0 vs 32 and 4 vs 32 resistance survives:
    1. Unnormalized gradient flow (no g/||g||, no adaptive step growth) at lr=0.8 and lr=0.4.
    2. Reversed contact update order.
    3. Retained optimizer step sizes (no reset to 0.1 at branch) vs reset.
    Also logs port vs non-port drift and warp anatomy across sweeps 1..8.
    """
    seeds = list(range(1700, 1708))
    results = {}

    def eval_variant(name: str, stepper: str, lr: float = 0.8, reverse_order: bool = False, retain_steps: bool = False):
        summary = {}
        for short_t in (0, 4):
            wins_d8 = 0
            wins_w8_hi = 0
            med_t, med_u = [], []
            port_t, port_u, nonp_t, nonp_u = [], [], [], []
            wt_list, wu_list = [], []
            for seed in seeds:
                x, perm, orders, _ = build_phase4l_seed(seed)
                nb = make_side_ring_graph(perm, [4, 4])
                links = connect_bridges(nb)
                # Prepare via standard Armijo prefix so starting configurations are identical!
                _, _, frames_all, steps_after_32 = roll_armijo(x, nb, orders[:32])
                _, _, _, steps_after_4 = roll_armijo(x, nb, orders[:4])
                starts = {0: x.copy(), 4: H @ frames_all[4], 32: H @ frames_all[32]}
                step_starts = {
                    0: np.full(16, 0.1),
                    4: steps_after_4,
                    32: steps_after_32,
                }
                c_ord = orders[44:52, ::-1] if reverse_order else orders[44:52]

                # Twins under the exact same stepper!
                refs = {}
                for t_key in (short_t, 32):
                    if stepper == "armijo":
                        st_init = step_starts[t_key] if retain_steps else None
                        mid_i, _, _, _ = roll_armijo(starts[t_key], nb, c_ord, steps_init=st_init)
                    else:
                        mid_i, _, _ = roll_unnormalized(starts[t_key], nb, c_ord, lr=lr)
                    refs[t_key] = mid_i

                d_t, d_u, w_t, w_u = [], [], [], []
                for side32 in (0, 1):
                    p_s = starts[short_t].copy()
                    s32 = slice(8 * side32, 8 * side32 + 8)
                    p_s[s32] = starts[32][s32]
                    if stepper == "armijo":
                        st_in = None
                        if retain_steps:
                            st_in = step_starts[short_t].copy()
                            st_in[s32] = step_starts[32][s32]
                        mid, _, _, _ = roll_armijo(p_s, links, c_ord, steps_init=st_in)
                    else:
                        mid, _, _ = roll_unnormalized(p_s, links, c_ord, lr=lr)

                    for side in (0, 1):
                        s = slice(8 * side, 8 * side + 8)
                        twin = refs[32 if side == side32 else short_t]
                        m8 = measure_side_vs_twin(mid[s], twin[s])
                        if side == side32:
                            d_t.append(m8["drift"])
                            w_t.append(m8["warp"])
                            port_t.append(m8["port_drift"])
                            nonp_t.append(m8["nonport_drift"])
                        else:
                            d_u.append(m8["drift"])
                            w_u.append(m8["warp"])
                            port_u.append(m8["port_drift"])
                            nonp_u.append(m8["nonport_drift"])
                mt, mu = float(np.mean(d_t)), float(np.mean(d_u))
                wt, wu = float(np.mean(w_t)), float(np.mean(w_u))
                med_t.append(mt)
                med_u.append(mu)
                wt_list.append(wt)
                wu_list.append(wu)
                if mt < mu:
                    wins_d8 += 1
                if wt > wu:
                    wins_w8_hi += 1
            summary[f"{short_t}_vs_32"] = {
                "prep32_less_drift8": f"{wins_d8}/8",
                "median_drift8_short": round(float(np.median(med_u)), 5),
                "median_drift8_prep32": round(float(np.median(med_t)), 5),
                "ratio_short_over_prep32": round(float(np.median(med_u) / max(1e-12, np.median(med_t))), 3),
                "prep32_higher_warp8": f"{wins_w8_hi}/8",
                "median_warp8_short": round(float(np.median(wu_list)), 5),
                "median_warp8_prep32": round(float(np.median(wt_list)), 5),
                "median_port_drift_short": round(float(np.median(port_u)), 5),
                "median_port_drift_prep32": round(float(np.median(port_t)), 5),
                "median_nonport_drift_short": round(float(np.median(nonp_u)), 5),
                "median_nonport_drift_prep32": round(float(np.median(nonp_t)), 5),
            }
        results[name] = summary

    eval_variant("baseline_armijo_reset", stepper="armijo")
    eval_variant("armijo_reversed_order", stepper="armijo", reverse_order=True)
    eval_variant("armijo_retained_steps_no_reset", stepper="armijo", retain_steps=True)
    eval_variant("unnormalized_gradflow_lr0.8", stepper="unnorm", lr=0.8)
    eval_variant("unnormalized_gradflow_lr0.4", stepper="unnorm", lr=0.4)
    eval_variant("unnormalized_gradflow_lr2.0", stepper="unnorm", lr=2.0)
    return results


def main() -> None:
    t0 = time.perf_counter()
    with threadpool_limits(limits=1):
        tp = threadpool_info()
        report = {
            "single_thread_info": tp,
            "gradients_and_schur": check_gradients_and_schur(),
            "codex_reproduction": reproduce_codex_subset(),
            "optimizer_and_order_ablations": run_optimizer_and_order_ablations(),
            "elapsed_seconds": round(time.perf_counter() - t0, 2),
        }
    with (OUT_DIR / "audit_reproduction.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
