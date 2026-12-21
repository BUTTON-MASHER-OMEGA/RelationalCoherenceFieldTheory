"""Discriminating small alternative addressing the two flaws exposed by the primary audit:

1. Finite-sample background chirality skew (8/12 right-leaning random exteriors in seeds 700..711
   allowed even a reflection-even O(4) scalar ext_ov_mean_192 to reach 18/24 under LOEO midpoint
   shift while depressing the zero-parameter exterior witness to 15/24).
   -> Fix: Use 12 mirror-antithetic fresh environments (6 fresh seeds 720..725 + their 6 exact
      O(4)-reflected partner environments), with Leave-One-Mirror-Pair-Out (LOMPO) evaluation
      so every training split has exact zero background chirality bias.

2. Kinematic-freeze confound in Codex's ramp_both (d=1 tangent restriction at peak contact load
   L=19 froze the core inside its initial chiral hemisphere, preserving 23/24 at peak t=56).
   -> Fix: Compare ramp_both (L=1..19..0, d=6..1..6) directly against unfrozen contact compression
      ramp_contacts (L=1..19..0, d=6 throughout) and late_from_peak_contacts (unexposed t=56
      exterior swap under d=6) on the same 12 mirror-balanced environments.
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
from itertools import product
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits

from model_dynamics import (
    N_CORE,
    N_MODULES,
    RAMP_LEVELS,
    STEP_RESET_SWEEPS,
    make_initial_state,
    measure_boundary_step,
    measure_core,
    measure_exterior,
    qconj,
    setup_environment,
    update_single_module,
)

OUT_DIR = Path(__file__).resolve().parent
BASE_SEEDS = list(range(720, 726))  # 6 fresh seeds -> 12 mirror-balanced environments
SWAP_MAT6 = np.block([[np.zeros((3, 3)), -np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])


def make_mirror_environment(env: dict) -> dict:
    """Exact O(4)-reflected environment: p_ext -> qconj(p_ext), u_core <-> qconj(v_core), basis reflected."""
    m_env = dict(env)
    m_env["seed"] = f"{env['seed']}M"
    # Under q -> qconj(q): qconj(u T^{(0)} v) = qconj(v) qconj(T^{(0)}) qconj(u) = qconj(v) T^{(1)} qconj(u).
    # Setting u' = qconj(v), v' = qconj(u) ensures qconj(p(B=0, env)) == p(B=1, m_env) identically!
    m_env["u_core"] = qconj(env["v_core"]).copy()
    m_env["v_core"] = qconj(env["u_core"]).copy()
    m_env["p_ext0"] = qconj(env["p_ext0"]).copy()
    m_env["basis"] = np.einsum("ab,nbc->nac", SWAP_MAT6, env["basis"])
    return m_env


def run_arm(
    env: dict,
    p_init: np.ndarray,
    mode: str,
    start_sweep: int = 1,
    steps_init: np.ndarray | None = None,
) -> dict:
    """mode in {'disconnected_d6', 'ramp_both', 'ramp_contacts', 'late_contacts'}."""
    p = p_init.copy()
    steps = np.full(N_MODULES, 0.1, dtype=np.float64) if steps_init is None else steps_init.copy()
    snaps = {}
    steps_snaps = {}
    bnd_records = []

    for sw in range(start_sweep, len(RAMP_LEVELS) + 1):
        if sw in STEP_RESET_SWEEPS:
            steps[:] = 0.1
        sched_level = RAMP_LEVELS[sw - 1]
        eff_level = 0 if mode == "disconnected_d6" else sched_level
        nb = env["stack"][eff_level]
        cross_edges = env["cross_edges_by_level"][eff_level]
        perm = env["order"][sw - 1]

        for mod_i in perm:
            idx = int(mod_i)
            dim = int(env["dim_schedule"][sw - 1, idx]) if mode == "ramp_both" else 6
            update_single_module(p, steps, idx, nb[idx], env["basis"][idx], dim)

        if sw <= 112:
            b_chi, b_ov = measure_boundary_step(p, cross_edges)
            bnd_records.append((sw, eff_level, b_chi, b_ov))

        if sw in (56, 112, 192):
            snaps[sw] = p.copy()
            steps_snaps[sw] = steps.copy()

    return {"snaps": snaps, "steps_snaps": steps_snaps, "bnd_records": bnd_records}


def eval_channel(y0: np.ndarray, y1: np.ndarray, pair_ids: np.ndarray, is_chi: bool = True) -> dict:
    """Evaluate paired difference, zero-parameter witness, and Leave-One-Mirror-Pair-Out (LOMPO) 1D decoder."""
    diffs = y1 - y0
    # Exact sign-flip across all 2^12 = 4096 flips
    flips12 = np.array(list(product([1.0, -1.0], repeat=12)), dtype=np.float64)
    p_sign = float(np.mean(np.abs((flips12 @ diffs) / 12.0) >= abs(float(np.mean(diffs))) - 1e-15))

    # Fixed witness (zero parameters)
    fw_acc = None
    fw_corr = None
    fw_p = None
    if is_chi:
        c_orig = np.where(y0 > 0, 1.0, np.where(y0 < 0, 0.0, 0.5)) + np.where(
            y1 < 0, 1.0, np.where(y1 > 0, 0.0, 0.5)
        )
        c_swap = np.where(y1 > 0, 1.0, np.where(y1 < 0, 0.0, 0.5)) + np.where(
            y0 < 0, 1.0, np.where(y0 > 0, 0.0, 0.5)
        )
        fw_corr = float(np.sum(c_orig))
        fw_acc = fw_corr / 24.0
        swaps12 = np.array(list(product([0, 1], repeat=12)), dtype=int)
        null_fw = np.array([np.sum(np.where(s == 0, c_orig, c_swap)) for s in swaps12])
        fw_p = float(np.mean(np.abs(null_fw - 12.0) >= abs(fw_corr - 12.0) - 1e-12))

    # Leave-One-Mirror-Pair-Out (6 folds of 4 runs = 24 single-run predictions)
    def lompo_corr(v0: np.ndarray, v1: np.ndarray) -> float:
        tot = 0.0
        for p_id in range(6):
            tr = pair_ids != p_id
            te = np.flatnonzero(pair_ids == p_id)
            m0, m1 = float(np.mean(v0[tr])), float(np.mean(v1[tr]))
            thr = 0.5 * (m0 + m1)
            pol = 1.0 if m1 >= m0 else -1.0
            for idx in te:
                for tb, val in ((0, v0[idx]), (1, v1[idx])):
                    d = pol * (val - thr)
                    tot += 0.5 if abs(d) < 1e-14 else float((1 if d > 0 else 0) == tb)
        return tot

    obs_lompo = lompo_corr(y0, y1)
    swaps12 = np.array(list(product([0, 1], repeat=12)), dtype=int)
    null_lompo = np.array(
        [lompo_corr(np.where(s == 0, y0, y1), np.where(s == 0, y1, y0)) for s in swaps12]
    )
    p_lompo = float(np.mean(null_lompo >= obs_lompo - 1e-12))

    return {
        "mean_b0": float(np.mean(y0)),
        "mean_b1": float(np.mean(y1)),
        "mean_paired_diff": float(np.mean(diffs)),
        "sign_split_neg_pos": [int(np.sum(diffs < -1e-12)), int(np.sum(diffs > 1e-12))],
        "exact_paired_signflip_p": p_sign,
        "fixed_witness_correct_24": fw_corr,
        "fixed_witness_accuracy": fw_acc,
        "fixed_witness_exact_p": fw_p,
        "lompo_1d_correct_24": obs_lompo,
        "lompo_1d_accuracy": obs_lompo / 24.0,
        "lompo_1d_exact_p": p_lompo,
    }


def main() -> None:
    t0 = time.perf_counter()
    with threadpool_limits(limits=1):
        envs = []
        for p_id, s in enumerate(BASE_SEEDS):
            base_e = setup_environment(s)
            base_e["pair_id"] = p_id
            mirr_e = make_mirror_environment(base_e)
            mirr_e["pair_id"] = p_id
            envs.append(base_e)
            envs.append(mirr_e)

        rows = []
        for env_idx, env in enumerate(envs):
            disc = {}
            rboth = {}
            rcont = {}
            for bit in (0, 1):
                p0 = make_initial_state(env, bit)
                disc[bit] = run_arm(env, p0, "disconnected_d6")
                rboth[bit] = run_arm(env, p0, "ramp_both")
                rcont[bit] = run_arm(env, p0, "ramp_contacts")

            # Verify zero exterior leakage in disconnected_d6
            assert np.max(np.abs(disc[1]["snaps"][192][N_CORE:] - disc[0]["snaps"][192][N_CORE:])) == 0.0

            # Late swap at peak t=56 under unfrozen d=6 contacts
            lcont = {}
            for bit in (0, 1):
                p_sw = np.vstack([rcont[bit]["snaps"][56][:N_CORE], disc[bit]["snaps"][56][N_CORE:]])
                st_sw = np.concatenate(
                    [rcont[bit]["steps_snaps"][56][:N_CORE], disc[bit]["steps_snaps"][56][N_CORE:]]
                )
                res = run_arm(env, p_sw, "late_contacts", start_sweep=57, steps_init=st_sw)
                res["snaps"][56] = p_sw.copy()
                lcont[bit] = res

            for arm_name, store in (
                ("disconnected_d6", disc),
                ("ramp_both", rboth),
                ("ramp_contacts", rcont),
                ("late_contacts", lcont),
            ):
                for bit in (0, 1):
                    res = store[bit]
                    c56 = measure_core(res["snaps"][56][:N_CORE])
                    c192 = measure_core(res["snaps"][192][:N_CORE])
                    e192 = measure_exterior(res["snaps"][192][N_CORE:], env["ext_ring_edges_local"])
                    early_b = [r[2] for r in res["bnd_records"] if 1 <= r[0] <= 36 and r[1] > 0]
                    late_b = [r[2] for r in res["bnd_records"] if 77 <= r[0] <= 112 and r[1] > 0]
                    rows.append(
                        {
                            "env_idx": env_idx,
                            "pair_id": env["pair_id"],
                            "seed": str(env["seed"]),
                            "arm": arm_name,
                            "bit": bit,
                            "core_chi_56": c56["chi"],
                            "core_is600_56": c56["is_600"],
                            "core_chi_192": c192["chi"],
                            "core_is600_192": c192["is_600"],
                            "core_is3p2_192": c192["is_3plus2"],
                            "ext_chi_192": e192["chi"],
                            "ext_ring_chi_192": e192["ring_chi"],
                            "ext_sharedL_192": e192["shared_L"],
                            "ext_sharedR_192": e192["shared_R"],
                            "ext_ov_mean_192": e192["ov_mean"],
                            "bnd_chi_early": float(np.mean(early_b)) if early_b else 0.0,
                            "bnd_chi_late": float(np.mean(late_b)) if late_b else 0.0,
                        }
                    )

        with (OUT_DIR / "alternative_trials.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        # Summarize mirror-balanced alternative results
        pair_ids = np.array([e["pair_id"] for e in envs], dtype=int)
        alt_summary = {
            "n_environments": 12,
            "design": "6 fresh seeds (720..725) + 6 exact O(4)-mirror partners (720M..725M)",
            "elapsed_seconds": round(time.perf_counter() - t0, 3),
            "arms": {},
        }

        # Verify exact zero net background chirality bias in disconnected_d6
        d_ext0 = np.array(
            [r["ext_chi_192"] for r in rows if r["arm"] == "disconnected_d6" and r["bit"] == 0]
        )
        assert abs(float(np.mean(d_ext0))) < 1e-11, f"Mirror balance residual: {np.mean(d_ext0)}"
        alt_summary["disconnected_mean_ext_chi_192"] = float(np.mean(d_ext0))

        for arm_name in ("ramp_both", "ramp_contacts", "late_contacts"):
            sub = [r for r in rows if r["arm"] == arm_name]
            n600 = sum(r["core_is600_192"] for r in sub)
            kept = sum(
                1
                for r in sub
                if r["core_is600_192"] == 1
                and ((r["bit"] == 0 and r["core_chi_192"] > 0.1) or (r["bit"] == 1 and r["core_chi_192"] < -0.1))
            )
            flipped = sum(
                1
                for r in sub
                if r["core_is600_192"] == 1
                and ((r["bit"] == 0 and r["core_chi_192"] < -0.1) or (r["bit"] == 1 and r["core_chi_192"] > 0.1))
            )

            def arr(col: str, b: int) -> np.ndarray:
                return np.array([r[col] for r in sub if r["bit"] == b], dtype=np.float64)

            alt_summary["arms"][arm_name] = {
                "core_600_t192": f"{n600}/24",
                "core_600_kept_hand": f"{kept}/{n600}" if n600 else "0/0",
                "core_600_flipped_hand": f"{flipped}/{n600}" if n600 else "0/0",
                "core_chi_56": eval_channel(arr("core_chi_56", 0), arr("core_chi_56", 1), pair_ids, True),
                "core_chi_192": eval_channel(arr("core_chi_192", 0), arr("core_chi_192", 1), pair_ids, True),
                "ext_chi_192": eval_channel(arr("ext_chi_192", 0), arr("ext_chi_192", 1), pair_ids, True),
                "ext_ring_chi_192": eval_channel(
                    arr("ext_ring_chi_192", 0), arr("ext_ring_chi_192", 1), pair_ids, True
                ),
                "ext_ov_mean_192_pure_O4": eval_channel(
                    arr("ext_ov_mean_192", 0), arr("ext_ov_mean_192", 1), pair_ids, False
                ),
                "bnd_chi_early": eval_channel(arr("bnd_chi_early", 0), arr("bnd_chi_early", 1), pair_ids, True),
                "bnd_chi_late": eval_channel(arr("bnd_chi_late", 0), arr("bnd_chi_late", 1), pair_ids, True),
            }

        with (OUT_DIR / "alternative_summary.json").open("w", encoding="utf-8") as f:
            json.dump(alt_summary, f, indent=2)

        print("=== MIRROR-BALANCED ALTERNATIVE SUMMARY ===")
        print(f"Disconnected mean ext_chi_192: {alt_summary['disconnected_mean_ext_chi_192']:.3e}")
        for arm_name, d in alt_summary["arms"].items():
            print(
                f"\n[{arm_name}] core_600={d['core_600_t192']} (kept={d['core_600_kept_hand']}, flipped={d['core_600_flipped_hand']})"
            )
            for ck in (
                "core_chi_56",
                "core_chi_192",
                "ext_chi_192",
                "ext_ring_chi_192",
                "ext_ov_mean_192_pure_O4",
                "bnd_chi_early",
                "bnd_chi_late",
            ):
                c = d[ck]
                print(
                    f"  {ck:25s} | diff={c['mean_paired_diff']:+.6f} (p={c['exact_paired_signflip_p']:.4f}) | "
                    f"fixed={c['fixed_witness_correct_24']}/24 | LOMPO={c['lompo_1d_correct_24']}/24 (p={c['lompo_1d_exact_p']:.4f})"
                )


if __name__ == "__main__":
    main()
