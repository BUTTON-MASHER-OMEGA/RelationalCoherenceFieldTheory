"""Investigations D & F: Dominance vs. Resistance & Internal Accommodation Anatomy.

Seeds: 2300..2311 (12 fresh paired environments).
Compares 0 vs 32, 4 vs 32, and 32 vs 32 (reversed roles averaged per seed) under both
Phase 4L Armijo (reset 0.1) and unnormalized gradient flow (lr=2.0).

Measures separately (Section 4D):
  - self-displacement (drift8, drift32)
  - partner displacement
  - direction of partner alignment (fractional pull toward self's initial reference & Phase 4J nearer-ref)
  - internal distortion (warp8, warp_port_nonport8, warp_nonport_only8, geom8)
  - recovery time (isolated sweeps after separation until warp < 1e-4)
  - boundary mismatch (mean cross-bridge overlap during contact)
  - accumulated adjustment (excess accepted path vs twin)
  - persistence after separation (drift32 / drift8 retention ratio)

Decomposes internal accommodation sweep-by-sweep (Section 4F):
  - port_drift(t), nonport_drift(t), warp_pnp(t), warp_np(t), step_port(t), step_nonport(t)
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
    build_phase4l_seed,
    connect_bridges,
    make_side_ring_graph,
    measure_side_vs_twin,
    quat_set_dist,
    roll_armijo,
    roll_unnormalized,
    score,
    stabilizers,
)

OUT_DIR = Path(__file__).resolve().parent
SEEDS = list(range(2300, 2312))


def boundary_mismatch_mean(frames_c: np.ndarray) -> float:
    """Mean k=8 overlap across bridges (0,8) and (4,12) over contact sweeps 1..8."""
    vals = []
    for t in range(1, len(frames_c)):
        p = H @ frames_c[t]
        for a, b in ((0, 8), (4, 12)):
            dots = p[a] @ p[b].T
            vals.append(float(np.exp(8.0 * (dots - 1.0)).mean()))
    return float(np.mean(vals))


def recovery_time_sweeps(frames_rec: np.ndarray, side: int, tol: float = 1e-4) -> int:
    """First recovery sweep (1..24) where internal right warp < tol (or 25 if unrecovered)."""
    s = slice(8 * side, 8 * side + 8)
    for t in range(1, len(frames_rec)):
        p_s = H @ frames_rec[t, s]
        r_s = stabilizers(p_s)[1]
        # Fast proxy: max dist to module 0 * sqrt(...) or exact RMS warp
        w = float(
            np.sqrt(
                np.mean(
                    [quat_set_dist(r_s[i], r_s[j]) ** 2 for i in range(8) for j in range(i + 1, 8)]
                )
            )
        )
        if w < tol:
            return t
    return len(frames_rec)


def mean_dist_to_ref(p_side: np.ndarray, ref24: np.ndarray) -> float:
    r_s = stabilizers(p_side)[1]
    return float(np.mean([quat_set_dist(u, ref24) for u in r_s]))


def main() -> None:
    t0 = time.perf_counter()
    with threadpool_limits(limits=1):
        rows = []
        sweep_rows = []

        for seed in SEEDS:
            x, perm, orders, _ = build_phase4l_seed(seed)
            nb = make_side_ring_graph(perm, [4, 4])
            links = connect_bridges(nb)

            _, _, frames_p, _ = roll_armijo(x, nb, orders[:32])
            starts = {0: x.copy(), 4: H @ frames_p[4], 32: H @ frames_p[32]}

            # Initial right stabilizer references (identical across prep durations by Schur's lemma!)
            refA = stabilizers(x[:8])[1][0]
            refB = stabilizers(x[8:])[1][0]
            D0 = quat_set_dist(refA, refB)

            # Disconnected twins (Armijo & unnormalized)
            twins_arm = {}
            twins_un = {}
            for tk, p_s in starts.items():
                ma, st_iso_c, fc_iso, _ = roll_armijo(p_s, nb, orders[44:52])
                ea, _, _, _ = roll_armijo(ma, nb, orders[52:76])
                twins_arm[tk] = (ma, ea, st_iso_c, fc_iso)
                mu, _, _ = roll_unnormalized(p_s, nb, orders[44:52], lr=2.0)
                eu, _, _ = roll_unnormalized(mu, nb, orders[52:76], lr=2.0)
                twins_un[tk] = (mu, eu)

            for short_t in (0, 4, 32):
                roles = (0,) if short_t == 32 else (0, 1)
                for side32 in roles:
                    p_init = starts[short_t].copy()
                    s32 = slice(8 * side32, 8 * side32 + 8)
                    p_init[s32] = starts[32][s32]

                    # Armijo run
                    mid_a, st_live_c, fc_live, _ = roll_armijo(p_init, links, orders[44:52])
                    end_a, _, fr_live, _ = roll_armijo(mid_a, nb, orders[52:76])
                    bnd_ov = boundary_mismatch_mean(fc_live)

                    # Unnormalized run
                    mid_u, _, _ = roll_unnormalized(p_init, links, orders[44:52], lr=2.0)
                    end_u, _, _ = roll_unnormalized(mid_u, nb, orders[52:76], lr=2.0)

                    # Sweep-by-sweep anatomy for 4 vs 32 (Armijo)
                    if short_t == 4:
                        for sw in range(1, 9):
                            p_sw = H @ fc_live[sw]
                            for side in (0, 1):
                                s = slice(8 * side, 8 * side + 8)
                                dur_self = 32 if side == side32 else 4
                                p_iso_sw = H @ twins_arm[dur_self][3][sw, s]
                                ms = measure_side_vs_twin(p_sw[s], p_iso_sw)
                                sweep_rows.append(
                                    {
                                        "seed": seed,
                                        "side32": side32,
                                        "side": side,
                                        "is_prep32": int(side == side32),
                                        "sweep": sw,
                                        "drift": ms["drift"],
                                        "port_drift": ms["port_drift"],
                                        "nonport_drift": ms["nonport_drift"],
                                        "warp": ms["warp"],
                                        "warp_pnp": ms["warp_port_nonport"],
                                        "warp_np": ms["warp_nonport_only"],
                                        "step_port": float(st_live_c[sw - 1, [8 * side, 8 * side + 4]].mean()),
                                        "step_nonport": float(
                                            st_live_c[sw - 1, [8 * side + k for k in (1, 2, 3, 5, 6, 7)]].mean()
                                        ),
                                    }
                                )

                    # Per-side directional dominance and accommodation summary
                    for side in (0, 1):
                        s = slice(8 * side, 8 * side + 8)
                        sp = slice(8 * (1 - side), 8 * (1 - side) + 8)
                        dur_self = 32 if side == side32 else short_t
                        dur_part = short_t if side == side32 else 32
                        ref_self = refA if side == 0 else refB
                        ref_part = refB if side == 0 else refA

                        m8 = measure_side_vs_twin(mid_a[s], twins_arm[dur_self][0][s])
                        m32 = measure_side_vs_twin(end_a[s], twins_arm[dur_self][1][s])
                        m8_p = measure_side_vs_twin(mid_a[sp], twins_arm[dur_part][0][sp])
                        m32_p = measure_side_vs_twin(end_a[sp], twins_arm[dur_part][1][sp])

                        # Directional alignment toward self's reference (at t=8 and t=32)
                        self_to_self8 = mean_dist_to_ref(mid_a[s], ref_self) / D0
                        self_to_part8 = mean_dist_to_ref(mid_a[s], ref_part) / D0
                        part_to_self8 = mean_dist_to_ref(mid_a[sp], ref_self) / D0
                        part_to_part8 = mean_dist_to_ref(mid_a[sp], ref_part) / D0

                        self_to_self32 = mean_dist_to_ref(end_a[s], ref_self) / D0
                        self_to_part32 = mean_dist_to_ref(end_a[s], ref_part) / D0
                        part_to_self32 = mean_dist_to_ref(end_a[sp], ref_self) / D0
                        part_to_part32 = mean_dist_to_ref(end_a[sp], ref_part) / D0

                        # Unnormalized directional pull
                        m8_u = measure_side_vs_twin(mid_u[s], twins_un[dur_self][0][s])
                        part_pull_u8 = 1.0 - mean_dist_to_ref(mid_u[sp], ref_self) / D0

                        motion = float((st_live_c[:, s] - twins_arm[dur_self][2][:, s]).sum() / 8.0)
                        rec_t = recovery_time_sweeps(fr_live, side, tol=1e-4)

                        rows.append(
                            {
                                "seed": seed,
                                "short_t": short_t,
                                "side32": side32,
                                "side": side,
                                "is_prep32": int(side == side32),
                                "D0": D0,
                                "self_drift8": m8["drift"],
                                "partner_drift8": m8_p["drift"],
                                "self_drift32": m32["drift"],
                                "partner_drift32": m32_p["drift"],
                                "retention_ratio": m32["drift"] / max(1e-12, m8["drift"]),
                                "port_drift8": m8["port_drift"],
                                "nonport_drift8": m8["nonport_drift"],
                                "warp8": m8["warp"],
                                "warp_pnp8": m8["warp_port_nonport"],
                                "warp_np8": m8["warp_nonport_only"],
                                "geom8": m8["geom"],
                                "recovery_sweeps": rec_t,
                                "boundary_mismatch": bnd_ov,
                                "motion": motion,
                                "partner_pull_toward_self8": 1.0 - part_to_self8,
                                "partner_pull_toward_self32": 1.0 - part_to_self32,
                                "both_nearer_self_ref8": int(
                                    self_to_self8 < self_to_part8 and part_to_self8 < part_to_part8
                                ),
                                "both_nearer_self_ref32": int(
                                    self_to_self32 < self_to_part32 and part_to_self32 < part_to_part32
                                ),
                                "unnorm_self_drift8": m8_u["drift"],
                                "unnorm_partner_pull8": part_pull_u8,
                            }
                        )
            print(f"Exp D/F seed {seed} done", flush=True)

        with (OUT_DIR / "exp_d_dominance.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        with (OUT_DIR / "exp_f_sweep_anatomy.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(sweep_rows[0].keys()))
            w.writeheader()
            w.writerows(sweep_rows)

        # Summarize D & F
        summary = {"n_seeds": len(SEEDS), "dominance": {}, "sweep_anatomy_4vs32": {}, "elapsed_seconds": round(time.perf_counter() - t0, 2)}
        for short_t in (0, 4):
            sub = [r for r in rows if r["short_t"] == short_t]
            less_self_d8 = 0
            more_pull_p8 = 0
            more_pull_p32 = 0
            nearer_self8_p32 = 0
            nearer_self8_sh = 0
            nearer_self32_p32 = 0
            nearer_self32_sh = 0
            less_unnorm_d8 = 0
            more_unnorm_pull8 = 0

            med_vals = {
                k: []
                for k in (
                    "p32_drift8", "sh_drift8", "p32_pull8", "sh_pull8", "p32_pull32", "sh_pull32",
                    "p32_warp8", "sh_warp8", "p32_warp_pnp8", "sh_warp_pnp8",
                    "p32_warp_np8", "sh_warp_np8", "p32_rec", "sh_rec",
                    "p32_motion", "sh_motion", "p32_ret", "sh_ret",
                )
            }
            for seed in SEEDS:
                s_p = [r for r in sub if r["seed"] == seed and r["is_prep32"] == 1]
                s_s = [r for r in sub if r["seed"] == seed and r["is_prep32"] == 0]
                dp, ds = np.mean([r["self_drift8"] for r in s_p]), np.mean([r["self_drift8"] for r in s_s])
                pp8, ps8 = np.mean([r["partner_pull_toward_self8"] for r in s_p]), np.mean([r["partner_pull_toward_self8"] for r in s_s])
                pp32, ps32 = np.mean([r["partner_pull_toward_self32"] for r in s_p]), np.mean([r["partner_pull_toward_self32"] for r in s_s])
                if dp < ds: less_self_d8 += 1
                if pp8 > ps8: more_pull_p8 += 1
                if pp32 > ps32: more_pull_p32 += 1
                if np.mean([r["unnorm_self_drift8"] for r in s_p]) < np.mean([r["unnorm_self_drift8"] for r in s_s]):
                    less_unnorm_d8 += 1
                if np.mean([r["unnorm_partner_pull8"] for r in s_p]) > np.mean([r["unnorm_partner_pull8"] for r in s_s]):
                    more_unnorm_pull8 += 1
                nearer_self8_p32 += sum(r["both_nearer_self_ref8"] for r in s_p)
                nearer_self8_sh += sum(r["both_nearer_self_ref8"] for r in s_s)
                nearer_self32_p32 += sum(r["both_nearer_self_ref32"] for r in s_p)
                nearer_self32_sh += sum(r["both_nearer_self_ref32"] for r in s_s)

                med_vals["p32_drift8"].append(dp); med_vals["sh_drift8"].append(ds)
                med_vals["p32_pull8"].append(pp8); med_vals["sh_pull8"].append(ps8)
                med_vals["p32_pull32"].append(pp32); med_vals["sh_pull32"].append(ps32)
                med_vals["p32_warp8"].append(np.mean([r["warp8"] for r in s_p]))
                med_vals["sh_warp8"].append(np.mean([r["warp8"] for r in s_s]))
                med_vals["p32_warp_pnp8"].append(np.mean([r["warp_pnp8"] for r in s_p]))
                med_vals["sh_warp_pnp8"].append(np.mean([r["warp_pnp8"] for r in s_s]))
                med_vals["p32_warp_np8"].append(np.mean([r["warp_np8"] for r in s_p]))
                med_vals["sh_warp_np8"].append(np.mean([r["warp_np8"] for r in s_s]))
                med_vals["p32_rec"].append(np.mean([r["recovery_sweeps"] for r in s_p]))
                med_vals["sh_rec"].append(np.mean([r["recovery_sweeps"] for r in s_s]))
                med_vals["p32_motion"].append(np.mean([r["motion"] for r in s_p]))
                med_vals["sh_motion"].append(np.mean([r["motion"] for r in s_s]))
                med_vals["p32_ret"].append(np.mean([r["retention_ratio"] for r in s_p]))
                med_vals["sh_ret"].append(np.mean([r["retention_ratio"] for r in s_s]))

            summary["dominance"][f"{short_t}_vs_32"] = {
                "prep32_less_self_drift8": f"{less_self_d8}/12",
                "prep32_more_partner_pull8": f"{more_pull_p8}/12",
                "prep32_more_partner_pull32": f"{more_pull_p32}/12",
                "both_nearer_prep32_ref_t8_out_of_24": f"{nearer_self8_p32}/24",
                "both_nearer_short_ref_t8_out_of_24": f"{nearer_self8_sh}/24",
                "both_nearer_prep32_ref_t32_out_of_24": f"{nearer_self32_p32}/24",
                "both_nearer_short_ref_t32_out_of_24": f"{nearer_self32_sh}/24",
                "unnorm_prep32_less_drift8": f"{less_unnorm_d8}/12",
                "unnorm_prep32_more_pull8": f"{more_unnorm_pull8}/12",
                "medians": {k: round(float(np.median(v)), 5) for k, v in med_vals.items()},
            }

        # Equal-prep 32 vs 32: does the less-displaced side also pull its partner more?
        sub32 = [r for r in rows if r["short_t"] == 32]
        eq_less_pulls_more = 0
        for seed in SEEDS:
            r0 = [r for r in sub32 if r["seed"] == seed and r["side"] == 0][0]
            r1 = [r for r in sub32 if r["seed"] == seed and r["side"] == 1][0]
            if (r0["self_drift8"] - r1["self_drift8"]) * (
                r0["partner_pull_toward_self8"] - r1["partner_pull_toward_self8"]
            ) < 0:
                eq_less_pulls_more += 1
        summary["dominance"]["equal_32_vs_32_less_drift_pulls_partner_more"] = f"{eq_less_pulls_more}/12"

        # Sweep-by-sweep medians for 4 vs 32
        for sw in range(1, 9):
            for flag, label in ((1, "prep32"), (0, "prep4")):
                ss = [r for r in sweep_rows if r["sweep"] == sw and r["is_prep32"] == flag]
                summary["sweep_anatomy_4vs32"][f"sw{sw}_{label}"] = {
                    k: round(float(np.median([r[k] for r in ss])), 5)
                    for k in ("drift", "port_drift", "nonport_drift", "warp", "warp_pnp", "warp_np", "step_port", "step_nonport")
                }

        with (OUT_DIR / "exp_d_f_summary.json").open("w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
