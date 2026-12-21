"""Execute the pre-registered Phase 4E 12-environment paired experiment (single CPU thread)."""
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

from model_dynamics import (
    N_CORE,
    N_MODULES,
    RAMP_LEVELS,
    STEP_RESET_SWEEPS,
    make_initial_state,
    measure_boundary_step,
    measure_core,
    measure_exterior,
    setup_environment,
    update_single_module,
)

OUT_DIR = Path(__file__).resolve().parent
ENV_SEEDS = list(range(700, 712))  # 12 fresh paired environments
CHECKPOINTS = (0, 36, 56, 112, 192)


def run_trajectory(
    env: dict,
    p_init: np.ndarray,
    arm: str,
    start_sweep: int = 1,
    steps_init: np.ndarray | None = None,
) -> dict:
    """Run sweeps [start_sweep .. 192] deterministically under fixed environment policy."""
    p = p_init.copy()
    steps = np.full(N_MODULES, 0.1, dtype=np.float64) if steps_init is None else steps_init.copy()

    snaps = {}
    steps_snaps = {}
    if start_sweep == 1:
        snaps[0] = p.copy()

    bnd_records = []
    total_moves_core = 0
    total_moves_ext = 0

    for sw in range(start_sweep, len(RAMP_LEVELS) + 1):
        if sw in STEP_RESET_SWEEPS:
            steps[:] = 0.1

        sched_level = RAMP_LEVELS[sw - 1]
        eff_level = 0 if arm == "disconnected" else sched_level
        nb = env["stack"][eff_level]
        cross_edges = env["cross_edges_by_level"][eff_level]
        perm = env["order"][sw - 1]
        dims = env["dim_schedule"][sw - 1]

        sw_moves_core = 0
        sw_moves_ext = 0
        for mod_i in perm:
            idx = int(mod_i)
            moved, _ = update_single_module(
                p, steps, idx, nb[idx], env["basis"][idx], int(dims[idx])
            )
            if idx < N_CORE:
                sw_moves_core += moved
            else:
                sw_moves_ext += moved

        total_moves_core += sw_moves_core
        total_moves_ext += sw_moves_ext

        if sw <= 112:
            # Record boundary observable across active cross-edges (0.0 if disconnected)
            b_chi, b_ov = measure_boundary_step(p, cross_edges)
            bnd_records.append((sw, eff_level, b_chi, b_ov, sw_moves_core, sw_moves_ext))

        if sw in CHECKPOINTS:
            snaps[sw] = p.copy()
            steps_snaps[sw] = steps.copy()

    return {
        "snaps": snaps,
        "steps_snaps": steps_snaps,
        "bnd_records": bnd_records,
        "moves_core": total_moves_core,
        "moves_ext": total_moves_ext,
    }


def summarize_trial(
    seed: int,
    env_idx: int,
    arm: str,
    bit: int,
    snaps: dict[int, np.ndarray],
    bnd_records: list[tuple],
    ext_ring_edges_local: list[tuple[int, int]],
    moves_core: int,
    moves_ext: int,
) -> tuple[dict, dict]:
    """Compute pre-registered invariant readouts without passing bit/seed into readout functions."""
    row = {
        "env_idx": env_idx,
        "seed": seed,
        "arm": arm,
        "bit": bit,
        "moves_core": moves_core,
        "moves_ext": moves_ext,
    }
    spectra = {}

    for cp in (36, 56, 112, 192):
        if cp not in snaps:
            continue
        p_cp = snaps[cp]
        c_m = measure_core(p_cp[:N_CORE])
        e_m = measure_exterior(p_cp[N_CORE:], ext_ring_edges_local)

        row[f"core_chi_{cp}"] = c_m["chi"]
        row[f"core_alignL_{cp}"] = c_m["align_L"]
        row[f"core_alignR_{cp}"] = c_m["align_R"]
        row[f"core_sharedL_{cp}"] = c_m["shared_L"]
        row[f"core_sharedR_{cp}"] = c_m["shared_R"]
        row[f"core_shell_{cp}"] = c_m["shell_err"]
        row[f"core_is600_{cp}"] = c_m["is_600"]
        row[f"core_is3p2_{cp}"] = c_m["is_3plus2"]
        row[f"core_ov_{cp}"] = c_m["ov_mean"]

        row[f"ext_chi_{cp}"] = e_m["chi"]
        row[f"ext_ring_chi_{cp}"] = e_m["ring_chi"]
        row[f"ext_alignL_{cp}"] = e_m["align_L"]
        row[f"ext_alignR_{cp}"] = e_m["align_R"]
        row[f"ext_sharedL_{cp}"] = e_m["shared_L"]
        row[f"ext_sharedR_{cp}"] = e_m["shared_R"]
        row[f"ext_ov_mean_{cp}"] = e_m["ov_mean"]
        row[f"ext_ov_var_{cp}"] = e_m["ov_var"]

        if cp == 192:
            spectra["core_pair_angles_192"] = c_m["pair_angles"]
            spectra["ext_pair_angles_192"] = e_m["pair_angles"]
            spectra["ext_edge_overlaps_192"] = e_m["edge_overlaps"]

    # Boundary windows: early (1..36), peak (37..76), late (77..112)
    for w_name, lo, hi in (("early", 1, 36), ("peak", 37, 76), ("late", 77, 112)):
        sub = [r for r in bnd_records if lo <= r[0] <= hi and r[1] > 0]
        if sub:
            row[f"bnd_chi_{w_name}"] = float(np.mean([r[2] for r in sub]))
            row[f"bnd_ov_{w_name}"] = float(np.mean([r[3] for r in sub]))
        else:
            row[f"bnd_chi_{w_name}"] = 0.0
            row[f"bnd_ov_{w_name}"] = 0.0

    return row, spectra


def main() -> None:
    t0 = time.perf_counter()
    with threadpool_limits(limits=1):
        tp_info = threadpool_info()
        for entry in tp_info:
            assert entry["num_threads"] == 1, f"Thread limit violated: {entry}"

        trial_rows = []
        bnd_trace_rows = []
        npz_payload = {}

        for env_idx, seed in enumerate(ENV_SEEDS):
            t_env = time.perf_counter()
            env = setup_environment(seed)

            # Run disconnected and ramp_both first for B in {0, 1}
            disc_runs = {}
            ramp_runs = {}
            for bit in (0, 1):
                p0 = make_initial_state(env, bit)
                # Initial-state balance check at t=0
                c0 = measure_core(p0[:N_CORE])
                assert c0["shell_err"] < 1e-12
                npz_payload[f"s{seed}_b{bit}_p0"] = p0

                disc_runs[bit] = run_trajectory(env, p0, arm="disconnected", start_sweep=1)
                ramp_runs[bit] = run_trajectory(env, p0, arm="ramp_both", start_sweep=1)

            # Hard leakage assertion on disconnected exterior at all saved checkpoints
            for cp in CHECKPOINTS:
                diff_ext = np.max(
                    np.abs(
                        disc_runs[1]["snaps"][cp][N_CORE:]
                        - disc_runs[0]["snaps"][cp][N_CORE:]
                    )
                )
                assert diff_ext == 0.0, f"Exterior leakage detected at seed={seed}, cp={cp}: {diff_ext}"

            # Run late_from_peak: swap in unexposed disconnected t=56 exterior onto compressed ramp_both t=56 core
            late_runs = {}
            for bit in (0, 1):
                p_swap = np.zeros_like(ramp_runs[bit]["snaps"][56])
                p_swap[:N_CORE] = ramp_runs[bit]["snaps"][56][:N_CORE].copy()
                p_swap[N_CORE:] = disc_runs[bit]["snaps"][56][N_CORE:].copy()

                steps_swap = np.zeros(N_MODULES, dtype=np.float64)
                steps_swap[:N_CORE] = ramp_runs[bit]["steps_snaps"][56][:N_CORE].copy()
                steps_swap[N_CORE:] = disc_runs[bit]["steps_snaps"][56][N_CORE:].copy()

                late_res = run_trajectory(
                    env, p_swap, arm="late_from_peak", start_sweep=57, steps_init=steps_swap
                )
                late_res["snaps"][56] = p_swap.copy()
                late_runs[bit] = late_res

            for arm_name, arm_dict in (
                ("disconnected", disc_runs),
                ("ramp_both", ramp_runs),
                ("late_from_peak", late_runs),
            ):
                for bit in (0, 1):
                    res = arm_dict[bit]
                    row, spec = summarize_trial(
                        seed=seed,
                        env_idx=env_idx,
                        arm=arm_name,
                        bit=bit,
                        snaps=res["snaps"],
                        bnd_records=res["bnd_records"],
                        ext_ring_edges_local=env["ext_ring_edges_local"],
                        moves_core=res["moves_core"],
                        moves_ext=res["moves_ext"],
                    )
                    trial_rows.append(row)
                    for cp_k, arr_v in res["snaps"].items():
                        if cp_k in (56, 112, 192):
                            npz_payload[f"s{seed}_{arm_name}_b{bit}_p{cp_k}"] = arr_v
                    for sp_k, sp_v in spec.items():
                        npz_payload[f"s{seed}_{arm_name}_b{bit}_{sp_k}"] = sp_v
                    for sw, lvl, b_chi, b_ov, mc, me in res["bnd_records"]:
                        bnd_trace_rows.append(
                            {
                                "env_idx": env_idx,
                                "seed": seed,
                                "arm": arm_name,
                                "bit": bit,
                                "sweep": sw,
                                "level": lvl,
                                "bnd_chi": b_chi,
                                "bnd_ov": b_ov,
                                "moves_core": mc,
                                "moves_ext": me,
                            }
                        )

            print(
                f"env {env_idx:02d} (seed {seed}) done in {time.perf_counter() - t_env:.2f}s",
                flush=True,
            )

        # Save CSVs and NPZ inside lco_phase4e_information/
        all_fields = []
        for r in trial_rows:
            for k in r.keys():
                if k not in all_fields:
                    all_fields.append(k)
        with (OUT_DIR / "trials.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=all_fields)
            w.writeheader()
            w.writerows(trial_rows)

        with (OUT_DIR / "boundary_traces.csv").open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(bnd_trace_rows[0].keys()))
            w.writeheader()
            w.writerows(bnd_trace_rows)

        np.savez_compressed(OUT_DIR / "snapshots.npz", **npz_payload)

        meta = {
            "python": sys.executable,
            "threadpool_info": tp_info,
            "n_environments": len(ENV_SEEDS),
            "seeds": ENV_SEEDS,
            "arms": ["disconnected", "ramp_both", "late_from_peak"],
            "n_trials_total": len(trial_rows),
            "elapsed_seconds": round(time.perf_counter() - t0, 3),
        }
        with (OUT_DIR / "run_metadata.json").open("w", encoding="utf-8") as f:
            json.dump(meta, f, indent=2)

        print(f"Completed {len(trial_rows)} trials in {meta['elapsed_seconds']}s.", flush=True)


if __name__ == "__main__":
    main()
