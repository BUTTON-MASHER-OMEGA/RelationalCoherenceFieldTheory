"""Independent verification suite for Phase 4E experiment, dynamics, and readouts."""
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
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_info, threadpool_limits

from model_dynamics import (
    H,
    N_CORE,
    N_EXT,
    N_MODULES,
    make_initial_state,
    measure_boundary_step,
    measure_core,
    measure_exterior,
    mul,
    qconj,
    rotate,
    score,
    setup_environment,
    unit,
)
from run_experiment import ENV_SEEDS, run_trajectory

OUT_DIR = Path(__file__).resolve().parent
THEORY_ROOT = OUT_DIR.parents[3]
CODEX_4B = THEORY_ROOT / "projects" / "ops-codex" / "research" / "lco-phase4b-composite"


def check_codex_dynamics_equivalence() -> dict:
    """Verify local copy of score() and rotate() matches Codex Phase 4B bit-for-bit (read-only)."""
    sys.path.insert(0, str(CODEX_4B))
    import free as codex_free  # sys.dont_write_bytecode is True -> zero writes

    rng = np.random.default_rng(99101)
    q = unit(rng.normal(size=(6, 2, 4)))
    p = mul(mul(q[:, 0, None, :], H[None, :, :]), q[:, 1, None, :])
    x = p[:2]
    others = np.broadcast_to(p[2:].reshape(1, -1, 4), (2, 4 * 24, 4)).copy()
    t_vec = rng.normal(size=(2, 6)) * 0.15

    s1, g1 = score(x, others, 8.0, 1.0, True)
    s2, g2 = codex_free.score(x, others, 8, 1, True)
    r1 = rotate(x, t_vec)
    r2 = codex_free.rotate(x, t_vec)

    max_s_diff = float(np.max(np.abs(s1 - s2)))
    max_g_diff = float(np.max(np.abs(g1 - g2)))
    max_r_diff = float(np.max(np.abs(r1 - r2)))
    assert max_s_diff < 1e-15 and max_g_diff < 1e-14 and max_r_diff < 1e-15
    return {
        "max_score_diff_vs_codex_4b": max_s_diff,
        "max_grad_diff_vs_codex_4b": max_g_diff,
        "max_rotate_diff_vs_codex_4b": max_r_diff,
    }


def check_encoding_balance_and_invariance() -> dict:
    """Verify initial B=0 vs B=1 energy/spectrum balance and readout SO(4)/O(4)/relabel invariance."""
    max_init_score_gap = 0.0
    max_init_grad_norm = 0.0
    max_chi_asym = 0.0

    for seed in ENV_SEEDS:
        env = setup_environment(seed)
        p0 = make_initial_state(env, 0)
        p1 = make_initial_state(env, 1)

        # Exact initial exterior match
        assert np.array_equal(p0[N_CORE:], p1[N_CORE:])

        # Internal K5 score & gradient check on both core states
        for p_init, sign in ((p0, 1.0), (p1, -1.0)):
            core = p_init[:N_CORE]
            scores_i = []
            for i in range(N_CORE):
                oth = np.delete(core, i, axis=0).reshape(1, -1, 4)
                si, gi = score(core[i : i + 1], oth, 8.0, 1.0, True)
                scores_i.append(float(si[0]))
                max_init_grad_norm = max(max_init_grad_norm, float(np.linalg.norm(gi)))
            if sign > 0:
                s_b0 = np.mean(scores_i)
                c_b0 = measure_core(core)
            else:
                s_b1 = np.mean(scores_i)
                c_b1 = measure_core(core)

        max_init_score_gap = max(max_init_score_gap, abs(s_b0 - s_b1))
        assert c_b0["chi"] > 0.14 and c_b1["chi"] < -0.14
        max_chi_asym = max(max_chi_asym, abs(c_b0["chi"] + c_b1["chi"]))
        assert c_b0["shell_err"] < 1e-12 and c_b1["shell_err"] < 1e-12

    assert max_init_score_gap < 1e-14
    assert max_init_grad_norm < 1e-13
    assert max_chi_asym < 1e-14

    # Randomized invariance tests on a generic non-symmetric 24-module configuration
    rng = np.random.default_rng(99102)
    env = setup_environment(700)
    q_rand = unit(rng.normal(size=(N_MODULES, 2, 4)))
    p_test = unit(mul(mul(q_rand[:, 0, None, :], H[None, :, :]), q_rand[:, 1, None, :]))

    base_core = measure_core(p_test[:N_CORE])
    base_ext = measure_exterior(p_test[N_CORE:], env["ext_ring_edges_local"])
    base_bnd = measure_boundary_step(p_test, env["cross_edges_by_level"][7])

    # Apply common SO(4) rotation (u, v), module permutations, and random vertex permutations
    u_rot = unit(rng.normal(size=(4,)))
    v_rot = unit(rng.normal(size=(4,)))
    p_rot = unit(mul(mul(u_rot[None, None, :], p_test), v_rot[None, None, :]))
    for m_i in range(N_MODULES):
        p_rot[m_i] = p_rot[m_i, rng.permutation(24)]

    perm_c = rng.permutation(N_CORE)
    perm_e = rng.permutation(N_EXT)
    inv_perm_c = np.argsort(perm_c)
    inv_perm_e = np.argsort(perm_e)

    p_core_trans = p_rot[:N_CORE][perm_c]
    p_ext_trans = p_rot[N_CORE:][perm_e]
    new_ring_edges = [
        tuple(sorted((int(inv_perm_e[a]), int(inv_perm_e[b]))))
        for (a, b) in env["ext_ring_edges_local"]
    ]

    p_all_trans = np.vstack([p_core_trans, p_ext_trans])
    new_cross = [
        (int(inv_perm_c[c_i]), N_CORE + int(inv_perm_e[e_j - N_CORE]))
        for (c_i, e_j) in env["cross_edges_by_level"][7]
    ]

    rot_core = measure_core(p_core_trans)
    rot_ext = measure_exterior(p_ext_trans, new_ring_edges)
    rot_bnd = measure_boundary_step(p_all_trans, new_cross)

    max_so4_err = max(
        abs(base_core["chi"] - rot_core["chi"]),
        abs(base_core["ov_mean"] - rot_core["ov_mean"]),
        float(np.max(np.abs(base_core["pair_angles"] - rot_core["pair_angles"]))),
        abs(base_ext["chi"] - rot_ext["chi"]),
        abs(base_ext["ring_chi"] - rot_ext["ring_chi"]),
        abs(base_ext["ov_mean"] - rot_ext["ov_mean"]),
        float(np.max(np.abs(base_ext["pair_angles"] - rot_ext["pair_angles"]))),
        abs(base_bnd[0] - rot_bnd[0]),
        abs(base_bnd[1] - rot_bnd[1]),
    )
    assert max_so4_err < 1e-12, f"SO(4)/relabel invariance error too large: {max_so4_err}"

    # Improper O(4) reflection test (q -> conj(q)): chi flips sign, O(4) observables stay invariant!
    p_refl = qconj(p_test)
    refl_core = measure_core(p_refl[:N_CORE])
    refl_ext = measure_exterior(p_refl[N_CORE:], env["ext_ring_edges_local"])
    max_o4_err = max(
        abs(base_core["chi"] + refl_core["chi"]),
        abs(base_ext["chi"] + refl_ext["chi"]),
        abs(base_core["ov_mean"] - refl_core["ov_mean"]),
        abs(base_ext["ov_mean"] - refl_ext["ov_mean"]),
        float(np.max(np.abs(base_ext["pair_angles"] - refl_ext["pair_angles"]))),
    )
    assert max_o4_err < 1e-12, f"O(4) reflection transformation error: {max_o4_err}"

    return {
        "max_init_score_gap_b0_vs_b1": max_init_score_gap,
        "max_init_internal_grad_norm": max_init_grad_norm,
        "max_init_chi_mirror_asymmetry": max_chi_asym,
        "max_so4_and_relabeling_invariance_error": max_so4_err,
        "max_o4_reflection_equivariance_error": max_o4_err,
    }


def check_saved_artifacts_and_replay() -> dict:
    """Verify saved CSV/NPZ completeness, rigidity, zero leakage, and deterministic replay."""
    with (OUT_DIR / "trials.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 72, f"Expected 72 trials, got {len(rows)}"

    snaps = np.load(OUT_DIR / "snapshots.npz")
    gram_h = H @ H.T
    max_rigidity_err = 0.0
    max_csv_consistency_err = 0.0
    max_disc_ext_diff = 0.0

    for r in rows:
        s = int(r["seed"])
        arm = r["arm"]
        b = int(r["bit"])
        for cp in (56, 112, 192):
            arr = snaps[f"s{s}_{arm}_b{b}_p{cp}"]
            assert arr.shape == (24, 24, 4)
            rig_err = float(np.max(np.abs(arr @ arr.transpose(0, 2, 1) - gram_h)))
            max_rigidity_err = max(max_rigidity_err, rig_err)
        p192 = snaps[f"s{s}_{arm}_b{b}_p192"]
        c192 = measure_core(p192[:N_CORE])
        max_csv_consistency_err = max(
            max_csv_consistency_err, abs(c192["chi"] - float(r["core_chi_192"]))
        )

    for s in ENV_SEEDS:
        for cp in (56, 112, 192):
            d_ext = float(
                np.max(
                    np.abs(
                        snaps[f"s{s}_disconnected_b1_p{cp}"][N_CORE:]
                        - snaps[f"s{s}_disconnected_b0_p{cp}"][N_CORE:]
                    )
                )
            )
            max_disc_ext_diff = max(max_disc_ext_diff, d_ext)

    assert max_rigidity_err < 1e-9
    assert max_csv_consistency_err < 1e-12
    assert max_disc_ext_diff == 0.0

    # Bit-for-bit deterministic replay on seed 700, ramp_both, bit=1
    env700 = setup_environment(700)
    p0_700 = make_initial_state(env700, 1)
    replay = run_trajectory(env700, p0_700, arm="ramp_both", start_sweep=1)
    replay_diff = float(
        np.max(np.abs(replay["snaps"][192] - snaps["s700_ramp_both_b1_p192"]))
    )
    assert replay_diff == 0.0, f"Deterministic replay mismatch: {replay_diff}"

    return {
        "n_trials_verified": len(rows),
        "max_module_rigidity_error": max_rigidity_err,
        "max_csv_vs_npz_readout_error": max_csv_consistency_err,
        "max_disconnected_exterior_leakage": max_disc_ext_diff,
        "seed700_deterministic_replay_max_diff": replay_diff,
    }


def check_alternative_artifacts() -> dict:
    """Verify mirror-balanced alternative CSV/JSON completeness and exact mirror balance."""
    with (OUT_DIR / "alternative_trials.csv").open("r", encoding="utf-8") as f:
        alt_rows = list(csv.DictReader(f))
    assert len(alt_rows) == 96, f"Expected 96 alternative rows, got {len(alt_rows)}"
    alt_sum = json.loads((OUT_DIR / "alternative_summary.json").read_text(encoding="utf-8"))
    assert abs(float(alt_sum["disconnected_mean_ext_chi_192"])) < 1e-11
    return {
        "n_alternative_trials_verified": len(alt_rows),
        "disconnected_mirror_balance_residual": float(alt_sum["disconnected_mean_ext_chi_192"]),
    }


def main() -> None:
    with threadpool_limits(limits=1):
        tp = threadpool_info()
        for entry in tp:
            assert entry["num_threads"] == 1
        report = {
            "status": "PASS",
            "single_thread_verified": True,
            "threadpool_info": tp,
            "codex_equivalence": check_codex_dynamics_equivalence(),
            "encoding_and_invariance": check_encoding_balance_and_invariance(),
            "artifacts_and_replay": check_saved_artifacts_and_replay(),
            "alternative_check": check_alternative_artifacts(),
        }
    with (OUT_DIR / "verification_report.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
