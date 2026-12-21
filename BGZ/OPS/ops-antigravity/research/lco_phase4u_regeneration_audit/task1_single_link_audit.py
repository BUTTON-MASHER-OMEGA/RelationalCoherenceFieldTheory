"""Phase 4U Task 1: Independent audit of single-link 84 -> 31 near-pair separation."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import time
import numpy as np
import pandas as pd

from audit_core import (
    OUT_DIR, DIR_4T, ref24, native24_mask, ideal_rank2_gram,
    load_late_4s, gram_step, factor_step, gram_to_factor,
    gram_speed, vertex_scores, participation_ratio, num_rank,
)


def select_single_links(m_batch):
    """Reproduce exact single.py seeded selection (rng(46000+i)) for within and cross 2-hop links."""
    target = ideal_rank2_gram()
    within_edges = []
    cross_edges = []
    m_within = m_batch.copy()
    m_cross = m_batch.copy()
    for i in range(len(m_batch)):
        b = m_batch[i]
        two_hop = (b.astype(int) @ b.astype(int)) > 0
        cand_w = np.argwhere(np.triu((target == 1.0) & (~b) & two_hop, 1))
        cand_c = np.argwhere(np.triu((target == -0.5) & (~b) & two_hop, 1))
        u_w, v_w = cand_w[np.random.default_rng(46000 + i).integers(len(cand_w))]
        u_c, v_c = cand_c[np.random.default_rng(46000 + i).integers(len(cand_c))]
        assert (b[u_w] & b[v_w]).any() and (b[u_c] & b[v_c]).any()
        within_edges.append((int(u_w), int(v_w)))
        cross_edges.append((int(u_c), int(v_c)))
        m_within[i, u_w, v_w] = m_within[i, v_w, u_w] = True
        m_cross[i, u_c, v_c] = m_cross[i, v_c, u_c] = True
    return m_within, m_cross, within_edges, cross_edges


def run_gram(g0, m, T=24000, h=1.0):
    g = g0.copy()
    steps = int(round(T / h))
    for _ in range(steps):
        g = gram_step(g, m, h)
    return g


def run_factor(g0, m, T=24000, h=1.0):
    x = gram_to_factor(g0)
    steps = int(round(T / h))
    for _ in range(steps):
        x = factor_step(x, m, h)
    return x @ np.swapaxes(x, -1, -2)


def main():
    t0 = time.time()
    g0, m0 = load_late_4s()
    m_within, m_cross, within_edges, cross_edges = select_single_links(m0)

    # Check 4D inner product of selected within-cluster edges (antipodal -1 vs orthogonal 0 in 24-cell)
    x24 = ref24()
    g24 = x24 @ x24.T

    print("Running 8 trials x {fixed, within, cross} in Gram-space (h=1.0, T=24000)...", flush=True)
    g_fixed = run_gram(g0, m0, T=24000, h=1.0)
    g_within_gram = run_gram(g0, m_within, T=24000, h=1.0)
    g_cross = run_gram(g0, m_cross, T=24000, h=1.0)

    print("Running independent factor-space verification on 8 within trials (h=1.0, T=24000)...", flush=True)
    g_within_fac = run_factor(g0, m_within, T=24000, h=1.0)
    gram_vs_fac_max_err = float(np.abs(g_within_gram - g_within_fac).max())
    print(f"Gram vs Factor max abs diff (h=1.0, all 8 trials): {gram_vs_fac_max_err:.3e}", flush=True)

    # Compare against upstream one1.npz (read-only check)
    one1 = np.load(DIR_4T / "one1.npz")
    upstream_within_diff = float(np.abs(g_within_fac - one1["g"][:8]).max())
    upstream_cross_diff = float(np.abs(g_cross - one1["g"][8:]).max())
    print(f"Independent factor vs upstream one1.npz[:8] max diff: {upstream_within_diff:.3e}")
    print(f"Independent gram vs upstream one1.npz[8:] max diff: {upstream_cross_diff:.3e}")

    # Collect per-trial detailed diagnostics
    thresholds = [0.90, 0.95, 0.99, 0.999, 0.9999]
    rows = []
    iu = np.triu_indices(24, 1)

    for i in range(8):
        u, v = within_edges[i]
        uc, vc = cross_edges[i]
        init_near_99 = (g0[i] > 0.99) & np.triu(np.ones((24, 24), bool), 1)
        fin_w_99 = (g_within_gram[i] > 0.99) & np.triu(np.ones((24, 24), bool), 1)
        sep_mask = init_near_99 & (~fin_w_99)
        touch_uv = np.zeros((24, 24), bool)
        touch_uv[u, :] = touch_uv[:, u] = True
        touch_uv[v, :] = touch_uv[:, v] = True
        sep_total = int(sep_mask.sum())
        sep_touch = int((sep_mask & touch_uv).sum())
        sep_excl = int((sep_mask & (~touch_uv)).sum())

        # Untouched original edges (excluding incident to u or v)
        untouched_orig = m0[i] & (~touch_uv)
        dg_wf = g_within_gram[i] - g_fixed[i]
        dg_cf = g_cross[i] - g_fixed[i]
        dg_wc = g_within_gram[i] - g_cross[i]

        excl_pairs = (~touch_uv) & np.triu(np.ones((24, 24), bool), 1)

        rec = {
            "trial": i,
            "within_u": u,
            "within_v": v,
            "within_ref_dot": float(g24[u, v]),
            "within_common_nbrs": int((m0[i, u] & m0[i, v]).sum()),
            "cross_u": uc,
            "cross_v": vc,
            "init_near_0.99": int(init_near_99.sum()),
            "fixed_near_0.99": int(np.triu(g_fixed[i] > 0.99, 1).sum()),
            "cross_near_0.99": int(np.triu(g_cross[i] > 0.99, 1).sum()),
            "within_near_0.99": int(fin_w_99.sum()),
            "sep_total_0.99": sep_total,
            "sep_touch_uv": sep_touch,
            "sep_excl_uv": sep_excl,
            "added_edge_g0": float(g0[i, u, v]),
            "added_edge_g_end": float(g_within_gram[i, u, v]),
            "cross_edge_g0": float(g0[i, uc, vc]),
            "cross_edge_g_end": float(g_cross[i, uc, vc]),
            "pr_fixed": float(participation_ratio(g_fixed[i])),
            "pr_cross": float(participation_ratio(g_cross[i])),
            "pr_within": float(participation_ratio(g_within_gram[i])),
            "rank_fixed": num_rank(g_fixed[i]),
            "rank_cross": num_rank(g_cross[i]),
            "rank_within": num_rank(g_within_gram[i]),
            "frob_within_vs_fixed": float(np.linalg.norm(dg_wf, "fro")),
            "frob_cross_vs_fixed": float(np.linalg.norm(dg_cf, "fro")),
            "frob_within_vs_cross": float(np.linalg.norm(dg_wc, "fro")),
            "maxabs_within_vs_fixed": float(np.abs(dg_wf).max()),
            "maxabs_cross_vs_fixed": float(np.abs(dg_cf).max()),
            "meanabs_excl_uv_within_vs_fixed": float(np.abs(dg_wf[excl_pairs]).mean()),
            "meanabs_untouched_orig_within_vs_fixed": float(np.abs(dg_wf[untouched_orig]).mean()),
            "gram_vs_fac_max_err": float(np.abs(g_within_gram[i] - g_within_fac[i]).max()),
            "speed_fixed": float(gram_speed(g_fixed[i:i+1], m0[i:i+1])[0]),
            "speed_within": float(gram_speed(g_within_gram[i:i+1], m_within[i:i+1])[0]),
            "speed_cross": float(gram_speed(g_cross[i:i+1], m_cross[i:i+1])[0]),
        }
        for tau in thresholds:
            rec[f"within_near_{tau}"] = int(np.triu(g_within_gram[i] > tau, 1).sum())
            rec[f"fixed_near_{tau}"] = int(np.triu(g_fixed[i] > tau, 1).sum())
            rec[f"cross_near_{tau}"] = int(np.triu(g_cross[i] > tau, 1).sum())
        rows.append(rec)

    df_trials = pd.DataFrame(rows)
    df_trials.to_csv(OUT_DIR / "task1_single_link_trials.csv", index=False)

    # Structural symmetry check on trial 0: antipodal (ref_dot == -1) vs orthogonal (ref_dot == 0)
    print("Running structural symmetry check (antipodal vs orthogonal within-cluster pairs) on trial 0...", flush=True)
    target = ideal_rank2_gram()
    b0 = m0[0]
    two_hop0 = (b0.astype(int) @ b0.astype(int)) > 0
    cand_anti = np.argwhere(np.triu((target == 1.0) & (~b0) & two_hop0 & (np.abs(g24 + 1.0) < 1e-8), 1))
    cand_orth = np.argwhere(np.triu((target == 1.0) & (~b0) & two_hop0 & (np.abs(g24) < 1e-8), 1))
    sym_rows = []
    for label, cand in [("antipodal_dot_-1", cand_anti), ("orthogonal_dot_0", cand_orth)]:
        if len(cand) == 0:
            sym_rows.append({"pair_type": label, "available_2hop": 0})
            continue
        u, v = int(cand[0][0]), int(cand[0][1])
        m_test = b0.copy()
        m_test[u, v] = m_test[v, u] = True
        g_end = run_gram(g0[0:1], m_test[None, :, :], T=24000, h=1.0)[0]
        sym_rows.append({
            "pair_type": label,
            "available_2hop": int(len(cand)),
            "u": u, "v": v,
            "common_nbrs": int((b0[u] & b0[v]).sum()),
            "near_0.99": int(np.triu(g_end > 0.99, 1).sum()),
            "pr": float(participation_ratio(g_end)),
            "added_edge_g_end": float(g_end[u, v]),
            "frob_vs_fixed": float(np.linalg.norm(g_end - g_fixed[0], "fro")),
        })
    df_sym = pd.DataFrame(sym_rows)
    df_sym.to_csv(OUT_DIR / "task1_symmetry_check.csv", index=False)

    # Exact rank-2 vs controlled perturbation ladder around exact rank-2
    print("Running exact rank-2 and perturbation ladder...", flush=True)
    g_r2 = ideal_rank2_gram()
    m_w0 = m_within[0:1]
    u0, v0 = within_edges[0]
    ladder_rows = []
    for eps in [0.0, 1e-10, 1e-6, 1e-4]:
        g_init = (1.0 - eps) * g_r2 + eps * np.eye(24)
        spd0 = float(gram_speed(g_init[None, :, :], m_w0)[0])
        g_end = run_gram(g_init[None, :, :], m_w0, T=24000, h=1.0)[0]
        spd_end = float(gram_speed(g_end[None, :, :], m_w0)[0])
        ladder_rows.append({
            "eps": eps,
            "init_speed": spd0,
            "end_speed": spd_end,
            "end_near_0.99": int(np.triu(g_end > 0.99, 1).sum()),
            "end_pr": float(participation_ratio(g_end)),
            "end_rank": num_rank(g_end),
            "end_added_edge_g": float(g_end[u0, v0]),
            "frob_shift_from_init": float(np.linalg.norm(g_end - g_init, "fro")),
        })
    df_ladder = pd.DataFrame(ladder_rows)
    df_ladder.to_csv(OUT_DIR / "task1_rank2_perturbation_ladder.csv", index=False)

    # Step refinement on witness trial 0: h in {1.0, 0.5, 0.25} in both Gram and Factor space
    print("Running witness trial 0 step refinement (h=1.0, 0.5, 0.25)...", flush=True)
    ref_grams = {}
    ref_facs = {}
    for h in [1.0, 0.5, 0.25]:
        ref_grams[h] = run_gram(g0[0:1], m_within[0:1], T=24000, h=h)[0]
        ref_facs[h] = run_factor(g0[0:1], m_within[0:1], T=24000, h=h)[0]

    ref_rows = []
    for h in [1.0, 0.5, 0.25]:
        gg = ref_grams[h]
        gf = ref_facs[h]
        ref_rows.append({
            "h": h,
            "gram_near_0.99": int(np.triu(gg > 0.99, 1).sum()),
            "fac_near_0.99": int(np.triu(gf > 0.99, 1).sum()),
            "gram_pr": float(participation_ratio(gg)),
            "fac_pr": float(participation_ratio(gf)),
            "gram_vs_fac_max_err": float(np.abs(gg - gf).max()),
            "gram_vs_h025_max_err": float(np.abs(gg - ref_grams[0.25]).max()),
            "fac_vs_h025_max_err": float(np.abs(gf - ref_facs[0.25]).max()),
            "added_edge_g_end": float(gg[u0, v0]),
        })
    df_ref = pd.DataFrame(ref_rows)
    df_ref.to_csv(OUT_DIR / "task1_step_refinement.csv", index=False)

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "gram_vs_fac_max_err_8trials": gram_vs_fac_max_err,
        "upstream_one1_within_diff": upstream_within_diff,
        "upstream_one1_cross_diff": upstream_cross_diff,
        "within_near_0.99_values": df_trials["within_near_0.99"].tolist(),
        "sep_excl_uv_values": df_trials["sep_excl_uv"].tolist(),
        "median_pr_fixed": float(df_trials["pr_fixed"].median()),
        "median_pr_cross": float(df_trials["pr_cross"].median()),
        "median_pr_within": float(df_trials["pr_within"].median()),
        "median_frob_within_vs_fixed": float(df_trials["frob_within_vs_fixed"].median()),
        "median_frob_cross_vs_fixed": float(df_trials["frob_cross_vs_fixed"].median()),
    }
    (OUT_DIR / "task1_summary.json").write_text(json.dumps(summary, indent=2))
    print("\n--- TASK 1 SUMMARY ---")
    print(json.dumps(summary, indent=2))
    print("\n--- THRESHOLD SENSITIVITY (median across 8 trials) ---")
    for tau in thresholds:
        print(f"tau={tau}: fixed={df_trials[f'fixed_near_{tau}'].median():.1f}, "
              f"cross={df_trials[f'cross_near_{tau}'].median():.1f}, "
              f"within={df_trials[f'within_near_{tau}'].median():.1f} "
              f"(min={df_trials[f'within_near_{tau}'].min()}, max={df_trials[f'within_near_{tau}'].max()})")
    print("\n--- SYMMETRY CHECK ---")
    print(df_sym.to_string(index=False))
    print("\n--- RANK-2 LADDER ---")
    print(df_ladder.to_string(index=False))
    print("\n--- STEP REFINEMENT (trial 0) ---")
    print(df_ref.to_string(index=False))


if __name__ == "__main__":
    main()
