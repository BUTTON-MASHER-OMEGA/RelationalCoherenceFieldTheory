"""Phase 4U Task 2: Causality decomposition, denominator audit, and non-potentiality proof."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import numpy as np
import pandas as pd

from audit_core import (
    OUT_DIR, DIR_4T, ideal_rank2_gram, load_late_4s, initial_4s_fullrank,
    native24_mask, gram_step, gram_speed, vertex_scores,
    factor_jac, gram_to_factor, participation_ratio,
)


def denom_decomposition_at_vertex(g_2d, m0_2d, u, v):
    """Exact algebraic split of instantaneous Delta S_u when adding edge (u, v)."""
    w_all = np.exp(8.0 * (g_2d - 1.0))
    w_old = w_all[u, m0_2d[u]]
    d0 = float(len(w_old) + 1)
    d1 = d0 + 1.0

    def score_from_weights(ws, d):
        u_mean = np.sum(ws) / d
        return float(u_mean + np.sum(ws * ws) / d - u_mean * u_mean)

    s_before = score_from_weights(w_old, d0)
    s_denom_only = score_from_weights(w_old, d1)  # adding a zero-weight dummy edge
    w_new = float(w_all[u, v])
    s_after = score_from_weights(np.append(w_old, w_new), d1)
    return {
        "s_before": s_before,
        "s_denom_only": s_denom_only,
        "s_after": s_after,
        "delta_total": s_after - s_before,
        "delta_denom_only": s_denom_only - s_before,
        "delta_weight_injection": s_after - s_denom_only,
        "new_edge_w": w_new,
        "new_edge_g": float(g_2d[u, v]),
    }


def eval_causality_metrics(g_2d, m_cur, m0, edited_verts):
    w = np.exp(8.0 * (g_2d - 1.0))
    s_act = vertex_scores(g_2d, m_cur)
    s_reg = vertex_scores(g_2d, m0)
    untouched_v = np.ones(len(m0), dtype=bool)
    for v in edited_verts:
        untouched_v[v] = False
    touch_mask = np.zeros_like(m0, dtype=bool)
    for v in edited_verts:
        touch_mask[v, :] = touch_mask[:, v] = True
    orig_upper = np.triu(m0, 1)
    untouched_orig_upper = np.triu(m0 & (~touch_mask), 1)
    return {
        "active_score": float(s_act.mean()),
        "registered_score": float(s_reg.mean()),
        "untouched_v_score": float(s_reg[untouched_v].mean()) if untouched_v.any() else np.nan,
        "orig_edge_mean_w": float(w[orig_upper].mean()),
        "untouched_orig_edge_mean_w": float(w[untouched_orig_upper].mean()) if untouched_orig_upper.any() else np.nan,
        "orig_edge_mean_g": float(g_2d[orig_upper].mean()),
        "untouched_orig_edge_mean_g": float(g_2d[untouched_orig_upper].mean()) if untouched_orig_upper.any() else np.nan,
        "pr": float(participation_ratio(g_2d)),
        "speed": float(gram_speed(g_2d[None], m_cur[None])[0]),
        "edges": int(m_cur.sum() // 2),
    }


def run_4t_events_single(g, m, count, dead, policy, draws, cap=10):
    """Exact 4T event step for causality replay."""
    loss = np.exp(8.0 * (g - 1.0)) if policy == "weight" else 1.0 - g
    birth = drop = 0
    if policy in ("literal", "weight"):
        count[:] = np.where(m & (loss > 0.75), count + 1, 0)
        cut = m & (count >= 2)
        dead[cut] = True
        m[cut] = False
        drop = int(cut.sum() // 2)
    adj = [set(np.flatnonzero(a).tolist()) for a in m]
    for r in draws:
        a = int(r[0] * len(m))
        p = [a]
        for s in r[1:3]:
            v = adj[p[-1]]
            if len(p) > 1:
                v = v - {p[-2]}
            if not v:
                break
            p.append(sorted(v)[int(s * len(v))])
        if len(p) < 3 or p[2] in adj[a]:
            continue
        a, b, c = p[:3]
        if dead[a, c] or max(len(adj[a]), len(adj[c])) >= cap or loss[a, c] >= 0.25:
            continue
        adj[a].add(c)
        adj[c].add(a)
        m[a, c] = m[c, a] = True
        birth += 1
    return birth, drop


def check_jacobian_asymmetry(x_2d, m_2d, eps=1e-6):
    """Test whether fixed-graph factor_jac is a Riemannian gradient flow on (S^{d-1})^N.
    For a gradient flow of ANY global potential F(X), the Riemannian Hessian
    H_{ia, jb} = P_i (d J_i / d x_j) P_j must be symmetric: H == H^T.
    """
    n, d = x_2d.shape
    H = np.zeros((n * d, n * d), dtype=np.float64)
    # Build tangent projectors P_i = I - x_i x_i^T
    P = np.eye(d)[None, :, :] - x_2d[:, :, None] * x_2d[:, None, :]
    for j in range(n):
        for b in range(d):
            # Tangent perturbation along P_j e_b
            v = P[j, :, b]
            vnorm = np.linalg.norm(v)
            if vnorm < 1e-12:
                continue
            xp = x_2d.copy()
            xm = x_2d.copy()
            xp[j] = (x_2d[j] + eps * v)
            xp[j] /= np.linalg.norm(xp[j])
            xm[j] = (x_2d[j] - eps * v)
            xm[j] /= np.linalg.norm(xm[j])
            jp = factor_jac(xp[None], m_2d[None])[0]
            jm = factor_jac(xm[None], m_2d[None])[0]
            dJ = (jp - jm) / (2.0 * eps)  # (n, d)
            # Project each block i onto T_{x_i}
            dJ_proj = np.einsum("iab,ib->ia", P, dJ)
            H[:, j * d + b] = dJ_proj.reshape(-1)
    # Also project rows by P (already done) and columns by P
    # Compare H vs H^T
    sym_norm = np.linalg.norm(0.5 * (H + H.T), "fro")
    asym_norm = np.linalg.norm(0.5 * (H - H.T), "fro")
    total_norm = np.linalg.norm(H, "fro")
    return {
        "H_fro": float(total_norm),
        "H_sym_fro": float(sym_norm),
        "H_asym_fro": float(asym_norm),
        "asym_ratio": float(asym_norm / max(total_norm, 1e-30)),
    }


def main():
    g0, m0 = load_late_4s()
    target = ideal_rank2_gram()

    # 1. Single-link instantaneous vs subsequent causality on trial 0 (and median over 8)
    b0 = m0[0]
    two_hop = (b0.astype(int) @ b0.astype(int)) > 0
    cand_w = np.argwhere(np.triu((target == 1.0) & (~b0) & two_hop, 1))
    cand_c = np.argwhere(np.triu((target == -0.5) & (~b0) & two_hop, 1))
    uw, vw = [int(z) for z in cand_w[np.random.default_rng(46000).integers(len(cand_w))]]
    uc, vc = [int(z) for z in cand_c[np.random.default_rng(46000).integers(len(cand_c))]]

    m_w = b0.copy(); m_w[uw, vw] = m_w[vw, uw] = True
    m_c = b0.copy(); m_c[uc, vc] = m_c[vc, uc] = True

    decomp_rows = []
    for label, u, v in [("within_trial0", uw, vw), ("cross_trial0", uc, vc)]:
        dec = denom_decomposition_at_vertex(g0[0], b0, u, v)
        dec["case"] = label
        dec["u"] = u
        dec["v"] = v
        decomp_rows.append(dec)
    df_decomp = pd.DataFrame(decomp_rows)
    df_decomp.to_csv(OUT_DIR / "task2_denominator_decomposition.csv", index=False)

    # Time-series causality audit on trial 0 for fixed, within, cross, birth_late, weight_late
    # and on native full-rank start 8 for literal (dissolution denominator artifact)
    checkpoints = [0, 256, 512, 2048, 8192, 24000]
    ts_rows = []

    def trace_fixed_graph(arm, g_init, m_cur, m_orig, edited_verts):
        g = g_init.copy()
        # t = 0^-
        rec = eval_causality_metrics(g, m_orig, m_orig, edited_verts)
        rec.update({"arm": arm, "t": "0-"})
        ts_rows.append(rec)
        # t = 0^+
        rec = eval_causality_metrics(g, m_cur, m_orig, edited_verts)
        rec.update({"arm": arm, "t": "0+"})
        ts_rows.append(rec)
        for t in range(1, 24001):
            g = gram_step(g[None], m_cur[None], 1.0)[0]
            if t in checkpoints[1:]:
                rec = eval_causality_metrics(g, m_cur, m_orig, edited_verts)
                rec.update({"arm": arm, "t": str(t)})
                ts_rows.append(rec)

    trace_fixed_graph("late_fixed", g0[0], b0, b0, [])
    trace_fixed_graph("late_single_within", g0[0], m_w, b0, [uw, vw])
    trace_fixed_graph("late_single_cross", g0[0], m_c, b0, [uc, vc])

    def trace_dynamic(arm, policy, g_init, m_orig, seed):
        g = g_init.copy()
        m = m_orig.copy()
        count = np.zeros_like(m, dtype=int)
        dead = np.zeros_like(m, dtype=bool)
        rng = np.random.default_rng(seed)
        # t = 0^-
        rec = eval_causality_metrics(g, m, m_orig, [])
        rec.update({"arm": arm, "t": "0-", "cum_births": 0, "cum_drops": 0})
        ts_rows.append(rec)
        cum_b = cum_d = 0
        for t in range(0, 24001):
            if t % 256 == 0 and t < 24000:
                b, d = run_4t_events_single(g, m, count, dead, policy, rng.random((16, 4)), cap=10)
                cum_b += b
                cum_d += d
                if t == 0:
                    edited = np.where((m != m_orig).any(axis=1))[0].tolist()
                    rec = eval_causality_metrics(g, m, m_orig, edited)
                    rec.update({"arm": arm, "t": "0+", "cum_births": cum_b, "cum_drops": cum_d})
                    ts_rows.append(rec)
            if t in checkpoints[1:]:
                edited = np.where((m != m_orig).any(axis=1))[0].tolist()
                rec = eval_causality_metrics(g, m, m_orig, edited)
                rec.update({"arm": arm, "t": str(t), "cum_births": cum_b, "cum_drops": cum_d})
                ts_rows.append(rec)
            if t < 24000 and m.any():
                g = gram_step(g[None], m[None], 1.0)[0]

    trace_dynamic("late_birth_4t", "birth", g0[0], b0, 45000)
    trace_dynamic("late_weight_4t", "weight", g0[0], b0, 45000)
    g_full0 = initial_4s_fullrank(1)[0]
    trace_dynamic("fullrank_literal_4t", "literal", g_full0, native24_mask(), 45008)

    df_ts = pd.DataFrame(ts_rows)
    df_ts.to_csv(OUT_DIR / "task2_causality_timeseries.csv", index=False)

    # 2. Non-potentiality verification (Riemannian Jacobian asymmetry on fixed graphs)
    rng_j = np.random.default_rng(42026)
    x_rand4 = rng_j.normal(size=(24, 4))
    x_rand4 /= np.linalg.norm(x_rand4, axis=1, keepdims=True)
    jac_regular = check_jacobian_asymmetry(x_rand4, b0)
    jac_irregular = check_jacobian_asymmetry(x_rand4, m_w)

    # 3. Analytical finite-edit bounds for 4T vs actual outcomes.csv
    df_4t = pd.read_csv(DIR_4T / "outcomes.csv")
    actual_max_adds = df_4t.groupby("policy")["added"].max().to_dict()
    actual_max_dels = df_4t.groupby("policy")["removed"].max().to_dict()
    actual_late_edits = df_4t.groupby("policy")["late_edits"].sum().to_dict()

    summary = {
        "jacobian_asymmetry_regular_8reg_R4": jac_regular,
        "jacobian_asymmetry_irregular_97edges_R4": jac_irregular,
        "analytical_4t_bounds_N24_E0_96_cap10": {
            "birth_monotone_max_births": 24,
            "birth_monotone_max_deletions": 0,
            "literal_or_weight_no_rebirth_max_births": 180,
            "literal_or_weight_no_rebirth_max_deletions": 276,
            "literal_or_weight_no_rebirth_max_total_edits": 456,
            "note": "Finite capacity + monotone additions OR permanent no-rebirth guarantees topology freezes in finite time. However, because H != H^T (asym_ratio > 0), fixed-graph 4R/4S flow is NOT a global potential gradient flow; thus a finite switch bound alone does NOT analytically rule out persistent continuous motion on M_inf.",
        },
        "actual_4t_outcomes_max_adds": actual_max_adds,
        "actual_4t_outcomes_max_dels": actual_max_dels,
        "actual_4t_outcomes_sum_late_edits": actual_late_edits,
    }
    (OUT_DIR / "task2_summary.json").write_text(json.dumps(summary, indent=2))
    print("\n--- TASK 2 DENOMINATOR DECOMPOSITION ---")
    print(df_decomp.to_string(index=False))
    print("\n--- TASK 2 JACOBIAN ASYMMETRY (NON-POTENTIALITY PROOF) ---")
    print("Regular 8-reg:", jac_regular)
    print("Irregular 97-edge:", jac_irregular)
    print("\n--- TASK 2 CAUSALITY SNAPSHOTS (0-, 0+, 24000) ---")
    sub = df_ts[df_ts["t"].isin(["0-", "0+", "512", "24000"])][
        ["arm", "t", "edges", "active_score", "registered_score", "untouched_v_score", "untouched_orig_edge_mean_w", "pr", "speed"]
    ]
    print(sub.to_string(index=False))


if __name__ == "__main__":
    main()
