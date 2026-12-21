"""Phase 4U Task 1 Addendum: Exact 2D rank-2 factor check and 40-pair dot-product distribution."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import numpy as np
import pandas as pd

from audit_core import (
    OUT_DIR, ideal_rank2_gram, load_late_4s, factor_step,
    gram_step, participation_ratio, num_rank,
)


def main():
    g0, m0 = load_late_4s()
    target = ideal_rank2_gram()
    b0 = m0[0]
    two_hop = (b0.astype(int) @ b0.astype(int)) > 0
    cand_w = np.argwhere(np.triu((target == 1.0) & (~b0) & two_hop, 1))
    u, v = [int(z) for z in cand_w[np.random.default_rng(46000).integers(len(cand_w))]]
    mw = b0.copy()
    mw[u, v] = mw[v, u] = True

    # Build exact 3-cluster vectors in R^2 (strictly 2 columns -> algebraic rank <= 2)
    c0 = np.array([1.0, 0.0])
    c1 = np.array([-0.5, np.sqrt(3.0) / 2.0])
    c2 = np.array([-0.5, -np.sqrt(3.0) / 2.0])
    cl0 = np.where(target[0] > 0.5)[0]
    rem = [i for i in range(24) if i not in cl0]
    cl1 = np.where(target[rem[0]] > 0.5)[0]
    cl2 = [i for i in range(24) if i not in cl0 and i not in cl1]
    x2 = np.zeros((24, 2))
    x2[cl0] = c0
    x2[cl1] = c1
    x2[cl2] = c2

    # 1. Exact 2D factor (no explicit noise; only IEEE-754 sqrt(3)/2 roundoff)
    x2_ex = x2.copy()
    for _ in range(24000):
        x2_ex = factor_step(x2_ex[None], mw[None], 1.0)[0]
    g2_ex = x2_ex @ x2_ex.T

    # 2. Perturbed 2D factor (1e-6 in R^2, still strictly rank <= 2)
    rng = np.random.default_rng(123)
    x2_p = x2 + 1e-6 * rng.normal(size=(24, 2))
    x2_p /= np.linalg.norm(x2_p, axis=1, keepdims=True)
    for _ in range(24000):
        x2_p = factor_step(x2_p[None], mw[None], 1.0)[0]
    g2_p = x2_p @ x2_p.T

    # 3. 24x24 Gram-space on exact target (eps=0.0)
    g24_ex = target.copy()
    for _ in range(24000):
        g24_ex = gram_step(g24_ex[None], mw[None], 1.0)[0]

    # 4. Trial 0 actual late_4s within-cluster evolution: distribution of 40 excl-uv vs 13 touch-uv pairs
    gw = g0[0].copy()
    for _ in range(24000):
        gw = gram_step(gw[None], mw[None], 1.0)[0]
    init99 = (g0[0] > 0.99) & np.triu(np.ones((24, 24), bool), 1)
    fin99 = (gw > 0.99) & np.triu(np.ones((24, 24), bool), 1)
    touch = np.zeros((24, 24), bool)
    touch[u, :] = touch[:, u] = True
    touch[v, :] = touch[:, v] = True
    vals_excl = gw[init99 & (~fin99) & (~touch)]
    vals_touch = gw[init99 & (~fin99) & touch]

    rows = [
        {
            "regime": "exact_2D_factor_no_noise",
            "alg_rank_cap": 2,
            "near_0.99": int(np.triu(g2_ex > 0.99, 1).sum()),
            "near_0.95": int(np.triu(g2_ex > 0.95, 1).sum()),
            "pr": float(participation_ratio(g2_ex)),
            "num_rank": num_rank(g2_ex),
            "g_uv": float(g2_ex[u, v]),
        },
        {
            "regime": "perturbed_2D_factor_1e-6",
            "alg_rank_cap": 2,
            "near_0.99": int(np.triu(g2_p > 0.99, 1).sum()),
            "near_0.95": int(np.triu(g2_p > 0.95, 1).sum()),
            "pr": float(participation_ratio(g2_p)),
            "num_rank": num_rank(g2_p),
            "g_uv": float(g2_p[u, v]),
        },
        {
            "regime": "gram24_exact_target_eps0_roundoff",
            "alg_rank_cap": 24,
            "near_0.99": int(np.triu(g24_ex > 0.99, 1).sum()),
            "near_0.95": int(np.triu(g24_ex > 0.95, 1).sum()),
            "pr": float(participation_ratio(g24_ex)),
            "num_rank": num_rank(g24_ex),
            "g_uv": float(g24_ex[u, v]),
        },
        {
            "regime": "late_4s_trial0_actual",
            "alg_rank_cap": 24,
            "near_0.99": int(np.triu(gw > 0.99, 1).sum()),
            "near_0.95": int(np.triu(gw > 0.95, 1).sum()),
            "pr": float(participation_ratio(gw)),
            "num_rank": num_rank(gw),
            "g_uv": float(gw[u, v]),
        },
    ]
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "task1_rank2_vs_gram_roundoff.csv", index=False)

    dist = {
        "trial0_within_edge": [u, v],
        "sep_excl_uv_count": int(len(vals_excl)),
        "sep_excl_uv_min": float(vals_excl.min()),
        "sep_excl_uv_median": float(np.median(vals_excl)),
        "sep_excl_uv_max": float(vals_excl.max()),
        "sep_touch_uv_count": int(len(vals_touch)),
        "sep_touch_uv_min": float(vals_touch.min()),
        "sep_touch_uv_median": float(np.median(vals_touch)),
        "sep_touch_uv_max": float(vals_touch.max()),
    }
    (OUT_DIR / "task1_pair_distribution.json").write_text(json.dumps(dist, indent=2))
    print(df.to_string(index=False))
    print(json.dumps(dist, indent=2))


if __name__ == "__main__":
    main()
