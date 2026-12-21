"""Phase 4U Task 3: Exploratory minimal local reversible policy with matched controls and cadence/step checks."""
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
    OUT_DIR, load_late_4s, initial_4s_fullrank, native24_mask,
    random_regular_masks, gram_step, gram_speed, vertex_scores,
    participation_ratio, algebraic_connectivity, count_components, num_rank,
)


def build_12_starts():
    g_late, m_late = load_late_4s()
    g_full = initial_4s_fullrank(4)
    m_nat = np.tile(native24_mask()[None], (4, 1, 1))
    m_ran = random_regular_masks(4)

    g_all = np.concatenate([g_late[:4], g_full, g_full], axis=0)
    m_all = np.concatenate([m_late[:4], m_nat, m_ran], axis=0)
    groups = ["late"] * 4 + ["native"] * 4 + ["random"] * 4
    ids = [0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3]
    seeds = [47000 + i for i in range(12)]
    return g_all, m_all, groups, ids, seeds


def step_policy_single(g, m, count, dead, ever_deleted, touched_pairs, policy, rng,
                       cap=10, d_min=8, theta_birth=0.25, theta_del=0.75, k_persist=2,
                       single_done=False):
    """Apply one local topology check for a single graph."""
    n = len(m)
    loss = 1.0 - g
    births = 0
    drops = 0
    rebirths = 0

    if policy == "fixed":
        return 0, 0, 0, single_done

    # 1. Deletion / release examination (for rev_local and no_recycle)
    if policy in ("rev_local", "no_recycle"):
        count[:] = np.where(m & (loss > theta_del), count + 1, 0)
        elig = np.argwhere(np.triu(m & (count >= k_persist), 1))
        if len(elig) > 0:
            order = rng.permutation(len(elig))
            deg = m.sum(axis=1)
            for idx in order:
                u, v = int(elig[idx, 0]), int(elig[idx, 1])
                if deg[u] > d_min and deg[v] > d_min:
                    m[u, v] = m[v, u] = False
                    count[u, v] = count[v, u] = 0
                    deg[u] -= 1
                    deg[v] -= 1
                    ever_deleted[u, v] = ever_deleted[v, u] = True
                    touched_pairs.add((min(u, v), max(u, v)))
                    if policy == "no_recycle":
                        dead[u, v] = dead[v, u] = True
                    drops += 1

    # 2. Local 2-hop encounter births (16 draws)
    draws = rng.random((16, 3))
    if policy == "single_event" and single_done:
        return births, drops, rebirths, single_done

    adj = [set(np.flatnonzero(a).tolist()) for a in m]
    for r in draws:
        if policy == "single_event" and single_done:
            break
        a = int(r[0] * n)
        v1 = adj[a]
        if not v1:
            continue
        b = sorted(v1)[int(r[1] * len(v1))]
        v2 = adj[b] - {a}
        if not v2:
            continue
        c = sorted(v2)[int(r[2] * len(v2))]
        if c in adj[a]:
            continue
        if dead[a, c] or len(adj[a]) >= cap or len(adj[c]) >= cap or loss[a, c] >= theta_birth:
            continue
        adj[a].add(c)
        adj[c].add(a)
        m[a, c] = m[c, a] = True
        count[a, c] = count[c, a] = 0
        touched_pairs.add((min(a, c), max(a, c)))
        if ever_deleted[a, c]:
            rebirths += 1
        births += 1
        if policy == "single_event":
            single_done = True
            break

    return births, drops, rebirths, single_done


def run_arm(policy, g_init, m_init, groups, ids, seeds, T=48000, period=256, h=1.0, tag="main"):
    k = len(g_init)
    g = g_init.copy()
    m = m_init.copy()
    m0 = m_init.copy()
    count = np.zeros_like(m, dtype=int)
    dead = np.zeros_like(m, dtype=bool)
    ever_deleted = np.zeros_like(m, dtype=bool)
    touched = [set() for _ in range(k)]
    single_done = [False] * k
    rngs = [np.random.default_rng(s) for s in seeds]

    # Per-trial event logs
    tot_b = np.zeros(k, dtype=int)
    tot_d = np.zeros(k, dtype=int)
    tot_rb = np.zeros(k, dtype=int)
    late_b = np.zeros(k, dtype=int)
    late_d = np.zeros(k, dtype=int)
    q4_ev = np.zeros(k, dtype=int)
    last_ev_t = np.full(k, -1, dtype=int)
    late_speeds = [[] for _ in range(k)]

    min_eig_all = np.ones(k)
    max_dev_all = np.zeros(k)

    steps = int(round(T / h))
    check_every = int(round(period / h))

    for tick in range(steps + 1):
        t = tick * h
        if tick % check_every == 0:
            if tick < steps:
                for i in range(k):
                    b, d, rb, single_done[i] = step_policy_single(
                        g[i], m[i], count[i], dead[i], ever_deleted[i], touched[i],
                        policy, rngs[i], single_done=single_done[i]
                    )
                    tot_b[i] += b
                    tot_d[i] += d
                    tot_rb[i] += rb
                    if t >= 24000:
                        late_b[i] += b
                        late_d[i] += d
                    if t >= 36000:
                        q4_ev[i] += (b + d)
                    if b + d > 0:
                        last_ev_t[i] = int(round(t))
                # Invariants
                assert not m.diagonal(axis1=1, axis2=2).any()
                assert np.array_equal(m, np.swapaxes(m, 1, 2))
                assert m.sum(axis=2).max() <= 10
                if policy in ("rev_local", "no_recycle"):
                    assert m.sum(axis=2).min() >= 8

            if t >= 24000:
                sp = gram_speed(g, m)
                for i in range(k):
                    late_speeds[i].append(float(sp[i]))
            if tick % (check_every * 8) == 0 or tick == steps:
                eigs = np.linalg.eigvalsh(g)
                min_eig_all = np.minimum(min_eig_all, eigs[:, 0])
                devs = np.abs(g.diagonal(axis1=1, axis2=2) - 1.0).max(axis=1)
                max_dev_all = np.maximum(max_dev_all, devs)

        if tick < steps and m.any():
            g = gram_step(g, m, h)

    sp_final = gram_speed(g, m)
    rows = []
    for i in range(k):
        orig_u = np.triu(m0[i], 1)
        w_fin = np.exp(8.0 * (g[i] - 1.0))
        rows.append({
            "tag": tag,
            "policy": policy,
            "period": period,
            "h": h,
            "T": T,
            "group": groups[i],
            "start_id": ids[i],
            "seed": seeds[i],
            "total_births": int(tot_b[i]),
            "total_drops": int(tot_d[i]),
            "rebirths": int(tot_rb[i]),
            "late_births_24k_48k": int(late_b[i]),
            "late_drops_24k_48k": int(late_d[i]),
            "final_q_events_36k_48k": int(q4_ev[i]),
            "last_event_t": int(last_ev_t[i]),
            "distinct_contacts": len(touched[i]),
            "final_edges": int(m[i].sum() // 2),
            "orig_retention": float((m[i] & m0[i]).sum() / m0[i].sum()),
            "components": count_components(m[i]),
            "min_deg": int(m[i].sum(axis=1).min()),
            "max_deg": int(m[i].sum(axis=1).max()),
            "lambda2": algebraic_connectivity(m[i]),
            "active_score": float(vertex_scores(g[i], m[i]).mean()),
            "registered_score": float(vertex_scores(g[i], m0[i]).mean()),
            "orig_edge_mean_w": float(w_fin[orig_u].mean()),
            "final_speed": float(sp_final[i]),
            "late_mean_speed": float(np.mean(late_speeds[i])),
            "pr": float(participation_ratio(g[i])),
            "num_rank": num_rank(g[i]),
            "min_eig": float(min_eig_all[i]),
            "max_diag_dev": float(max_dev_all[i]),
        })
    return rows


def main():
    t0 = time.time()
    g_all, m_all, groups, ids, seeds = build_12_starts()

    all_rows = []
    policies = ["fixed", "single_event", "birth_only", "no_recycle", "rev_local"]
    for pol in policies:
        tp = time.time()
        print(f"Running main arm: {pol} (12 starts, T=48000, period=256, h=1.0)...", flush=True)
        rows = run_arm(pol, g_all, m_all, groups, ids, seeds, T=48000, period=256, h=1.0, tag="main")
        all_rows.extend(rows)
        df_tmp = pd.DataFrame(rows)
        print(f"  done in {time.time()-tp:.1f}s | tot_b={df_tmp['total_births'].sum()}, "
              f"tot_d={df_tmp['total_drops'].sum()}, rb={df_tmp['rebirths'].sum()}, "
              f"late_ev={(df_tmp['late_births_24k_48k']+df_tmp['late_drops_24k_48k']).sum()}, "
              f"q4_ev={df_tmp['final_q_events_36k_48k'].sum()}, med_PR={df_tmp['pr'].median():.3f}", flush=True)

    df_main = pd.DataFrame(all_rows)
    df_main.to_csv(OUT_DIR / "task3_main_trials.csv", index=False)

    # Cadence & step checks on matched 4-start subset: indices [0, 1 (late), 4 (native), 8 (random)]
    sub_idx = [0, 1, 4, 8]
    g_sub = g_all[sub_idx]
    m_sub = m_all[sub_idx]
    grp_sub = [groups[i] for i in sub_idx]
    id_sub = [ids[i] for i in sub_idx]
    seed_sub = [seeds[i] for i in sub_idx]

    check_rows = []
    for tag, per, h in [("cadence_512", 512, 1.0), ("step_h0.5", 256, 0.5)]:
        for pol in ["no_recycle", "rev_local"]:
            tp = time.time()
            print(f"Running {tag} check: {pol} (4 starts, T=48000, period={per}, h={h})...", flush=True)
            rows = run_arm(pol, g_sub, m_sub, grp_sub, id_sub, seed_sub, T=48000, period=per, h=h, tag=tag)
            check_rows.extend(rows)
            df_tmp = pd.DataFrame(rows)
            print(f"  done in {time.time()-tp:.1f}s | tot_b={df_tmp['total_births'].sum()}, "
                  f"tot_d={df_tmp['total_drops'].sum()}, rb={df_tmp['rebirths'].sum()}, "
                  f"late_ev={(df_tmp['late_births_24k_48k']+df_tmp['late_drops_24k_48k']).sum()}, "
                  f"q4_ev={df_tmp['final_q_events_36k_48k'].sum()}", flush=True)

    df_checks = pd.DataFrame(check_rows)
    df_checks.to_csv(OUT_DIR / "task3_cadence_step_checks.csv", index=False)

    # Print grouped summaries
    print("\n--- TASK 3 MAIN SUMMARY BY GROUP & POLICY ---")
    agg = df_main.groupby(["group", "policy"]).agg({
        "total_births": "sum",
        "total_drops": "sum",
        "rebirths": "sum",
        "late_births_24k_48k": "sum",
        "late_drops_24k_48k": "sum",
        "final_q_events_36k_48k": "sum",
        "distinct_contacts": "median",
        "orig_retention": "median",
        "registered_score": "median",
        "pr": "median",
        "num_rank": "median",
        "final_speed": "median",
        "components": "max",
    })
    print(agg.round(6).to_string())

    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "main_totals_by_policy": df_main.groupby("policy")[
            ["total_births", "total_drops", "rebirths", "late_births_24k_48k", "late_drops_24k_48k", "final_q_events_36k_48k"]
        ].sum().to_dict(),
    }
    (OUT_DIR / "task3_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nTask 3 complete in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
