"""Phase 4M self-contained single-thread 16-module dynamics, diagnostics, and controls.

Strictly isolated in projects/ops-antigravity/research/lco_phase4m_inertia_audit/.
Replicates the Phase 4E/4L unanchored SO(4) rigid-24-cell update bit-for-bit, and adds:
  - Unnormalized small-step gradient flow (for optimizer-artifact ablation)
  - Full pre-contact state observables (residual gradient, internal mismatch, dispersion,
    local curvature K, collective/stiffness Hessian spectrum after removing rigid zero modes,
    relaxed port-perturbation susceptibility, geometric organization)
  - Dominance, partner alignment, internal accommodation (port vs non-port decomposition),
    and recovery diagnostics.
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

from itertools import combinations, product
import numpy as np
from scipy.optimize import linear_sum_assignment

# Standard 24-cell (binary tetrahedral group 2T) in unit quaternion coordinates
H = np.vstack(
    (
        np.eye(4),
        -np.eye(4),
        np.array(list(product([0.5, -0.5], repeat=4)), dtype=np.float64),
    )
)


def qconj(q: np.ndarray) -> np.ndarray:
    return q * np.array([1.0, -1.0, -1.0, -1.0])


def mul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    w, x, y, z = np.moveaxis(a, -1, 0)
    s, i, j, k = np.moveaxis(b, -1, 0)
    return np.stack(
        (
            w * s - x * i - y * j - z * k,
            w * i + x * s + y * k - z * j,
            w * j - x * k + y * s + z * i,
            w * k + x * j - y * i + z * s,
        ),
        axis=-1,
    )


def unit(q: np.ndarray) -> np.ndarray:
    return q / np.maximum(1e-30, np.linalg.norm(q, axis=-1, keepdims=True))


_BASIS4 = np.eye(4, dtype=np.float64)
GEN6 = np.stack(
    [mul(a, _BASIS4) for a in _BASIS4[1:]] + [mul(_BASIS4, a) for a in _BASIS4[1:]]
)


def rotate(p: np.ndarray, t: np.ndarray) -> np.ndarray:
    x = t.reshape(-1, 2, 3)
    r = np.linalg.norm(x, axis=2, keepdims=True)
    q = np.concatenate([np.cos(r), np.sinc(r / np.pi) * x], axis=2)
    return mul(mul(q[:, 0, None], p), q[:, 1, None])


def score(
    p: np.ndarray, others: np.ndarray, k: float = 8.0, disp: float = 1.0, grad: bool = False
):
    z = np.exp(k * (p @ others.transpose(0, 2, 1) - 1.0))
    denom = p.shape[1] * (others.shape[1] + 1)
    mean = z.sum((1, 2)) / denom
    s = mean + disp * ((z * z).sum((1, 2)) / denom - mean * mean)
    if not grad:
        return s
    g = (k / denom * z * (1.0 + 2.0 * disp * (z - mean[:, None, None]))) @ others
    tang = (p.transpose(0, 2, 1) @ g).reshape(-1, 16) @ GEN6.reshape(6, 16).T
    return s, tang


def score_components(p_single: np.ndarray, others: np.ndarray, k: float = 8.0) -> tuple[float, float, float]:
    """Return (total_score, mean_overlap, dispersion_var) for one module against its neighbors."""
    z = np.exp(k * (p_single @ others.transpose(0, 2, 1) - 1.0))
    denom = p_single.shape[1] * (others.shape[1] + 1)
    mean = float(z.sum() / denom)
    var = float((z * z).sum() / denom - mean * mean)
    return mean + var, mean, var


def update_single_module(
    p: np.ndarray,
    steps: np.ndarray,
    i: int,
    nb_i: list[int],
    disp: float = 1.0,
) -> tuple[int, float]:
    """Exact Phase 4E/4L normalized-gradient Armijo backtracking step (all 6 SO(4) axes)."""
    x = p[i : i + 1]
    others = p[nb_i].reshape(1, -1, 4)
    s, g = score(x, others, 8.0, disp, True)
    norm = float(np.linalg.norm(g))
    if norm < 1e-13:
        return 0, 0.0
    direction = g / norm
    a = float(steps[i])
    for _ in range(24):
        y = rotate(x, -direction * a)
        gain = float((s - score(y, others, 8.0, disp))[0])
        if gain > max(2e-15, 0.05 * a * norm):
            p[i] = unit(y[0])
            steps[i] = min(0.4, max(1e-6, a * 1.6))
            return 1, a
        a *= 0.5
    return 0, 0.0


def update_single_module_unnormalized(
    p: np.ndarray,
    i: int,
    nb_i: list[int],
    lr: float = 0.8,
    disp: float = 1.0,
) -> tuple[int, float]:
    """Unnormalized gradient-descent step (no g/||g|| normalization, no adaptive step history)."""
    x = p[i : i + 1]
    others = p[nb_i].reshape(1, -1, 4)
    s, g = score(x, others, 8.0, disp, True)
    norm = float(np.linalg.norm(g))
    if norm < 1e-13:
        return 0, 0.0
    step_lr = lr
    for _ in range(20):
        delta = -step_lr * g
        step_len = float(np.linalg.norm(delta))
        y = rotate(x, delta)
        gain = float((s - score(y, others, 8.0, disp))[0])
        if gain > max(2e-15, 0.05 * step_lr * norm * norm):
            p[i] = unit(y[0])
            return 1, step_len
        step_lr *= 0.5
    return 0, 0.0


def build_phase4l_seed(seed: int) -> tuple[np.ndarray, list[np.ndarray], np.ndarray, np.ndarray]:
    """Exact Phase 4L trial.py build(seed) initialization (16 modules = 2 x 8-module sides)."""
    rng = np.random.default_rng(seed)
    q = unit(rng.normal(size=(16, 1, 4)))
    r = unit(rng.normal(size=(2, 1, 4)))
    x = mul(mul(q, H), np.repeat(r, 8, axis=0))
    perm = [rng.permutation(8), rng.permutation(8) + 8]
    orders = np.stack([rng.permutation(16) for _ in range(76)])
    axis = unit(rng.normal(size=(2, 3)))
    return x, perm, orders, axis


def make_side_ring_graph(perm: list[np.ndarray], degrees: list[int]) -> list[list[int]]:
    """Build two disconnected 8-module circulant rings with degrees[0], degrees[1]."""
    nb: list[list[int]] = [[] for _ in range(16)]
    for row, k in zip(perm, degrees):
        for j, i in enumerate(row):
            nb[int(i)] = sorted(
                int(row[(j + d) % 8]) for d in range(-k // 2, k // 2 + 1) if d != 0
            )
    return nb


def connect_bridges(nb: list[list[int]], ports: tuple[int, ...] = (0, 4)) -> list[list[int]]:
    out = [list(v) for v in nb]
    for i in ports:
        out[i].append(i + 8)
        out[i + 8].append(i)
    return [sorted(v) for v in out]


def roll_armijo(
    x: np.ndarray,
    nb: list[list[int]],
    orders: np.ndarray,
    steps_init: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Roll Phase 4L Armijo dynamics. Returns (p_end, accepted_steps, frames, final_step_sizes)."""
    p = x.copy()
    a = np.full(len(p), 0.1, dtype=np.float64) if steps_init is None else steps_init.copy()
    steps_log = np.zeros((len(orders), len(p)), dtype=np.float64)
    frames = [p[:, :4].copy()]
    for t, row in enumerate(orders):
        for i in row:
            steps_log[t, int(i)] = update_single_module(p, a, int(i), nb[int(i)])[1]
        frames.append(p[:, :4].copy())
    return p, steps_log, np.array(frames), a


def roll_unnormalized(
    x: np.ndarray,
    nb: list[list[int]],
    orders: np.ndarray,
    lr: float = 0.8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Roll unnormalized gradient-flow dynamics. Returns (p_end, accepted_steps, frames)."""
    p = x.copy()
    steps_log = np.zeros((len(orders), len(p)), dtype=np.float64)
    frames = [p[:, :4].copy()]
    for t, row in enumerate(orders):
        for i in row:
            steps_log[t, int(i)] = update_single_module_unnormalized(p, int(i), nb[int(i)], lr=lr)[1]
        frames.append(p[:, :4].copy())
    return p, steps_log, np.array(frames)


# ---------------------------------------------------------------------------
# Symmetry, distance, geometry, and pre-contact state diagnostics
# ---------------------------------------------------------------------------

def stabilizers(p_sub: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    inv0 = qconj(p_sub[:, 0:1, :])
    return mul(p_sub, inv0), mul(inv0, p_sub)


def quat_set_dist(x24: np.ndarray, y24: np.ndarray) -> float:
    """Optimal one-to-one RMS chord distance between two 24-quaternion stabilizer sets."""
    c = np.maximum(0.0, 2.0 - 2.0 * (x24 @ y24.T))
    ri, ci = linear_sum_assignment(c)
    return float(np.sqrt(c[ri, ci].mean()))


def pair_min_angles_deg(p_side: np.ndarray) -> np.ndarray:
    n = len(p_side)
    q = p_side.reshape(-1, 4)
    z = (q @ q.T).reshape(n, 24, n, 24).max(axis=(1, 3))
    iu, ju = np.triu_indices(n, 1)
    return np.degrees(np.arccos(np.clip(z[iu, ju], -1.0, 1.0)))


def measure_side_vs_twin(p_live_side: np.ndarray, p_iso_side: np.ndarray) -> dict:
    """Phase 4L core metrics plus port vs non-port breakdown."""
    r_live = stabilizers(p_live_side)[1]
    r_iso = stabilizers(p_iso_side)[1]
    per_mod_drift = np.array([quat_set_dist(u, v) for u, v in zip(r_live, r_iso)])
    drift = float(per_mod_drift.mean())
    port_drift = float(per_mod_drift[[0, 4]].mean())
    nonport_drift = float(per_mod_drift[[1, 2, 3, 5, 6, 7]].mean())
    pair_d = [quat_set_dist(r_live[i], r_live[j]) for i, j in combinations(range(8), 2)]
    warp = float(np.sqrt(np.mean(np.square(pair_d))))
    # Separate port-nonport vs nonport-nonport warp
    pnp = [quat_set_dist(r_live[i], r_live[j]) for i in (0, 4) for j in (1, 2, 3, 5, 6, 7)]
    npnp = [quat_set_dist(r_live[i], r_live[j]) for i, j in combinations((1, 2, 3, 5, 6, 7), 2)]
    warp_port_nonport = float(np.sqrt(np.mean(np.square(pnp))))
    warp_nonport_only = float(np.sqrt(np.mean(np.square(npnp))))
    geom_rms = float(
        np.sqrt(np.mean((pair_min_angles_deg(p_live_side) - pair_min_angles_deg(p_iso_side)) ** 2))
    )
    return {
        "drift": drift,
        "port_drift": port_drift,
        "nonport_drift": nonport_drift,
        "warp": warp,
        "warp_port_nonport": warp_port_nonport,
        "warp_nonport_only": warp_nonport_only,
        "geom": geom_rms,
    }


def side_internal_score(p_side: np.ndarray, nb_local: list[list[int]]) -> float:
    total = 0.0
    for i in range(len(p_side)):
        oth = p_side[nb_local[i]].reshape(1, -1, 4)
        total += float(score(p_side[i : i + 1], oth, 8.0, 1.0, False)[0])
    return total


def port_curvature_K(p_side: np.ndarray, nb_local: list[list[int]], h: float = 0.04) -> float:
    """Exact Phase 4L local internal score curvature K on ports (0, 4) along 3 right axes."""
    s0 = side_internal_score(p_side, nb_local)
    vals = []
    for axis in np.eye(6)[3:] * h:
        for port in (0, 4):
            y = p_side.copy()
            y[port] = rotate(p_side[port : port + 1], axis)[0]
            sp = side_internal_score(y, nb_local)
            y[port] = rotate(p_side[port : port + 1], -axis)[0]
            sm = side_internal_score(y, nb_local)
            vals.append((sp + sm - 2.0 * s0) / (h * h))
    return float(np.mean(vals))


def side_state_observables(p_side: np.ndarray, nb_local: list[list[int]]) -> dict:
    """Comprehensive pre-contact observables for an 8-module side."""
    n = len(p_side)
    grads_L = []
    grads_R = []
    totals = []
    means = []
    disps = []
    for i in range(n):
        oth = p_side[nb_local[i]].reshape(1, -1, 4)
        s_i, m_i, v_i = score_components(p_side[i : i + 1], oth)
        _, g_i = score(p_side[i : i + 1], oth, 8.0, 1.0, True)
        totals.append(s_i)
        means.append(m_i)
        disps.append(v_i)
        grads_L.append(float(np.linalg.norm(g_i[0, :3])))
        grads_R.append(float(np.linalg.norm(g_i[0, 3:])))

    angles = pair_min_angles_deg(p_side)
    # Active-edge angles only
    edge_angles = []
    v_all = p_side.reshape(n, 24, 4)
    for i in range(n):
        for j in nb_local[i]:
            if i < j:
                md = float(np.max(v_all[i] @ v_all[j].T))
                edge_angles.append(float(np.degrees(np.arccos(np.clip(md, -1.0, 1.0)))))

    r_stab = stabilizers(p_side)[1]
    l_stab = stabilizers(p_side)[0]
    r_warp = float(
        np.sqrt(np.mean([quat_set_dist(r_stab[i], r_stab[j]) ** 2 for i, j in combinations(range(n), 2)]))
    )
    l_warp = float(
        np.sqrt(np.mean([quat_set_dist(l_stab[i], l_stab[j]) ** 2 for i, j in combinations(range(n), 2)]))
    )
    return {
        "score_sum": float(np.sum(totals)),
        "mismatch_mean": float(np.mean(means)),
        "dispersion_mean": float(np.mean(disps)),
        "grad_L_rms": float(np.sqrt(np.mean(np.square(grads_L)))),
        "grad_L_max": float(np.max(grads_L)),
        "grad_L_ports": float(np.mean([grads_L[0], grads_L[4]])),
        "grad_R_rms": float(np.sqrt(np.mean(np.square(grads_R)))),
        "K_port": port_curvature_K(p_side, nb_local),
        "r_warp": r_warp,
        "l_warp": l_warp,
        "edge_angle_mean": float(np.mean(edge_angles)),
        "edge_angle_min": float(np.min(edge_angles)),
        "all_angle_mean": float(np.mean(angles)),
    }


def right_sector_hessian_metrics(
    p_side: np.ndarray, nb_local: list[list[int]], h: float = 1e-5
) -> dict:
    """Compute the 24x24 right-rotation Hessian of total internal score on an 8-module side.

    Removes the 3 global rigid right-rotation zero modes (uniform turn of all 8 modules).
    Returns:
      - lambda_min_nz: smallest non-zero eigenvalue (collective softest internal right mode)
      - lambda_mean_nz: mean of the 21 non-zero eigenvalues
      - effective_port_stiffness: Schur-complement effective stiffness of ports (0, 4) after
        allowing the 6 non-port modules to relax/accommodate in the right sector!
      - zero_mode_residual: max |H v_rigid| verifying rigid-rotation invariance
    """
    n = len(p_side)  # 8
    dim = 3 * n      # 24 right-rotation DOFs

    def grad_R_all(p_cur: np.ndarray) -> np.ndarray:
        """Exact gradient of total internal score wrt all 24 right-rotation DOFs via finite diff?
        Wait: since total internal score = sum_i s_i(p_i, p_{nb[i]}), d(total)/d(t_R,j) has contributions
        from BOTH s_j AND s_k for k in nb[j]! Compute by central differences of total score."""
        g_out = np.zeros(dim, dtype=np.float64)
        for m_i in range(n):
            for ax in range(3):
                t6 = np.zeros((1, 6), dtype=np.float64)
                t6[0, 3 + ax] = h
                yp = p_cur.copy()
                yp[m_i] = rotate(p_cur[m_i : m_i + 1], t6)[0]
                ym = p_cur.copy()
                ym[m_i] = rotate(p_cur[m_i : m_i + 1], -t6)[0]
                g_out[3 * m_i + ax] = (
                    side_internal_score(yp, nb_local) - side_internal_score(ym, nb_local)
                ) / (2.0 * h)
        return g_out

    # Compute exact Hessian columns via central differences of exact single-DOF total-score gradient
    # Faster: use exact analytical gradient of total internal score!
    # Wait: let's compute H_mat[a, b] using exact analytical total-score gradient!
    def total_score_grad_R(p_cur: np.ndarray) -> np.ndarray:
        """Exact analytical gradient of sum_i score(p_i, p_{nb[i]}) wrt right rotations of all 8 modules."""
        g_total = np.zeros((n, 3), dtype=np.float64)
        for i in range(n):
            nb_i = nb_local[i]
            x = p_cur[i : i + 1]  # (1, 24, 4)
            oth = p_cur[nb_i].reshape(1, -1, 4)  # (1, 24*deg, 4)
            z = np.exp(8.0 * (x @ oth.transpose(0, 2, 1) - 1.0))  # (1, 24, 24*deg)
            denom = 24.0 * (oth.shape[1] + 1)
            mean = z.sum() / denom
            w = (8.0 / denom) * z * (1.0 + 2.0 * (z - mean))  # (1, 24, 24*deg)
            # Contribution to module i
            g_x = w @ oth  # (1, 24, 4)
            t_i = (x.transpose(0, 2, 1) @ g_x).reshape(16) @ GEN6[3:].reshape(3, 16).T
            g_total[i] += t_i
            # Contribution to each neighbor j in nb_i
            w_split = w[0].reshape(24, len(nb_i), 24)
            for idx_j, j in enumerate(nb_i):
                # d(s_i)/d(p_j) = w_split[:, idx_j, :].T @ x[0] -> shape (24, 4)
                g_j = w_split[:, idx_j, :].T @ x[0]
                t_j = (p_cur[j].T @ g_j).reshape(16) @ GEN6[3:].reshape(3, 16).T
                g_total[j] += t_j
        return g_total.reshape(dim)

    H_mat = np.zeros((dim, dim), dtype=np.float64)
    for m_i in range(n):
        for ax in range(3):
            col = 3 * m_i + ax
            t6 = np.zeros((1, 6), dtype=np.float64)
            t6[0, 3 + ax] = h
            yp = p_side.copy()
            yp[m_i] = rotate(p_side[m_i : m_i + 1], t6)[0]
            ym = p_side.copy()
            ym[m_i] = rotate(p_side[m_i : m_i + 1], -t6)[0]
            H_mat[:, col] = (total_score_grad_R(yp) - total_score_grad_R(ym)) / (2.0 * h)

    H_sym = 0.5 * (H_mat + H_mat.T)

    # Orthonormal basis for 3 rigid right-rotation zero modes (uniform across all 8 modules)
    V_rigid = np.zeros((dim, 3), dtype=np.float64)
    for ax in range(3):
        V_rigid[ax::3, ax] = 1.0 / np.sqrt(n)
    zero_res = float(np.linalg.norm(H_sym @ V_rigid))

    # Project onto 21D orthogonal complement (internal right-deformation modes)
    P_orth = np.eye(dim) - V_rigid @ V_rigid.T
    # Build orthonormal basis Q21 for complement
    u_svd, s_svd, _ = np.linalg.svd(P_orth)
    Q21 = u_svd[:, s_svd > 0.5]  # (24, 21)
    H21 = Q21.T @ H_sym @ Q21
    evals = np.linalg.eigvalsh(H21)

    # Effective port stiffness after allowing non-ports to accommodate (Schur complement on ports {0,4}):
    # Port DOFs: indices [0,1,2, 12,13,14]; Non-port DOFs: remaining 18 indices
    port_idx = [0, 1, 2, 12, 13, 14]
    nonport_idx = [k for k in range(dim) if k not in port_idx]
    H_pp = H_sym[np.ix_(port_idx, port_idx)]
    H_pn = H_sym[np.ix_(port_idx, nonport_idx)]
    H_nn = H_sym[np.ix_(nonport_idx, nonport_idx)]
    # Check if H_nn is positive definite (only possible near settled configurations)
    eig_nn = np.linalg.eigvalsh(H_nn)
    if eig_nn[0] > 1e-6:
        S_port = H_pp - H_pn @ np.linalg.solve(H_nn, H_pn.T)
        # Remove the 3 rigid modes restricted to the 6 port DOFs (uniform turn of both ports)
        V_p_rigid = np.zeros((6, 3), dtype=np.float64)
        for ax in range(3):
            V_p_rigid[ax, ax] = 1.0 / np.sqrt(2.0)
            V_p_rigid[3 + ax, ax] = 1.0 / np.sqrt(2.0)
        Q_p_rel = np.zeros((6, 3), dtype=np.float64)
        for ax in range(3):
            Q_p_rel[ax, ax] = 1.0 / np.sqrt(2.0)
            Q_p_rel[3 + ax, ax] = -1.0 / np.sqrt(2.0)
        eff_port_rel_stiff = float(np.mean(np.linalg.eigvalsh(Q_p_rel.T @ S_port @ Q_p_rel)))
        # Also compute local single-port stiffness (diagonal block trace / 6)
        local_port_stiff = float(np.trace(H_pp) / 6.0)
        accommodation_ratio = float(eff_port_rel_stiff / max(1e-12, local_port_stiff))
    else:
        eff_port_rel_stiff = float("nan")
        local_port_stiff = float(np.trace(H_pp) / 6.0)
        accommodation_ratio = float("nan")

    return {
        "hess_zero_mode_res": zero_res,
        "hess_min_eig_nz": float(evals[0]),
        "hess_med_eig_nz": float(np.median(evals)),
        "hess_mean_eig_nz": float(np.mean(evals)),
        "hess_max_eig_nz": float(evals[-1]),
        "hess_neg_eigs_count": int(np.sum(evals < -1e-6)),
        "hess_local_port_stiff": local_port_stiff,
        "hess_eff_port_rel_stiff": eff_port_rel_stiff,
        "hess_accommodation_ratio": accommodation_ratio,
    }
