"""Conditional 24-module rigid-24-cell toy dynamics and invariant readouts.

Adapted cleanly as a self-contained local copy of Codex Phase 4B/4C/4D dynamics
so upstream and sibling packages remain strictly read-only (zero bytecode writes).
No target geometry, label, ID, seed, or bit metadata participates in updates or readouts.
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
import networkx as nx

N_MODULES = 24
N_CORE = 5
N_EXT = 19

# Standard 24-cell (binary tetrahedral group 2T) in unit quaternion coordinates
H = np.vstack(
    (
        np.eye(4),
        -np.eye(4),
        np.array(list(product([0.5, -0.5], repeat=4)), dtype=np.float64),
    )
)

PHI = (1.0 + 5.0 ** 0.5) / 2.0
A_GEN = np.array([PHI, 0.0, 1.0 / PHI, 1.0], dtype=np.float64) / 2.0

# Exact 120-vertex sorted inner-product row for a regular 600-cell
TARGET_600_ROW = np.sort(
    np.repeat(
        [-1.0, -PHI / 2.0, -0.5, -0.5 / PHI, 0.0, 0.5 / PHI, 0.5, PHI / 2.0, 1.0],
        [1, 12, 20, 12, 30, 12, 20, 12, 1],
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


def update_single_module(
    p: np.ndarray,
    steps: np.ndarray,
    i: int,
    nb_i: list[int],
    basis_i: np.ndarray,
    dim: int,
    disp: float = 1.0,
) -> tuple[int, float]:
    """Exact Phase 4D one-module projected-gradient backtracking update."""
    x = p[i : i + 1]
    others = p[nb_i].reshape(1, -1, 4)
    s, g = score(x, others, 8.0, disp, True)
    if dim < 6:
        b = basis_i[:, :dim]
        g = g @ b @ b.T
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


# Phase 4D gradual ramp schedule (112 intervention sweeps + 80 post-release sweeps = 192)
_RAMP_HALF = np.repeat(np.arange(1, 19), 2).tolist()
RAMP_LEVELS = _RAMP_HALF + [19] * 40 + _RAMP_HALF[::-1] + [0] * 80  # length 192
STEP_RESET_SWEEPS = frozenset({1, 19, 37, 77, 95, 113})


def build_core_templates() -> tuple[np.ndarray, np.ndarray]:
    """Build canonical B=0 (right-shared 2T) and B=1 (left-shared 2T) 600-cell 5-module templates."""
    powers = [np.array([1.0, 0.0, 0.0, 0.0])]
    for _ in range(4):
        powers.append(unit(mul(A_GEN, powers[-1])))
    powers_arr = np.array(powers, dtype=np.float64)  # (5, 4)

    # B=0: Left cosets A^m H -> common right stabilizer H (shared = [2, 24], chi > 0)
    t0 = mul(powers_arr[:, None, :], H[None, :, :])
    # B=1: Right cosets H conj(A^m) -> common left stabilizer H (shared = [24, 2], chi < 0)
    t1 = mul(H[None, :, :], qconj(powers_arr)[:, None, :])
    return unit(t0), unit(t1)


TEMPLATE_B0, TEMPLATE_B1 = build_core_templates()


def setup_environment(seed: int) -> dict:
    """Create one fresh paired environment with zero bit-dependent RNG branching."""
    rng = np.random.default_rng(seed)

    # Common random SO(4) frame (u_e, v_e) and random S_5 slot permutation for the core
    u_core = unit(rng.normal(size=(4,)))
    v_core = unit(rng.normal(size=(4,)))
    core_perm = rng.permutation(N_CORE)

    # Exterior 19 rigid modules: independent normalized Gaussian left/right quaternions
    q_ext = unit(rng.normal(size=(N_EXT, 2, 4)))
    p_ext0 = unit(mul(mul(q_ext[:, 0, None, :], H[None, :, :]), q_ext[:, 1, None, :]))

    # 192 full-system update permutations over all 24 modules
    order = np.array([rng.permutation(N_MODULES) for _ in range(len(RAMP_LEVELS))], dtype=int)

    # Module-local 6x6 orthonormal tangent bases (with QR diagonal-sign stabilization for Haar O(6))
    raw_mat = rng.normal(size=(N_MODULES, 6, 6))
    q_mat, r_mat = np.linalg.qr(raw_mat)
    signs = np.sign(np.diagonal(r_mat, axis1=1, axis2=2))
    signs[signs == 0.0] = 1.0
    basis = q_mat * signs[:, None, :]

    # Phase 4D core-clique + 19-module degree-4 circulant ring + nested cross-boundary contacts
    outside = rng.permutation(np.arange(N_CORE, N_MODULES))
    stack = []
    cross_edges_by_level = []
    for level in range(20):
        g = nx.complete_graph(N_CORE)
        for idx, node in enumerate(outside):
            for offset in (1, 2):
                g.add_edge(int(node), int(outside[(idx + offset) % N_EXT]))
        cross = []
        for i_core in range(N_CORE):
            for j_step in range(level):
                ext_node = int(outside[(i_core * 4 + j_step) % N_EXT])
                g.add_edge(i_core, ext_node)
                cross.append((i_core, ext_node))
        stack.append([sorted(g[i]) for i in range(N_MODULES)])
        cross_edges_by_level.append(cross)

    # Exterior-only ring edges (shifted to local exterior indices 0..18 for exterior-only readouts)
    ext_ring_edges_local = []
    for idx in range(N_EXT):
        u_loc = int(outside[idx] - N_CORE)
        for offset in (1, 2):
            v_loc = int(outside[(idx + offset) % N_EXT] - N_CORE)
            a, b = (u_loc, v_loc) if u_loc < v_loc else (v_loc, u_loc)
            if (a, b) not in ext_ring_edges_local:
                ext_ring_edges_local.append((a, b))
    ext_ring_edges_local.sort()
    assert len(ext_ring_edges_local) == 38

    # Precompute exact per-sweep, per-module allowed tangent dimension schedule from ramp_both
    dim_schedule = np.zeros((len(RAMP_LEVELS), N_MODULES), dtype=int)
    for t_idx, level in enumerate(RAMP_LEVELS):
        d_core = 6 - round(5 * level / 19)
        nb_full = stack[level]
        for mod_i in range(N_MODULES):
            if mod_i < N_CORE:
                dim_schedule[t_idx, mod_i] = d_core
            else:
                extra_deg = len(nb_full[mod_i]) - 4
                dim_schedule[t_idx, mod_i] = 6 - round(5 * extra_deg / 19)

    return {
        "seed": seed,
        "u_core": u_core,
        "v_core": v_core,
        "core_perm": core_perm,
        "p_ext0": p_ext0,
        "order": order,
        "basis": basis,
        "outside": outside,
        "stack": stack,
        "cross_edges_by_level": cross_edges_by_level,
        "ext_ring_edges_local": ext_ring_edges_local,
        "dim_schedule": dim_schedule,
    }


def make_initial_state(env: dict, bit: int) -> np.ndarray:
    """Assemble 24-module initial state for bit in {0, 1} under env's common frame and permutation."""
    assert bit in (0, 1)
    tmpl = TEMPLATE_B0 if bit == 0 else TEMPLATE_B1
    permuted = tmpl[env["core_perm"]]
    rotated_core = unit(
        mul(mul(env["u_core"][None, None, :], permuted), env["v_core"][None, None, :])
    )
    p0 = np.zeros((N_MODULES, 24, 4), dtype=np.float64)
    p0[:N_CORE] = rotated_core
    p0[N_CORE:] = env["p_ext0"].copy()
    return p0


# ---------------------------------------------------------------------------
# Rotation- and relabel-invariant readouts (no labels, IDs, or seeds accepted)
# ---------------------------------------------------------------------------

def stabilizers(p_sub: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Intrinsic left (P x0^-1) and right (x0^-1 P) 24-element stabilizer sets per module."""
    inv0 = qconj(p_sub[:, 0:1, :])
    left = mul(p_sub, inv0)
    right = mul(inv0, p_sub)
    return left, right


def stabilizer_sim_matrices(p_sub: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Symmetric pairwise set-alignment matrices (sim_L, sim_R) in [0, 1], invariant to SO(4), module order, and vertex order."""
    left, right = stabilizers(p_sub)
    dots_l = np.einsum("iaf,jbf->ijab", left, left)
    dots_r = np.einsum("iaf,jbf->ijab", right, right)
    raw_l = dots_l.max(axis=3).mean(axis=2)
    raw_r = dots_r.max(axis=3).mean(axis=2)
    return 0.5 * (raw_l + raw_l.T), 0.5 * (raw_r + raw_r.T)


def subset_chirality(p_sub: np.ndarray) -> tuple[float, float, float]:
    """Return (align_L, align_R, chi = align_R - align_L) over all unordered pairs in p_sub."""
    sim_l, sim_r = stabilizer_sim_matrices(p_sub)
    iu, ju = np.triu_indices(len(p_sub), 1)
    al = float(sim_l[iu, ju].mean())
    ar = float(sim_r[iu, ju].mean())
    return al, ar, ar - al


def discrete_shared_counts(p_sub: np.ndarray, tol: float = 1e-4) -> tuple[int, int]:
    """Symmetric discrete shared-stabilizer count (Codex analyze.py shared() generalized symmetrically)."""
    left, right = stabilizers(p_sub)
    out = []
    # Check intersection against module 0 (since intersection across ALL modules in p_sub is symmetric!)
    # Wait: max_m min_b ||A_{m,b} - A_{0,a}|| < tol checks whether element a of module 0 appears in EVERY module m.
    # To make even finite-tolerance triangle effects strictly permutation-invariant across modules,
    # average or take minimum over anchor module, or use chordal all-pairs check:
    for arr in (left, right):
        # arr: (M, 24, 4). Element (r, a) is shared by all modules iff max_m min_b ||arr[m,b] - arr[r,a]|| < tol.
        # Taking median/max across anchor r makes it 100% invariant to module permutation!
        counts = []
        for r_idx in range(len(p_sub)):
            dist = np.linalg.norm(arr[:, None, :, :] - arr[r_idx, :, None, :], axis=-1).min(2).max(0)
            counts.append(int(np.sum(dist < tol)))
        # Modal/minimum symmetric intersection count
        out.append(int(min(counts)))
    return out[0], out[1]


def sorted_pair_min_angles_deg(p_sub: np.ndarray) -> np.ndarray:
    """Sorted inter-module minimum angles in degrees: strictly O(4)- and relabel-invariant."""
    v = p_sub.reshape(-1, 4)
    m_num = len(p_sub)
    max_dots = (v @ v.T).reshape(m_num, 24, m_num, 24).max(axis=(1, 3))
    iu, ju = np.triu_indices(m_num, 1)
    angles = np.degrees(np.arccos(np.clip(max_dots[iu, ju], -1.0, 1.0)))
    return np.sort(angles)


def shell_error_600(p_core: np.ndarray) -> float:
    """Codex O(4)+relabel-invariant 120-vertex sorted dot-product error from regular 600-cell."""
    v = p_core.reshape(120, 4)
    return float(np.max(np.abs(np.sort(v @ v.T, axis=1) - TARGET_600_ROW)))


def count_3plus2_signature(p_core: np.ndarray) -> int:
    """Codex O(4)+relabel-invariant 3+2 pair-angle signature detector."""
    v = p_core.reshape(120, 4)
    max_dots = (v @ v.T).reshape(5, 24, 5, 24).max(axis=(1, 3))
    d = np.degrees(np.arccos(np.clip(max_dots, -1.0, 1.0)))
    mask = np.abs(d - 23.924) < 0.05
    pairs = np.argwhere(np.triu(np.abs(d - 25.45) < 0.05, 1))
    count = 0
    for l_idx, r_idx in pairs:
        common = np.flatnonzero(mask[l_idx] & mask[r_idx])
        for a, b, c in combinations(common, 3):
            if max(abs(d[a, b] - 32.5), abs(d[a, c] - 32.5), abs(d[b, c] - 32.5)) < 0.05:
                count += 1
    return count


def edge_list_overlap_stats(p_sub: np.ndarray, edges: list[tuple[int, int]]) -> tuple[float, float, np.ndarray]:
    """Pure O(4)-invariant k=8 overlap mean, variance, and sorted per-edge mean overlap vector."""
    if not edges:
        return 0.0, 0.0, np.zeros((0,), dtype=np.float64)
    ui = np.array([e[0] for e in edges], dtype=int)
    vi = np.array([e[1] for e in edges], dtype=int)
    dots = np.einsum("eaf,ebf->eab", p_sub[ui], p_sub[vi])
    z = np.exp(8.0 * (dots - 1.0))  # (E, 24, 24)
    per_edge = np.sort(z.mean(axis=(1, 2)))
    return float(z.mean()), float(z.var()), per_edge


def measure_core(p_core: np.ndarray) -> dict:
    al, ar, chi = subset_chirality(p_core)
    sh_l, sh_r = discrete_shared_counts(p_core)
    sh_err = shell_error_600(p_core)
    alt_cnt = count_3plus2_signature(p_core)
    k5_edges = list(combinations(range(N_CORE), 2))
    ov_mean, ov_var, _ = edge_list_overlap_stats(p_core, k5_edges)
    pair_angles = sorted_pair_min_angles_deg(p_core)
    return {
        "align_L": al,
        "align_R": ar,
        "chi": chi,
        "shared_L": sh_l,
        "shared_R": sh_r,
        "shell_err": sh_err,
        "is_600": int(sh_err < 1e-4),
        "is_3plus2": int(alt_cnt > 0),
        "ov_mean": ov_mean,
        "ov_var": ov_var,
        "pair_angles": pair_angles,
    }


def measure_exterior(p_ext: np.ndarray, ext_ring_edges_local: list[tuple[int, int]]) -> dict:
    al, ar, chi = subset_chirality(p_ext)
    sim_l, sim_r = stabilizer_sim_matrices(p_ext)
    ui = np.array([e[0] for e in ext_ring_edges_local], dtype=int)
    vi = np.array([e[1] for e in ext_ring_edges_local], dtype=int)
    ring_chi = float(np.mean(sim_r[ui, vi] - sim_l[ui, vi]))
    sh_l, sh_r = discrete_shared_counts(p_ext)
    ov_mean, ov_var, sorted_edge_ov = edge_list_overlap_stats(p_ext, ext_ring_edges_local)
    pair_angles = sorted_pair_min_angles_deg(p_ext)
    return {
        "align_L": al,
        "align_R": ar,
        "chi": chi,
        "ring_chi": ring_chi,
        "shared_L": sh_l,
        "shared_R": sh_r,
        "ov_mean": ov_mean,
        "ov_var": ov_var,
        "pair_angles": pair_angles,
        "edge_overlaps": sorted_edge_ov,
    }


def measure_boundary_step(p_all: np.ndarray, cross_edges: list[tuple[int, int]]) -> tuple[float, float]:
    """Return (bnd_chi, bnd_overlap_mean) across active core-exterior edges at current sweep."""
    if not cross_edges:
        return 0.0, 0.0
    sim_l, sim_r = stabilizer_sim_matrices(p_all)
    ui = np.array([e[0] for e in cross_edges], dtype=int)
    vi = np.array([e[1] for e in cross_edges], dtype=int)
    b_chi = float(np.mean(sim_r[ui, vi] - sim_l[ui, vi]))
    dots = np.einsum("eaf,ebf->eab", p_all[ui], p_all[vi])
    z_mean = float(np.exp(8.0 * (dots - 1.0)).mean())
    return b_chi, z_mean
