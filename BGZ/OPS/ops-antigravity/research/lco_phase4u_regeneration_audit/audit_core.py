"""Independent first-principles implementation of 4R/4S Gram & factor dynamics for Phase 4U audit."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

from itertools import product
from pathlib import Path
import numpy as np
import networkx as nx

REPO_ROOT = Path(r"C:\Users\blaur\projects\theory")
DIR_4S = REPO_ROOT / "projects" / "ops-codex" / "research" / "lco-phase4s-rank"
DIR_4T = REPO_ROOT / "projects" / "ops-codex" / "research" / "lco-phase4t-adjacency"
OUT_DIR = Path(__file__).resolve().parent


def ref24():
    axes = np.vstack((np.eye(4), -np.eye(4)))
    cube = np.array(list(product([-1.0, 1.0], repeat=4))) / 2.0
    return np.vstack((axes, cube))


def native24_mask():
    x = ref24()
    g = x @ x.T
    m = np.abs(g - 0.5) < 1e-8
    assert m.shape == (24, 24) and np.all(m.sum(1) == 8) and not np.any(np.diag(m))
    return m


def ideal_rank2_gram():
    x = ref24()
    g = x @ x.T
    return np.where(np.abs(g) == 0.5, -0.5, 1.0)


def load_late_4s():
    f = np.load(DIR_4S / "long_32.npz")
    g = f["end"][8:16].copy()
    m_stored = f["mask"][8:16].astype(bool)
    m_nat = native24_mask()
    assert np.all(m_stored == m_nat[None, :, :]), "Native mask mismatch with long_32.npz"
    return g, m_stored


def initial_4s_fullrank(k=8):
    """Reproduce Phase 4S initial(24)[:k] from first principles."""
    n = 24
    r = np.random.default_rng(44000 + n)
    a = r.normal(size=(12, n, n))
    a = a + a.transpose(0, 2, 1)
    a *= 1.0 - np.eye(n)
    max_abs_eig = np.max(np.abs(np.linalg.eigvalsh(a)), axis=1)
    a = np.eye(n) + 0.8 * a / max_abs_eig[:, None, None]
    return a[:k].copy()


def random_regular_masks(k=8):
    return np.array([
        nx.to_numpy_array(nx.random_regular_graph(8, 24, seed=44100 + i), nodelist=list(range(24))).astype(bool)
        for i in range(k)
    ])


# --- Independent Gram-space dynamics ---
def gram_coeff(g, m):
    """Compute C(G, M) for batch (..., N, N)."""
    m_f = m.astype(np.float64)
    w = np.exp(8.0 * (g - 1.0)) * m_f
    den = m_f.sum(axis=-1, keepdims=True) + 1.0
    u = w.sum(axis=-1, keepdims=True) / den
    a = (8.0 / den) * w * (1.0 + 2.0 * (w - u))
    diag_term = (a * g).sum(axis=-1, keepdims=True) * np.eye(g.shape[-1])
    return a - diag_term


def _gram_norm(u, g):
    norms = np.sqrt(((u @ g) * u).sum(axis=-1, keepdims=True))
    return u / norms


def gram_step(g, m, h):
    """Midpoint-projected Gram congruence step G -> Q G Q^T."""
    n = g.shape[-1]
    eye = np.eye(n)
    c0 = gram_coeff(g, m)
    b = _gram_norm(eye - 0.5 * h * c0, g)
    g_mid = b @ g @ np.swapaxes(b, -1, -2)
    c_mid = gram_coeff(g_mid, m)
    q = _gram_norm(eye - h * (c_mid @ b), g)
    g_next = q @ g @ np.swapaxes(q, -1, -2)
    return 0.5 * (g_next + np.swapaxes(g_next, -1, -2))


def gram_speed(g, m):
    d = gram_coeff(g, m) @ g
    return np.abs(d + np.swapaxes(d, -1, -2)).max(axis=(-2, -1))


# --- Independent Factor-space dynamics ---
def unit_rows(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def gram_to_factor(g):
    """Convert PSD Gram matrix batch (..., N, N) to unit-row factor matrix (..., N, N)."""
    w, v = np.linalg.eigh(g)
    w_pos = np.maximum(w, 0.0)
    x = v * np.sqrt(w_pos)[..., None, :]
    return unit_rows(x)


def factor_jac(x, m):
    m_f = m.astype(np.float64)
    g = x @ np.swapaxes(x, -1, -2)
    w = np.exp(8.0 * (g - 1.0)) * m_f
    den = m_f.sum(axis=-1, keepdims=True) + 1.0
    u = w.sum(axis=-1, keepdims=True) / den
    d = ((8.0 / den) * w * (1.0 + 2.0 * (w - u))) @ x
    return d - (d * x).sum(axis=-1, keepdims=True) * x


def factor_step(x, m, h):
    x_mid = unit_rows(x - 0.5 * h * factor_jac(x, m))
    return unit_rows(x - h * factor_jac(x_mid, m))


# --- Scores & Diagnostics ---
def vertex_scores(g, m):
    m_f = m.astype(np.float64)
    w = np.exp(8.0 * (g - 1.0)) * m_f
    d = m_f.sum(axis=-1) + 1.0
    u = w.sum(axis=-1) / d
    return u + (w * w).sum(axis=-1) / d - u * u


def participation_ratio(g):
    n = g.shape[-1]
    return (n * n) / (g * g).sum(axis=(-2, -1))


def algebraic_connectivity(m_2d):
    deg = m_2d.sum(axis=1).astype(np.float64)
    lap = np.diag(deg) - m_2d.astype(np.float64)
    eigs = np.linalg.eigvalsh(lap)
    return float(eigs[1]) if len(eigs) > 1 else 0.0


def count_components(m_2d):
    return nx.number_connected_components(nx.from_numpy_array(m_2d))


def num_rank(g_2d, tol=1e-6):
    w = np.linalg.eigvalsh(g_2d)
    return int(np.sum(w > tol * w[-1]))
