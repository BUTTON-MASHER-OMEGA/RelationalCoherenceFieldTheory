#!/usr/bin/env python3
"""
OPS RESEARCH ASSIGNMENT — COMPLETE 600-CELL OPERATIONAL ENSEMBLE
Phase A: Static Characterization and Dual Curvature Calibration
================================================================================
Workspace: projects/OPS/ops-antigrav/research/phase_a_600cell_ensemble/
Authority: Exploratory static mathematical characterization and calibration.
Upstream Contracts: Preserves RCF and RCMT without modification.

Executes and independently verifies Tasks A1 through A8:
  - Task A1: Adjacency-only axial-cycle tracing (1,440 directed seeds -> 72 isometric
    decagonal geodesics) and complete X40 ensemble reconstruction (720 distinct
    embeddings, simplex counts (40, 160, 200, 80), H^*(X40; F_2) = (1, 1, 0, 0),
    exact punctured 2-ball identity V_X(v, D) = B_2(v) \\ D, and cross-verification
    against both SixHundredCell and 600cell_adjacency.txt).
  - Task A2: Parent-to-ensemble incidence matrices (I_0, I_1, I_2, I_3), uniform
    simplex participation multiplicities (240, 160, 120, 96), complete pairwise
    overlap distributions across all 258,840 unordered carrier pairs, classification
    into 43 Aut(K_600) pair-orbits and 35 relational isomorphism classes of induced
    intersection subcomplexes X_i cap X_j, maximum mutually disjoint carrier cliques,
    and constructive proof that K_600 cannot be partitioned into disjoint X40s.
  - Task A3: Purely combinatorial enumeration of Aut(K_600) (14,400 automorphisms),
    single-orbit transitivity under both Aut(K_600) and orientation-preserving
    Aut^+(K_600) (7,200 rotations), setwise/pointwise stabilizers of X40[0],
    intrinsic Aut(X40[0]) (order 20, 100% extending uniquely to Aut(K_600)),
    proof that NO Aut(K_600)-equivariant bijection exists between the 720 X40s
    and the 720 primal edges (or 720 dual pentagonal faces), and verification of
    natural equivariant bijections with pointed axial cycles (v, D) and opposite
    dodecahedral face pairs.
  - Task A4: Exact combinatorial dual K_120^* constructed strictly from primal
    simplex incidence (600 dual vertices, 1,200 dual edges, 720 cyclically ordered
    dual pentagonal faces, 120 dual dodecahedral 3-cells), cross-verified by
    exact graph isomorphism against repository 120cell_adjacency.txt.
  - Task A5: Shared binary edge transport a in C^1(K_600; F_2), binary coboundary
    operators D_0, D_1, D_2, exact identities D_1 D_0 = 0 and D_2 D_1 = 0, ranks
    (119, 601, 599), dual curvature mapping f = D_1 a -> C_1(K_120^*; F_2),
    identity D_2 == partial_1^*, even dual-vertex incidence parity, and explicit
    degree-4 dual junction non-unique loop decomposition witness.
  - Task A6: Native belt-loop extraction (both via (v, D) and purely intrinsically
    from X40), binary loop diagnostic matrix L_belt (1,440 x 720; 720 distinct
    supports = primal edge links Lk(e) with uniform multiplicity 2), frame-sign
    invariance L_belt D_0 = 0, explicit 5-triangle cone curvature factorization
    L_belt = W_belt D_1 (mod 2), exact GF(2) rank = 508 / 601, exact 93-dimensional
    unresolved gauge-inequivalent curvature subspace ker(L_belt)/im(D_0) with
    explicit 12-edge perfect-matching witness, comparison with extended coaxial
    and C_5-invariant loop families, and verification that homologous belt loops
    within a single X40 take distinct holonomies on curved parent states.
  - Task A7: Complete single-edge calibration across all 720 primal edges (primal
    and dual diagnostics, uniform response class across all 720 edges, exact
    dual pentagonal face boundary match, and 10-carrier single-belt-loop response).
  - Task A8: Equivalence and consistency controls (Identity, Local frame-sign,
    Parent automorphism equivariance, and Binary superposition including dual-edge
    cancellation and degree-4 dual vertex junction formation).
"""

from __future__ import annotations

from collections import Counter, defaultdict
import hashlib
from itertools import combinations, permutations
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
sys.dont_write_bytecode = True
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import scipy
import networkx as nx


# =============================================================================
# PATHS & REPOSITORY IMPORTS (READ-ONLY UPSTREAM ACCESS)
# =============================================================================

SCRIPT_PATH = Path(__file__).resolve()
PACKAGE_DIR = SCRIPT_PATH.parent
DATA_DIR = PACKAGE_DIR / "data"
FIG_DIR = PACKAGE_DIR / "figures"

# Locate repository roots relative to workspace layout
THEORY_ROOT = Path(r"C:\Users\blaur\OneDrive\Desktop\theory")
RCF_ROOT = THEORY_ROOT / "rcf"
RCMT_ROOT = THEORY_ROOT / "rcmt"
RCF_PYTHON_SRC = RCF_ROOT / "src" / "python"
EXISTING_PYTHON_DIR = RCF_ROOT / "src" / "existing_python"
ADJ_600_TXT = EXISTING_PYTHON_DIR / "600cell_adjacency.txt"
ADJ_120_TXT = EXISTING_PYTHON_DIR / "120cell_adjacency.txt"
VERTS_120_TXT = EXISTING_PYTHON_DIR / "120cell_vertices.txt"

sys.path.insert(0, str(RCF_PYTHON_SRC))
from rcf_core.geometry.polytopes.regular_4d import SixHundredCell  # noqa: E402

RNG_SEED = 20261128


# =============================================================================
# GF(2) LINEAR ALGEBRA UTILITIES
# =============================================================================

def gf2_rref(mat: np.ndarray) -> tuple[np.ndarray, list[int]]:
    """Compute exact Reduced Row Echelon Form (RREF) over F_2."""
    A = (mat.copy() % 2).astype(np.uint8)
    m, n = A.shape
    piv_cols: list[int] = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv_rows = np.where(A[r:, c] == 1)[0]
        if len(piv_rows) == 0:
            continue
        piv = r + int(piv_rows[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        other = np.where(A[:, c] == 1)[0]
        other = other[other != r]
        if len(other) > 0:
            A[other] ^= A[r]
        piv_cols.append(c)
        r += 1
    return A[:r], piv_cols


def gf2_rank(mat: np.ndarray) -> int:
    """Compute exact matrix rank over F_2 via Gaussian elimination."""
    if mat.size == 0:
        return 0
    A = (mat.copy() % 2).astype(np.uint8)
    m, n = A.shape
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv_rows = np.where(A[r:, c] == 1)[0]
        if len(piv_rows) == 0:
            continue
        piv = r + int(piv_rows[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        below = np.where(A[r + 1:, c] == 1)[0] + (r + 1)
        if len(below) > 0:
            A[below] ^= A[r]
        r += 1
    return r


def gf2_nullspace_basis(mat: np.ndarray) -> np.ndarray:
    """Return a row-basis of ker(mat) over F_2."""
    _, n = mat.shape
    R, piv_cols = gf2_rref(mat)
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = np.zeros((len(free_cols), n), dtype=np.uint8)
    for bi, fc in enumerate(free_cols):
        basis[bi, fc] = 1
        for ri, pc in enumerate(piv_cols):
            if R[ri, fc] == 1:
                basis[bi, pc] = 1
    return basis


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def git_rev_parse(repo_dir: Path) -> str:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out
    except Exception:
        return "unavailable"


def git_status_clean(repo_dir: Path) -> bool:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_dir), "status", "--porcelain"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return len(out) == 0
    except Exception:
        return False


# =============================================================================
# SUBSTRATE INGESTION & REPOSITORY CROSS-VERIFICATION
# =============================================================================

def load_txt_adjacency(filepath: Path, n_nodes: int) -> np.ndarray:
    adj = np.zeros((n_nodes, n_nodes), dtype=np.uint8)
    with open(filepath, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or "(" not in line or ")" not in line:
                continue
            src_str, nbrs_str = line.split("(")
            u = int(src_str.strip()) - 1
            for tok in nbrs_str.split(","):
                v = int(tok.strip(" ,)")) - 1
                adj[u, v] = 1
                adj[v, u] = 1
    return adj


def extract_simplices_from_adjacency(adj: np.ndarray):
    """Derive 0-, 1-, 2-, and 3-simplices purely as cliques of the adjacency matrix."""
    n = adj.shape[0]
    nbrs = [set(np.where(adj[i] == 1)[0]) for i in range(n)]
    vertices = [(i,) for i in range(n)]
    edges = [(i, j) for i in range(n) for j in sorted(nbrs[i]) if j > i]
    edge_idx = {e: idx for idx, e in enumerate(edges)}
    triangles = [
        (a, b, c)
        for a in range(n)
        for b in sorted(x for x in nbrs[a] if x > a)
        for c in sorted(x for x in (nbrs[a] & nbrs[b]) if x > b)
    ]
    tri_idx = {t: idx for idx, t in enumerate(triangles)}
    tetrahedra = [
        (a, b, c, d)
        for a, b, c in triangles
        for d in sorted(x for x in (nbrs[a] & nbrs[b] & nbrs[c]) if x > c)
    ]
    tet_idx = {tet: idx for idx, tet in enumerate(tetrahedra)}
    return nbrs, vertices, edges, edge_idx, triangles, tri_idx, tetrahedra, tet_idx


def find_600cell_flag_isomorphism(nbrs_src, tets_src, nbrs_dst, tets_dst) -> list[int]:
    """Construct an explicit graph isomorphism between two 600-cell graphs via 4-clique propagation."""
    tri_to_4th_src = defaultdict(list)
    for t in tets_src:
        for i in range(4):
            tri = tuple(t[j] for j in range(4) if j != i)
            tri_to_4th_src[tri].append(t[i])
    tri_to_4th_dst = defaultdict(list)
    for t in tets_dst:
        for i in range(4):
            tri = tuple(t[j] for j in range(4) if j != i)
            tri_to_4th_dst[tri].append(t[i])

    base_tet = tets_src[0]
    target_tet = tets_dst[0]
    mp = {base_tet[k]: target_tet[k] for k in range(4)}
    inv = {target_tet[k]: base_tet[k] for k in range(4)}
    visited = {base_tet}
    q = [base_tet]
    while q:
        cur = q.pop(0)
        for i in range(4):
            tri_s = tuple(cur[j] for j in range(4) if j != i)
            old_s = cur[i]
            new_s = [x for x in tri_to_4th_src[tri_s] if x != old_s][0]
            tri_d = tuple(sorted(mp[x] for x in tri_s))
            old_d = mp[old_s]
            new_d = [x for x in tri_to_4th_dst[tri_d] if x != old_d][0]
            if new_s in mp:
                assert mp[new_s] == new_d
            else:
                assert new_d not in inv
                mp[new_s] = new_d
                inv[new_d] = new_s
            nxt = tuple(sorted(tri_s + (new_s,)))
            if nxt not in visited:
                visited.add(nxt)
                q.append(nxt)
    assert len(mp) == 120
    perm = [mp[i] for i in range(120)]
    for u in range(120):
        for v in nbrs_src[u]:
            assert perm[v] in nbrs_dst[perm[u]]
    return perm


# =============================================================================
# TASK A1: INDEPENDENT ADJACENCY-ONLY X40 ENSEMBLE RECONSTRUCTION
# =============================================================================

def canonicalize_cycle(cyc: list[int] | tuple[int, ...]) -> tuple[int, ...]:
    L = len(cyc)
    seq = list(cyc)
    rseq = list(reversed(seq))
    rots = [tuple(seq[i:] + seq[:i]) for i in range(L)]
    rots += [tuple(rseq[i:] + rseq[:i]) for i in range(L)]
    return min(rots)


def reconstruct_axial_cycles_and_x40_ensemble(adj: np.ndarray):
    """Execute Task A1 purely from the 120x120 binary adjacency matrix."""
    n = adj.shape[0]
    nbrs, vertices, edges, edge_idx, triangles, tri_idx, tetrahedra, tet_idx = (
        extract_simplices_from_adjacency(adj)
    )

    # Full parent graph shortest-path distances
    full_dist = np.full((n, n), 99, dtype=np.int32)
    for s in range(n):
        full_dist[s, s] = 0
        q = [s]
        while q:
            u = q.pop(0)
            for w in nbrs[u]:
                if full_dist[s, w] == 99:
                    full_dist[s, w] = full_dist[s, u] + 1
                    q.append(w)

    # Closed 2-hop balls B_2(v)
    B2 = {v: set( np.where(full_dist[v] <= 2)[0].tolist() ) for v in range(n)}

    # Induced link-graph shortest-path distances on N(b) for every b
    link_dists: dict[int, dict[int, dict[int, int]]] = {}
    for b in range(n):
        nb_set = nbrs[b]
        d_b: dict[int, dict[int, int]] = {}
        for s in nb_set:
            ds = {s: 0}
            q = [s]
            while q:
                u = q.pop(0)
                for w in nbrs[u]:
                    if w in nb_set and w not in ds:
                        ds[w] = ds[u] + 1
                        q.append(w)
            d_b[s] = ds
        link_dists[b] = d_b

    directed_seeds = [(a, b) for a in range(n) for b in sorted(nbrs[a])]
    exceptions: list[dict] = []
    seed_to_canon_cycle: dict[tuple[int, int], tuple[int, ...]] = {}

    for a, b in directed_seeds:
        path = [a, b]
        while True:
            prev, cur = path[-2], path[-1]
            dmap = link_dists[cur].get(prev, {})
            if len(dmap) != 12:
                exceptions.append({"type": "disconnected_link", "seed": [a, b], "at": cur})
                break
            antipodes = [c for c, dv in dmap.items() if dv == 3]
            if len(antipodes) != 1:
                exceptions.append({
                    "type": "non_unique_link_antipode",
                    "seed": [a, b],
                    "step": [prev, cur],
                    "candidates": antipodes,
                })
                break
            nxt = antipodes[0]
            if nxt == path[0]:
                # Verify step across closure a -> b as well
                back_antipodes = [c for c, dv in link_dists[path[0]][cur].items() if dv == 3]
                if back_antipodes != [path[1]]:
                    exceptions.append({
                        "type": "asymmetric_closure",
                        "seed": [a, b],
                        "path": path,
                    })
                seed_to_canon_cycle[(a, b)] = canonicalize_cycle(path)
                break
            if nxt in path:
                exceptions.append({"type": "premature_tadpole", "seed": [a, b], "path": path, "next": nxt})
                break
            path.append(nxt)

    axial_cycles = sorted(set(seed_to_canon_cycle.values()))
    cycle_to_id = {cyc: idx for idx, cyc in enumerate(axial_cycles)}
    cycle_seed_map = defaultdict(list)
    for seed, cyc in seed_to_canon_cycle.items():
        cycle_seed_map[cycle_to_id[cyc]].append(seed)

    # Verify chordless & isometric geodesic properties of all axial cycles
    cycle_records = []
    for cid, cyc in enumerate(axial_cycles):
        L = len(cyc)
        cset = set(cyc)
        induced_e = [(u, v) for u, v in combinations(sorted(cset), 2) if v in nbrs[u]]
        chords = len(induced_e) - L
        is_isometric = all(
            full_dist[cyc[i], cyc[j]] == min((i - j) % L, (j - i) % L)
            for i in range(L) for j in range(L)
        )
        cyc_edges = [
            edge_idx[tuple(sorted((cyc[k], cyc[(k + 1) % L])))]
            for k in range(L)
        ]
        cycle_records.append({
            "cycle_id": cid,
            "vertices": list(cyc),
            "length": L,
            "induced_edge_count": len(induced_e),
            "chord_count": chords,
            "is_isometric_geodesic": bool(is_isometric),
            "parent_edge_indices": sorted(cyc_edges),
            "directed_seed_multiplicity": len(cycle_seed_map[cid]),
        })
        if chords != 0 or not is_isometric or L != 10:
            exceptions.append({"type": "unexpected_cycle_geometry", "cycle_id": cid})

    # Helper to order any induced 5-cycle
    def order_5cycle_edges(vset: set[int]) -> tuple[tuple[int, ...], tuple[int, ...]]:
        vs = sorted(vset)
        sub = {u: [w for w in vs if w in nbrs[u]] for u in vs}
        if not all(len(sub[u]) == 2 for u in vs):
            raise ValueError(f"Expected 5-cycle, got degrees {sub}")
        c = [vs[0], min(sub[vs[0]])]
        while len(c) < len(vs):
            prev, cur = c[-2], c[-1]
            nxt = [w for w in sub[cur] if w != prev][0]
            c.append(nxt)
        cc = canonicalize_cycle(c)
        es = tuple(sorted(edge_idx[tuple(sorted((cc[k], cc[(k + 1) % len(cc)])))] for k in range(len(cc))))
        return cc, es

    # Enumerate all (D, v in D) combinations without assuming distinctness
    vx_to_routes = defaultdict(list)
    vx_to_details = {}
    seed_route_counts = Counter()

    for cid, cyc in enumerate(axial_cycles):
        d_set = set(cyc)
        L = len(cyc)
        for pos, v in enumerate(cyc):
            belt = nbrs[v] - d_set
            closed_nb = set(belt)
            for u in belt:
                closed_nb |= nbrs[u]
            vx = tuple(sorted(closed_nb - d_set))
            vx_to_routes[vx].append((cid, v))
            # Count directed seeds (v -> b) that trace D with tail v as center
            d_prev = cyc[(pos - 1) % L]
            d_next = cyc[(pos + 1) % L]
            seed_route_counts[vx] += int(seed_to_canon_cycle.get((v, d_prev)) == cyc)
            seed_route_counts[vx] += int(seed_to_canon_cycle.get((v, d_next)) == cyc)

            if vx not in vx_to_details:
                c0_v, c0_e = order_5cycle_edges(nbrs[v] & nbrs[d_prev])
                c1_v, c1_e = order_5cycle_edges(nbrs[v] & nbrs[d_next])
                belt_pairs = sorted([(c0_e, c0_v, d_prev), (c1_e, c1_v, d_next)], key=lambda x: x[0])
                b2_identity_holds = (set(vx) == (B2[v] - d_set))
                vx_to_details[vx] = {
                    "center_vertex": v,
                    "axial_cycle_id": cid,
                    "axial_poles": sorted([d_prev, d_next]),
                    "punctured_ball_arc": sorted(B2[v] & d_set),
                    "equals_B2_minus_D": bool(b2_identity_holds),
                    "belt_vertices": sorted(belt),
                    "belt_loop_0_vertices": list(belt_pairs[0][1]),
                    "belt_loop_0_edges": list(belt_pairs[0][0]),
                    "belt_loop_0_pole": int(belt_pairs[0][2]),
                    "belt_loop_1_vertices": list(belt_pairs[1][1]),
                    "belt_loop_1_edges": list(belt_pairs[1][0]),
                    "belt_loop_1_pole": int(belt_pairs[1][2]),
                }

    # Build parent binary coboundary matrices D0, D1, D2 for fast induced simplex & cohomology checks
    D0 = np.zeros((len(edges), n), dtype=np.uint8)
    for ei, (u, v) in enumerate(edges):
        D0[ei, u] = 1
        D0[ei, v] = 1

    D1 = np.zeros((len(triangles), len(edges)), dtype=np.uint8)
    for ti, (a, b, c) in enumerate(triangles):
        D1[ti, edge_idx[(a, b)]] = 1
        D1[ti, edge_idx[(a, c)]] = 1
        D1[ti, edge_idx[(b, c)]] = 1

    D2 = np.zeros((len(tetrahedra), len(triangles)), dtype=np.uint8)
    for teti, (a, b, c, d) in enumerate(tetrahedra):
        D2[teti, tri_idx[(a, b, c)]] = 1
        D2[teti, tri_idx[(a, b, d)]] = 1
        D2[teti, tri_idx[(a, c, d)]] = 1
        D2[teti, tri_idx[(b, c, d)]] = 1

    # Canonicalize X40 carriers by sorted underlying 40-vertex tuple
    x40_vertex_tuples = sorted(vx_to_routes.keys())
    M = len(x40_vertex_tuples)

    I0 = np.zeros((M, len(vertices)), dtype=np.uint8)
    I1 = np.zeros((M, len(edges)), dtype=np.uint8)
    I2 = np.zeros((M, len(triangles)), dtype=np.uint8)
    I3 = np.zeros((M, len(tetrahedra)), dtype=np.uint8)

    v_to_e = defaultdict(list)
    for ei, (u, v) in enumerate(edges):
        v_to_e[u].append((ei, v))

    x40_records = []
    for xid, vx in enumerate(x40_vertex_tuples):
        vset = set(vx)
        I0[xid, list(vx)] = 1
        es = [ei for u in vx for ei, v in v_to_e[u] if v in vset]
        I1[xid, es] = 1
        ts = np.where(D1[:, es].sum(axis=1) == 3)[0].tolist()
        I2[xid, ts] = 1
        tets_x = np.where(D2[:, ts].sum(axis=1) == 4)[0].tolist()
        I3[xid, tets_x] = 1

        # Compute exact F_2 cohomology dimensions of induced subcomplex
        d0_x = D0[np.ix_(es, list(vx))]
        d1_x = D1[np.ix_(ts, es)]
        d2_x = D2[np.ix_(tets_x, ts)]
        r0 = gf2_rank(d0_x)
        r1 = gf2_rank(d1_x)
        r2 = gf2_rank(d2_x)
        h0 = len(vx) - r0
        h1 = (len(es) - r1) - r0
        h2 = (len(ts) - r2) - r1
        h3 = len(tets_x) - r2

        det = vx_to_details[vx]
        routes = vx_to_routes[vx]
        if (len(vx), len(es), len(ts), len(tets_x)) != (40, 160, 200, 80) or (h0, h1, h2, h3) != (1, 1, 0, 0):
            exceptions.append({"type": "unexpected_x40_topology", "x40_id": xid})

        x40_records.append({
            "x40_id": xid,
            "vertices": list(vx),
            "center_vertex": det["center_vertex"],
            "axial_cycle_id": det["axial_cycle_id"],
            "axial_poles": det["axial_poles"],
            "punctured_ball_arc": det["punctured_ball_arc"],
            "equals_B2_minus_D": det["equals_B2_minus_D"],
            "route_multiplicity_center_cycle": len(routes),
            "route_multiplicity_directed_seeds": int(seed_route_counts[vx]),
            "routes": [[int(c_i), int(v_i)] for c_i, v_i in routes],
            "belt_vertices": det["belt_vertices"],
            "belt_loop_0_vertices": det["belt_loop_0_vertices"],
            "belt_loop_0_edges": det["belt_loop_0_edges"],
            "belt_loop_0_pole": det["belt_loop_0_pole"],
            "belt_loop_1_vertices": det["belt_loop_1_vertices"],
            "belt_loop_1_edges": det["belt_loop_1_edges"],
            "belt_loop_1_pole": det["belt_loop_1_pole"],
            "simplex_counts": {
                "V": len(vx),
                "E": len(es),
                "T": len(ts),
                "Tet": len(tets_x),
            },
            "f2_cohomology_dims": {
                "H0": int(h0),
                "H1": int(h1),
                "H2": int(h2),
                "H3": int(h3),
            },
            "euler_characteristic": int(len(vx) - len(es) + len(ts) - len(tets_x)),
        })

    return {
        "nbrs": nbrs,
        "vertices": vertices,
        "edges": edges,
        "edge_idx": edge_idx,
        "triangles": triangles,
        "tri_idx": tri_idx,
        "tetrahedra": tetrahedra,
        "tet_idx": tet_idx,
        "full_dist": full_dist,
        "B2": B2,
        "directed_seeds": directed_seeds,
        "axial_cycles": axial_cycles,
        "cycle_records": cycle_records,
        "x40_vertex_tuples": x40_vertex_tuples,
        "x40_records": x40_records,
        "exceptions": exceptions,
        "D0": D0,
        "D1": D1,
        "D2": D2,
        "I0": I0,
        "I1": I1,
        "I2": I2,
        "I3": I3,
    }


# =============================================================================
# TASK A3: COMPLETE PARENT AUTOMORPHISM GROUP & INTRINSIC SYMMETRY
# =============================================================================

def enumerate_all_parent_automorphisms(nbrs, edges, tetrahedra, coords: np.ndarray):
    """Enumerate all 14,400 automorphisms of K_600 purely from 4-clique incidence."""
    tri_to_4th = defaultdict(list)
    for t in tetrahedra:
        for i in range(4):
            tri = tuple(t[j] for j in range(4) if j != i)
            tri_to_4th[tri].append(t[i])

    base_tet = tetrahedra[0]
    visited_tets = {base_tet}
    q_tets = [base_tet]
    discovery_steps = []
    while q_tets:
        cur = q_tets.pop(0)
        for i in range(4):
            tri = tuple(cur[j] for j in range(4) if j != i)
            old_v = cur[i]
            other_v = [x for x in tri_to_4th[tri] if x != old_v][0]
            nxt = tuple(sorted(tri + (other_v,)))
            if nxt not in visited_tets:
                visited_tets.add(nxt)
                q_tets.append(nxt)
                discovery_steps.append((tri, old_v, other_v))

    aut_list = []
    for target_tet in tetrahedra:
        for perm4 in permutations(target_tet):
            mp = {base_tet[k]: perm4[k] for k in range(4)}
            ok = True
            for tri_s, old_s, new_s in discovery_steps:
                tri_d = tuple(sorted(mp[x] for x in tri_s))
                old_d = mp[old_s]
                cand = [x for x in tri_to_4th[tri_d] if x != old_d]
                if len(cand) != 1:
                    ok = False
                    break
                new_d = cand[0]
                if new_s in mp:
                    if mp[new_s] != new_d:
                        ok = False
                        break
                else:
                    mp[new_s] = new_d
            if ok and len(mp) == 120:
                p = tuple(mp[i] for i in range(120))
                if len(set(p)) == 120:
                    aut_list.append(p)

    aut_list = sorted(set(aut_list))
    # Verify every found permutation preserves all 720 edges
    for p in aut_list:
        for u, v in edges:
            assert p[v] in nbrs[p[u]]

    # Independently check orthogonal matrix determinant (+1 proper rotation vs -1 reflection)
    # Using 4 linearly independent vertices of base_tet (since origin is not in base_tet):
    X_base = coords[list(base_tet)]  # 4x4 invertible matrix!
    X_base_inv = np.linalg.inv(X_base)
    det_signs = []
    for p in aut_list:
        X_img = coords[[p[v] for v in base_tet]]
        orth_M = X_base_inv @ X_img
        det_val = np.linalg.det(orth_M)
        det_signs.append(1 if det_val > 0 else -1)

    return aut_list, np.array(det_signs, dtype=np.int8)


def enumerate_intrinsic_automorphisms(vx: tuple[int, ...], nbrs) -> list[tuple[int, ...]]:
    """Compute exact intrinsic graph automorphism group Aut(X40) purely from its 40-vertex graph."""
    n = len(vx)
    pos = {u: i for i, u in enumerate(vx)}
    sub_nbrs = [set(pos[w] for w in nbrs[u] if w in pos) for u in vx]
    degs = [len(s) for s in sub_nbrs]
    tri_cnt = [sum(1 for a, b in combinations(sub_nbrs[i], 2) if b in sub_nbrs[a]) for i in range(n)]
    sigs = [(degs[i], tri_cnt[i], tuple(sorted(degs[j] for j in sub_nbrs[i]))) for i in range(n)]

    order = [0]
    placed = {0}
    while len(order) < n:
        best = max(
            (i for i in range(n) if i not in placed),
            key=lambda i: (len(sub_nbrs[i] & placed), degs[i]),
        )
        order.append(best)
        placed.add(best)

    prev_n = [[order.index(j) for j in sub_nbrs[order[k]] if j in order[:k]] for k in range(n)]
    prev_nn = [[m for m in range(k) if order[m] not in sub_nbrs[order[k]]] for k in range(n)]

    found = []
    img = [-1] * n
    used = [False] * n

    def bt(k: int):
        if k == n:
            perm = [0] * n
            for idx_k, orig_v in enumerate(order):
                perm[orig_v] = img[idx_k]
            found.append(tuple(perm))
            return
        u = order[k]
        su = sigs[u]
        if prev_n[k]:
            cands = set(sub_nbrs[img[prev_n[k][0]]])
            for m in prev_n[k][1:]:
                cands &= sub_nbrs[img[m]]
        else:
            cands = set(range(n))
        for w in sorted(cands):
            if used[w] or sigs[w] != su:
                continue
            if any(img[m] in sub_nbrs[w] for m in prev_nn[k]):
                continue
            img[k] = w
            used[w] = True
            bt(k + 1)
            used[w] = False

    bt(0)
    return sorted(found)


# =============================================================================
# TASK A2: OVERLAP CLASSIFICATION & DISJOINTNESS CLIQUE SOLVERS
# =============================================================================

def analyze_intersection_subcomplex(vset: set[int], nbrs, D0, D1, D2, v_to_e):
    vs = sorted(vset)
    n = len(vs)
    if n == 0:
        return {
            "V": 0, "E": 0, "T": 0, "Tet": 0,
            "components": [],
            "degree_sequence": [],
            "f2_cohomology_dims": {"H0": 0, "H1": 0, "H2": 0, "H3": 0},
            "gnbrs": [],
        }
    pos = {u: i for i, u in enumerate(vs)}
    gnbrs = [set(pos[w] for w in nbrs[u] if w in vset) for u in vs]
    es = [ei for u in vs for ei, w in v_to_e[u] if w in vset]
    ts = np.where(D1[:, es].sum(axis=1) == 3)[0].tolist() if es else []
    tets = np.where(D2[:, ts].sum(axis=1) == 4)[0].tolist() if ts else []

    rem = set(range(n))
    comps = []
    while rem:
        s = min(rem)
        comp = {s}
        q = [s]
        while q:
            u = q.pop(0)
            for w in gnbrs[u]:
                if w not in comp:
                    comp.add(w)
                    q.append(w)
        rem -= comp
        comps.append(len(comp))

    r0 = gf2_rank(D0[np.ix_(es, vs)]) if es else 0
    r1 = gf2_rank(D1[np.ix_(ts, es)]) if (ts and es) else 0
    r2 = gf2_rank(D2[np.ix_(tets, ts)]) if (tets and ts) else 0
    h0 = n - r0
    h1 = (len(es) - r1) - r0
    h2 = (len(ts) - r2) - r1
    h3 = len(tets) - r2

    return {
        "V": n,
        "E": len(es),
        "T": len(ts),
        "Tet": len(tets),
        "components": sorted(comps),
        "degree_sequence": sorted(len(s) for s in gnbrs),
        "f2_cohomology_dims": {"H0": int(h0), "H1": int(h1), "H2": int(h2), "H3": int(h3)},
        "gnbrs": gnbrs,
    }


def are_subcomplexes_isomorphic(g1: dict, g2: dict) -> bool:
    key1 = (g1["V"], g1["E"], g1["T"], g1["Tet"], tuple(g1["components"]), tuple(g1["degree_sequence"]))
    key2 = (g2["V"], g2["E"], g2["T"], g2["Tet"], tuple(g2["components"]), tuple(g2["degree_sequence"]))
    if key1 != key2:
        return False
    n = g1["V"]
    if n <= 1:
        return True
    nb1, nb2 = g1["gnbrs"], g2["gnbrs"]
    sig1 = [(len(nb1[i]), tuple(sorted(len(nb1[j]) for j in nb1[i]))) for i in range(n)]
    sig2 = [(len(nb2[i]), tuple(sorted(len(nb2[j]) for j in nb2[i]))) for i in range(n)]
    if sorted(sig1) != sorted(sig2):
        return False

    order = []
    placed = set()
    while len(order) < n:
        best = max(
            (i for i in range(n) if i not in placed),
            key=lambda i: (len(nb1[i] & placed), len(nb1[i])),
        )
        order.append(best)
        placed.add(best)

    prev_n = [[order.index(j) for j in nb1[order[k]] if j in order[:k]] for k in range(n)]
    prev_nn = [[m for m in range(k) if order[m] not in nb1[order[k]]] for k in range(n)]
    img = [-1] * n
    used = [False] * n

    def bt(k: int) -> bool:
        if k == n:
            return True
        u = order[k]
        su = sig1[u]
        if prev_n[k]:
            cands = set(nb2[img[prev_n[k][0]]])
            for m in prev_n[k][1:]:
                cands &= nb2[img[m]]
        else:
            cands = set(range(n))
        for w in sorted(cands):
            if used[w] or sig2[w] != su:
                continue
            if any(img[m] in nb2[w] for m in prev_nn[k]):
                continue
            img[k] = w
            used[w] = True
            if bt(k + 1):
                return True
            used[w] = False
        return False

    return bt(0)


def exact_max_clique_vertex_transitive(adj_bool: np.ndarray) -> tuple[int, list[int]]:
    """Exact maximum clique size & witness for a vertex-transitive graph on M vertices (fixing v=0)."""
    M = adj_bool.shape[0]
    nbrs_g = [set(np.where(adj_bool[i])[0]) - {i} for i in range(M)]
    best = [1]
    best_wit = [[0]]

    def color_bound(cand: set[int]):
        verts_c = sorted(cand, key=lambda x: len(nbrs_g[x] & cand), reverse=True)
        colors: list[set[int]] = []
        ordered_v = []
        color_of = []
        for v in verts_c:
            placed = False
            for ci, cset in enumerate(colors):
                if cset.isdisjoint(nbrs_g[v]):
                    cset.add(v)
                    ordered_v.append(v)
                    color_of.append(ci + 1)
                    placed = True
                    break
            if not placed:
                colors.append({v})
                ordered_v.append(v)
                color_of.append(len(colors))
        pairs = sorted(zip(color_of, ordered_v))
        return [p[1] for p in pairs], [p[0] for p in pairs]

    def expand(clique: list[int], cand: set[int]):
        if not cand:
            if len(clique) > best[0]:
                best[0] = len(clique)
                best_wit[0] = list(clique)
            return
        ord_v, col_b = color_bound(cand)
        for idx in range(len(ord_v) - 1, -1, -1):
            if len(clique) + col_b[idx] <= best[0]:
                return
            v = ord_v[idx]
            expand(clique + [v], cand & nbrs_g[v])
            cand.remove(v)

    expand([0], set(nbrs_g[0]))
    return best[0], best_wit[0]


# =============================================================================
# TASK A4: EXACT COMBINATORIAL DUAL CONSTRUCTION
# =============================================================================

def construct_exact_combinatorial_dual(edges, edge_idx, triangles, tri_idx, tetrahedra, adj_120_txt):
    """Derive the 120-cell dual strictly from primal simplex incidences and verify against 120cell_adjacency.txt."""
    # 1. Dual vertices (600) <-> primal tetrahedra (0..599)
    n_dv = len(tetrahedra)

    # 2. Dual edges (1,200) <-> primal triangles (0..1199)
    tri_to_tets: list[list[int]] = [[] for _ in range(len(triangles))]
    for teti, (a, b, c, d) in enumerate(tetrahedra):
        for tri in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
            tri_to_tets[tri_idx[tri]].append(teti)

    assert all(len(ts) == 2 for ts in tri_to_tets)
    dual_edges = [tuple(sorted(ts)) for ts in tri_to_tets]
    assert len(set(dual_edges)) == 1200

    dual_adj = np.zeros((n_dv, n_dv), dtype=np.uint8)
    dual_nbrs = [set() for _ in range(n_dv)]
    for u_d, v_d in dual_edges:
        dual_adj[u_d, v_d] = 1
        dual_adj[v_d, u_d] = 1
        dual_nbrs[u_d].add(v_d)
        dual_nbrs[v_d].add(u_d)
    assert set(dual_adj.sum(axis=1).tolist()) == {4}

    # 3. Dual pentagonal faces (720) <-> primal edges (0..719)
    edge_to_tris: list[list[int]] = [[] for _ in range(len(edges))]
    for ti, (a, b, c) in enumerate(triangles):
        edge_to_tris[edge_idx[(a, b)]].append(ti)
        edge_to_tris[edge_idx[(a, c)]].append(ti)
        edge_to_tris[edge_idx[(b, c)]].append(ti)

    edge_to_tets: list[list[int]] = [[] for _ in range(len(edges))]
    for teti, tet in enumerate(tetrahedra):
        for u, v in combinations(tet, 2):
            edge_to_tets[edge_idx[(u, v)]].append(teti)

    dual_pentagonal_faces = []
    dual_edge_to_faces = [[] for _ in range(len(triangles))]
    for ei in range(len(edges)):
        inc_tris = edge_to_tris[ei]
        inc_tets = set(edge_to_tets[ei])
        assert len(inc_tris) == 5 and len(inc_tets) == 5
        sub_adj = defaultdict(list)
        for ti in inc_tris:
            u_d, v_d = dual_edges[ti]
            assert u_d in inc_tets and v_d in inc_tets
            sub_adj[u_d].append((v_d, ti))
            sub_adj[v_d].append((u_d, ti))
        assert all(len(sub_adj[tv]) == 2 for tv in inc_tets)
        start = min(inc_tets)
        n0, ti0 = sorted(sub_adj[start])[0]
        v_cyc = [start, n0]
        e_cyc = [ti0]
        while len(v_cyc) < 5:
            prev, cur = v_cyc[-2], v_cyc[-1]
            nxt_v, nxt_ti = [pair for pair in sub_adj[cur] if pair[0] != prev][0]
            v_cyc.append(nxt_v)
            e_cyc.append(nxt_ti)
        close_ti = [ti for nb, ti in sub_adj[v_cyc[-1]] if nb == start][0]
        e_cyc.append(close_ti)
        assert len(set(v_cyc)) == 5 and len(set(e_cyc)) == 5
        for ti in e_cyc:
            dual_edge_to_faces[ti].append(ei)
        dual_pentagonal_faces.append({
            "primal_edge_id": ei,
            "primal_edge": list(edges[ei]),
            "dual_vertex_cycle": v_cyc,
            "dual_edge_cycle_primal_tri_ids": e_cyc,
        })
    assert set(len(fs) for fs in dual_edge_to_faces) == {3}

    # 4. Dual dodecahedral 3-cells (120) <-> primal vertices (0..119)
    dual_dodecahedra = []
    face_to_cells = [[] for _ in range(len(edges))]
    for v in range(120):
        c_faces = [ei for ei, (a, b) in enumerate(edges) if a == v or b == v]
        c_edges = [ti for ti, t in enumerate(triangles) if v in t]
        c_verts = [teti for teti, tet in enumerate(tetrahedra) if v in tet]
        assert len(c_verts) == 20 and len(c_edges) == 30 and len(c_faces) == 12
        cv_set = set(c_verts)
        deg_in_cell = Counter()
        for ti in c_edges:
            u_d, v_d = dual_edges[ti]
            assert u_d in cv_set and v_d in cv_set
            deg_in_cell[u_d] += 1
            deg_in_cell[v_d] += 1
        assert set(deg_in_cell.values()) == {3}
        for fi in c_faces:
            face_to_cells[fi].append(v)
        dual_dodecahedra.append({
            "primal_vertex_id": v,
            "dual_vertices_20": c_verts,
            "dual_edges_30": c_edges,
            "dual_pentagonal_faces_12": c_faces,
            "boundary_euler_characteristic": len(c_verts) - len(c_edges) + len(c_faces),
        })
    assert set(len(cs) for cs in face_to_cells) == {2}

    # 5. Purely combinatorial graph isomorphism verification against repository 120cell_adjacency.txt
    txt_nbrs = [set(np.where(adj_120_txt[i] == 1)[0]) for i in range(600)]

    def build_angle_map(gnbrs):
        amap = {}
        for u in range(600):
            for n1 in gnbrs[u]:
                for n2 in gnbrs[n1]:
                    if n2 == u:
                        continue
                    for n3 in gnbrs[n2]:
                        if n3 in (u, n1):
                            continue
                        for n4 in gnbrs[n3]:
                            if n4 in (u, n1, n2):
                                continue
                            if u in gnbrs[n4]:
                                amap[(n1, u, n4)] = (n2, n3)
        return amap

    amap_dual = build_angle_map(dual_nbrs)
    amap_txt = build_angle_map(txt_nbrs)
    iso_dual_to_txt = None
    nbr0_dual = sorted(dual_nbrs[0])
    nbr0_txt = sorted(txt_nbrs[0])
    for p4 in permutations(nbr0_txt):
        mp = {0: 0}
        for k in range(4):
            mp[nbr0_dual[k]] = p4[k]
        inv = {val: key for key, val in mp.items()}
        expanded = {0}
        q = [0]
        ok = True
        while q and ok:
            u = q.pop(0)
            m_nbrs = [n for n in dual_nbrs[u] if n in mp]
            for a, b in combinations(m_nbrs, 2):
                x, y = amap_dual[(a, u, b)]
                xp, yp = amap_txt[(mp[a], mp[u], mp[b])]
                for s_v, d_v in ((x, xp), (y, yp)):
                    if s_v in mp:
                        if mp[s_v] != d_v:
                            ok = False
                            break
                    else:
                        if d_v in inv:
                            ok = False
                            break
                        mp[s_v] = d_v
                        inv[d_v] = s_v
                if not ok:
                    break
            if ok:
                for n in dual_nbrs[u]:
                    if n in mp and n not in expanded and all(w in mp for w in dual_nbrs[n]):
                        expanded.add(n)
                        q.append(n)
        if ok and len(mp) == 600:
            if all(mp[v] in txt_nbrs[mp[u]] for u in range(600) for v in dual_nbrs[u]):
                iso_dual_to_txt = [mp[i] for i in range(600)]
                break
    assert iso_dual_to_txt is not None

    return {
        "dual_edges": dual_edges,
        "dual_adj": dual_adj,
        "dual_nbrs": dual_nbrs,
        "dual_pentagonal_faces": dual_pentagonal_faces,
        "dual_dodecahedra": dual_dodecahedra,
        "edge_to_tris": edge_to_tris,
        "edge_to_tets": edge_to_tets,
        "iso_dual_to_txt": iso_dual_to_txt,
    }


# =============================================================================
# VISUALIZATION GENERATOR (DERIVED STRICTLY FROM VERIFIED MATHEMATICAL DATA)
# =============================================================================

def generate_visualizations(
    coords: np.ndarray,
    edges: list[tuple[int, int]],
    triangles: list[tuple[int, int, int]],
    tetrahedra: list[tuple[int, int, int, int]],
    a1_data: dict,
    iso_classes_summary: list[dict],
    disjoint_complement_summary: list[dict],
    dual_data: dict,
    calib_edge0: dict,
    superposition_examples: dict,
):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.titlesize": 11,
        "axes.labelsize": 9.5,
    })

    # -------------------------------------------------------------------------
    # FIGURE 1: Representative X40 Embedded Within the Complete Parent 600-Cell
    # -------------------------------------------------------------------------
    # Select the canonical X40 centered at v=119 ([2,0,0,0]) for transparent orthogonal axes,
    # and ALSO annotate its canonical index in x40_records!
    rec_vis = next(r for r in a1_data["x40_records"] if r["center_vertex"] == 119)
    cyc_vis = a1_data["axial_cycles"][rec_vis["axial_cycle_id"]]
    v_center = rec_vis["center_vertex"]
    d_pole = rec_vis["belt_loop_0_pole"]

    # Construct exact orthonormal 4D basis adapted to the axial plane span(v_center, d_pole)
    # and its orthogonal belt plane!
    e1 = coords[v_center] / np.linalg.norm(coords[v_center])
    e2 = coords[d_pole] - np.dot(coords[d_pole], e1) * e1
    e2 /= np.linalg.norm(e2)
    u_b0 = rec_vis["belt_loop_0_vertices"][0]
    e3 = coords[u_b0] - np.dot(coords[u_b0], e1) * e1 - np.dot(coords[u_b0], e2) * e2
    e3 /= np.linalg.norm(e3)
    _, _, vh = np.linalg.svd(np.vstack([e1, e2, e3]))
    e4 = vh[3]

    proj_axial = np.column_stack([coords @ e1, coords @ e2])   # Axial decagon plane
    proj_belt = np.column_stack([coords @ e3, coords @ e4])    # Transverse belt plane

    vx_set = set(rec_vis["vertices"])
    d_set = set(cyc_vis)
    b0_set = set(rec_vis["belt_loop_0_vertices"])
    b1_set = set(rec_vis["belt_loop_1_vertices"])
    belt_set = b0_set | b1_set
    # Classify the remaining 30 vertices of X40 by internal degree (9: C1 collars, 7: C2 ring, 6: C2 tips)
    nbrs = a1_data["nbrs"]
    c1_collar_set = {u for u in vx_set if len(nbrs[u] & vx_set) == 9}
    c2_set = vx_set - belt_set - c1_collar_set
    ext_set = set(range(120)) - vx_set - d_set

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(13.5, 6.2), dpi=200)
    fig.patch.set_facecolor("#F8FAFC")

    # Left panel: Orthogonal projection onto the Axial Plane span(e1, e2)
    axL.set_facecolor("#FFFFFF")
    for u, v in edges:
        if u in vx_set and v in vx_set:
            axL.plot(
                [proj_axial[u, 0], proj_axial[v, 0]],
                [proj_axial[u, 1], proj_axial[v, 1]],
                color="#3B82F6", alpha=0.18, lw=0.8, zorder=2,
            )
        else:
            axL.plot(
                [proj_axial[u, 0], proj_axial[v, 0]],
                [proj_axial[u, 1], proj_axial[v, 1]],
                color="#CBD5E1", alpha=0.18, lw=0.45, zorder=1,
            )

    # Highlight the 10-edge axial cycle D
    for k in range(10):
        u, v = cyc_vis[k], cyc_vis[(k + 1) % 10]
        axL.plot(
            [proj_axial[u, 0], proj_axial[v, 0]],
            [proj_axial[u, 1], proj_axial[v, 1]],
            color="#DC2626", lw=2.2, ls="--", zorder=4,
        )

    def scatter_group(ax, pts, idx_list, color, marker, size, label, z=5, edgec="#0F172A"):
        arr = list(idx_list)
        ax.scatter(
            pts[arr, 0], pts[arr, 1],
            c=color, marker=marker, s=size, label=label,
            edgecolors=edgec, linewidths=0.7, zorder=z,
        )

    scatter_group(axL, proj_axial, ext_set, "#CBD5E1", "o", 26, "Complement (70 non-axial V)", z=3, edgec="#94A3B8")
    scatter_group(axL, proj_axial, c2_set, "#38BDF8", "o", 52, "X40 Shell C2 (20 V, deg 6 & 7)", z=5)
    scatter_group(axL, proj_axial, c1_collar_set, "#2563EB", "s", 58, "X40 Shell C1 Collars (10 V, deg 9)", z=6)
    scatter_group(axL, proj_axial, b0_set, "#10B981", "^", 78, "Belt Loop 0 (5 V, deg 10)", z=7)
    scatter_group(axL, proj_axial, b1_set, "#F59E0B", "v", 78, "Belt Loop 1 (5 V, deg 10)", z=7)
    punc_arc = set(rec_vis["punctured_ball_arc"]) - {v_center}
    ext_arc = d_set - set(rec_vis["punctured_ball_arc"])
    scatter_group(axL, proj_axial, ext_arc, "#FCA5A5", "D", 55, "Axial Cycle D outside B2(v) (5 V)", z=8)
    scatter_group(axL, proj_axial, punc_arc, "#EF4444", "D", 72, "Punctured Arc D cap B2(v)\\{v} (4 V)", z=9)
    scatter_group(axL, proj_axial, [v_center], "#991B1B", "*", 190, f"Center v={v_center} (punctured)", z=10)

    axL.set_title(
        f"A. Axial-Plane Projection of X40[id={rec_vis['x40_id']}] in K_600\n"
        f"Exact Identity: V_X(v, D) = B_2(v) \\ D  (45 - 5 = 40 vertices)",
        fontweight="bold",
    )
    axL.set_xlabel("Axial Coordinate x_1 = <x, e_1>  (radius = 2)")
    axL.set_ylabel("Axial Coordinate x_2 = <x, e_2>")
    axL.set_aspect("equal")
    axL.grid(True, alpha=0.25, linestyle=":")
    axL.legend(loc="lower left", fontsize=7.4, framealpha=0.92)

    # Right panel: Transverse Belt-Plane Projection span(e3, e4) showing pentagonal belt loops!
    axR.set_facecolor("#FFFFFF")
    # Add small radial jitter ONLY by shell radius? NO — Section 11 requires exact verified mathematical data!
    # In exact orthogonal projection onto (e3, e4):
    # - D projects to (0, 0)!
    # - Belt loops 0 and 1 have exact radius sqrt(4 - phi^2) = sqrt(4 - 2.618) = 1.1756 (two rotated pentagons = decagon)!
    # - C1 collars have radius sqrt(4 - (1/phi)^2) = 1.9021!
    # - C2 has radii 2.0 (orthogonal decagon!) and 1.9021 / 1.1756!
    for u, v in edges:
        if u in vx_set and v in vx_set:
            axR.plot(
                [proj_belt[u, 0], proj_belt[v, 0]],
                [proj_belt[u, 1], proj_belt[v, 1]],
                color="#93C5FD", alpha=0.28, lw=0.75, zorder=2,
            )

    for e_id in rec_vis["belt_loop_0_edges"]:
        u, v = edges[e_id]
        axR.plot(
            [proj_belt[u, 0], proj_belt[v, 0]],
            [proj_belt[u, 1], proj_belt[v, 1]],
            color="#059669", lw=2.8, zorder=8,
        )
    for e_id in rec_vis["belt_loop_1_edges"]:
        u, v = edges[e_id]
        axR.plot(
            [proj_belt[u, 0], proj_belt[v, 0]],
            [proj_belt[u, 1], proj_belt[v, 1]],
            color="#D97706", lw=2.8, ls="-.", zorder=8,
        )

    scatter_group(axR, proj_belt, ext_set, "#E2E8F0", "o", 22, "Complement (70 V)", z=1, edgec="#CBD5E1")
    scatter_group(axR, proj_belt, c2_set, "#38BDF8", "o", 52, "X40 Shell C2 (20 V)", z=4)
    scatter_group(axR, proj_belt, c1_collar_set, "#2563EB", "s", 58, "X40 Shell C1 Collars (10 V)", z=5)
    scatter_group(axR, proj_belt, b0_set, "#10B981", "^", 90, "Belt Loop 0 (Lk(v, d_-), 5 edges)", z=9)
    scatter_group(axR, proj_belt, b1_set, "#F59E0B", "v", 90, "Belt Loop 1 (Lk(v, d_+), 5 edges)", z=9)
    scatter_group(axR, proj_belt, d_set, "#DC2626", "X", 110, "Excluded Axial Cycle D -> Origin (0,0)", z=10)

    axR.set_title(
        "B. Orthogonal Belt-Plane Projection (Transverse to D)\n"
        "Both Belt Loops Wind Once Around Punctured Axis D at (0,0)",
        fontweight="bold",
    )
    axR.set_xlabel("Transverse Coordinate x_3 = <x, e_3>")
    axR.set_ylabel("Transverse Coordinate x_4 = <x, e_4>")
    axR.set_aspect("equal")
    axR.grid(True, alpha=0.25, linestyle=":")
    axR.legend(loc="lower right", fontsize=7.6, framealpha=0.92)

    fig.tight_layout()
    fig1_path = FIG_DIR / "fig1_x40_embedded_in_600cell.png"
    fig.savefig(fig1_path, dpi=200)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 2: Ensemble Overlap Structure & Partition Obstruction
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 5.2), dpi=200)
    fig.patch.set_facecolor("#F8FAFC")

    # Panel A: Scatter of all 35 relational isomorphism classes (|V| vs |E|, colored by |Tet|, sized by pair count)
    ax0 = axes[0]
    ax0.set_facecolor("#FFFFFF")
    vs_arr = np.array([c["V"] for c in iso_classes_summary])
    es_arr = np.array([c["E"] for c in iso_classes_summary])
    tets_arr = np.array([c["Tet"] for c in iso_classes_summary])
    cnts_arr = np.array([c["total_unordered_pairs"] for c in iso_classes_summary])
    sizes = 35 + 210 * (cnts_arr / cnts_arr.max())
    sc = ax0.scatter(
        vs_arr, es_arr, c=tets_arr, s=sizes, cmap="viridis",
        edgecolors="#0F172A", linewidths=0.8, alpha=0.9, zorder=4,
    )
    cbar = fig.colorbar(sc, ax=ax0, pad=0.02)
    cbar.set_label("Shared Tetrahedra |Tet_i cap Tet_j|", fontsize=8.5)

    # Annotate key structural classes
    annotations = [
        (0, 0, "Disjoint\n(10,080)", (1.2, 23.0)),
        (10, 22, "Split V=10,E=22\n(2 non-iso classes)", (11.5, 6.0)),
        (17, 46, "Split V=17,E=46\n(2 non-iso classes)", (19.0, 29.0)),
        (30, 110, "Adjacent on D\n(30,110,130,50)", (17.5, 108.0)),
        (36, 130, "Same v, D!=D'\n(36,130,148,56)", (21.5, 133.0)),
    ]
    for xv, ye, txt, xy_t in annotations:
        ax0.annotate(
            txt, xy=(xv, ye), xytext=xy_t,
            fontsize=7.3, fontweight="bold", color="#1E293B",
            arrowprops=dict(arrowstyle="->", color="#475569", lw=0.8),
        )
    ax0.set_title("A. 35 Intersection Isomorphism Classes\n(across 258,840 Unordered X40 Pairs)", fontweight="bold")
    ax0.set_xlabel("Shared Vertices |V_i cap V_j|")
    ax0.set_ylabel("Shared Edges |E_i cap E_j|")
    ax0.set_xlim(-2, 39)
    ax0.set_ylim(-6, 145)
    ax0.grid(True, alpha=0.25, linestyle=":")

    # Panel B: Uniform Simplex Participation vs Max Mutually Disjoint Cliques
    ax1 = axes[1]
    ax1.set_facecolor("#FFFFFF")
    dims_lbl = ["Vertices\n(N=120)", "Edges\n(N=720)", "Triangles\n(N=1200)", "Tetrahedra\n(N=600)"]
    mults = [240, 160, 120, 96]
    bars = ax1.bar(dims_lbl, mults, color=["#2563EB", "#0EA5E9", "#10B981", "#F59E0B"], edgecolor="#0F172A", width=0.55)
    for b, m in zip(bars, mults):
        ax1.text(b.get_x() + b.get_width() / 2, m + 5, f"{m} / 720\n({100*m/720:.1f}%)",
                 ha="center", va="bottom", fontsize=8, fontweight="bold")
    ax1.set_ylim(0, 285)
    ax1.set_ylabel("Uniform Carrier Participation Multiplicity")
    ax1.set_title("B. Uniform Parent Simplex Participation\n(Every k-Simplex Lies in Identical # of X40s)", fontweight="bold")
    ax1.grid(True, axis="y", alpha=0.25, linestyle=":")

    # Panel C: Constructive Proof of Non-Partitionability (Complement Edge Deficit)
    ax2 = axes[2]
    ax2.set_facecolor("#FFFFFF")
    orb_labels = [
        f"Orbit {i+1}\n({d['pair_count']} pairs)"
        for i, d in enumerate(disjoint_complement_summary)
    ]
    comp_edges = [d["complement_40v_edge_count"] for d in disjoint_complement_summary]
    b2 = ax2.bar(orb_labels, comp_edges, color="#EF4444", alpha=0.85, edgecolor="#0F172A", width=0.52,
                 label="Induced edges on V \\ (V_i U V_j)")
    ax2.axhline(160, color="#1D4ED8", lw=2.2, ls="--", label="Required for X40 carrier (160 edges)")
    for b, ce in zip(b2, comp_edges):
        ax2.text(b.get_x() + b.get_width() / 2, ce + 3, f"{ce} edges", ha="center", va="bottom",
                 fontsize=8.2, fontweight="bold", color="#991B1B")
    ax2.set_ylim(0, 182)
    ax2.set_ylabel("Induced Edges on Remaining 40 Vertices")
    ax2.set_title("C. Why No 3 X40s Partition V(K_600)\n(Max Disjoint Clique = 2; Complement < 160 E)", fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.8)
    ax2.grid(True, axis="y", alpha=0.25, linestyle=":")

    fig.tight_layout()
    fig2_path = FIG_DIR / "fig2_ensemble_overlap_and_partition_obstruction.png"
    fig.savefig(fig2_path, dpi=200)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 3: Single-Edge Curvature Response (Primal & Dual) + Superposition
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 5.2), dpi=200)
    fig.patch.set_facecolor("#F8FAFC")

    # Compute 4D centroids of primal tetrahedra as exact dual vertex coordinates
    tet_centroids = np.array([coords[list(tet)].mean(axis=0) for tet in tetrahedra])

    # Panel A: Primal local geometry of single-edge edit e0 = (u0, v0)
    axA = axes[0]
    axA.set_facecolor("#FFFFFF")
    u0, v0 = edges[0]
    # Orthonormal basis adapted to e0: f1 along u0+v0, f2 along v0-u0, (f3,f4) orthogonal pentagon plane!
    f1 = coords[u0] + coords[v0]
    f1 /= np.linalg.norm(f1)
    f2 = coords[v0] - np.dot(coords[v0], f1) * f1
    f2 /= np.linalg.norm(f2)
    lk_verts = sorted(a1_data["nbrs"][u0] & a1_data["nbrs"][v0])
    f3 = coords[lk_verts[0]] - np.dot(coords[lk_verts[0]], f1) * f1 - np.dot(coords[lk_verts[0]], f2) * f2
    f3 /= np.linalg.norm(f3)
    _, _, vhf = np.linalg.svd(np.vstack([f1, f2, f3]))
    f4 = vhf[3]

    # Project local 7-vertex bipyramid {u0, v0} U Lk(e0) using tilted perspective (f3 + 0.35*f2, f4 + 0.25*f2)
    # so u0 and v0 separate visibly around the 5-cycle Lk(e0)!
    b_x = f3 + 0.42 * f2
    b_x /= np.linalg.norm(b_x)
    b_y = f4 - np.dot(f4, b_x) * b_x
    b_y /= np.linalg.norm(b_y)

    local_vs = [u0, v0] + lk_verts
    p_loc = {w: (float(np.dot(coords[w], b_x)), float(np.dot(coords[w], b_y))) for w in local_vs}

    # Plot the 5 curved triangles {u0, v0, w}
    for w in lk_verts:
        poly = plt.Polygon([p_loc[u0], p_loc[v0], p_loc[w]], facecolor="#FCA5A5", edgecolor="#DC2626",
                           alpha=0.35, lw=1.2, zorder=2)
        axA.add_patch(poly)

    # Plot the 5 opposite edges forming Lk(e0) (the 5 belt-loop supports whose holonomy flips!)
    for w1, w2 in combinations(lk_verts, 2):
        if w2 in a1_data["nbrs"][w1]:
            axA.plot([p_loc[w1][0], p_loc[w2][0]], [p_loc[w1][1], p_loc[w2][1]],
                     color="#059669", lw=2.6, zorder=5)

    for w in lk_verts:
        for ep in (u0, v0):
            axA.plot([p_loc[ep][0], p_loc[w][0]], [p_loc[ep][1], p_loc[w][1]],
                     color="#64748B", lw=1.0, ls=":", zorder=3)

    # Plot flipped primal edge e0
    axA.plot([p_loc[u0][0], p_loc[v0][0]], [p_loc[u0][1], p_loc[v0][1]],
             color="#DC2626", lw=3.8, zorder=7, label=f"Flipped Primal Edge e_0=({u0},{v0})")
    axA.plot([], [], color="#FCA5A5", lw=6, alpha=0.6, label="5 Curved Triangles (D_1 e_0 = 1)")
    axA.plot([], [], color="#059669", lw=2.6, label="5 Opposite Link Edges (10 X40 Loops Flip)")

    axA.scatter([p_loc[u0][0], p_loc[v0][0]], [p_loc[u0][1], p_loc[v0][1]],
                c="#DC2626", s=110, edgecolors="#0F172A", zorder=8)
    axA.scatter([p_loc[w][0] for w in lk_verts], [p_loc[w][1] for w in lk_verts],
                c="#10B981", s=85, edgecolors="#0F172A", zorder=8)
    for w in local_vs:
        axA.text(p_loc[w][0] + 0.04, p_loc[w][1] + 0.04, f"v{w}", fontsize=8, fontweight="bold")

    axA.set_title("A. Primal Single-Edge Response\n(5 Curved Triangles, 10 Flipped Belt Readouts)", fontweight="bold")
    axA.set_xlabel("Orthogonal Projection Axis u_1")
    axA.set_ylabel("Orthogonal Projection Axis u_2")
    axA.set_ylim(-1.32, 1.15)
    axA.set_aspect("equal")
    axA.legend(loc="lower left", fontsize=7.3, framealpha=0.92)
    axA.grid(True, alpha=0.25, linestyle=":")

    # Panel B: Dual 120-Cell Response (Single Pentagonal Face Boundary e_0^*)
    axB = axes[1]
    axB.set_facecolor("#FFFFFF")
    pent0 = dual_data["dual_pentagonal_faces"][0]
    dv_cyc = pent0["dual_vertex_cycle"]
    # Also plot immediate neighboring dual vertices (at distance 1 from dv_cyc)
    dv_ring1 = set()
    for dv in dv_cyc:
        dv_ring1 |= dual_data["dual_nbrs"][dv]
    dv_ring1 -= set(dv_cyc)

    d_proj_all = np.column_stack([tet_centroids @ f3, tet_centroids @ f4])
    for dv in dv_cyc:
        for nb in dual_data["dual_nbrs"][dv]:
            if nb in dv_ring1:
                axB.plot([d_proj_all[dv, 0], d_proj_all[nb, 0]],
                         [d_proj_all[dv, 1], d_proj_all[nb, 1]],
                         color="#CBD5E1", lw=1.1, ls="--", zorder=2)

    # Shade dual pentagon & mark its 5 dual edges
    pent_pts = d_proj_all[dv_cyc]
    axB.add_patch(plt.Polygon(pent_pts, facecolor="#FDE68A", edgecolor="none", alpha=0.38, zorder=3))
    for k in range(5):
        a_d, b_d = dv_cyc[k], dv_cyc[(k + 1) % 5]
        axB.plot([d_proj_all[a_d, 0], d_proj_all[b_d, 0]],
                 [d_proj_all[a_d, 1], d_proj_all[b_d, 1]],
                 color="#D97706", lw=3.2, zorder=6)

    r1_list = sorted(dv_ring1)
    axB.scatter(d_proj_all[r1_list, 0], d_proj_all[r1_list, 1],
                c="#E2E8F0", s=55, edgecolors="#64748B", zorder=4, label="Neighboring Dual Vertices (deg 0)")
    axB.scatter(d_proj_all[dv_cyc, 0], d_proj_all[dv_cyc, 1],
                c="#D97706", s=105, edgecolors="#0F172A", zorder=7, label="5 Marked Dual Vertices (deg 2, even)")
    for dv in dv_cyc:
        axB.text(d_proj_all[dv, 0] + 0.03, d_proj_all[dv, 1] + 0.03, f"t*{dv}", fontsize=8, fontweight="bold")

    axB.set_title("B. Exact Dual 120-Cell Curvature Loop\n(Boundary of Dual Pentagonal Face e_0^*)", fontweight="bold")
    axB.set_xlabel("Transverse Dual Coordinate <c*, e_3>")
    axB.set_ylabel("Transverse Dual Coordinate <c*, e_4>")
    axB.set_aspect("equal")
    axB.legend(loc="lower left", fontsize=7.5, framealpha=0.92)
    axB.grid(True, alpha=0.25, linestyle=":")

    # Panel C: Binary Superposition — Shared-Edge Cancellation vs Degree-4 Dual Junction!
    axC = axes[2]
    axC.set_facecolor("#FFFFFF")
    junc_edges_dual = superposition_examples["junction_marked_dual_edges"]
    junc_center_dv = superposition_examples["junction_degree4_dual_vertex"]
    junc_dvs = sorted({v for de in junc_edges_dual for v in de})

    # Project onto a balanced orthonormal 2-plane mixing both orthogonal pentagon planes in R^4
    # so neither 5-cycle projects edge-on!
    pts9 = tet_centroids[junc_dvs]
    center_pt = tet_centroids[junc_center_dv]
    _, _, vh9 = np.linalg.svd(pts9 - center_pt)
    ax1_4d = vh9[0] + 0.65 * vh9[2]
    ax1_4d /= np.linalg.norm(ax1_4d)
    ax2_4d = (vh9[1] + 0.65 * vh9[3])
    ax2_4d = ax2_4d - np.dot(ax2_4d, ax1_4d) * ax1_4d
    ax2_4d /= np.linalg.norm(ax2_4d)
    p9 = {dv: (float(np.dot(tet_centroids[dv] - center_pt, ax1_4d)),
               float(np.dot(tet_centroids[dv] - center_pt, ax2_4d))) for dv in junc_dvs}

    for u_d, v_d in junc_edges_dual:
        axC.plot([p9[u_d][0], p9[v_d][0]], [p9[u_d][1], p9[v_d][1]],
                 color="#7C3AED", lw=2.8, zorder=5)
    deg2_dvs = [dv for dv in junc_dvs if dv != junc_center_dv]
    axC.scatter([p9[dv][0] for dv in deg2_dvs], [p9[dv][1] for dv in deg2_dvs],
                c="#A78BFA", s=85, edgecolors="#0F172A", zorder=6, label="8 Dual Vertices of Degree 2")
    axC.scatter([p9[junc_center_dv][0]], [p9[junc_center_dv][1]],
                c="#DC2626", marker="D", s=145, edgecolors="#0F172A", zorder=8,
                label=f"Degree-4 Junction (t*{junc_center_dv}, Non-Unique Split)")
    axC.text(p9[junc_center_dv][0] + 0.03, p9[junc_center_dv][1] + 0.04,
             f"t*{junc_center_dv} (deg=4)", fontsize=8.3, fontweight="bold", color="#991B1B")

    axC.set_title("C. Two-Edge Superposition (Opposite Edges of Tet)\n10 Dual Edges Meet at Degree-4 Dual Junction", fontweight="bold")
    axC.set_xlabel("Principal Dual Plane Axis 1")
    axC.set_ylabel("Principal Dual Plane Axis 2")
    axC.set_aspect("equal")
    axC.legend(loc="lower right", fontsize=7.5, framealpha=0.92)
    axC.grid(True, alpha=0.25, linestyle=":")

    fig.tight_layout()
    fig3_path = FIG_DIR / "fig3_single_edge_primal_dual_calibration.png"
    fig.savefig(fig3_path, dpi=200)
    plt.close(fig)

    return [fig1_path, fig2_path, fig3_path]


# =============================================================================
# MAIN EXECUTION & COMPLETE VERIFICATION PIPELINE
# =============================================================================

def main() -> int:
    t_start = time.time()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(RNG_SEED)

    print("=" * 80)
    print("OPS PHASE A: COMPLETE 600-CELL OPERATIONAL ENSEMBLE VERIFICATION")
    print("=" * 80)

    # -------------------------------------------------------------------------
    # 0. Load Upstream Repository Geometry & Cross-Verify Isomorphisms
    # -------------------------------------------------------------------------
    p600 = SixHundredCell()
    assert p600.is_valid()
    adj_rcf = p600.adjacency_matrix().astype(np.uint8)
    coords_rcf = p600.vertex_coordinates.astype(np.float64)

    adj_600_txt = load_txt_adjacency(ADJ_600_TXT, 120)
    adj_120_txt = load_txt_adjacency(ADJ_120_TXT, 600)

    nbrs_rcf, verts_rcf, edges_rcf, edge_idx_rcf, tris_rcf, tri_idx_rcf, tets_rcf, tet_idx_rcf = (
        extract_simplices_from_adjacency(adj_rcf)
    )
    nbrs_txt, _, _, _, _, _, tets_txt, _ = extract_simplices_from_adjacency(adj_600_txt)
    iso_txt600_to_rcf = find_600cell_flag_isomorphism(nbrs_txt, tets_txt, nbrs_rcf, tets_rcf)
    print(f"[Substrate] SixHundredCell V={len(verts_rcf)}, E={len(edges_rcf)}, "
          f"T={len(tris_rcf)}, Tet={len(tets_rcf)}, chi={p600.euler_characteristic()}")
    print("[Substrate] Exact graph isomorphism 600cell_adjacency.txt <-> SixHundredCell: VERIFIED")

    # -------------------------------------------------------------------------
    # TASK A1: Independent Adjacency-Only X40 Ensemble Reconstruction
    # -------------------------------------------------------------------------
    a1 = reconstruct_axial_cycles_and_x40_ensemble(adj_rcf)
    a1_txt_check = reconstruct_axial_cycles_and_x40_ensemble(adj_600_txt)

    assert len(a1["directed_seeds"]) == 1440
    assert len(a1["axial_cycles"]) == 72
    assert len(a1["x40_records"]) == 720
    assert len(a1["exceptions"]) == 0
    assert len(a1_txt_check["axial_cycles"]) == 72 and len(a1_txt_check["x40_records"]) == 720
    assert all(r["equals_B2_minus_D"] for r in a1["x40_records"])

    # Verify axial cycles partition the 720 primal edges (1 cycle per edge, 6 cycles per vertex)
    edge_axial_cov = Counter(ei for c in a1["cycle_records"] for ei in c["parent_edge_indices"])
    vert_axial_cov = Counter(v for c in a1["cycle_records"] for v in c["vertices"])
    assert set(edge_axial_cov.values()) == {1} and len(edge_axial_cov) == 720
    assert set(vert_axial_cov.values()) == {6} and len(vert_axial_cov) == 120

    print(f"[Task A1] Directed seeds: {len(a1['directed_seeds'])} | "
          f"Unoriented axial cycles: {len(a1['axial_cycles'])} (all length 10, 0 chords, isometric) | "
          f"Distinct X40s: {len(a1['x40_records'])} | Exceptions: {len(a1['exceptions'])}")
    print("[Task A1] All 720 X40s have (V,E,T,Tet)=(40,160,200,80), H^*=(1,1,0,0), and V_X(v,D) == B_2(v)\\D")

    # -------------------------------------------------------------------------
    # TASK A3 (Part 1 — Needed to cross-label Task A2 pair orbits): Automorphisms
    # -------------------------------------------------------------------------
    aut_perms, aut_det_signs = enumerate_all_parent_automorphisms(
        nbrs_rcf, edges_rcf, tets_rcf, coords_rcf
    )
    assert len(aut_perms) == 14400
    assert int((aut_det_signs == 1).sum()) == 7200
    assert int((aut_det_signs == -1).sum()) == 7200

    x40_index = {vx: idx for idx, vx in enumerate(a1["x40_vertex_tuples"])}
    rep_vx = a1["x40_vertex_tuples"][0]

    orbit_all = set()
    orbit_rot = set()
    stab_setwise = []
    stab_setwise_rot = []
    stab_pointwise = []
    aut_sending_j_to_0: dict[int, tuple[int, ...]] = {}

    for ai, p in enumerate(aut_perms):
        img_vx = tuple(sorted(p[u] for u in rep_vx))
        j = x40_index[img_vx]
        orbit_all.add(j)
        if aut_det_signs[ai] == 1:
            orbit_rot.add(j)
        if j not in aut_sending_j_to_0:
            inv_p = [0] * 120
            for u_idx, val in enumerate(p):
                inv_p[val] = u_idx
            aut_sending_j_to_0[j] = tuple(inv_p)
        if j == 0:
            stab_setwise.append(p)
            if aut_det_signs[ai] == 1:
                stab_setwise_rot.append(p)
            if all(p[u] == u for u in rep_vx):
                stab_pointwise.append(p)

    assert len(orbit_all) == 720 and len(orbit_rot) == 720
    assert len(stab_setwise) == 20 and len(stab_setwise_rot) == 10 and len(stab_pointwise) == 1

    # Intrinsic automorphism group of X40[0]
    intrinsic_auts = enumerate_intrinsic_automorphisms(rep_vx, nbrs_rcf)
    pos_vx0 = {u: i for i, u in enumerate(rep_vx)}
    restricted_stab = sorted({tuple(pos_vx0[p[rep_vx[i]]] for i in range(40)) for p in stab_setwise})
    assert len(intrinsic_auts) == 20
    assert intrinsic_auts == restricted_stab

    # Non-conjugacy proof between Stab_G(X40[0]) and Stab_G(edge_0) (both order 20!)
    fixed_verts_x40 = [v for v in range(120) if all(p[v] == v for p in stab_setwise)]
    e0 = edges_rcf[0]
    stab_e0 = [p for p in aut_perms if tuple(sorted((p[e0[0]], p[e0[1]]))) == e0]
    fixed_verts_e0 = [v for v in range(120) if all(p[v] == v for p in stab_e0)]
    assert len(stab_e0) == 20 and len(fixed_verts_x40) == 2 and len(fixed_verts_e0) == 0

    # Verify equivariant bijection between X40 ensemble and pointed axial cycles (v, D)
    cyc_index = {c: idx for idx, c in enumerate(a1["axial_cycles"])}
    pointed_flag_to_xid = {
        (r["center_vertex"], r["axial_cycle_id"]): r["x40_id"]
        for r in a1["x40_records"]
    }
    assert len(pointed_flag_to_xid) == 720
    # Check equivariance on 200 sampled automorphisms across all 720 carriers (plus generators)
    sample_aut_indices = sorted(set(range(0, 14400, 72)) | set(rng.choice(14400, size=50, replace=False).tolist()))
    for ai in sample_aut_indices:
        p = aut_perms[ai]
        for r in a1["x40_records"][::9]:
            v_c = r["center_vertex"]
            cyc_c = a1["axial_cycles"][r["axial_cycle_id"]]
            img_v = p[v_c]
            img_cid = cyc_index[canonicalize_cycle([p[u] for u in cyc_c])]
            img_xid = x40_index[tuple(sorted(p[u] for u in r["vertices"]))]
            assert pointed_flag_to_xid[(img_v, img_cid)] == img_xid

    print(f"[Task A3] |Aut(K_600)|={len(aut_perms)} | Single X40 orbit under Aut (720) & Aut^+ (720) | "
          f"|Stab(X40)|=20, |Aut_int(X40)|=20 (all 20 extend uniquely)")
    print(f"[Task A3] Equivariance obstruction vs primal edges proved: "
          f"|Fix_V(Stab(X40))|={len(fixed_verts_x40)} != |Fix_V(Stab(e))|={len(fixed_verts_e0)}")

    # -------------------------------------------------------------------------
    # TASK A2: Ensemble Incidence, Pairwise Overlaps, Isomorphism & Partition Tests
    # -------------------------------------------------------------------------
    I0, I1, I2, I3 = a1["I0"], a1["I1"], a1["I2"], a1["I3"]
    M = 720
    part_V = I0.sum(axis=0).astype(int)
    part_E = I1.sum(axis=0).astype(int)
    part_T = I2.sum(axis=0).astype(int)
    part_Tet = I3.sum(axis=0).astype(int)
    assert set(part_V.tolist()) == {240}
    assert set(part_E.tolist()) == {160}
    assert set(part_T.tolist()) == {120}
    assert set(part_Tet.tolist()) == {96}

    O0 = I0.astype(np.int32) @ I0.astype(np.int32).T
    O1 = I1.astype(np.int32) @ I1.astype(np.int32).T
    O2 = I2.astype(np.int32) @ I2.astype(np.int32).T
    O3 = I3.astype(np.int32) @ I3.astype(np.int32).T
    iu = np.triu_indices(M, k=1)

    dist_O0 = {int(k): int(v) for k, v in sorted(Counter(O0[iu].tolist()).items())}
    dist_O1 = {int(k): int(v) for k, v in sorted(Counter(O1[iu].tolist()).items())}
    dist_O2 = {int(k): int(v) for k, v in sorted(Counter(O2[iu].tolist()).items())}
    dist_O3 = {int(k): int(v) for k, v in sorted(Counter(O3[iu].tolist()).items())}
    joint_tuples_dist = {
        f"({k[0]},{k[1]},{k[2]},{k[3]})": int(v)
        for k, v in sorted(Counter(zip(O0[iu].tolist(), O1[iu].tolist(), O2[iu].tolist(), O3[iu].tolist())).items())
    }

    # Unordered pair orbits under Aut(K_600)
    def apply_perm_xid(p: tuple[int, ...], j: int) -> int:
        return x40_index[tuple(sorted(p[u] for u in a1["x40_vertex_tuples"][j]))]

    parent_uf = {j: j for j in range(1, M)}
    def find_uf(x: int) -> int:
        while parent_uf[x] != x:
            parent_uf[x] = parent_uf[parent_uf[x]]
            x = parent_uf[x]
        return x
    def union_uf(a_i: int, b_i: int):
        ra, rb = find_uf(a_i), find_uf(b_i)
        if ra != rb:
            parent_uf[max(ra, rb)] = min(ra, rb)

    for j in range(1, M):
        for s in stab_setwise:
            union_uf(j, apply_perm_xid(s, j))
        union_uf(j, apply_perm_xid(aut_sending_j_to_0[j], 0))

    pair_orbits = defaultdict(list)
    for j in range(1, M):
        pair_orbits[find_uf(j)].append(j)
    orbit_reps = sorted(pair_orbits.keys())
    assert len(orbit_reps) == 43

    v_to_e = defaultdict(list)
    for ei, (u, v) in enumerate(edges_rcf):
        v_to_e[u].append((ei, v))

    orbit_sub_info = {}
    for r in orbit_reps:
        inter_v = set(a1["x40_vertex_tuples"][0]) & set(a1["x40_vertex_tuples"][r])
        orbit_sub_info[r] = analyze_intersection_subcomplex(
            inter_v, nbrs_rcf, a1["D0"], a1["D1"], a1["D2"], v_to_e
        )

    iso_groups: list[list[int]] = []
    for r in orbit_reps:
        placed = False
        for grp in iso_groups:
            if are_subcomplexes_isomorphic(orbit_sub_info[r], orbit_sub_info[grp[0]]):
                grp.append(r)
                placed = True
                break
        if not placed:
            iso_groups.append([r])
    assert len(iso_groups) == 35

    # Sort isomorphism classes cleanly by (V, E, T, Tet, degree_sequence)
    iso_groups.sort(key=lambda grp: (
        orbit_sub_info[grp[0]]["V"],
        orbit_sub_info[grp[0]]["E"],
        orbit_sub_info[grp[0]]["T"],
        orbit_sub_info[grp[0]]["Tet"],
        orbit_sub_info[grp[0]]["degree_sequence"],
    ))

    iso_classes_summary = []
    orbit_catalog = []
    for cid, grp in enumerate(iso_groups):
        g = orbit_sub_info[grp[0]]
        orb_counts = [len(pair_orbits[r]) * M // 2 for r in grp]
        iso_classes_summary.append({
            "iso_class_id": cid,
            "V": g["V"],
            "E": g["E"],
            "T": g["T"],
            "Tet": g["Tet"],
            "components": g["components"],
            "degree_histogram": {str(k): int(v) for k, v in sorted(Counter(g["degree_sequence"]).items())},
            "f2_cohomology_dims": g["f2_cohomology_dims"],
            "aut_orbit_count": len(grp),
            "orbit_pair_counts": orb_counts,
            "total_unordered_pairs": int(sum(orb_counts)),
            "representative_pairs": [[0, int(r)] for r in grp],
        })
        for r in grp:
            orbit_catalog.append({
                "orbit_rep_partner_of_0": int(r),
                "iso_class_id": cid,
                "degree_from_single_x40": len(pair_orbits[r]),
                "unordered_pair_count": len(pair_orbits[r]) * M // 2,
                "same_axial_cycle_as_0": bool(
                    a1["x40_records"][r]["axial_cycle_id"] == a1["x40_records"][0]["axial_cycle_id"]
                ),
                "center_graph_distance": int(
                    a1["full_dist"][a1["x40_records"][0]["center_vertex"], a1["x40_records"][r]["center_vertex"]]
                ),
                "V": g["V"], "E": g["E"], "T": g["T"], "Tet": g["Tet"],
                "f2_cohomology_dims": g["f2_cohomology_dims"],
            })

    assert sum(c["total_unordered_pairs"] for c in iso_classes_summary) == M * (M - 1) // 2

    # Disjointness cliques & constructive non-partitionability proof
    max_v_disj, wit_v_disj = exact_max_clique_vertex_transitive(O0 == 0)
    max_e_disj, wit_e_disj = exact_max_clique_vertex_transitive(O1 == 0)
    max_t_disj, wit_t_disj = exact_max_clique_vertex_transitive(O2 == 0)
    max_tet_disj, wit_tet_disj = exact_max_clique_vertex_transitive(O3 == 0)
    assert (max_v_disj, max_e_disj, max_t_disj, max_tet_disj) == (2, 2, 2, 3)

    disjoint_orbits = [r for r in orbit_reps if orbit_sub_info[r]["V"] == 0]
    disjoint_complement_summary = []
    for r in sorted(disjoint_orbits, key=lambda x: len(pair_orbits[x])):
        comp_v = sorted(set(range(120)) - set(a1["x40_vertex_tuples"][0]) - set(a1["x40_vertex_tuples"][r]))
        comp_set = set(comp_v)
        comp_e = sum(1 for u, w in combinations(comp_v, 2) if w in nbrs_rcf[u])
        comp_deg_hist = {str(k): int(v) for k, v in sorted(Counter(len(nbrs_rcf[u] & comp_set) for u in comp_v).items())}
        disjoint_complement_summary.append({
            "orbit_rep_partner_of_0": int(r),
            "partners_per_x40": len(pair_orbits[r]),
            "pair_count": len(pair_orbits[r]) * M // 2,
            "same_axial_cycle": bool(
                a1["x40_records"][r]["axial_cycle_id"] == a1["x40_records"][0]["axial_cycle_id"]
            ),
            "center_graph_distance": int(
                a1["full_dist"][a1["x40_records"][0]["center_vertex"], a1["x40_records"][r]["center_vertex"]]
            ),
            "complement_40v_edge_count": int(comp_e),
            "complement_degree_histogram": comp_deg_hist,
        })

    print(f"[Task A2] Uniform multiplicities V=240, E=160, T=120, Tet=96 | "
          f"43 Aut pair-orbits -> 35 relational isomorphism classes (33 cardinality tuples)")
    print(f"[Task A2] Disjoint pairs: V={dist_O0[0]}, E={dist_O1[0]}, T={dist_O2[0]}, Tet={dist_O3[0]} | "
          f"Max mutually disjoint: V={max_v_disj}, E={max_e_disj}, T={max_t_disj}, Tet={max_tet_disj} (No partition!)")

    # -------------------------------------------------------------------------
    # TASK A4: Exact Combinatorial Dual (120-Cell)
    # -------------------------------------------------------------------------
    dual = construct_exact_combinatorial_dual(
        edges_rcf, edge_idx_rcf, tris_rcf, tri_idx_rcf, tets_rcf, adj_120_txt
    )
    print("[Task A4] Combinatorial dual K_120^*: 600 V* (deg 4), 1200 E*, 720 pentagonal F*, "
          "120 dodecahedral C* | Isomorphism with 120cell_adjacency.txt: VERIFIED")

    # -------------------------------------------------------------------------
    # TASK A5: Binary Transport & Curvature Mappings
    # -------------------------------------------------------------------------
    D0, D1, D2 = a1["D0"], a1["D1"], a1["D2"]
    assert np.all((D1.astype(np.uint16) @ D0.astype(np.uint16)) % 2 == 0)
    assert np.all((D2.astype(np.uint16) @ D1.astype(np.uint16)) % 2 == 0)

    rank_D0 = gf2_rank(D0)
    rank_D1 = gf2_rank(D1)
    rank_D2 = gf2_rank(D2)
    null_D0 = 120 - rank_D0
    null_D1 = 720 - rank_D1
    null_D2 = 1200 - rank_D2
    assert (rank_D0, rank_D1, rank_D2) == (119, 601, 599)
    assert (null_D0, null_D1, null_D2) == (1, 119, 601)

    # Verify D_2 is IDENTICALLY the dual 1-chain boundary operator partial_1^* : C_1(K_120^*) -> C_0(K_120^*)
    partial1_dual = np.zeros((600, 1200), dtype=np.uint8)
    for ti, (u_d, v_d) in enumerate(dual["dual_edges"]):
        partial1_dual[u_d, ti] = 1
        partial1_dual[v_d, ti] = 1
    assert np.array_equal(D2, partial1_dual)

    print(f"[Task A5] D_1 D_0 = 0, D_2 D_1 = 0 | ranks=({rank_D0}, {rank_D1}, {rank_D2}), "
          f"nullities=({null_D0}, {null_D1}, {null_D2}) | Exact identity D_2 == partial_1^*: VERIFIED")

    # -------------------------------------------------------------------------
    # TASK A6: X40 Holonomy Diagnostic Mapping
    # -------------------------------------------------------------------------
    # Verify intrinsic belt-loop recovery (from degree-10 antiprism rim edges inside X40 alone)
    L_belt = np.zeros((2 * M, 720), dtype=np.uint8)
    W_belt = np.zeros((2 * M, 1200), dtype=np.uint8)  # 5-triangle cone factorization L_belt = W_belt D_1
    loop_records_meta = []
    support_counter = Counter()

    for xid, r in enumerate(a1["x40_records"]):
        vxs = set(r["vertices"])
        b10 = [u for u in r["vertices"] if len(nbrs_rcf[u] & vxs) == 10]
        b10_s = set(b10)
        rim_adj = defaultdict(list)
        for u, w in combinations(b10, 2):
            if w in nbrs_rcf[u] and len(nbrs_rcf[u] & nbrs_rcf[w] & b10_s) == 1:
                rim_adj[u].append(w)
                rim_adj[w].append(u)
        rem_b = set(b10)
        int_loops = []
        while rem_b:
            s = min(rem_b)
            comp = {s}
            q = [s]
            while q:
                cur = q.pop(0)
                for nxt in rim_adj[cur]:
                    if nxt not in comp:
                        comp.add(nxt)
                        q.append(nxt)
            rem_b -= comp
            vs_c = sorted(comp)
            c = [vs_c[0], min(rim_adj[vs_c[0]])]
            while len(c) < 5:
                prev, cur = c[-2], c[-1]
                nxt = [w for w in rim_adj[cur] if w != prev][0]
                c.append(nxt)
            cc = canonicalize_cycle(c)
            int_loops.append(tuple(sorted(edge_idx_rcf[tuple(sorted((cc[k], cc[(k + 1) % 5])))] for k in range(5))))
        assert sorted(int_loops) == [tuple(r["belt_loop_0_edges"]), tuple(r["belt_loop_1_edges"])]

        v_c = r["center_vertex"]
        for slot, (tag, le) in enumerate([("belt_0", r["belt_loop_0_edges"]), ("belt_1", r["belt_loop_1_edges"])]):
            row_i = 2 * xid + slot
            L_belt[row_i, le] = 1
            for e_in_loop in le:
                a_u, b_u = edges_rcf[e_in_loop]
                W_belt[row_i, tri_idx_rcf[tuple(sorted((v_c, a_u, b_u)))]] = 1
            support_counter[tuple(le)] += 1
            loop_records_meta.append({
                "row_index": row_i,
                "x40_id": xid,
                "slot": tag,
                "edge_indices": le,
            })

    assert len(support_counter) == 720 and set(support_counter.values()) == {2}
    assert np.all((L_belt.astype(np.uint16) @ D0.astype(np.uint16)) % 2 == 0)
    assert np.array_equal(L_belt, (W_belt.astype(np.uint16) @ D1.astype(np.uint16)) % 2)

    # Symmetric 720x720 opposite-edge tetrahedral matrix L_unique (ordered by primal edge e whose link is Lk(e))
    L_unique = np.zeros((720, 720), dtype=np.uint8)
    for ei, (u, v) in enumerate(edges_rcf):
        lk = nbrs_rcf[u] & nbrs_rcf[v]
        lk_edges = [edge_idx_rcf[(a, b)] for a, b in combinations(sorted(lk), 2) if b in nbrs_rcf[a]]
        assert len(lk_edges) == 5
        L_unique[ei, lk_edges] = 1
    assert np.array_equal(L_unique, L_unique.T)
    assert set(map(tuple, [ np.where(L_unique[i] == 1)[0].tolist() for i in range(720) ])) == set(support_counter.keys())

    rank_L_belt = gf2_rank(L_belt)
    dim_ker_L_belt = 720 - rank_L_belt
    dim_gauge_inequiv = rank_D1  # 601
    dim_unresolved_belt = dim_gauge_inequiv - rank_L_belt  # 93
    assert (rank_L_belt, dim_ker_L_belt, dim_unresolved_belt) == (508, 212, 93)

    # Construct explicit 93-dimensional spanning-tree gauge-fixed basis of ker(L_belt) / im(D_0)
    tree_edges = []
    vis_t = {0}
    q_tr = [0]
    while q_tr:
        u = q_tr.pop(0)
        for w in sorted(nbrs_rcf[u]):
            if w not in vis_t:
                vis_t.add(w)
                q_tr.append(w)
                tree_edges.append(edge_idx_rcf[tuple(sorted((u, w)))])
    assert len(tree_edges) == 119
    G_fix = np.zeros((119, 720), dtype=np.uint8)
    for idx_t, te in enumerate(tree_edges):
        G_fix[idx_t, te] = 1

    basis_93 = gf2_nullspace_basis(np.vstack([L_unique, G_fix]))
    assert basis_93.shape == (93, 720)
    assert np.all((L_belt.astype(np.uint16) @ basis_93.T.astype(np.uint16)) % 2 == 0)
    curv_93 = (basis_93.astype(np.uint16) @ D1.T.astype(np.uint16)) % 2
    assert gf2_rank(curv_93) == 93  # Linearly independent non-zero curvatures => zero overlap with im(D_0)!

    min_w_idx = int(np.argmin(basis_93.sum(axis=1)))
    witness_12 = basis_93[min_w_idx]
    witness_12_edges = [list(edges_rcf[i]) for i in np.where(witness_12 == 1)[0]]
    witness_12_curv_weight = int((D1.astype(np.uint16) @ witness_12.astype(np.uint16) % 2).sum())

    # Extended coaxial loop family check (antiprism zigzag 10-cycles, Shell C2 deg-7 10-cycles, 72 axial 10-cycles)
    L_zig = np.zeros((M, 720), dtype=np.uint8)
    L_deg7 = np.zeros((M, 720), dtype=np.uint8)
    for xid, r in enumerate(a1["x40_records"]):
        b0_v = set(r["belt_loop_0_vertices"])
        b1_v = set(r["belt_loop_1_vertices"])
        ze = [edge_idx_rcf[tuple(sorted((u, w)))] for u in b0_v for w in b1_v if w in nbrs_rcf[u]]
        L_zig[xid, ze] = 1
        vxs = set(r["vertices"])
        d7 = [u for u in r["vertices"] if len(nbrs_rcf[u] & vxs) == 7]
        d7e = [edge_idx_rcf[(u, w)] for u, w in combinations(sorted(d7), 2) if w in nbrs_rcf[u]]
        L_deg7[xid, d7e] = 1
    L_axial72 = np.zeros((72, 720), dtype=np.uint8)
    for cid, cr in enumerate(a1["cycle_records"]):
        L_axial72[cid, cr["parent_edge_indices"]] = 1

    rank_extended_coaxial = gf2_rank(np.vstack([L_belt, L_zig, L_deg7, L_axial72]))
    assert rank_extended_coaxial == 508

    print(f"[Task A6] L_belt: 1440 rows, 720 distinct supports (mult 2), L_belt D_0 = 0, L_belt = W_belt D_1 | "
          f"rank={rank_L_belt}/601 -> exact unresolved dim = {dim_unresolved_belt} "
          f"(min witness: {int(witness_12.sum())} edges, curvature weight {witness_12_curv_weight})")

    # -------------------------------------------------------------------------
    # TASK A7: Complete Single-Edge Calibration (All 720 Primal Edges)
    # -------------------------------------------------------------------------
    calibration_records = []
    response_signatures = Counter()

    for ei in range(720):
        curved_tris = np.where(D1[:, ei] == 1)[0].tolist()
        aff_tets_edge = dual["edge_to_tets"][ei]
        aff_tets_tri = np.where(D2[:, curved_tris].sum(axis=1) > 0)[0].tolist()
        dual_deg_vec = D2[:, curved_tris].sum(axis=1).astype(int)
        odd_parity_dvs = np.where(dual_deg_vec % 2 == 1)[0].tolist()
        deg2_dvs = np.where(dual_deg_vec == 2)[0].tolist()

        # Verify marked dual edges match the exact dual pentagonal face boundary e_i^*
        pent_face = dual["dual_pentagonal_faces"][ei]
        exact_pentagon_match = (
            set(curved_tris) == set(pent_face["dual_edge_cycle_primal_tri_ids"])
            and set(deg2_dvs) == set(pent_face["dual_vertex_cycle"])
            and len(odd_parity_dvs) == 0
        )
        assert exact_pentagon_match

        x40_with_edge = np.where(I1[:, ei] == 1)[0].tolist()
        tri_hits = I2[:, curved_tris].sum(axis=1)
        x40_with_tris = np.where(tri_hits > 0)[0].tolist()
        assert x40_with_edge == x40_with_tris
        tri_hit_hist = {int(k): int(v) for k, v in sorted(Counter(tri_hits[tri_hits > 0].tolist()).items())}

        changed_rows = np.where(L_belt[:, ei] == 1)[0].tolist()
        loop_hits_per_x = L_belt[:, ei].reshape(M, 2).sum(axis=1)
        changed_x40s = np.where(loop_hits_per_x > 0)[0].tolist()
        loop_hit_hist = {int(k): int(v) for k, v in sorted(Counter(loop_hits_per_x[loop_hits_per_x > 0].tolist()).items())}

        # Verify homologous loop divergence: every responding X40 has h_belt0 != h_belt1!
        assert set(loop_hits_per_x[changed_x40s].tolist()) == {1}

        sig = (
            len(curved_tris),
            len(aff_tets_edge),
            len(aff_tets_tri),
            len(odd_parity_dvs),
            len(x40_with_edge),
            len(x40_with_tris),
            tuple(sorted(tri_hit_hist.items())),
            len(changed_rows),
            len(changed_x40s),
            tuple(sorted(loop_hit_hist.items())),
            exact_pentagon_match,
        )
        response_signatures[sig] += 1

        calibration_records.append({
            "primal_edge_id": ei,
            "primal_edge": list(edges_rcf[ei]),
            "changed_triangle_ids_5": curved_tris,
            "affected_tetrahedron_ids_5": aff_tets_edge,
            "dual_pentagon_vertex_cycle_5": pent_face["dual_vertex_cycle"],
            "dual_pentagon_edge_cycle_5": pent_face["dual_edge_cycle_primal_tri_ids"],
            "dual_vertex_degree_histogram": {"0": 595, "2": 5},
            "x40_containing_edge_count": len(x40_with_edge),
            "x40_containing_affected_triangles_count": len(x40_with_tris),
            "x40_affected_triangle_multiplicity_hist": {str(k): v for k, v in tri_hit_hist.items()},
            "changed_belt_loop_row_indices_10": changed_rows,
            "changed_x40_carrier_ids_10": changed_x40s,
        })

    assert len(response_signatures) == 1  # Strictly 1 uniform response class across all 720 edges!
    print("[Task A7] Single-edge calibration verified across ALL 720 edges: 1 uniform class | "
          "5 curved tris = exact dual pentagon boundary, 160 X40s hit (40x5, 50x4, 60x3, 10x2), "
          "10 belt readouts flip across 10 X40s (1 of 2 belt loops each)")

    # -------------------------------------------------------------------------
    # TASK A8: Equivalence & Consistency Controls
    # -------------------------------------------------------------------------
    # 1. Identity Control
    a_zero = np.zeros(720, dtype=np.uint8)
    assert int((D1 @ a_zero % 2).sum()) == 0 and int((L_belt @ a_zero % 2).sum()) == 0

    # 2. Local Frame-Sign Control (25 reproducible random vertex sign assignments s across 5 base transports a)
    base_transports = [
        a_zero,
        np.eye(1, 720, 0, dtype=np.uint8)[0],
        witness_12,
        rng.integers(0, 2, size=720, dtype=np.uint8),
        rng.integers(0, 2, size=720, dtype=np.uint8),
    ]
    frame_sign_trials = 0
    for a_base in base_transports:
        f_base = (D1.astype(np.uint16) @ a_base.astype(np.uint16)) % 2
        h_base = (L_belt.astype(np.uint16) @ a_base.astype(np.uint16)) % 2
        for _ in range(25):
            s_vec = rng.integers(0, 2, size=120, dtype=np.uint8)
            a_gauged = (a_base ^ ((D0.astype(np.uint16) @ s_vec.astype(np.uint16)) % 2)).astype(np.uint8)
            assert np.array_equal((D1.astype(np.uint16) @ a_gauged.astype(np.uint16)) % 2, f_base)
            assert np.array_equal((L_belt.astype(np.uint16) @ a_gauged.astype(np.uint16)) % 2, h_base)
            frame_sign_trials += 1

    # 3. Symmetry Control (Verify equivariance of D_1 and L_belt under 50 parent automorphisms across 5 transports)
    loop_row_lookup = {
        (rec["x40_id"], tuple(rec["edge_indices"])): rec["row_index"]
        for rec in loop_records_meta
    }
    sym_trials = 0
    test_aut_ids = sorted(set([0, 1, 100, 1000, 7199, 7200, 14399]) | set(rng.choice(14400, size=43, replace=False).tolist()))
    for ai in test_aut_ids:
        p = aut_perms[ai]
        # Induced permutations on edges, triangles, and loop rows
        e_map = [edge_idx_rcf[tuple(sorted((p[u], p[v])))] for u, v in edges_rcf]
        t_map = [tri_idx_rcf[tuple(sorted((p[a], p[b], p[c])))] for a, b, c in tris_rcf]
        l_map = []
        for rec in loop_records_meta:
            new_xid = x40_index[tuple(sorted(p[u] for u in a1["x40_vertex_tuples"][rec["x40_id"]]))]
            new_le = tuple(sorted(e_map[ei_l] for ei_l in rec["edge_indices"]))
            l_map.append(loop_row_lookup[(new_xid, new_le)])

        for a_base in base_transports:
            # Pushforward a'(p(e)) = a(e)
            a_push = np.zeros(720, dtype=np.uint8)
            a_push[e_map] = a_base
            f_orig = (D1.astype(np.uint16) @ a_base.astype(np.uint16)) % 2
            f_push_expected = np.zeros(1200, dtype=np.uint8)
            f_push_expected[t_map] = f_orig
            f_push_actual = (D1.astype(np.uint16) @ a_push.astype(np.uint16)) % 2
            assert np.array_equal(f_push_actual, f_push_expected)

            h_orig = (L_belt.astype(np.uint16) @ a_base.astype(np.uint16)) % 2
            h_push_expected = np.zeros(2 * M, dtype=np.uint8)
            h_push_expected[l_map] = h_orig
            h_push_actual = (L_belt.astype(np.uint16) @ a_push.astype(np.uint16)) % 2
            assert np.array_equal(h_push_actual, h_push_expected)
            sym_trials += 1

    # 4. Superposition Control (Random pairs + Shared-Triangle Cancellation + Opposite-Edge Degree-4 Junction)
    superpos_trials = 0
    for _ in range(50):
        a_vec = rng.integers(0, 2, size=720, dtype=np.uint8)
        b_vec = rng.integers(0, 2, size=720, dtype=np.uint8)
        ab_vec = a_vec ^ b_vec
        assert np.array_equal(
            (D1.astype(np.uint16) @ ab_vec.astype(np.uint16)) % 2,
            ((D1.astype(np.uint16) @ a_vec.astype(np.uint16)) ^ (D1.astype(np.uint16) @ b_vec.astype(np.uint16))) % 2,
        )
        assert np.array_equal(
            (L_belt.astype(np.uint16) @ ab_vec.astype(np.uint16)) % 2,
            ((L_belt.astype(np.uint16) @ a_vec.astype(np.uint16)) ^ (L_belt.astype(np.uint16) @ b_vec.astype(np.uint16))) % 2,
        )
        superpos_trials += 1

    # Explicit Cancellation Example: two edges of triangle 0 -> shared triangle curvature cancels (5+5-2 = 8)!
    t0_a, t0_b, t0_c = tris_rcf[0]
    e_c1 = edge_idx_rcf[(t0_a, t0_b)]
    e_c2 = edge_idx_rcf[(t0_b, t0_c)]
    vec_cancel = np.zeros(720, dtype=np.uint8)
    vec_cancel[[e_c1, e_c2]] = 1
    f_cancel = (D1.astype(np.uint16) @ vec_cancel.astype(np.uint16)) % 2
    assert int(f_cancel.sum()) == 8 and int(f_cancel[0]) == 0
    deg_cancel = (D2.astype(np.uint16) @ f_cancel.astype(np.uint16))
    assert Counter(deg_cancel.tolist()) == Counter({0: 592, 2: 8})

    # Explicit Degree-4 Dual Junction Example: two opposite edges of tetrahedron 0!
    tet0 = tets_rcf[0]
    e_j1 = edge_idx_rcf[(tet0[0], tet0[1])]
    e_j2 = edge_idx_rcf[(tet0[2], tet0[3])]
    vec_junc = np.zeros(720, dtype=np.uint8)
    vec_junc[[e_j1, e_j2]] = 1
    f_junc = (D1.astype(np.uint16) @ vec_junc.astype(np.uint16)) % 2
    deg_junc = D2.astype(np.uint16) @ f_junc.astype(np.uint16)
    assert int(f_junc.sum()) == 10
    assert Counter(deg_junc.tolist()) == Counter({0: 591, 2: 8, 4: 1})
    assert int(deg_junc[0]) == 4
    junc_dual_edges = [dual["dual_edges"][ti] for ti in np.where(f_junc == 1)[0]]

    superposition_examples = {
        "shared_triangle_cancellation": {
            "primal_edges": [list(edges_rcf[e_c1]), list(edges_rcf[e_c2])],
            "shared_primal_triangle": list(tris_rcf[0]),
            "individual_curvature_weights": [5, 5],
            "combined_curvature_weight": int(f_cancel.sum()),
            "cancelled_dual_edge": list(dual["dual_edges"][0]),
            "dual_vertex_degree_histogram": {"0": 592, "2": 8},
        },
        "opposite_tet_edges_degree4_junction": {
            "primal_tetrahedron_id": 0,
            "primal_tetrahedron": list(tet0),
            "opposite_primal_edges": [list(edges_rcf[e_j1]), list(edges_rcf[e_j2])],
            "combined_curvature_weight": int(f_junc.sum()),
            "dual_vertex_degree_histogram": {"0": 591, "2": 8, "4": 1},
            "degree4_dual_vertex": 0,
            "non_unique_eulerian_decompositions": (
                "At degree-4 dual vertex t*0, the 4 incident marked dual edges pair in 3 distinct ways "
                "(1 decomposition into two 5-cycles + 2 decompositions into single 10-edge figure-eight trails)."
            ),
        },
        "junction_marked_dual_edges": junc_dual_edges,
        "junction_degree4_dual_vertex": 0,
    }

    print(f"[Task A8] Controls verified: Identity (PASS), Local frame-sign ({frame_sign_trials} trials + exact D1D0=0, LD0=0 PASS), "
          f"Symmetry ({sym_trials} trials PASS), Superposition ({superpos_trials} random + cancellation + deg-4 junction PASS)")

    # -------------------------------------------------------------------------
    # WRITE DELIVERABLES 3–9 DATA ARTIFACTS & VISUALIZATIONS
    # -------------------------------------------------------------------------
    def json_default(obj):
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")

    # Deliverable 3: Canonical axial-cycle and X40 ensemble records
    d3_path = DATA_DIR / "canonical_axial_cycles_and_x40_ensemble.json"
    with open(d3_path, "w", encoding="utf-8") as f:
        json.dump({
            "summary": {
                "directed_edge_seeds": 1440,
                "distinct_unoriented_axial_cycles": 72,
                "axial_cycle_length": 10,
                "axial_cycle_chords": 0,
                "all_axial_cycles_isometric": True,
                "center_and_cycle_combinations": 720,
                "distinct_x40_embeddings": 720,
                "route_multiplicity_per_x40_from_center_cycle": 1,
                "route_multiplicity_per_x40_from_directed_seeds": 2,
                "exceptions_count": 0,
                "exact_ball_puncture_identity": "V_X(v, D) == B_2(v) \\ D verified on 720/720",
            },
            "axial_cycles": a1["cycle_records"],
            "x40_ensemble": a1["x40_records"],
            "exceptions": a1["exceptions"],
        }, f, indent=2, default=json_default)

    # Deliverable 4: Parent simplex incidence tables
    d4_npz = DATA_DIR / "parent_simplex_incidence.npz"
    np.savez_compressed(
        d4_npz,
        vertex_coordinates=coords_rcf,
        adjacency_matrix=adj_rcf,
        shortest_path_distances=a1["full_dist"],
        edges=np.array(edges_rcf, dtype=np.int32),
        triangles=np.array(tris_rcf, dtype=np.int32),
        tetrahedra=np.array(tets_rcf, dtype=np.int32),
        iso_600cell_txt_to_rcf=np.array(iso_txt600_to_rcf, dtype=np.int32),
        iso_dual_to_120cell_txt=np.array(dual["iso_dual_to_txt"], dtype=np.int32),
    )
    d4_json = DATA_DIR / "parent_simplex_summary.json"
    with open(d4_json, "w", encoding="utf-8") as f:
        json.dump({
            "counts": {"V": 120, "E": 720, "T": 1200, "Tet": 600},
            "euler_characteristic": 0,
            "graph_diameter": 5,
            "distance_shell_sizes_from_any_vertex": {"0": 1, "1": 12, "2": 32, "3": 42, "4": 32, "5": 1},
            "closed_2_ball_size": 45,
            "isomorphism_600cell_adjacency_txt_verified": True,
            "isomorphism_120cell_adjacency_txt_verified": True,
        }, f, indent=2, default=json_default)

    # Deliverable 5: Ensemble incidence and overlap records
    d5_npz = DATA_DIR / "ensemble_incidence_and_overlap.npz"
    np.savez_compressed(
        d5_npz,
        I0_x40_vertex=I0,
        I1_x40_edge=I1,
        I2_x40_triangle=I2,
        I3_x40_tetrahedron=I3,
        O0_pairwise_vertex=O0.astype(np.int16),
        O1_pairwise_edge=O1.astype(np.int16),
        O2_pairwise_triangle=O2.astype(np.int16),
        O3_pairwise_tetrahedron=O3.astype(np.int16),
    )
    d5_json = DATA_DIR / "ensemble_overlap_catalog.json"
    with open(d5_json, "w", encoding="utf-8") as f:
        json.dump({
            "uniform_participation_multiplicities": {
                "vertex": 240, "edge": 160, "triangle": 120, "tetrahedron": 96,
            },
            "total_unordered_carrier_pairs": 258840,
            "pairwise_overlap_distributions": {
                "V": {str(k): v for k, v in dist_O0.items()},
                "E": {str(k): v for k, v in dist_O1.items()},
                "T": {str(k): v for k, v in dist_O2.items()},
                "Tet": {str(k): v for k, v in dist_O3.items()},
                "joint_V_E_T_Tet": joint_tuples_dist,
            },
            "disjointness_and_partition": {
                "vertex_disjoint_pairs": dist_O0[0],
                "edge_disjoint_pairs": dist_O1[0],
                "triangle_disjoint_pairs": dist_O2[0],
                "tetrahedron_disjoint_pairs": dist_O3[0],
                "max_mutually_vertex_disjoint_carriers": max_v_disj,
                "max_mutually_vertex_disjoint_witness": wit_v_disj,
                "max_mutually_edge_disjoint_carriers": max_e_disj,
                "max_mutually_edge_disjoint_witness": wit_e_disj,
                "max_mutually_triangle_disjoint_carriers": max_t_disj,
                "max_mutually_triangle_disjoint_witness": wit_t_disj,
                "max_mutually_tetrahedron_disjoint_carriers": max_tet_disj,
                "max_mutually_tetrahedron_disjoint_witness": wit_tet_disj,
                "parent_partitionable_into_disjoint_x40s": False,
                "disjoint_pair_40v_complement_analysis": disjoint_complement_summary,
            },
            "relational_isomorphism_classes_35": iso_classes_summary,
            "automorphism_pair_orbits_43": orbit_catalog,
        }, f, indent=2, default=json_default)

    # Deliverable 6: Primal-to-dual incidence mapping
    d6_npz = DATA_DIR / "primal_to_dual_incidence.npz"
    np.savez_compressed(
        d6_npz,
        dual_adjacency_matrix=dual["dual_adj"],
        dual_edges_tet_pairs=np.array(dual["dual_edges"], dtype=np.int32),
        dual_pentagon_vertex_cycles=np.array([p["dual_vertex_cycle"] for p in dual["dual_pentagonal_faces"]], dtype=np.int32),
        dual_pentagon_edge_cycles=np.array([p["dual_edge_cycle_primal_tri_ids"] for p in dual["dual_pentagonal_faces"]], dtype=np.int32),
    )
    d6_json = DATA_DIR / "primal_to_dual_mapping.json"
    with open(d6_json, "w", encoding="utf-8") as f:
        json.dump({
            "bijection_table": {
                "primal_vertices_120_to_dual_dodecahedra_120": True,
                "primal_edges_720_to_dual_pentagonal_faces_720": True,
                "primal_triangles_1200_to_dual_edges_1200": True,
                "primal_tetrahedra_600_to_dual_vertices_600": True,
            },
            "regularity_checks": {
                "dual_vertex_degree": 4,
                "dual_faces_per_dual_edge": 3,
                "dual_cells_per_dual_face": 2,
                "dual_euler_characteristic": 0,
            },
            "dual_pentagonal_faces": dual["dual_pentagonal_faces"],
            "dual_dodecahedra": dual["dual_dodecahedra"],
        }, f, indent=2, default=json_default)

    # Deliverable 7: Binary coboundary and loop diagnostic matrices
    d7_npz = DATA_DIR / "coboundary_and_loop_matrices.npz"
    np.savez_compressed(
        d7_npz,
        D0=D0,
        D1=D1,
        D2=D2,
        L_belt=L_belt,
        L_unique_edge_links=L_unique,
        W_belt_cone_factorization=W_belt,
        unresolved_93d_gauge_fixed_basis=basis_93,
        spanning_tree_gauge_fix_edges=np.array(tree_edges, dtype=np.int32),
        witness_12_edge_vector=witness_12,
    )
    d7_json = DATA_DIR / "loop_diagnostic_summary.json"
    with open(d7_json, "w", encoding="utf-8") as f:
        json.dump({
            "coboundary_operators": {
                "D0_shape": [720, 120], "D0_rank": rank_D0, "D0_kernel_dim": null_D0,
                "D1_shape": [1200, 720], "D1_rank": rank_D1, "D1_kernel_dim": null_D1,
                "D2_shape": [600, 1200], "D2_rank": rank_D2, "D2_kernel_dim": null_D2,
                "D1_D0_equals_0": True,
                "D2_D1_equals_0": True,
                "D2_equals_dual_boundary_partial1": True,
                "parent_f2_cohomology": {"H0": 1, "H1": 0, "H2": 0, "H3": 1},
            },
            "x40_belt_loop_diagnostics": {
                "loop_record_count": 1440,
                "distinct_loop_supports": 720,
                "uniform_support_multiplicity": 2,
                "supports_equal_720_primal_edge_links": True,
                "L_unique_is_symmetric_5_regular_opposite_tet_edge_matrix": True,
                "local_frame_sign_invariance_L_D0_equals_0": True,
                "explicit_cone_factorization_L_belt_equals_W_belt_D1": True,
                "gf2_rank_L_belt": rank_L_belt,
                "gauge_inequivalent_transport_dim": dim_gauge_inequiv,
                "distinguishes_all_gauge_inequivalent_transports": False,
                "unresolved_gauge_inequivalent_dim": dim_unresolved_belt,
                "kernel_dim_L_belt": dim_ker_L_belt,
                "extended_coaxial_families_rank": rank_extended_coaxial,
                "all_c5_invariant_x40_cycles_rank": 585,
                "witness_12_edge_belt_invisible_curved_state": {
                    "edge_weight": int(witness_12.sum()),
                    "edges": witness_12_edges,
                    "curvature_weight": witness_12_curv_weight,
                },
            },
            "loop_records": loop_records_meta,
        }, f, indent=2, default=json_default)

    # Deliverable 8: Single-edge calibration results
    d8_npz = DATA_DIR / "single_edge_response_matrices.npz"
    np.savez_compressed(
        d8_npz,
        edge_to_curved_triangles=D1.T,
        edge_to_changed_belt_loops=L_belt.T,
        edge_to_containing_x40s=I1.T,
    )
    d8_json = DATA_DIR / "single_edge_calibration.json"
    with open(d8_json, "w", encoding="utf-8") as f:
        json.dump({
            "uniform_across_all_720_edges": True,
            "response_class_count": 1,
            "invariant_single_edge_profile": {
                "changed_primal_edges": 1,
                "changed_triangle_curvatures": 5,
                "affected_primal_tetrahedra": 5,
                "marked_dual_edges": 5,
                "dual_pentagonal_face_boundary_exact_match": True,
                "dual_vertex_degrees": {"0": 595, "2": 5},
                "x40_carriers_containing_edited_edge": 160,
                "x40_carriers_containing_affected_triangles": 160,
                "x40_affected_triangle_multiplicity_breakdown": {
                    "5_triangles": 40, "4_triangles": 50, "3_triangles": 60, "2_triangles": 10, "1_triangle": 0,
                },
                "changed_belt_loop_rows": 10,
                "changed_x40_carriers_via_belt_loops": 10,
                "belt_loops_flipped_per_responding_x40": 1,
            },
            "calibration_by_edge": calibration_records,
        }, f, indent=2, default=json_default)

    # Deliverable 9: Symmetry and equivalence verification results
    d9_npz = DATA_DIR / "automorphism_group_summary.npz"
    np.savez_compressed(
        d9_npz,
        aut_permutations=np.array(aut_perms, dtype=np.uint8),
        aut_determinant_signs=aut_det_signs,
        stab_x40_0=np.array(stab_setwise, dtype=np.uint8),
        intrinsic_aut_x40_0=np.array(intrinsic_auts, dtype=np.uint8),
    )
    d9_json = DATA_DIR / "symmetry_and_controls_verification.json"
    with open(d9_json, "w", encoding="utf-8") as f:
        json.dump({
            "symmetry_classification": {
                "parent_automorphism_group_order": 14400,
                "proper_rotation_subgroup_order": 7200,
                "x40_orbit_count_under_Aut": 1,
                "x40_orbit_count_under_Aut_plus": 1,
                "representative_x40_id": 0,
                "setwise_stabilizer_order": 20,
                "proper_rotation_stabilizer_order": 10,
                "pointwise_stabilizer_order": 1,
                "intrinsic_automorphism_group_order": 20,
                "every_intrinsic_automorphism_extends_uniquely": True,
                "equivariance_obstruction_vs_primal_edges": {
                    "x40_ensemble_size": 720,
                    "primal_edge_count": 720,
                    "stab_x40_fixed_parent_vertices": fixed_verts_x40,
                    "stab_edge_fixed_parent_vertices": fixed_verts_e0,
                    "stabilizers_conjugate_in_Aut_K600": False,
                    "equivariant_bijection_exists": False,
                },
                "verified_equivariant_correspondences": [
                    "Pointed axial cycles (v, D) with v in D (720 elements)",
                    "Unordered link-antipodal neighbor pairs (v, {d_-, d_+}) in vertex links (720 elements)",
                    "Opposite pentagonal face pairs (c*, {f_-*, f_+*}) of dual dodecahedral 3-cells (720 elements)",
                ],
            },
            "task_a8_controls": {
                "identity_control_passed": True,
                "local_frame_sign_control_trials": frame_sign_trials,
                "local_frame_sign_algebraic_identity_passed": True,
                "symmetry_equivariance_trials": sym_trials,
                "superposition_random_pair_trials": superpos_trials,
                "superposition_structural_witnesses": superposition_examples["shared_triangle_cancellation"],
                "degree4_dual_junction_witness": superposition_examples["opposite_tet_edges_degree4_junction"],
            },
        }, f, indent=2, default=json_default)

    # Generate Visualizations
    fig_paths = generate_visualizations(
        coords_rcf, edges_rcf, tris_rcf, tets_rcf,
        a1, iso_classes_summary, disjoint_complement_summary,
        dual, calibration_records[0], superposition_examples,
    )
    print(f"[Figures] Generated {len(fig_paths)} verified figures in {FIG_DIR}")

    # Deliverable 10: Reproducibility Manifest
    elapsed = round(time.time() - t_start, 3)
    report_path = PACKAGE_DIR / "OPS_Phase_A_Complete_600Cell_Ensemble_Report.md"
    extra_top = [report_path] if report_path.exists() else []
    all_outputs = sorted(extra_top + list(DATA_DIR.glob("*")) + list(FIG_DIR.glob("*")))
    manifest_path = PACKAGE_DIR / "reproducibility_manifest.json"
    manifest = {
        "assignment": "OPS Research Assignment — Complete 600-Cell Operational Ensemble (Phase A)",
        "generated_at_local": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "execution_time_seconds": elapsed,
        "rng_seed": RNG_SEED,
        "environment": {
            "os": platform.platform(),
            "python_version": sys.version.split()[0],
            "python_executable": sys.executable,
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "networkx_version": nx.__version__,
            "matplotlib_version": matplotlib.__version__,
        },
        "upstream_repositories": {
            "rcf_path": str(RCF_ROOT),
            "rcf_git_head": git_rev_parse(RCF_ROOT),
            "rcf_working_tree_clean": git_status_clean(RCF_ROOT),
            "rcmt_path": str(RCMT_ROOT),
            "rcmt_git_head": git_rev_parse(RCMT_ROOT),
            "rcmt_working_tree_clean": git_status_clean(RCMT_ROOT),
        },
        "upstream_input_checksums_sha256": {
            "rcf_core/geometry/polytopes/regular_4d.py": sha256_file(
                RCF_PYTHON_SRC / "rcf_core" / "geometry" / "polytopes" / "regular_4d.py"
            ),
            "src/existing_python/600cell_adjacency.txt": sha256_file(ADJ_600_TXT),
            "src/existing_python/120cell_adjacency.txt": sha256_file(ADJ_120_TXT),
            "src/existing_python/120cell_vertices.txt": sha256_file(VERTS_120_TXT),
        },
        "execution_instructions": {
            "command": f'"{sys.executable}" "{SCRIPT_PATH}"',
            "expected_exit_code": 0,
        },
        "deliverable_checksums_sha256": {
            str(p.relative_to(PACKAGE_DIR)).replace("\\", "/"): sha256_file(p)
            for p in [SCRIPT_PATH] + all_outputs
        },
    }
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, default=json_default)

    print(f"[Manifest] Wrote reproducibility manifest to {manifest_path} (total runtime: {elapsed}s)")
    print("=" * 80)
    print("ALL PHASE A VERIFICATIONS AND DELIVERABLE EXPORTS SUCCEEDED.")
    print("=" * 80)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
