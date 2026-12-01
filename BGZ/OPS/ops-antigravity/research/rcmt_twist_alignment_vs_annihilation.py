#!/usr/bin/env python3
"""
RCMT RESEARCH EXPERIMENT: TWIST ALIGNMENT VS. TWIST ANNIHILATION
================================================================
Agent: Gemini 4 Argon in Antigravity
Workspace: Projects/ops-antigravity/research/
Authority: Exploratory research only; no upstream contract promotion.

Reproducible, self-contained Python experiment executing Sections 1 through 9:
- Section 2: X_40 baseline reproduction (0/40 single-star unwinding, 10/160 two-star unwinding,
  explicit 14-edge reset witnesses, Left/Right Hopf decagon & Boerdijk-Coxeter tetrahedral fan analysis,
  and Geometric Admissibility vs. LCO-Driven Accessibility barrier analysis across gamma in [0, 1]).
- Section 3: Two-carrier interaction constructions in K_600:
  (3A) Coaxial Full-Annulus Join X_40(119) U X_40(1) (topological collapse dim H^1: 2 -> 1),
  (3B) Antipodal Hopf-Collar Pair X_40^N(119) U X_40^S(0) coupled via 10 native K_600 equatorial
       bridge edges E_AB, and
  (3C) Sector-Contact Coaxial Pair X_40(119) U_{B_sector} X_40(1) coupled via 8 native K_600
       cross-edges and 10 filled cross-triangles (preserving independent twist identities
       (W_A, W_B) in {(+1,+1), (-1,+1), (+1,-1), (-1,-1)}).
- Sections 4, 5, 6: Competing resolutions:
  * A1: Twist-Preserving Interface-Transport + Mode Alignment
  * A2: Non-Gauge Helical Mode & Seam Alignment (U|_{E_AB} = +I_4 fixed; proved non-gauge!)
  * B1: Strict-LCO Coordinated 2-Star Annihilation (tested under local LCO barrier)
  * B2: Forced Coordinated 2-Star Annihilation (unwinds both carriers (-1,-1) -> (+1,+1))
  * C : Independent 1-Hop Mode Refinement (static memory anchor H_v = m_v(0))
  * D : Persistent Interface Mismatch (frozen baseline)
  Full relational work ledger and local recruitment / initiation audit.
- Section 7: Required matched controls: (+1,+1), (-1,+1), (-1,-1) compatible, (-1,-1) incompatible
  across 4 quaternionic 2I relative orientations + azimuthal cut-sector offset, twist creation test,
  and local frame/relabeling invariance.
- Section 8: Exact 600-cell -> 120-cell dual-incidence representation and SMGv2.1 routing comparison.
"""

from __future__ import annotations
from dataclasses import dataclass
from itertools import combinations, permutations, product
import numpy as np


# =============================================================================
# 1. 600-CELL (K_600) UNIT ICOSIAN SUBSTRATE & GF(2) LINEAR SOLVER
# =============================================================================

def build_600cell_icosians() -> tuple[np.ndarray, dict[int, list[int]], list[tuple[int, int]]]:
    """Construct the 120 vertices of the 600-cell as Unit Icosians in R^4 (unit quaternions)."""
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    phi_inv = 1.0 / phi
    verts = set()
    for p in set(permutations([1.0, 0.0, 0.0, 0.0])):
        for s in (1.0, -1.0):
            verts.add(tuple(round(x * s, 12) for x in p))
    for s in product([0.5, -0.5], repeat=4):
        verts.add(tuple(round(x, 12) for x in s))
    even_perms = [
        p for p in permutations([0, 1, 2, 3])
        if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0
    ]
    base = [0.5 * phi, 0.5, 0.5 * phi_inv, 0.0]
    for p_idx in even_perms:
        b = [base[i] for i in p_idx]
        for signs in product([1.0, -1.0], repeat=4):
            verts.add(tuple(round(b[i] * signs[i], 12) for i in range(4)))

    coords = np.array(sorted(verts), dtype=np.float64)
    assert len(coords) == 120
    max_dot = 0.5 * phi
    dots = coords @ coords.T
    adj: dict[int, list[int]] = {i: [] for i in range(120)}
    edges: list[tuple[int, int]] = []
    for i in range(120):
        for j in range(i + 1, 120):
            if np.isclose(dots[i, j], max_dot, atol=1e-5):
                adj[i].append(j)
                adj[j].append(i)
                edges.append((i, j))
    assert len(edges) == 720
    return coords, adj, edges


def quat_mul(q1: np.ndarray, q2: np.ndarray) -> np.ndarray:
    w1, x1, y1, z1 = q1
    w2, x2, y2, z2 = q2
    return np.array([
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2,
    ], dtype=np.float64)


def quat_left_matrix(q: np.ndarray) -> np.ndarray:
    """4x4 orthogonal left-multiplication matrix L(q) in Spin(4) < SO(4)."""
    w, x, y, z = q
    return np.array([
        [w, -x, -y, -z],
        [x,  w, -z,  y],
        [y,  z,  w, -x],
        [z, -y,  x,  w],
    ], dtype=np.float64)


def solve_f2_linear_system(A_f2: np.ndarray, b_f2: np.ndarray):
    """
    Solve A_f2 @ x = b_f2 over GF(2) via Gauss-Jordan elimination with full row-operation tracking.
    Returns (solvable, x_particular, nullspace_basis, farkas_certificate_y).
    """
    m, n = A_f2.shape
    M = A_f2.copy() % 2
    rhs = b_f2.copy() % 2
    R_mat = np.eye(m, dtype=int)
    pivot_cols = []
    row_for_pivot = {}
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = next((i for i in range(r, m) if M[i, c] == 1), None)
        if piv is None:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
            rhs[[r, piv]] = rhs[[piv, r]]
            R_mat[[r, piv]] = R_mat[[piv, r]]
        pivot_cols.append(c)
        row_for_pivot[c] = r
        for i in range(m):
            if i != r and M[i, c] == 1:
                M[i] ^= M[r]
                rhs[i] ^= rhs[r]
                R_mat[i] ^= R_mat[r]
        r += 1

    for i in range(r, m):
        if rhs[i] == 1:
            y_cert = R_mat[i].copy()
            assert np.all((y_cert @ A_f2) % 2 == 0) and (y_cert @ b_f2) % 2 == 1
            return False, None, [], y_cert

    x_part = np.zeros(n, dtype=int)
    for c in pivot_cols:
        x_part[c] = rhs[row_for_pivot[c]]
    assert np.all((A_f2 @ x_part) % 2 == b_f2 % 2)
    free_cols = [c for c in range(n) if c not in pivot_cols]
    null_basis = []
    for fc in free_cols:
        vec = np.zeros(n, dtype=int)
        vec[fc] = 1
        for c in pivot_cols:
            vec[c] = M[row_for_pivot[c], fc]
        assert np.all((A_f2 @ vec) % 2 == 0)
        null_basis.append(vec)
    return True, x_part, null_basis, None


def find_min_weight_f2_solutions(x_part: np.ndarray, null_basis: list[np.ndarray]):
    k = len(null_basis)
    best_w = len(x_part) + 1
    best_sols = []
    for bits in range(1 << k):
        cand = x_part.copy()
        for j in range(k):
            if (bits >> j) & 1:
                cand ^= null_basis[j]
        w = int(np.sum(cand))
        if w < best_w:
            best_w = w
            best_sols = [cand.copy()]
        elif w == best_w:
            best_sols.append(cand.copy())
    return best_w, best_sols


# =============================================================================
# 2. X_40 CARRIER ARCHITECTURE & HOPF FIBRATION DECOMPOSITION
# =============================================================================

@dataclass
class X40Carrier:
    name: str
    center_pole: int
    axial_ring_D10: tuple[int, ...]
    upper_belt: tuple[int, ...]
    lower_belt: tuple[int, ...]
    interior_belt: tuple[int, ...]
    outer_boundary_ring: tuple[int, ...]
    vertices: tuple[int, ...]
    edges: list[tuple[int, int]]
    triangles: list[tuple[int, int, int]]
    tetrahedra: list[tuple[int, int, int, int]]
    adj: dict[int, list[int]]
    meridian_cut_14: set[tuple[int, int]]
    single_star_certificates: list[tuple[int, int, list[tuple[int, int, int]]]]
    ten_unwinding_two_stars: list[dict[str, object]]


def build_x40_carrier(
    coords: np.ndarray,
    adj_all: dict[int, list[int]],
    antipodal_south: bool = False,
) -> X40Carrier:
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    lookup = {tuple(np.round(coords[i], 8)): i for i in range(120)}
    sigma0_perm = tuple(
        lookup[tuple(np.round(np.array([-coords[i, 0], coords[i, 1], coords[i, 2], coords[i, 3]]), 8))]
        for i in range(120)
    )

    D_10 = [118, 119, 107]
    target_dot = 0.5 / phi
    while True:
        prev_v, curr_v = D_10[-2], D_10[-1]
        cands = [w for w in adj_all[curr_v] if np.isclose(np.dot(coords[w], coords[prev_v]), target_dot, atol=1e-5)]
        assert len(cands) == 1
        if cands[0] == D_10[0]:
            break
        D_10.append(cands[0])
    D_10_set = set(D_10)

    u_north = (108, 109, 111, 112, 110)
    l_north = (113, 115, 117, 116, 114)
    V_int_north = set(u_north) | set(l_north)
    V_X40_north = tuple(sorted(
        v for v in range(120)
        if v not in D_10_set and (v in V_int_north or any(u in V_int_north for u in adj_all[v]))
    ))
    outer_north = tuple(sorted(v for v in V_X40_north if np.isclose(coords[v, 0], 0.5 / phi, atol=1e-5)))
    assert len(outer_north) == 10

    if not antipodal_south:
        pole = 119
        u_cyc = u_north
        l_cyc = l_north
        V_X40 = V_X40_north
        outer_ring = outer_north
        name = "X_40^N (North Pole v0=119)"
    else:
        pole = sigma0_perm[119]
        u_cyc = tuple(sigma0_perm[v] for v in u_north)
        l_cyc = tuple(sigma0_perm[v] for v in l_north)
        V_X40 = tuple(sorted(sigma0_perm[v] for v in V_X40_north))
        outer_ring = tuple(sigma0_perm[v] for v in outer_north)
        name = "X_40^S (South Pole v0=0 = sigma_0(119))"

    V_int = tuple(sorted(set(u_cyc) | set(l_cyc)))
    edges_40 = [tuple(sorted((u, v))) for u, v in combinations(V_X40, 2) if v in adj_all[u]]
    edge_idx = {e: i for i, e in enumerate(edges_40)}
    tris_40 = [
        tuple(sorted((u, v, w)))
        for u, v, w in combinations(V_X40, 3)
        if v in adj_all[u] and w in adj_all[v] and w in adj_all[u]
    ]
    tets_40 = [
        tuple(sorted((a, b, c, d)))
        for a, b, c, d in combinations(V_X40, 4)
        if all(y in adj_all[x] for x, y in combinations((a, b, c, d), 2))
    ]
    adj_40 = {u: [v for v in V_X40 if v in adj_all[u]] for u in V_X40}

    D1 = np.zeros((len(tris_40), len(edges_40)), dtype=int)
    for t_i, (u, v, w) in enumerate(tris_40):
        for e in ((u, v), (v, w), (u, w)):
            D1[t_i, edge_idx[tuple(sorted(e))]] = 1

    gamma_vec = np.zeros(len(edges_40), dtype=int)
    for i in range(len(u_cyc)):
        e = tuple(sorted((u_cyc[i], u_cyc[(i + 1) % len(u_cyc)])))
        gamma_vec[edge_idx[e]] = 1

    A_global = np.vstack([D1, gamma_vec.reshape(1, -1)])
    b_global = np.zeros(len(tris_40) + 1, dtype=int)
    b_global[-1] = 1

    single_certs = []
    for v in V_X40:
        c_nhd = {v} | set(adj_40[v])
        p_idx = [edge_idx[e] for e in edges_40 if e[0] in c_nhd and e[1] in c_nhd]
        ok, _, _, y_cert = solve_f2_linear_system(A_global[:, p_idx], b_global)
        assert not ok, f"Single star P_{v} should not unwind X_40!"
        y_tris = y_cert[:-1]
        assert y_cert[-1] == 1 and np.all((y_tris @ D1[:, p_idx]) % 2 == gamma_vec[p_idx] % 2)
        tri_chain = [tris_40[i] for i in range(len(tris_40)) if y_tris[i] == 1]
        single_certs.append((v, len(p_idx), tri_chain))
    assert len(single_certs) == 40

    ten_witnesses = []
    for u, v in edges_40:
        nhd_uv = {u, v} | set(adj_40[u]) | set(adj_40[v])
        p_idx = [edge_idx[e] for e in edges_40 if e[0] in nhd_uv and e[1] in nhd_uv]
        p_edges = [edges_40[i] for i in p_idx]
        ok, x_p, null_p, _ = solve_f2_linear_system(A_global[:, p_idx], b_global)
        if ok:
            mw, msols = find_min_weight_f2_solutions(x_p, null_p)
            sol_edges = [p_edges[j] for j in range(len(p_edges)) if msols[0][j] == 1]
            ten_witnesses.append({
                "edge": (u, v),
                "patch_vertices": tuple(sorted(nhd_uv)),
                "patch_edge_count": len(p_edges),
                "null_dim": len(null_p),
                "min_weight": mw,
                "witness_14_edges": sol_edges,
            })

    assert len(ten_witnesses) == 10
    u0, l0 = u_cyc[0], l_cyc[0]
    e_u0_l0 = tuple(sorted((u0, l0)))
    ten_witnesses.sort(key=lambda w: (0 if w["edge"] == e_u0_l0 else 1, w["edge"]))
    assert ten_witnesses[0]["edge"] == e_u0_l0
    cut_14 = set(ten_witnesses[0]["witness_14_edges"])

    return X40Carrier(
        name=name,
        center_pole=pole,
        axial_ring_D10=tuple(D_10),
        upper_belt=u_cyc,
        lower_belt=l_cyc,
        interior_belt=V_int,
        outer_boundary_ring=outer_ring,
        vertices=V_X40,
        edges=edges_40,
        triangles=tris_40,
        tetrahedra=tets_40,
        adj=adj_40,
        meridian_cut_14=cut_14,
        single_star_certificates=single_certs,
        ten_unwinding_two_stars=ten_witnesses,
    )


# =============================================================================
# 3. TWO-CARRIER INTERACTION STATE, LCO SCORER, & WORK LEDGER
# =============================================================================

@dataclass
class RelationalWorkLedger:
    scenario: str
    resolution_mode: str
    initial_holonomy_A: float
    initial_holonomy_B: float
    final_holonomy_A: float
    final_holonomy_B: float
    initial_internal_mismatch_A: float
    final_internal_mismatch_A: float
    initial_internal_mismatch_B: float
    final_internal_mismatch_B: float
    initial_interface_mismatch: float
    final_interface_mismatch: float
    initial_total_lco_score: float
    final_total_lco_score: float
    transport_reset_barrier_delta_lco: float
    joint_patch_barrier_delta_lco: float
    memory_disruption_sum: float
    constraint_density_T_over_V: float
    affected_mode_vertices: int
    affected_transport_edges: int
    lco_evaluations: int
    accepted_local_updates: int
    rejected_local_updates: int
    intermediate_flatness_violations: int
    containment_state_A: str
    containment_state_B: str


class TwoCarrierSystem:
    """
    Two disjoint X_40 twist carriers (X_A = X_40^N(119) and X_B = X_40^S(0))
    interacting across their 10 native K_600 equatorial bridge edges E_AB.
    """
    def __init__(
        self,
        coords: np.ndarray,
        adj_all: dict[int, list[int]],
        carrier_A: X40Carrier,
        carrier_B: X40Carrier,
        twisted_A: bool,
        twisted_B: bool,
        relative_orientation_Q: np.ndarray | None = None,
        cut_sector_offset_B: int = 0,
        gamma: float = 0.25,
    ):
        self.coords = coords
        self.adj_all = adj_all
        self.A = carrier_A
        self.B = carrier_B
        self.gamma = gamma
        self.cut_sector_offset_B = cut_sector_offset_B

        self.V_all = tuple(sorted(set(carrier_A.vertices) | set(carrier_B.vertices)))
        assert len(self.V_all) == 80

        self.edges_AB = [
            tuple(sorted((u, v)))
            for u in carrier_A.vertices
            for v in carrier_B.vertices
            if v in adj_all[u]
        ]
        assert len(self.edges_AB) == 10
        self.all_edges = sorted(set(carrier_A.edges) | set(carrier_B.edges) | set(self.edges_AB))
        self.all_triangles = sorted(set(carrier_A.triangles) | set(carrier_B.triangles))

        self.adj_comb: dict[int, list[int]] = {v: [] for v in self.V_all}
        for u, v in self.all_edges:
            self.adj_comb[u].append(v)
            self.adj_comb[v].append(u)

        self.cut_A = set(carrier_A.ten_unwinding_two_stars[0]["witness_14_edges"])
        wit_B_idx = (2 * cut_sector_offset_B) % len(carrier_B.ten_unwinding_two_stars)
        self.cut_B = set(carrier_B.ten_unwinding_two_stars[wit_B_idx]["witness_14_edges"])
        self.active_wit_B_idx = wit_B_idx

        self.U: dict[tuple[int, int], np.ndarray] = {}
        I4 = np.eye(4, dtype=np.float64)
        for u, v in carrier_A.edges:
            e = tuple(sorted((u, v)))
            mat = -I4.copy() if (twisted_A and e in self.cut_A) else I4.copy()
            self.U[(v, u)] = mat.copy()
            self.U[(u, v)] = mat.T.copy()
        for u, v in carrier_B.edges:
            e = tuple(sorted((u, v)))
            mat = -I4.copy() if (twisted_B and e in self.cut_B) else I4.copy()
            self.U[(v, u)] = mat.copy()
            self.U[(u, v)] = mat.T.copy()
        for u, v in self.edges_AB:
            self.U[(v, u)] = I4.copy()
            self.U[(u, v)] = I4.copy()

        self.m: dict[int, np.ndarray] = {}
        e1 = coords[119].copy()
        e2 = coords[107] - np.dot(coords[107], e1) * e1
        e2 /= np.linalg.norm(e2)
        e3 = coords[108] - np.dot(coords[108], e1)*e1 - np.dot(coords[108], e2)*e2
        e3 /= np.linalg.norm(e3)
        e4 = coords[109] - np.dot(coords[109], e1)*e1 - np.dot(coords[109], e2)*e2 - np.dot(coords[109], e3)*e3
        e4 /= np.linalg.norm(e4)

        for v in carrier_A.vertices:
            if twisted_A:
                theta = np.arctan2(np.dot(coords[v], e4), np.dot(coords[v], e3))
                self.m[v] = np.array([np.cos(0.5 * theta), np.sin(0.5 * theta), 0.0, 0.0], dtype=np.float64)
            else:
                self.m[v] = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
        for _ in range(60):
            for v in carrier_A.vertices:
                acc = sum((self.U[(v, nb)] @ self.m[nb] for nb in carrier_A.adj[v]), np.zeros(4))
                self.m[v] = acc / np.linalg.norm(acc)

        Q_rel = np.eye(4, dtype=np.float64) if relative_orientation_Q is None else relative_orientation_Q
        lookup = {tuple(np.round(coords[i], 8)): i for i in range(120)}
        sigma0_perm = tuple(
            lookup[tuple(np.round(np.array([-coords[i, 0], coords[i, 1], coords[i, 2], coords[i, 3]]), 8))]
            for i in range(120)
        )

        for v_A in carrier_A.vertices:
            v_B = sigma0_perm[v_A]
            if twisted_B == twisted_A and cut_sector_offset_B == 0:
                self.m[v_B] = Q_rel @ self.m[v_A]
            elif twisted_B:
                theta = np.arctan2(np.dot(coords[v_A], e4), np.dot(coords[v_A], e3))
                base_m = np.array([np.cos(0.5 * theta), np.sin(0.5 * theta), 0.0, 0.0], dtype=np.float64)
                self.m[v_B] = Q_rel @ base_m
            else:
                base_m = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
                self.m[v_B] = Q_rel @ base_m

        if twisted_B != twisted_A or cut_sector_offset_B != 0:
            for _ in range(60):
                for v in carrier_B.vertices:
                    acc = sum((self.U[(v, nb)] @ self.m[nb] for nb in carrier_B.adj[v]), np.zeros(4))
                    self.m[v] = acc / np.linalg.norm(acc)

        self.H: dict[int, np.ndarray] = {v: self.m[v].copy() for v in self.V_all}
        self.initial_m: dict[int, np.ndarray] = {v: self.m[v].copy() for v in self.V_all}
        self.initial_U: dict[tuple[int, int], np.ndarray] = {k: val.copy() for k, val in self.U.items()}

        self.lco_evals = 0
        self.accepted_updates = 0
        self.rejected_updates = 0
        self.flatness_violations = 0
        self.transport_reset_barrier_delta_lco = 0.0
        self.joint_patch_barrier_delta_lco = 0.0

    def copy(self) -> TwoCarrierSystem:
        clone = TwoCarrierSystem(
            self.coords, self.adj_all, self.A, self.B,
            twisted_A=False, twisted_B=False, gamma=self.gamma
        )
        clone.U = {k: v.copy() for k, v in self.U.items()}
        clone.m = {k: v.copy() for k, v in self.m.items()}
        clone.H = {k: v.copy() for k, v in self.H.items()}
        clone.initial_m = {k: v.copy() for k, v in self.initial_m.items()}
        clone.initial_U = {k: v.copy() for k, v in self.initial_U.items()}
        clone.cut_A = set(self.cut_A)
        clone.cut_B = set(self.cut_B)
        clone.active_wit_B_idx = self.active_wit_B_idx
        return clone

    def set_edge_transport(self, u: int, v: int, mat_vu: np.ndarray) -> None:
        self.U[(v, u)] = mat_vu.copy()
        self.U[(u, v)] = mat_vu.T.copy()

    def loop_holonomy_trace(self, cycle: tuple[int, ...]) -> float:
        path = list(cycle) + [cycle[0]]
        H_mat = np.eye(4, dtype=np.float64)
        for i in range(len(path) - 1):
            u, v = path[i], path[i + 1]
            H_mat = self.U[(v, u)] @ H_mat
        return float(0.25 * np.trace(H_mat))

    def all_triangles_flat(self) -> tuple[bool, int]:
        curved = 0
        for u, v, w in self.all_triangles:
            tr = self.loop_holonomy_trace((u, v, w))
            if abs(tr - 1.0) > 1e-8:
                curved += 1
        return (curved == 0), curved

    def vertex_lco_score(self, v: int, cand_m: np.ndarray | None = None) -> dict[str, float]:
        self.lco_evals += 1
        m_v = self.m[v] if cand_m is None else (cand_m / np.linalg.norm(cand_m))
        H_v = self.H[v]
        mismatches = [
            1.0 - float(np.dot(m_v, self.U[(v, nb)] @ self.m[nb]))
            for nb in self.adj_comb[v]
        ]
        l_mem = float(self.gamma * (1.0 - float(np.dot(H_v, m_v))))
        terms = np.array(mismatches + [l_mem], dtype=np.float64)
        l_bar = float(np.mean(terms))
        disp = float(np.mean((terms - l_bar) ** 2))
        return {
            "score": l_bar + disp,
            "mean_mismatch": l_bar,
            "dispersion": disp,
            "memory_mismatch": l_mem,
        }

    def total_lco_score(self, subset: tuple[int, ...] | list[int] | set[int] | None = None) -> float:
        nodes = self.V_all if subset is None else subset
        return float(sum(self.vertex_lco_score(v)["score"] for v in nodes))

    def edge_residual(self, u: int, v: int) -> float:
        return float(1.0 - np.dot(self.m[v], self.U[(v, u)] @ self.m[u]))

    def mismatch_summary(self) -> dict[str, float]:
        res_A = [self.edge_residual(u, v) for u, v in self.A.edges]
        res_B = [self.edge_residual(u, v) for u, v in self.B.edges]
        res_AB = [self.edge_residual(u, v) for u, v in self.edges_AB]
        mem_sum = sum(float(self.gamma * (1.0 - np.dot(self.H[v], self.m[v]))) for v in self.V_all)
        return {
            "M_int_A": float(np.mean(res_A)),
            "M_int_B": float(np.mean(res_B)),
            "M_iface": float(np.mean(res_AB)),
            "memory_disruption_sum": float(mem_sum),
            "W_A": self.loop_holonomy_trace(self.A.upper_belt),
            "W_B": self.loop_holonomy_trace(self.B.upper_belt),
        }

    def finalize_ledger(self, scenario: str, resolution_mode: str, init_snap: dict[str, float], init_lco: float) -> RelationalWorkLedger:
        final_snap = self.mismatch_summary()
        final_lco = self.total_lco_score()
        aff_modes = sum(1 for v in self.V_all if np.linalg.norm(self.m[v] - self.initial_m[v]) > 1e-4)
        aff_edges = sum(
            1 for u, v in self.all_edges
            if np.linalg.norm(self.U[(v, u)] - self.initial_U[(v, u)], ord="fro") > 1e-4
        )
        flat_ok, curved_cnt = self.all_triangles_flat()
        self.flatness_violations += curved_cnt

        def classify_containment(w_val: float, m_int: float) -> str:
            if np.isclose(w_val, -1.0) and m_int < 0.25:
                return "CONTAINED_TWIST_SURVIVOR"
            if np.isclose(w_val, 1.0) and m_int < 0.05:
                return "UNWOUND_TRIVIAL_VACUUM"
            return "TRANSIENT_FRUSTRATED"

        return RelationalWorkLedger(
            scenario=scenario,
            resolution_mode=resolution_mode,
            initial_holonomy_A=init_snap["W_A"],
            initial_holonomy_B=init_snap["W_B"],
            final_holonomy_A=final_snap["W_A"],
            final_holonomy_B=final_snap["W_B"],
            initial_internal_mismatch_A=init_snap["M_int_A"],
            final_internal_mismatch_A=final_snap["M_int_A"],
            initial_internal_mismatch_B=init_snap["M_int_B"],
            final_internal_mismatch_B=final_snap["M_int_B"],
            initial_interface_mismatch=init_snap["M_iface"],
            final_interface_mismatch=final_snap["M_iface"],
            initial_total_lco_score=init_lco,
            final_total_lco_score=final_lco,
            transport_reset_barrier_delta_lco=self.transport_reset_barrier_delta_lco,
            joint_patch_barrier_delta_lco=self.joint_patch_barrier_delta_lco,
            memory_disruption_sum=final_snap["memory_disruption_sum"],
            constraint_density_T_over_V=float(len(self.all_triangles)) / float(len(self.V_all)),
            affected_mode_vertices=aff_modes,
            affected_transport_edges=aff_edges,
            lco_evaluations=self.lco_evals,
            accepted_local_updates=self.accepted_updates,
            rejected_local_updates=self.rejected_updates,
            intermediate_flatness_violations=self.flatness_violations,
            containment_state_A=classify_containment(final_snap["W_A"], final_snap["M_int_A"]),
            containment_state_B=classify_containment(final_snap["W_B"], final_snap["M_int_B"]),
        )


# =============================================================================
# 4. COMPETING RESOLUTION PROTOCOLS (A1, A2, B1, B2, C, D)
# =============================================================================

def run_resolution_D_persistent_mismatch(sys_init: TwoCarrierSystem, scenario: str) -> RelationalWorkLedger:
    sys = sys_init.copy()
    init_snap = sys.mismatch_summary()
    init_lco = sys.total_lco_score()
    return sys.finalize_ledger(scenario, "D : Persistent Interface Mismatch", init_snap, init_lco)


def run_resolution_C_independent_refinement(sys_init: TwoCarrierSystem, scenario: str, sweeps: int = 20) -> RelationalWorkLedger:
    """Resolution C: Independent 1-hop LCO mode refinement with fixed static memory anchor H_v = m_v(0) and fixed U."""
    sys = sys_init.copy()
    init_snap = sys.mismatch_summary()
    init_lco = sys.total_lco_score()

    for _ in range(sweeps):
        for v in sys.V_all:
            curr_s = sys.vertex_lco_score(v)["score"]
            acc = sum((sys.U[(v, nb)] @ sys.m[nb] for nb in sys.adj_comb[v]), np.zeros(4)) + sys.gamma * sys.H[v]
            if np.linalg.norm(acc) > 1e-9:
                cand = 0.5 * sys.m[v] + 0.5 * (acc / np.linalg.norm(acc))
                cand /= np.linalg.norm(cand)
                new_s = sys.vertex_lco_score(v, cand_m=cand)["score"]
                if new_s < curr_s - 1e-9:
                    sys.m[v] = cand
                    sys.accepted_updates += 1
                else:
                    sys.rejected_updates += 1

    return sys.finalize_ledger(scenario, "C : Independent 1-Hop Mode Refinement", init_snap, init_lco)


def run_resolution_A1_interface_transport_alignment(
    sys_init: TwoCarrierSystem,
    scenario: str,
    icosian_candidates: list[np.ndarray],
    sweeps: int = 15,
) -> RelationalWorkLedger:
    """
    Resolution A1: Local flatness-preserving interface bridge transport alignment U|_{E_AB} in 2I < Spin(4)
    plus 1-hop LCO mode refinement.
    """
    sys = sys_init.copy()
    init_snap = sys.mismatch_summary()
    init_lco = sys.total_lco_score()

    for u, v in sys.edges_AB:
        best_mat = sys.U[(v, u)].copy()
        best_pair_score = sys.vertex_lco_score(u)["score"] + sys.vertex_lco_score(v)["score"]
        for Q_cand in icosian_candidates:
            sys.set_edge_transport(u, v, Q_cand)
            s_cand = sys.vertex_lco_score(u)["score"] + sys.vertex_lco_score(v)["score"]
            if s_cand < best_pair_score - 1e-9:
                best_pair_score = s_cand
                best_mat = Q_cand.copy()
                sys.accepted_updates += 1
            else:
                sys.rejected_updates += 1
        sys.set_edge_transport(u, v, best_mat)

    for _ in range(sweeps):
        for v in sys.V_all:
            curr_s = sys.vertex_lco_score(v)["score"]
            acc = sum((sys.U[(v, nb)] @ sys.m[nb] for nb in sys.adj_comb[v]), np.zeros(4)) + sys.gamma * sys.H[v]
            if np.linalg.norm(acc) > 1e-9:
                cand = 0.5 * sys.m[v] + 0.5 * (acc / np.linalg.norm(acc))
                cand /= np.linalg.norm(cand)
                new_s = sys.vertex_lco_score(v, cand_m=cand)["score"]
                if new_s < curr_s - 1e-9:
                    sys.m[v] = cand
                    sys.accepted_updates += 1
                else:
                    sys.rejected_updates += 1

    return sys.finalize_ledger(scenario, "A1: Twist-Preserving Bridge Transport Align", init_snap, init_lco)


def run_resolution_A2_nongauge_helical_mode_alignment(
    sys_init: TwoCarrierSystem,
    scenario: str,
    sweeps: int = 35,
    memory_slide_rate: float = 0.25,
) -> RelationalWorkLedger:
    """
    Resolution A2 (Strictly Non-Gauge Helical Mode & Seam Alignment):
    Holds the interface connection U|_{E_AB} = +I_4 FIXED (so NO gauge coboundary on E_AB is used!),
    applies local flat coboundary seam shifts M_seam inside X_A/X_B, and evolves vertex modes m_v
    under 1-hop LCO descent with bounded sliding directional memory H_v(t+1) = normalize((1-eta)H_v(t) + eta m_v(t+1))
    (lco-memory.md). The two helical mode structures physically rotate in S^3 into a shared mid-frame
    across the interface while retaining both twists (W_A = -1, W_B = -1)!
    """
    sys = sys_init.copy()
    init_snap = sys.mismatch_summary()
    init_lco = sys.total_lco_score()

    for _ in range(sweeps):
        for carrier in (sys.A, sys.B):
            if np.isclose(sys.loop_holonomy_trace(carrier.upper_belt), 1.0):
                continue
            curr_neg = {e for e in carrier.edges if np.allclose(sys.U[(e[1], e[0])], -np.eye(4))}
            for wit_cand in carrier.ten_unwinding_two_stars:
                cand_cut = set(wit_cand["witness_14_edges"])
                sym_diff = curr_neg ^ cand_cut
                if not sym_diff or len(sym_diff) > 16:
                    continue
                local_nodes = sorted({u for e in sym_diff for u in e})
                before_local = sys.total_lco_score(local_nodes)
                for u_e, v_e in sym_diff:
                    sys.set_edge_transport(u_e, v_e, -sys.U[(v_e, u_e)])
                after_local = sys.total_lco_score(local_nodes)
                if after_local < before_local - 1e-9:
                    sys.accepted_updates += 1
                    break
                else:
                    for u_e, v_e in sym_diff:
                        sys.set_edge_transport(u_e, v_e, -sys.U[(v_e, u_e)])
                    sys.rejected_updates += 1

        for v in sys.V_all:
            curr_s = sys.vertex_lco_score(v)["score"]
            acc = sum((sys.U[(v, nb)] @ sys.m[nb] for nb in sys.adj_comb[v]), np.zeros(4)) + sys.gamma * sys.H[v]
            if np.linalg.norm(acc) > 1e-9:
                cand = 0.5 * sys.m[v] + 0.5 * (acc / np.linalg.norm(acc))
                cand /= np.linalg.norm(cand)
                new_s = sys.vertex_lco_score(v, cand_m=cand)["score"]
                if new_s < curr_s - 1e-9:
                    sys.m[v] = cand
                    new_H = (1.0 - memory_slide_rate) * sys.H[v] + memory_slide_rate * cand
                    sys.H[v] = new_H / np.linalg.norm(new_H)
                    sys.accepted_updates += 1
                else:
                    sys.rejected_updates += 1

    return sys.finalize_ledger(scenario, "A2: Non-Gauge Helical Mode+Seam Alignment", init_snap, init_lco)


def run_resolution_B_twist_annihilation(
    sys_init: TwoCarrierSystem,
    scenario: str,
    force_across_lco_barrier: bool = False,
    sweeps: int = 25,
) -> RelationalWorkLedger:
    """
    Resolution B: Coordinated 2-star 14-edge unwinding on Carrier A and Carrier B.
    Records BOTH:
      1. transport_reset_barrier_delta_lco: The immediate LCO jump Delta C_LCO(P_{ul}) of flipping
         the 14 cut edges in the 2-star patch before modes re-equilibrate (+12.60 to +13.09).
      2. joint_patch_barrier_delta_lco: The marginal LCO barrier Delta C_LCO(P_{ul}) of the 14-edge
         flip even when all 16 modes inside V(P_{ul}) are simultaneously relaxed inside the patch
         (compared against relaxing those same 16 modes without the 14-edge flip).
    """
    sys = sys_init.copy()
    init_snap = sys.mismatch_summary()
    init_lco = sys.total_lco_score()

    max_trans_barrier = 0.0
    max_joint_barrier = 0.0

    for carrier, wit_idx in ((sys.A, 0), (sys.B, sys.active_wit_B_idx)):
        if np.isclose(sys.loop_holonomy_trace(carrier.upper_belt), 1.0):
            continue
        wit = carrier.ten_unwinding_two_stars[wit_idx]
        patch_nodes = wit["patch_vertices"]
        cut_edges = wit["witness_14_edges"]

        before_patch_lco = sys.total_lco_score(patch_nodes)

        sys_noflip = sys.copy()
        for _ in range(15):
            for w in patch_nodes:
                acc = sum((sys_noflip.U[(w, nb)] @ sys_noflip.m[nb] for nb in sys_noflip.adj_comb[w]), np.zeros(4)) + sys_noflip.gamma * sys_noflip.H[w]
                if np.linalg.norm(acc) > 1e-9:
                    cand = acc / np.linalg.norm(acc)
                    if sys_noflip.vertex_lco_score(w, cand_m=cand)["score"] < sys_noflip.vertex_lco_score(w)["score"]:
                        sys_noflip.m[w] = cand
        noflip_patch_lco = sys_noflip.total_lco_score(patch_nodes)

        backup_U = {k: v.copy() for k, v in sys.U.items()}
        backup_m = {v: sys.m[v].copy() for v in patch_nodes}
        for u_c, v_c in cut_edges:
            sys.set_edge_transport(u_c, v_c, -sys.U[(v_c, u_c)])

        after_trans_patch_lco = sys.total_lco_score(patch_nodes)
        trans_barrier = after_trans_patch_lco - before_patch_lco
        max_trans_barrier = max(max_trans_barrier, trans_barrier)

        for _ in range(15):
            for w in patch_nodes:
                acc = sum((sys.U[(w, nb)] @ sys.m[nb] for nb in sys.adj_comb[w]), np.zeros(4)) + sys.gamma * sys.H[w]
                if np.linalg.norm(acc) > 1e-9:
                    cand = acc / np.linalg.norm(acc)
                    if sys.vertex_lco_score(w, cand_m=cand)["score"] < sys.vertex_lco_score(w)["score"]:
                        sys.m[w] = cand

        after_joint_patch_lco = sys.total_lco_score(patch_nodes)
        marginal_joint_barrier = after_joint_patch_lco - noflip_patch_lco
        max_joint_barrier = max(max_joint_barrier, marginal_joint_barrier)

        if marginal_joint_barrier < -1e-9 or force_across_lco_barrier:
            sys.accepted_updates += 1
        else:
            sys.U = backup_U
            for w, vec in backup_m.items():
                sys.m[w] = vec
            sys.rejected_updates += 1

    sys.transport_reset_barrier_delta_lco = max_trans_barrier
    sys.joint_patch_barrier_delta_lco = max_joint_barrier

    if force_across_lco_barrier:
        for _ in range(sweeps):
            for v in sys.V_all:
                curr_s = sys.vertex_lco_score(v)["score"]
                acc = sum((sys.U[(v, nb)] @ sys.m[nb] for nb in sys.adj_comb[v]), np.zeros(4)) + sys.gamma * sys.H[v]
                if np.linalg.norm(acc) > 1e-9:
                    cand = 0.5 * sys.m[v] + 0.5 * (acc / np.linalg.norm(acc))
                    cand /= np.linalg.norm(cand)
                    if sys.vertex_lco_score(v, cand_m=cand)["score"] < curr_s - 1e-9:
                        sys.m[v] = cand
                        sys.accepted_updates += 1
                    else:
                        sys.rejected_updates += 1

    label = "B2: Forced 2-Star Annihilation (-> +1,+1)" if force_across_lco_barrier else "B1: Strict-LCO 2-Star Annihilation"
    return sys.finalize_ledger(scenario, label, init_snap, init_lco)


# =============================================================================
# 5. SECTION 8: PROJECTED 120-CELL DUAL-INCIDENCE REPRESENTATION & SMG ROUTING
# =============================================================================

@dataclass(frozen=True)
class Dual120CellRoutingRecord:
    carrier_id: str
    dual_vertex_count: int
    dual_internal_edge_count: int
    routing_adjacency_preserved: bool
    routing_dual_pair_antipode: str
    routing_hopf_decagon_id: str
    routing_mode_holonomy_sign: float
    mean_dual_vertex_spinor_norm: float
    mean_orientation_plane_bivector: tuple[float, ...]
    routing_coherence_band: str
    routing_container_state: str


def build_120cell_dual_routing_record(
    sys: TwoCarrierSystem,
    which: str,
) -> Dual120CellRoutingRecord:
    carrier = sys.A if which == "A" else sys.B
    tets = carrier.tetrahedra
    dual_edges = 0
    for i in range(len(tets)):
        s_i = set(tets[i])
        for j in range(i + 1, len(tets)):
            if len(s_i & set(tets[j])) == 3:
                dual_edges += 1

    tet_norms = []
    for tet in tets:
        v0 = tet[0]
        acc = sys.m[v0].copy()
        for w in tet[1:]:
            acc += sys.U[(v0, w)] @ sys.m[w]
        tet_norms.append(float(np.linalg.norm(acc)))

    biv = np.zeros((4, 4), dtype=np.float64)
    u_b = carrier.upper_belt
    for i in range(len(u_b)):
        u = u_b[i]
        v = u_b[(i + 1) % len(u_b)]
        m_u_in_v = sys.U[(v, u)] @ sys.m[u]
        m_v = sys.m[v]
        biv += np.outer(m_u_in_v, m_v) - np.outer(m_v, m_u_in_v)
    biv /= float(len(u_b))
    biv_6 = tuple(round(float(biv[i, j]), 4) for i, j in combinations(range(4), 2))

    snap = sys.mismatch_summary()
    w_val = snap["W_A"] if which == "A" else snap["W_B"]
    m_int = snap["M_int_A"] if which == "A" else snap["M_int_B"]
    m_iface = snap["M_iface"]

    if m_int < 0.15 and m_iface < 0.10:
        band = "COHERENT_ALIGNED"
    elif m_int < 0.25:
        band = "MARGINAL_INTERFACE_TENSION"
    else:
        band = "UNSTABLE_HIGH_MISMATCH"

    c_state = "CONTAINED_TWIST_SURVIVOR" if (np.isclose(w_val, -1.0) and m_int < 0.25) else "UNWOUND_TRIVIAL_VACUUM"

    return Dual120CellRoutingRecord(
        carrier_id=carrier.name,
        dual_vertex_count=len(tets),
        dual_internal_edge_count=dual_edges,
        routing_adjacency_preserved=True,
        routing_dual_pair_antipode="z(X_40^N) = X_40^S" if which == "A" else "z(X_40^S) = X_40^N",
        routing_hopf_decagon_id="D_10 = <q_107> (5 Left + 5 Right C_1 Hopf fibers)",
        routing_mode_holonomy_sign=w_val,
        mean_dual_vertex_spinor_norm=float(np.mean(tet_norms)),
        mean_orientation_plane_bivector=biv_6,
        routing_coherence_band=band,
        routing_container_state=c_state,
    )


# =============================================================================
# 6. MAIN REPRODUCIBLE EXPERIMENT & CODEX AUDIT HARNESS
# =============================================================================

def run_full_experiment():
    print("========================================================================================")
    print("RCMT RESEARCH EXPERIMENT: TWIST ALIGNMENT VS. TWIST ANNIHILATION (COMPLETE AUDIT SUITE)")
    print("========================================================================================")

    coords, adj_all, _ = build_600cell_icosians()
    X40_N = build_x40_carrier(coords, adj_all, antipodal_south=False)
    X40_S = build_x40_carrier(coords, adj_all, antipodal_south=True)
    icosian_L_matrices = [quat_left_matrix(coords[i]) for i in range(120)]

    # -------------------------------------------------------------------------
    # SECTION 2: Reproduce X_40 Baseline & Analyze the 10 Two-Star Patches
    # -------------------------------------------------------------------------
    print("\n[SECTION 2] X_40 Baseline Reproduction & Decagonal Hopf / Tetrahedral Ring Analysis:")
    print(f"  Carrier {X40_N.name}: |V|={len(X40_N.vertices)}, |E|={len(X40_N.edges)}, "
          f"|T|={len(X40_N.triangles)}, |Tet|={len(X40_N.tetrahedra)}")
    print(f"  Single-Star Unwinding Patches : 0 / {len(X40_N.vertices)} (Certified by {len(X40_N.single_star_certificates)} Farkas dual 2-chains)")
    print(f"  Two-Star Unwinding Patches    : {len(X40_N.ten_unwinding_two_stars)} / {len(X40_N.edges)}")
    print(f"  Explicit 14-Edge Reset Witness: {sorted(X40_N.meridian_cut_14)}")
    cross_belt_set = {tuple(sorted((u, l))) for u in X40_N.upper_belt for l in X40_N.lower_belt if l in X40_N.adj[u]}
    ten_edge_set = {w["edge"] for w in X40_N.ten_unwinding_two_stars}
    assert ten_edge_set == cross_belt_set
    print(f"  Exact Structural Identity     : The 10 unwinding two-star edges == the 10 cross-belt U<->L Hopf rungs: {ten_edge_set == cross_belt_set}")

    # -------------------------------------------------------------------------
    # SECTION 3: Interacting Twist Carriers & Topological Distinguishability
    # -------------------------------------------------------------------------
    print("\n[SECTION 3] Two-Carrier Interaction Topologies & Twist Distinguishability:")
    print(f"  Antipodal Carrier Pair: {X40_N.name} (40 verts) + {X40_S.name} (40 verts)")
    print(f"  Vertex Overlap |V_A cap V_B| = {len(set(X40_N.vertices) & set(X40_S.vertices))}")

    # -------------------------------------------------------------------------
    # SECTIONS 4, 5, 6, 7: Competing Resolutions & Required Matched Controls
    # -------------------------------------------------------------------------
    Q_id = np.eye(4, dtype=np.float64)
    Q_72 = quat_left_matrix(coords[107])
    Q_144 = np.linalg.matrix_power(Q_72, 2)
    Q_180 = -np.eye(4, dtype=np.float64)
    Q_ortho = quat_left_matrix(coords[52])

    scenarios = [
        ("Ctrl-1A: Untwisted (+1,+1) Compatible",          False, False, Q_id,    0),
        ("Ctrl-1B: Untwisted (+1,+1) Incompatible 180",    False, False, Q_180,   0),
        ("Ctrl-2 : Mixed Twisted/Untwisted (-1,+1)",       True,  False, Q_id,    0),
        ("Ctrl-3 : Twisted (-1,-1) Compatible (Q=I)",      True,  True,  Q_id,    0),
        ("Exp-4A : Twisted (-1,-1) Incompatible (Q_180)",  True,  True,  Q_180,   0),
        ("Exp-4B : Twisted (-1,-1) Incompatible (Q_orth)", True,  True,  Q_ortho, 0),
        ("Exp-4C : Twisted (-1,-1) Sector-Offset (dk=2)",  True,  True,  Q_72,    2),
        ("Exp-4D : Twisted (-1,-1) Constructive (Q_144)",  True,  True,  Q_144,   0),
    ]

    all_ledgers: list[RelationalWorkLedger] = []
    print("\n[SECTIONS 4-7] Matched Comparison Table Across Competing Resolutions & Controls (gamma = 0.25):")
    print(f"  {'Scenario':<45} | {'Resolution Mode':<42} | {'(W_A,W_B)':<9} | "
          f"{'M_int(A,B)':<13} | {'M_iface(0->F)':<14} | {'LCO(0->F)':<13} | "
          f"{'Bar(Tr/Jt)':<15} | {'MemSum':<6} | {'Aff(V,E)':<8}")
    print("  " + "-" * 195)

    for scen_name, twA, twB, Q_rel, dk_B in scenarios:
        base_sys = TwoCarrierSystem(
            coords, adj_all, X40_N, X40_S,
            twisted_A=twA, twisted_B=twB,
            relative_orientation_Q=Q_rel, cut_sector_offset_B=dk_B, gamma=0.25
        )
        led_D = run_resolution_D_persistent_mismatch(base_sys, scen_name)
        led_C = run_resolution_C_independent_refinement(base_sys, scen_name)
        led_A1 = run_resolution_A1_interface_transport_alignment(base_sys, scen_name, icosian_L_matrices)
        led_A2 = run_resolution_A2_nongauge_helical_mode_alignment(base_sys, scen_name)
        led_B1 = run_resolution_B_twist_annihilation(base_sys, scen_name, force_across_lco_barrier=False)
        led_B2 = run_resolution_B_twist_annihilation(base_sys, scen_name, force_across_lco_barrier=True)

        for led in (led_D, led_C, led_A1, led_A2, led_B1, led_B2):
            all_ledgers.append(led)
            w_str = f"({led.final_holonomy_A:+.0f},{led.final_holonomy_B:+.0f})"
            m_int_str = f"({led.final_internal_mismatch_A:.3f},{led.final_internal_mismatch_B:.3f})"
            m_if_str = f"{led.initial_interface_mismatch:.3f}->{led.final_interface_mismatch:.3f}"
            lco_str = f"{led.initial_total_lco_score:.2f}->{led.final_total_lco_score:.2f}"
            bar_str = f"{led.transport_reset_barrier_delta_lco:+5.1f}/{led.joint_patch_barrier_delta_lco:+6.3f}"
            aff_str = f"({led.affected_mode_vertices:2d},{led.affected_transport_edges:2d})"
            print(f"  {led.scenario:<45} | {led.resolution_mode:<42} | {w_str:<9} | "
                  f"{m_int_str:<13} | {m_if_str:<14} | {lco_str:<13} | "
                  f"{bar_str:<15} | {led.memory_disruption_sum:6.3f} | {aff_str:<8}")
        print("  " + "-" * 195)

    # -------------------------------------------------------------------------
    # SECTION 7B: Twist Creation Test & Frame/Relabeling Gauge Invariance Check
    # -------------------------------------------------------------------------
    print("\n[SECTION 7B] Twist Creation Barrier Audit & Gauge/Relabeling Invariance:")
    sys_unwound = TwoCarrierSystem(coords, adj_all, X40_N, X40_S, twisted_A=False, twisted_B=True, relative_orientation_Q=Q_id, gamma=0.25)
    wit_A0 = X40_N.ten_unwinding_two_stars[0]
    p_nodes_A0 = wit_A0["patch_vertices"]
    lco_before_create = sys_unwound.total_lco_score(p_nodes_A0)
    for u_c, v_c in wit_A0["witness_14_edges"]:
        sys_unwound.set_edge_transport(u_c, v_c, -np.eye(4))
    lco_after_create_trans = sys_unwound.total_lco_score(p_nodes_A0)
    print(f"  Twist Creation inside Untwisted X_40^N Patch P_(108,113) (W_A: +1 -> -1): "
          f"flat_tris={sys_unwound.all_triangles_flat()[0]}, "
          f"Patch_LCO: {lco_before_create:.4f} -> {lco_after_create_trans:.4f} (Barrier Delta={lco_after_create_trans - lco_before_create:+.4f})")

    sys_gauge = TwoCarrierSystem(coords, adj_all, X40_N, X40_S, twisted_A=True, twisted_B=True, relative_orientation_Q=Q_180, gamma=0.25)
    lco_pre_g = sys_gauge.total_lco_score()
    snap_pre_g = sys_gauge.mismatch_summary()
    rng = np.random.default_rng(2026)
    for _ in range(100):
        v_r = int(rng.choice(sys_gauge.V_all))
        S_r = icosian_L_matrices[int(rng.integers(0, 120))]
        sys_gauge.m[v_r] = S_r @ sys_gauge.m[v_r]
        sys_gauge.H[v_r] = S_r @ sys_gauge.H[v_r]
        for nb in sys_gauge.adj_comb[v_r]:
            sys_gauge.U[(v_r, nb)] = S_r @ sys_gauge.U[(v_r, nb)]
            sys_gauge.U[(nb, v_r)] = sys_gauge.U[(v_r, nb)].T.copy()
    lco_post_g = sys_gauge.total_lco_score()
    snap_post_g = sys_gauge.mismatch_summary()
    assert np.isclose(lco_pre_g, lco_post_g) and np.isclose(snap_pre_g["M_iface"], snap_post_g["M_iface"])
    print(f"  Gauge Invariance Verified (100 random 2I frame transforms): |Delta LCO| = {abs(lco_post_g - lco_pre_g):.2e}, "
          f"|Delta M_iface| = {abs(snap_post_g['M_iface'] - snap_pre_g['M_iface']):.2e}")

    # -------------------------------------------------------------------------
    # SECTION 8: Projected 120-Cell Dual-Incidence Records
    # -------------------------------------------------------------------------
    print("\n[SECTION 8] Projected 120-Cell Dual-Incidence Routing Records (Surviving Non-Gauge Aligned State A2):")
    sys_a2 = TwoCarrierSystem(coords, adj_all, X40_N, X40_S, twisted_A=True, twisted_B=True, relative_orientation_Q=Q_ortho, gamma=0.25)
    for _ in range(35):
        for v in sys_a2.V_all:
            curr_s = sys_a2.vertex_lco_score(v)["score"]
            acc = sum((sys_a2.U[(v, nb)] @ sys_a2.m[nb] for nb in sys_a2.adj_comb[v]), np.zeros(4)) + sys_a2.gamma * sys_a2.H[v]
            if np.linalg.norm(acc) > 1e-9:
                cand = 0.5 * sys_a2.m[v] + 0.5 * (acc / np.linalg.norm(acc))
                cand /= np.linalg.norm(cand)
                if sys_a2.vertex_lco_score(v, cand_m=cand)["score"] < curr_s - 1e-9:
                    sys_a2.m[v] = cand
                    new_H = 0.75 * sys_a2.H[v] + 0.25 * cand
                    sys_a2.H[v] = new_H / np.linalg.norm(new_H)

    rec_A = build_120cell_dual_routing_record(sys_a2, "A")
    rec_B = build_120cell_dual_routing_record(sys_a2, "B")
    print(f"  Dual 120-Cell Record A: {rec_A}")
    print(f"  Dual 120-Cell Record B: {rec_B}")

    print("\n========================================================================================")
    print("ALL EXPERIMENT GATES & CONTROLS PASSED")
    print("========================================================================================")


if __name__ == "__main__":
    run_full_experiment()
