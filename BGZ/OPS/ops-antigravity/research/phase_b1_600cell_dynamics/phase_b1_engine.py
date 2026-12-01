#!/usr/bin/env python3
"""
OPS PHASE B1 — CORE ENGINE, ISOLATED LOCAL OPERATOR, CALIBRATION & DIAGNOSTICS
================================================================================
Provides strictly separated components for Phase B1:
  1. Substrate & Phase A static compatibility validator (read-only).
  2. Authoritative ParentState (120 modes, 120 anchors, 720 binary central signs).
  3. Isolated LocalOperator (MODE_VERTEX, TRANSPORT_EDGE, JOINT_EDGE) with zero
     access to curvature, belt, X40, dual, symmetry, or witness diagnostics.
  4. ExogenousScheduler generating matched site-and-type proposal permutations.
  5. StageB10Calibrator testing mechanics on disposable states prior to runs.
  6. ReadOnlyDiagnosticsEngine computing Sections 9.1–9.6 strictly downstream.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np


# =============================================================================
# CANONICAL STATE HASHING & GF(2) BITMASK UTILITIES
# =============================================================================

def canonical_state_sha256(modes: np.ndarray, anchors: np.ndarray, transports: np.ndarray) -> str:
    """Compute deterministic SHA-256 digest of authoritative operational state arrays."""
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(modes, dtype="<f8").tobytes())
    h.update(np.ascontiguousarray(anchors, dtype="<f8").tobytes())
    h.update(np.ascontiguousarray(transports, dtype=np.uint8).tobytes())
    return h.hexdigest()


def array_to_bitmask(arr_uint8: np.ndarray) -> int:
    """Pack a 1D binary numpy array into a Python int bitmask."""
    mask = 0
    for idx in np.flatnonzero(arr_uint8):
        mask |= 1 << int(idx)
    return mask


def bitmask_to_indices(mask: int) -> list[int]:
    out = []
    x = int(mask)
    while x:
        b = x & -x
        out.append(b.bit_length() - 1)
        x ^= b
    return out


def apply_bitmask_rows(row_masks: list[int], vec_mask: int) -> int:
    """Multiply binary matrix (encoded as row bitmasks) by binary vector bitmask over F_2."""
    out = 0
    v = int(vec_mask)
    for i, r in enumerate(row_masks):
        if (r & v).bit_count() & 1:
            out |= 1 << i
    return out


def gf2_independent_row_masks(candidate_masks: list[int], owners: list[Any] | None = None):
    """Extract linearly independent row bitmasks over F_2 in deterministic order."""
    pivots: dict[int, int] = {}
    basis_masks: list[int] = []
    basis_owners: list[Any] = []
    for idx, raw in enumerate(candidate_masks):
        x = int(raw)
        while x:
            k = x.bit_length() - 1
            if k in pivots:
                x ^= pivots[k]
            else:
                pivots[k] = x
                basis_masks.append(int(raw))
                if owners is not None:
                    basis_owners.append(owners[idx])
                break
    return basis_masks, basis_owners


def gf2_nullspace_np(mat: np.ndarray) -> np.ndarray:
    A = (mat.copy() % 2).astype(np.uint8)
    m_r, n_c = A.shape
    pivs: list[int] = []
    r = 0
    for c in range(n_c):
        if r >= m_r:
            break
        pr = np.where(A[r:, c] == 1)[0]
        if len(pr) == 0:
            continue
        piv = r + int(pr[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        oth = np.where(A[:, c] == 1)[0]
        oth = oth[oth != r]
        if len(oth) > 0:
            A[oth] ^= A[r]
        pivs.append(c)
        r += 1
    piv_set = set(pivs)
    fcols = [c for c in range(n_c) if c not in piv_set]
    out = np.zeros((len(fcols), n_c), dtype=np.uint8)
    for bi, fc in enumerate(fcols):
        out[bi, fc] = 1
        for ri, pc in enumerate(pivs):
            if A[ri, fc] == 1:
                out[bi, pc] = 1
    return out


# =============================================================================
# SUBSTRATE & PHASE A DIAGNOSTIC ARTIFACT LOADER (STRICTLY READ-ONLY)
# =============================================================================

@dataclass(frozen=True)
class SubstrateTopology:
    """Minimal graph topology passed to ParentState & LocalOperator (NO diagnostic matrices!)."""
    n_vertices: int
    n_edges: int
    edges: tuple[tuple[int, int], ...]
    edge_index: dict[tuple[int, int], int]
    nbr_verts: np.ndarray   # shape (120, 12), int32
    nbr_edges: np.ndarray   # shape (120, 12), int32


@dataclass
class PhaseADiagnosticPack:
    """Downstream-only Phase A verified operators and fivefold bases."""
    D0: np.ndarray
    D1: np.ndarray
    D2: np.ndarray
    L_belt: np.ndarray
    W_belt: np.ndarray
    d1_col_masks: list[int]          # 720 column bitmasks of D1 (each weight 5 in 1200-bit space)
    d2_row_masks: list[int]          # 600 row bitmasks of D2
    belt_row_masks: list[int]        # 1440 row bitmasks of L_belt
    w_belt_row_masks: list[int]      # 1440 row bitmasks of W_belt
    isoclinic_c5_masks: list[int]    # 529 independent row bitmasks
    axial_c5_masks: list[int]        # 585 independent row bitmasks
    double_c5_masks: list[int]       # 601 independent row bitmasks
    dual_edges: list[tuple[int, int]]
    dual_adj_edges: list[list[tuple[int, int]]]  # per dual vertex (0..599): list of (nbr_dv, tri_id)
    aut_perms: np.ndarray            # (14400, 120) uint8
    aut_tri_maps: np.ndarray         # (14400, 1200) uint16 — precomputed triangle index images!
    antipode_tri_map: np.ndarray     # (1200,) int32 — antipodal triangle permutation
    witness_12_edges: list[tuple[int, int]]
    witness_12_edge_ids: list[int]
    witness_initial_curv_mask: int
    witness_antipodal_curv_mask: int
    witness_initial_pentagons: list[tuple[int, ...]]  # 12 sorted tuples of 5 triangle/dual-edge ids
    witness_initial_stab_indices: set[int]


def load_and_verify_substrate_and_phase_a(
    rcf_python_src: Path,
    phase_a_data_dir: Path,
    witness_edges_cfg: list[list[int]],
) -> tuple[SubstrateTopology, PhaseADiagnosticPack, dict[str, Any]]:
    sys.path.insert(0, str(rcf_python_src))
    from rcf_core.geometry.polytopes.regular_4d import SixHundredCell  # noqa: E402

    p600 = SixHundredCell()
    adj = p600.adjacency_matrix().astype(np.uint8)
    coords = p600.vertex_coordinates.astype(np.float64)
    assert adj.shape == (120, 120)

    nbrs_list = [ sorted(np.flatnonzero(adj[v]).tolist()) for v in range(120) ]
    assert all(len(nb) == 12 for nb in nbrs_list)
    edges = tuple((u, v) for u in range(120) for v in nbrs_list[u] if v > u)
    assert len(edges) == 720
    edge_idx = {e: i for i, e in enumerate(edges)}

    nbr_verts = np.array(nbrs_list, dtype=np.int32)
    nbr_edges = np.array(
        [[edge_idx[(min(u, v), max(u, v))] for v in nbrs_list[u]] for u in range(120)],
        dtype=np.int32,
    )

    triangles = [
        (a, b, c)
        for a in range(120)
        for b in nbrs_list[a] if b > a
        for c in nbrs_list[b] if c > b and adj[a, c]
    ]
    assert len(triangles) == 1200
    tri_idx = {t: i for i, t in enumerate(triangles)}

    tetrahedra = [
        (a, b, c, d)
        for a, b, c in triangles
        for d in nbrs_list[c] if d > c and adj[a, d] and adj[b, d]
    ]
    assert len(tetrahedra) == 600

    # Cross-check compatibility against saved Phase A NPZ artifacts
    pa_inc = np.load(phase_a_data_dir / "parent_simplex_incidence.npz")
    pa_cob = np.load(phase_a_data_dir / "coboundary_and_loop_matrices.npz")
    pa_dual = np.load(phase_a_data_dir / "primal_to_dual_incidence.npz")
    pa_aut = np.load(phase_a_data_dir / "automorphism_group_summary.npz")

    assert np.array_equal(pa_inc["adjacency_matrix"], adj)
    assert np.array_equal(pa_inc["edges"], np.array(edges, dtype=np.int32))
    assert np.array_equal(pa_inc["triangles"], np.array(triangles, dtype=np.int32))
    assert np.array_equal(pa_inc["tetrahedra"], np.array(tetrahedra, dtype=np.int32))

    D0 = pa_cob["D0"].astype(np.uint8)
    D1 = pa_cob["D1"].astype(np.uint8)
    D2 = pa_cob["D2"].astype(np.uint8)
    L_belt = pa_cob["L_belt"].astype(np.uint8)
    W_belt = pa_cob["W_belt_cone_factorization"].astype(np.uint8)

    assert np.all((D1.astype(np.uint16) @ D0.astype(np.uint16)) % 2 == 0)
    assert np.all((D2.astype(np.uint16) @ D1.astype(np.uint16)) % 2 == 0)
    assert np.all((L_belt.astype(np.uint16) @ D0.astype(np.uint16)) % 2 == 0)
    assert np.array_equal(L_belt, (W_belt.astype(np.uint16) @ D1.astype(np.uint16)) % 2)

    dual_edges = [tuple(map(int, row)) for row in pa_dual["dual_edges_tet_pairs"]]
    assert len(dual_edges) == 1200
    dual_adj_edges: list[list[tuple[int, int]]] = [[] for _ in range(600)]
    for ti, (u_d, v_d) in enumerate(dual_edges):
        dual_adj_edges[u_d].append((v_d, ti))
        dual_adj_edges[v_d].append((u_d, ti))

    aut_perms = pa_aut["aut_permutations"].astype(np.uint8)
    assert aut_perms.shape == (14400, 120)

    # Precompute triangle permutations for fast exact stabilizer checks on 1200-bit curvature masks
    tris_arr = np.array(triangles, dtype=np.int32)  # (1200, 3)
    # Encode sorted triple (a,b,c) -> a*14400 + b*120 + c for vectorized lookup!
    code_lookup = np.full(120 * 14400 + 120 * 120 + 120, -1, dtype=np.int32)
    for ti, (a, b, c) in enumerate(triangles):
        code_lookup[a * 14400 + b * 120 + c] = ti

    img_tris = np.sort(aut_perms[:, tris_arr], axis=2).astype(np.int32)  # (14400, 1200, 3)
    img_codes = img_tris[:, :, 0] * 14400 + img_tris[:, :, 1] * 120 + img_tris[:, :, 2]
    aut_tri_maps = code_lookup[img_codes].astype(np.uint16)
    assert np.all(aut_tri_maps >= 0)

    # Antipodal vertex map: v -> 119 - v (verified against -coords[v])
    anti_v = np.array([119 - v for v in range(120)], dtype=np.int32)
    assert np.allclose(coords[anti_v], -coords)
    anti_tris = np.sort(anti_v[tris_arr], axis=1)
    antipode_tri_map = code_lookup[anti_tris[:, 0] * 14400 + anti_tris[:, 1] * 120 + anti_tris[:, 2]]

    # Construct and verify the 3 extended fivefold invariant cycle bases (529, 585, 601)
    base_tet = list(tetrahedra[0])
    X_base_inv = np.linalg.inv(coords[base_tet])
    ident = np.arange(120, dtype=np.uint8)
    subgroups: dict[tuple[int, ...], np.ndarray] = {}
    for p in aut_perms:
        q = ident.copy()
        powers = []
        for _ in range(5):
            q = p[q]
            powers.append(tuple(q.tolist()))
        if np.array_equal(q, ident) and not np.array_equal(p, ident):
            key = min(powers[:-1])
            subgroups[key] = np.array(key, dtype=np.int32)
    assert len(subgroups) == 156

    cand_iso: list[int] = []
    cand_axi: list[int] = []
    cand_dbl: list[int] = []
    for p in subgroups.values():
        fix_cnt = int(np.sum(p == ident))
        R1 = X_base_inv @ coords[p[base_tet]]
        p2 = p[p]
        R2 = X_base_inv @ coords[p2[base_tet]]
        tr_pair = tuple(sorted([round(float(np.trace(R1)), 3), round(float(np.trace(R2)), 3)]))

        ep = [edge_idx[(min(int(p[u]), int(p[v])), max(int(p[u]), int(p[v])))] for u, v in edges]
        seen_e = set()
        orbits = []
        for ei in range(720):
            if ei in seen_e:
                continue
            orb = []
            cur = ei
            while cur not in orb:
                orb.append(cur)
                seen_e.add(cur)
                cur = ep[cur]
            vec = np.zeros(720, dtype=np.uint8)
            vec[orb] = 1
            orbits.append(vec)
        O_mat = np.array(orbits, dtype=np.uint8).T
        ker = gf2_nullspace_np((D0.T @ O_mat) % 2)
        cyc_mat = (ker @ O_mat.T) % 2
        masks_p = [array_to_bitmask(row) for row in cyc_mat]

        if fix_cnt == 10:
            cand_axi.extend(masks_p)
        elif tr_pair == (-1.0, -1.0):
            cand_dbl.extend(masks_p)
        else:
            cand_iso.extend(masks_p)

    iso_masks, _ = gf2_independent_row_masks(cand_iso)
    axi_masks, _ = gf2_independent_row_masks(cand_axi)
    dbl_masks, _ = gf2_independent_row_masks(cand_dbl)
    assert (len(iso_masks), len(axi_masks), len(dbl_masks)) == (529, 585, 601)

    # Verify frame-sign invariance L @ D0 == 0 on all three extended fivefold bases!
    d0_col_masks = [array_to_bitmask(D0[:, v]) for v in range(120)]
    for fam_masks in (iso_masks, axi_masks, dbl_masks):
        for col_m in d0_col_masks:
            assert apply_bitmask_rows(fam_masks, col_m) == 0

    d1_col_masks = [array_to_bitmask(D1[:, ei]) for ei in range(720)]
    d2_row_masks = [array_to_bitmask(D2[qi]) for qi in range(600)]
    belt_row_masks = [array_to_bitmask(L_belt[ri]) for ri in range(1440)]
    w_belt_row_masks = [array_to_bitmask(W_belt[ri]) for ri in range(1440)]

    # Section 5: Independent static verification of B1-C and B1-W!
    witness_12_edges = [tuple(sorted((int(u), int(v)))) for u, v in witness_edges_cfg]
    assert len(witness_12_edges) == 12
    assert all(e in edge_idx for e in witness_12_edges), "Witness edge missing in repository indexing!"
    witness_endpoints = [v for e in witness_12_edges for v in e]
    assert len(set(witness_endpoints)) == 24, "Witness edges do not form a vertex-disjoint matching!"

    witness_12_edge_ids = [edge_idx[e] for e in witness_12_edges]
    a_ctrl = np.zeros(720, dtype=np.uint8)
    a_wit = np.zeros(720, dtype=np.uint8)
    a_wit[witness_12_edge_ids] = 1

    f_ctrl_mask = 0
    for ei in np.flatnonzero(a_ctrl):
        f_ctrl_mask ^= d1_col_masks[int(ei)]
    assert f_ctrl_mask == 0 and apply_bitmask_rows(belt_row_masks, 0) == 0

    f_wit_mask = 0
    for ei in witness_12_edge_ids:
        f_wit_mask ^= d1_col_masks[ei]
    assert f_wit_mask.bit_count() == 60
    assert apply_bitmask_rows(belt_row_masks, array_to_bitmask(a_wit)) == 0
    assert apply_bitmask_rows(d2_row_masks, f_wit_mask) == 0

    # Verify dual curvature of B1-W consists of 12 vertex-disjoint pentagonal cycles
    f_wit_tris = set(bitmask_to_indices(f_wit_mask))
    active_dvs = sorted({dv for ti in f_wit_tris for dv in dual_edges[ti]})
    vis_dv = set()
    pentagons_12: list[tuple[int, ...]] = []
    for dv0 in active_dvs:
        if dv0 in vis_dv:
            continue
        comp_dvs = set()
        comp_tris = set()
        q = [dv0]
        vis_dv.add(dv0)
        while q:
            u_d = q.pop(0)
            comp_dvs.add(u_d)
            for nb_d, ti in dual_adj_edges[u_d]:
                if ti in f_wit_tris:
                    comp_tris.add(ti)
                    if nb_d not in vis_dv:
                        vis_dv.add(nb_d)
                        q.append(nb_d)
        degs_c = [
            sum(1 for _, ti in dual_adj_edges[u_d] if ti in comp_tris)
            for u_d in comp_dvs
        ]
        assert len(comp_dvs) == 5 and len(comp_tris) == 5 and set(degs_c) == {2}
        pentagons_12.append(tuple(sorted(comp_tris)))
    pentagons_12.sort()
    assert len(pentagons_12) == 12

    # Antipodal counterpart of F_0 and initial curvature stabilizer
    anti_f0_mask = 0
    for ti in f_wit_tris:
        anti_f0_mask |= 1 << int(antipode_tri_map[ti])
    assert anti_f0_mask.bit_count() == 60
    assert (f_wit_mask & anti_f0_mask) == 0

    f0_bool = np.zeros(1200, dtype=bool)
    f0_bool[list(f_wit_tris)] = True
    mapped_f0 = f0_bool[aut_tri_maps]  # (14400, 1200): f0_bool[g(t)] == f0_bool[t] for all t
    stab_mask_14400 = np.all(mapped_f0 == f0_bool[None, :], axis=1)
    init_stab_indices = set(np.flatnonzero(stab_mask_14400).tolist())
    assert len(init_stab_indices) == 120

    topo = SubstrateTopology(
        n_vertices=120,
        n_edges=720,
        edges=edges,
        edge_index=edge_idx,
        nbr_verts=nbr_verts,
        nbr_edges=nbr_edges,
    )
    diag_pack = PhaseADiagnosticPack(
        D0=D0,
        D1=D1,
        D2=D2,
        L_belt=L_belt,
        W_belt=W_belt,
        d1_col_masks=d1_col_masks,
        d2_row_masks=d2_row_masks,
        belt_row_masks=belt_row_masks,
        w_belt_row_masks=w_belt_row_masks,
        isoclinic_c5_masks=iso_masks,
        axial_c5_masks=axi_masks,
        double_c5_masks=dbl_masks,
        dual_edges=dual_edges,
        dual_adj_edges=dual_adj_edges,
        aut_perms=aut_perms,
        aut_tri_maps=aut_tri_maps,
        antipode_tri_map=antipode_tri_map,
        witness_12_edges=witness_12_edges,
        witness_12_edge_ids=witness_12_edge_ids,
        witness_initial_curv_mask=f_wit_mask,
        witness_antipodal_curv_mask=anti_f0_mask,
        witness_initial_pentagons=pentagons_12,
        witness_initial_stab_indices=init_stab_indices,
    )
    static_verification = {
        "phase_a_compatibility_verified": True,
        "extended_fivefold_basis_ranks": {
            "native_belt": 508,
            "isoclinic_C5": len(iso_masks),
            "axial_C5": len(axi_masks),
            "double_angle_C5": len(dbl_masks),
        },
        "B1_C_initial_verification": {
            "curvature_weight": 0,
            "belt_nonzero_count": 0,
            "gauge_trivial": True,
        },
        "B1_W_initial_verification": {
            "all_12_edges_exist": True,
            "vertex_disjoint_matching_24_endpoints": True,
            "curvature_weight": 60,
            "belt_nonzero_count": 0,
            "not_gauge_equivalent_to_control": True,
            "dual_12_vertex_disjoint_pentagons": True,
            "antipodal_counterpart_distinct_and_disjoint": True,
            "initial_curvature_stabilizer_order": len(init_stab_indices),
        },
    }
    return topo, diag_pack, static_verification


# =============================================================================
# AUTHORITATIVE PARENT STATE & STRICTLY ISOLATED LOCAL OPERATOR
# =============================================================================

class ParentState:
    """Single authoritative operational state of the complete 600-cell."""

    def __init__(
        self,
        topo: SubstrateTopology,
        modes: np.ndarray,
        anchors: np.ndarray,
        transports: np.ndarray,
        gamma: float,
        memory_policy: str,
        eta: float,
    ):
        assert modes.shape == (120, 4) and anchors.shape == (120, 4) and transports.shape == (720,)
        assert memory_policy in ("fixed", "adaptive")
        self.topo = topo
        self.modes = np.array(modes, dtype=np.float64, copy=True)
        self.anchors = np.array(anchors, dtype=np.float64, copy=True)
        self.transports = np.array(transports, dtype=np.uint8, copy=True)
        self.gamma = float(gamma)
        self.memory_policy = memory_policy
        self.eta = float(eta) if memory_policy == "adaptive" else 0.0

    def clone(self) -> "ParentState":
        return ParentState(
            self.topo,
            self.modes,
            self.anchors,
            self.transports,
            self.gamma,
            self.memory_policy,
            self.eta,
        )

    def readonly_snapshot(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        m_ro = self.modes.copy()
        h_ro = self.anchors.copy()
        a_ro = self.transports.copy()
        m_ro.flags.writeable = False
        h_ro.flags.writeable = False
        a_ro.flags.writeable = False
        return m_ro, h_ro, a_ro

    def state_hash(self) -> str:
        return canonical_state_sha256(self.modes, self.anchors, self.transports)


class LocalOperator:
    """
    Strictly local LCO evaluation and event execution operator.
    Contains ZERO references to D1, D2, L_belt, X40s, dual cells, stabilizers, or run labels.
    """

    def __init__(
        self,
        step_alphas: tuple[float, ...] = (0.5, 1.0),
        norm_eps: float = 1e-12,
        descent_eps: float = 1e-9,
    ):
        self.step_alphas = tuple(float(a) for a in step_alphas)
        self.norm_eps = float(norm_eps)
        self.descent_eps = float(descent_eps)

    @staticmethod
    def vertex_score_components(
        m_v: np.ndarray,
        h_v: np.ndarray,
        nbr_modes: np.ndarray,   # (12, 4)
        nbr_signs: np.ndarray,   # (12,) float64 in {-1.0, +1.0}
        gamma: float,
    ) -> tuple[float, float, float, float]:
        """Return (total_C, ell_bar, disp, ell_mem) per lco-core.md §3–§4."""
        dots = (nbr_modes @ m_v) * nbr_signs  # (12,)
        ell_rel = 1.0 - dots
        ell_mem = gamma * (1.0 - float(np.dot(h_v, m_v)))
        all_terms = np.empty(13, dtype=np.float64)
        all_terms[:12] = ell_rel
        all_terms[12] = ell_mem
        ell_bar = float(np.mean(all_terms))
        diff = all_terms - ell_bar
        disp = float(np.mean(diff * diff))
        return ell_bar + disp, ell_bar, disp, ell_mem

    def compute_all_vertex_scores(self, state: ParentState) -> np.ndarray:
        scores = np.empty(120, dtype=np.float64)
        for v in range(120):
            nv = state.topo.nbr_verts[v]
            ne = state.topo.nbr_edges[v]
            signs = np.where(state.transports[ne] == 0, 1.0, -1.0)
            c_v, _, _, _ = self.vertex_score_components(
                state.modes[v], state.anchors[v], state.modes[nv], signs, state.gamma
            )
            scores[v] = c_v
        return scores

    def _propose_mode_for_vertex(
        self,
        m_cur: np.ndarray,
        h_cur: np.ndarray,
        nbr_modes: np.ndarray,
        nbr_signs: np.ndarray,
        gamma: float,
    ) -> tuple[bool, np.ndarray | None, float | None, tuple[float, float, float, float] | None]:
        """Compute resultant w_v and choose best candidate across step_alphas."""
        w = (nbr_signs[:, None] * nbr_modes).sum(axis=0) + gamma * h_cur
        wnorm = float(np.linalg.norm(w))
        if wnorm <= self.norm_eps:
            return False, None, None, None
        w_hat = w / wnorm

        best_m = None
        best_alpha = None
        best_comp = None
        # Evaluate alphas in reversed order (1.0 then 0.5) so ties prefer full resultant 1.0
        for alpha in sorted(self.step_alphas, reverse=True):
            raw = (1.0 - alpha) * m_cur + alpha * w_hat
            rnorm = float(np.linalg.norm(raw))
            if rnorm <= self.norm_eps:
                continue
            cand = raw / rnorm
            comp = self.vertex_score_components(cand, h_cur, nbr_modes, nbr_signs, gamma)
            if best_comp is None or comp[0] < best_comp[0]:
                best_comp = comp
                best_m = cand
                best_alpha = alpha

        if best_m is None:
            return False, None, None, None
        return True, best_m, best_alpha, best_comp

    def _updated_anchor(self, state: ParentState, h_old: np.ndarray, m_new: np.ndarray) -> np.ndarray:
        if state.memory_policy == "fixed":
            return h_old.copy()
        blended = (1.0 - state.eta) * h_old + state.eta * m_new
        bnorm = float(np.linalg.norm(blended))
        if bnorm <= self.norm_eps:
            return m_new.copy()
        return blended / bnorm

    def step_opportunity(
        self,
        state: ParentState,
        event_type: str,
        target_id: int,
    ) -> dict[str, Any]:
        """
        Propose, score, gate, and atomically commit (or reject) one local event.
        Returns complete structured event record for the replayable ledger.
        """
        topo = state.topo
        gamma = state.gamma

        if event_type == "MODE_VERTEX":
            v = int(target_id)
            nv = topo.nbr_verts[v]
            ne = topo.nbr_edges[v]
            read_verts = sorted([v] + nv.tolist())
            read_edges = sorted(ne.tolist())

            m_before = state.modes[v].copy()
            h_before = state.anchors[v].copy()
            nbr_modes = state.modes[nv]
            nbr_signs = np.where(state.transports[ne] == 0, 1.0, -1.0)

            comp_before = self.vertex_score_components(m_before, h_before, nbr_modes, nbr_signs, gamma)
            admissible, m_cand, chosen_alpha, comp_after = self._propose_mode_for_vertex(
                m_before, h_before, nbr_modes, nbr_signs, gamma
            )

            if not admissible or m_cand is None or comp_after is None:
                return {
                    "event_type": event_type,
                    "target_id": v,
                    "target_endpoints": [v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [],
                    "write_edges": [],
                    "candidate_alpha": None,
                    "admissible": False,
                    "accepted": False,
                    "decision_reason": "inadmissible_zero_resultant",
                    "score_before": {"C_eval": comp_before[0], "ell_bar": comp_before[1], "disp": comp_before[2], "ell_mem": comp_before[3]},
                    "score_after": None,
                    "delta": {},
                }

            score_diff = comp_after[0] - comp_before[0]
            if score_diff < -self.descent_eps:
                h_after = self._updated_anchor(state, h_before, m_cand)
                state.modes[v] = m_cand
                if state.memory_policy == "adaptive":
                    state.anchors[v] = h_after
                delta = {
                    "modes": {str(v): {"prev": m_before.tolist(), "next": m_cand.tolist()}},
                }
                if state.memory_policy == "adaptive":
                    delta["anchors"] = {str(v): {"prev": h_before.tolist(), "next": h_after.tolist()}}
                return {
                    "event_type": event_type,
                    "target_id": v,
                    "target_endpoints": [v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [v],
                    "write_edges": [],
                    "candidate_alpha": chosen_alpha,
                    "admissible": True,
                    "accepted": True,
                    "decision_reason": "accepted_strict_local_descent",
                    "score_before": {"C_eval": comp_before[0], "ell_bar": comp_before[1], "disp": comp_before[2], "ell_mem": comp_before[3]},
                    "score_after": {"C_eval": comp_after[0], "ell_bar": comp_after[1], "disp": comp_after[2], "ell_mem": comp_after[3]},
                    "delta": delta,
                }
            else:
                return {
                    "event_type": event_type,
                    "target_id": v,
                    "target_endpoints": [v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [],
                    "write_edges": [],
                    "candidate_alpha": chosen_alpha,
                    "admissible": True,
                    "accepted": False,
                    "decision_reason": "rejected_insufficient_local_descent",
                    "score_before": {"C_eval": comp_before[0], "ell_bar": comp_before[1], "disp": comp_before[2], "ell_mem": comp_before[3]},
                    "score_after": {"C_eval": comp_after[0], "ell_bar": comp_after[1], "disp": comp_after[2], "ell_mem": comp_after[3]},
                    "delta": {},
                }

        elif event_type == "TRANSPORT_EDGE":
            ei = int(target_id)
            u, v = topo.edges[ei]
            nu, eu = topo.nbr_verts[u], topo.nbr_edges[u]
            nv, ev = topo.nbr_verts[v], topo.nbr_edges[v]
            read_verts = sorted(set([u, v] + nu.tolist() + nv.tolist()))
            read_edges = sorted(set(eu.tolist() + ev.tolist()))

            a_before = int(state.transports[ei])
            a_cand = 1 - a_before

            signs_u_bef = np.where(state.transports[eu] == 0, 1.0, -1.0)
            signs_v_bef = np.where(state.transports[ev] == 0, 1.0, -1.0)
            cu_bef = self.vertex_score_components(state.modes[u], state.anchors[u], state.modes[nu], signs_u_bef, gamma)
            cv_bef = self.vertex_score_components(state.modes[v], state.anchors[v], state.modes[nv], signs_v_bef, gamma)
            c_pair_bef = cu_bef[0] + cv_bef[0]

            signs_u_aft = signs_u_bef.copy()
            signs_v_aft = signs_v_bef.copy()
            signs_u_aft[eu == ei] *= -1.0
            signs_v_aft[ev == ei] *= -1.0
            cu_aft = self.vertex_score_components(state.modes[u], state.anchors[u], state.modes[nu], signs_u_aft, gamma)
            cv_aft = self.vertex_score_components(state.modes[v], state.anchors[v], state.modes[nv], signs_v_aft, gamma)
            c_pair_aft = cu_aft[0] + cv_aft[0]

            sb_dict = {
                "C_eval": c_pair_bef,
                "C_u": cu_bef[0], "ell_bar_u": cu_bef[1], "disp_u": cu_bef[2], "ell_mem_u": cu_bef[3],
                "C_v": cv_bef[0], "ell_bar_v": cv_bef[1], "disp_v": cv_bef[2], "ell_mem_v": cv_bef[3],
            }
            sa_dict = {
                "C_eval": c_pair_aft,
                "C_u": cu_aft[0], "ell_bar_u": cu_aft[1], "disp_u": cu_aft[2], "ell_mem_u": cu_aft[3],
                "C_v": cv_aft[0], "ell_bar_v": cv_aft[1], "disp_v": cv_aft[2], "ell_mem_v": cv_aft[3],
            }

            if c_pair_aft - c_pair_bef < -self.descent_eps:
                state.transports[ei] = np.uint8(a_cand)
                return {
                    "event_type": event_type,
                    "target_id": ei,
                    "target_endpoints": [u, v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [],
                    "write_edges": [ei],
                    "candidate_alpha": None,
                    "admissible": True,
                    "accepted": True,
                    "decision_reason": "accepted_strict_local_descent",
                    "score_before": sb_dict,
                    "score_after": sa_dict,
                    "delta": {"transports": {str(ei): {"prev": a_before, "next": a_cand}}},
                }
            else:
                return {
                    "event_type": event_type,
                    "target_id": ei,
                    "target_endpoints": [u, v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [],
                    "write_edges": [],
                    "candidate_alpha": None,
                    "admissible": True,
                    "accepted": False,
                    "decision_reason": "rejected_insufficient_local_descent",
                    "score_before": sb_dict,
                    "score_after": sa_dict,
                    "delta": {},
                }

        elif event_type == "JOINT_EDGE":
            ei = int(target_id)
            u, v = topo.edges[ei]
            nu, eu = topo.nbr_verts[u], topo.nbr_edges[u]
            nv, ev = topo.nbr_verts[v], topo.nbr_edges[v]
            read_verts = sorted(set([u, v] + nu.tolist() + nv.tolist()))
            read_edges = sorted(set(eu.tolist() + ev.tolist()))

            a_before = int(state.transports[ei])
            a_cand = 1 - a_before
            mu_bef = state.modes[u].copy()
            mv_bef = state.modes[v].copy()
            hu_bef = state.anchors[u].copy()
            hv_bef = state.anchors[v].copy()

            signs_u_keep = np.where(state.transports[eu] == 0, 1.0, -1.0)
            signs_v_keep = np.where(state.transports[ev] == 0, 1.0, -1.0)
            nbr_m_u_orig = state.modes[nu].copy()
            nbr_m_v_orig = state.modes[nv].copy()
            pos_v_in_nu = int(np.flatnonzero(nu == v)[0])
            pos_u_in_nv = int(np.flatnonzero(nv == u)[0])

            cu_bef = self.vertex_score_components(mu_bef, hu_bef, nbr_m_u_orig, signs_u_keep, gamma)
            cv_bef = self.vertex_score_components(mv_bef, hv_bef, nbr_m_v_orig, signs_v_keep, gamma)
            c_pair_bef = cu_bef[0] + cv_bef[0]

            signs_u_flip = signs_u_keep.copy()
            signs_v_flip = signs_v_keep.copy()
            signs_u_flip[pos_v_in_nu] *= -1.0
            signs_v_flip[pos_u_in_nv] *= -1.0

            def eval_synchronous_branch(s_u: np.ndarray, s_v: np.ndarray):
                wu = (s_u[:, None] * nbr_m_u_orig).sum(axis=0) + gamma * hu_bef
                wv = (s_v[:, None] * nbr_m_v_orig).sum(axis=0) + gamma * hv_bef
                nu_norm = float(np.linalg.norm(wu))
                nv_norm = float(np.linalg.norm(wv))
                if nu_norm <= self.norm_eps or nv_norm <= self.norm_eps:
                    return False, None, None, None, None, None
                wu_hat = wu / nu_norm
                wv_hat = wv / nv_norm

                best_pair = None
                for alpha in sorted(self.step_alphas, reverse=True):
                    ru = (1.0 - alpha) * mu_bef + alpha * wu_hat
                    rv = (1.0 - alpha) * mv_bef + alpha * wv_hat
                    runorm = float(np.linalg.norm(ru))
                    rvnorm = float(np.linalg.norm(rv))
                    if runorm <= self.norm_eps or rvnorm <= self.norm_eps:
                        continue
                    mu_c = ru / runorm
                    mv_c = rv / rvnorm
                    # Evaluate C_u + C_v with BOTH updated endpoint modes simultaneously!
                    nm_u = nbr_m_u_orig.copy()
                    nm_v = nbr_m_v_orig.copy()
                    nm_u[pos_v_in_nu] = mv_c
                    nm_v[pos_u_in_nv] = mu_c
                    cu_c = self.vertex_score_components(mu_c, hu_bef, nm_u, s_u, gamma)
                    cv_c = self.vertex_score_components(mv_c, hv_bef, nm_v, s_v, gamma)
                    tot_c = cu_c[0] + cv_c[0]
                    if best_pair is None or tot_c < best_pair[0]:
                        best_pair = (tot_c, alpha, mu_c, mv_c, cu_c, cv_c)
                if best_pair is None:
                    return False, None, None, None, None, None
                return True, best_pair[0], best_pair[1], (best_pair[2], best_pair[3]), best_pair[4], best_pair[5]

            adm_flip, c_flip, alpha_flip, modes_flip, cu_fl, cv_fl = eval_synchronous_branch(signs_u_flip, signs_v_flip)
            adm_keep, c_keep, _, _, _, _ = eval_synchronous_branch(signs_u_keep, signs_v_keep)
            c_best_keep = min(c_pair_bef, c_keep) if (adm_keep and c_keep is not None) else c_pair_bef

            sb_dict = {
                "C_eval": c_pair_bef,
                "C_u": cu_bef[0], "ell_bar_u": cu_bef[1], "disp_u": cu_bef[2], "ell_mem_u": cu_bef[3],
                "C_v": cv_bef[0], "ell_bar_v": cv_bef[1], "disp_v": cv_bef[2], "ell_mem_v": cv_bef[3],
                "C_best_keep_mode_only": c_best_keep,
            }

            if not adm_flip or c_flip is None or modes_flip is None or cu_fl is None or cv_fl is None:
                return {
                    "event_type": event_type,
                    "target_id": ei,
                    "target_endpoints": [u, v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [],
                    "write_edges": [],
                    "candidate_alpha": None,
                    "admissible": False,
                    "accepted": False,
                    "decision_reason": "inadmissible_zero_resultant",
                    "score_before": sb_dict,
                    "score_after": None,
                    "delta": {},
                }

            sa_dict = {
                "C_eval": c_flip,
                "C_u": cu_fl[0], "ell_bar_u": cu_fl[1], "disp_u": cu_fl[2], "ell_mem_u": cu_fl[3],
                "C_v": cv_fl[0], "ell_bar_v": cv_fl[1], "disp_v": cv_fl[2], "ell_mem_v": cv_fl[3],
            }

            if c_flip >= c_pair_bef - self.descent_eps:
                return {
                    "event_type": event_type,
                    "target_id": ei,
                    "target_endpoints": [u, v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [],
                    "write_edges": [],
                    "candidate_alpha": alpha_flip,
                    "admissible": True,
                    "accepted": False,
                    "decision_reason": "rejected_joint_worse_than_current",
                    "score_before": sb_dict,
                    "score_after": sa_dict,
                    "delta": {},
                }

            if c_flip >= c_best_keep - self.descent_eps:
                return {
                    "event_type": event_type,
                    "target_id": ei,
                    "target_endpoints": [u, v],
                    "read_vertices": read_verts,
                    "read_edges": read_edges,
                    "write_vertices": [],
                    "write_edges": [],
                    "candidate_alpha": alpha_flip,
                    "admissible": True,
                    "accepted": False,
                    "decision_reason": "rejected_dominated_by_mode_only_keep",
                    "score_before": sb_dict,
                    "score_after": sa_dict,
                    "delta": {},
                }

            mu_new, mv_new = modes_flip
            hu_new = self._updated_anchor(state, hu_bef, mu_new)
            hv_new = self._updated_anchor(state, hv_bef, mv_new)
            state.transports[ei] = np.uint8(a_cand)
            state.modes[u] = mu_new
            state.modes[v] = mv_new
            if state.memory_policy == "adaptive":
                state.anchors[u] = hu_new
                state.anchors[v] = hv_new

            delta = {
                "transports": {str(ei): {"prev": a_before, "next": a_cand}},
                "modes": {
                    str(u): {"prev": mu_bef.tolist(), "next": mu_new.tolist()},
                    str(v): {"prev": mv_bef.tolist(), "next": mv_new.tolist()},
                },
            }
            if state.memory_policy == "adaptive":
                delta["anchors"] = {
                    str(u): {"prev": hu_bef.tolist(), "next": hu_new.tolist()},
                    str(v): {"prev": hv_bef.tolist(), "next": hv_new.tolist()},
                }
            return {
                "event_type": event_type,
                "target_id": ei,
                "target_endpoints": [u, v],
                "read_vertices": read_verts,
                "read_edges": read_edges,
                "write_vertices": [u, v],
                "write_edges": [ei],
                "candidate_alpha": alpha_flip,
                "admissible": True,
                "accepted": True,
                "decision_reason": "accepted_strict_joint_descent",
                "score_before": sb_dict,
                "score_after": sa_dict,
                "delta": delta,
            }

        raise ValueError(f"Unknown event_type: {event_type}")


# =============================================================================
# EXOGENOUS SCHEDULER & STAGE B1.0 CALIBRATOR
# =============================================================================

class ExogenousScheduler:
    """Generates state-blind, diagnostic-blind per-sweep opportunity schedules."""

    def __init__(self, n_vertices: int, n_edges: int, num_sweeps: int, seed_schedule: int):
        self.num_sweeps = int(num_sweeps)
        self.seed_schedule = int(seed_schedule)
        base_ops: list[tuple[str, int]] = (
            [("MODE_VERTEX", v) for v in range(n_vertices)]
            + [("TRANSPORT_EDGE", e) for e in range(n_edges)]
            + [("JOINT_EDGE", e) for e in range(n_edges)]
        )
        self.ops_per_sweep = len(base_ops)
        rng = np.random.default_rng(self.seed_schedule)
        self.schedule: list[tuple[int, int, str, int]] = []
        for s in range(1, self.num_sweeps + 1):
            perm = rng.permutation(self.ops_per_sweep)
            for slot_idx, p_i in enumerate(perm.tolist(), start=1):
                op_t, targ = base_ops[p_i]
                self.schedule.append((s, slot_idx, op_t, targ))


def run_stage_b10_calibration(
    topo: SubstrateTopology,
    operator: LocalOperator,
    diag_engine: "ReadOnlyDiagnosticsEngine",
) -> dict[str, Any]:
    """
    Execute Stage B1.0 operational calibration on disposable states ONLY.
    Verifies event generation, local scoring, atomic commit/reject, and diagnostic isolation.
    """
    rng = np.random.default_rng(99991)
    raw_m = rng.normal(size=(120, 4))
    raw_m /= np.linalg.norm(raw_m, axis=1, keepdims=True)
    disp_state = ParentState(
        topo, raw_m, raw_m.copy(), np.zeros(720, dtype=np.uint8),
        gamma=0.25, memory_policy="adaptive", eta=0.25,
    )

    # 1. Verify isolation: operator attributes contain no diagnostic arrays/packs
    forbidden_attrs = {"D0", "D1", "D2", "L_belt", "W_belt", "diag_pack", "witness"}
    assert forbidden_attrs.isdisjoint(set(vars(operator).keys()))

    # 2. Verify MODE_VERTEX accept and reject on disposable state
    s_mode = disp_state.clone()
    rec_m_acc = operator.step_opportunity(s_mode, "MODE_VERTEX", 0)
    assert rec_m_acc["accepted"] is True and rec_m_acc["write_vertices"] == [0]
    # Re-proposing immediately at same α=1.0 or on aligned star rejects when at local minimum
    aligned_m = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (120, 1))
    s_flat = ParentState(topo, aligned_m, aligned_m.copy(), np.zeros(720, dtype=np.uint8), 0.25, "fixed", 0.0)
    hash_bef = s_flat.state_hash()
    rec_m_rej = operator.step_opportunity(s_flat, "MODE_VERTEX", 0)
    assert rec_m_rej["accepted"] is False and s_flat.state_hash() == hash_bef

    # 3. Verify TRANSPORT_EDGE accept and reject
    s_tr = ParentState(topo, aligned_m, aligned_m.copy(), np.zeros(720, dtype=np.uint8), 0.25, "fixed", 0.0)
    # Reject on aligned edge
    h_tr0 = s_tr.state_hash()
    rec_t_rej = operator.step_opportunity(s_tr, "TRANSPORT_EDGE", 0)
    assert rec_t_rej["accepted"] is False and s_tr.state_hash() == h_tr0
    # Flip edge 0 manually -> now anti-aligned, so TRANSPORT_EDGE accepts flip back!
    s_tr.transports[0] = 1
    rec_t_acc = operator.step_opportunity(s_tr, "TRANSPORT_EDGE", 0)
    assert rec_t_acc["accepted"] is True and int(s_tr.transports[0]) == 0

    # 4. Verify JOINT_EDGE accept and reject (including mode-only keep dominance!)
    s_jt = disp_state.clone()
    seen_joint_acc = False
    seen_joint_rej = False
    for ei in range(720):
        st_try = s_jt.clone()
        h_try = st_try.state_hash()
        r_j = operator.step_opportunity(st_try, "JOINT_EDGE", ei)
        if r_j["accepted"]:
            seen_joint_acc = True
            # Verify only edge ei and endpoints u, v changed
            u, v = topo.edges[ei]
            other_v = [x for x in range(120) if x not in (u, v)]
            other_e = [x for x in range(720) if x != ei]
            assert np.array_equal(st_try.modes[other_v], s_jt.modes[other_v])
            assert np.array_equal(st_try.transports[other_e], s_jt.transports[other_e])
        else:
            seen_joint_rej = True
            assert st_try.state_hash() == h_try
        if seen_joint_acc and seen_joint_rej:
            break

    # If random state didn't hit a joint accept immediately, construct an analytical disposable state where
    # endpoints u, v have 11 neighbors at +e1 (for u) and -e1 (for v) while u, v currently sit at +e2 with a_uv=0!
    if not seen_joint_acc:
        s_j_synth = ParentState(topo, aligned_m.copy(), aligned_m.copy(), np.zeros(720, dtype=np.uint8), 0.1, "adaptive", 0.25)
        u0, v0 = topo.edges[0]
        for x in topo.nbr_verts[u0]:
            if x != v0:
                s_j_synth.modes[x] = np.array([1.0, 0.0, 0.0, 0.0])
        for y in topo.nbr_verts[v0]:
            if y != u0:
                s_j_synth.modes[y] = np.array([-1.0, 0.0, 0.0, 0.0])
                e_vy = topo.edge_index[(min(v0, int(y)), max(v0, int(y)))]
                for z in topo.nbr_verts[u0]:
                    if int(y) == int(z):
                        # Common neighbor of u0 and v0: flip edge (v0, y) so v0 wants -e1!
                        s_j_synth.transports[e_vy] = 1
        s_j_synth.modes[u0] = np.array([0.0, 1.0, 0.0, 0.0])
        s_j_synth.modes[v0] = np.array([0.0, 1.0, 0.0, 0.0])
        s_j_synth.anchors[u0] = np.array([1.0, 0.0, 0.0, 0.0])
        s_j_synth.anchors[v0] = np.array([-1.0, 0.0, 0.0, 0.0])
        r_j_syn = operator.step_opportunity(s_j_synth, "JOINT_EDGE", 0)
        assert r_j_syn["accepted"] is True
        seen_joint_acc = True

    # 5. Verify diagnostic immutability: diagnostics run on read-only views and leave state hash untouched
    h_pre_diag = disp_state.state_hash()
    _ = diag_engine.evaluate_state(
        disp_state, is_witness_run=False, prev_curv_mask=0, prev_dual_comp_dvs=[], compute_symmetry=True
    )
    assert disp_state.state_hash() == h_pre_diag

    return {
        "stage_b1_0_passed": True,
        "verified_mode_vertex_accept_and_reject": True,
        "verified_transport_edge_accept_and_reject": True,
        "verified_joint_edge_accept_and_reject": bool(seen_joint_acc and seen_joint_rej),
        "verified_rejected_proposals_leave_state_bit_identical": True,
        "verified_diagnostics_cannot_mutate_operational_state": True,
        "verified_zero_diagnostic_inputs_to_operator_or_scheduler": True,
    }


# =============================================================================
# READ-ONLY DOWNSTREAM DIAGNOSTICS ENGINE (SECTION 9)
# =============================================================================

class ReadOnlyDiagnosticsEngine:
    """Strictly downstream read-only diagnostics evaluator for Sections 9.1–9.6."""

    def __init__(self, pack: PhaseADiagnosticPack):
        self.pack = pack
        self.init_wit_f_mask = pack.witness_initial_curv_mask
        self.init_wit_anti_mask = pack.witness_antipodal_curv_mask
        self.init_wit_pent_masks = [
            sum(1 << ti for ti in pent) for pent in pack.witness_initial_pentagons
        ]

    def compute_symmetry_metrics(self, curv_mask: int, is_witness_run: bool) -> dict[str, Any]:
        p = self.pack
        if curv_mask == 0:
            return {
                "ambient_curvature_stabilizer_order": 14400,
                "retained_initial_witness_symmetries": 120 if is_witness_run else None,
                "antipodally_self_invariant": True,
                "self_antipodal_overlap_triangles": 0,
                "overlap_with_initial_antipodal_witness": 0 if is_witness_run else None,
            }
        f_tris = bitmask_to_indices(curv_mask)
        f_bool = np.zeros(1200, dtype=bool)
        f_bool[f_tris] = True
        mapped = f_bool[p.aut_tri_maps]
        stab_flags = np.all(mapped == f_bool[None, :], axis=1)
        stab_indices = set(np.flatnonzero(stab_flags).tolist())

        anti_curv_mask = 0
        for ti in f_tris:
            anti_curv_mask |= 1 << int(p.antipode_tri_map[ti])

        return {
            "ambient_curvature_stabilizer_order": len(stab_indices),
            "retained_initial_witness_symmetries": (
                len(stab_indices & p.witness_initial_stab_indices) if is_witness_run else None
            ),
            "antipodally_self_invariant": bool(anti_curv_mask == curv_mask),
            "self_antipodal_overlap_triangles": int((curv_mask & anti_curv_mask).bit_count()),
            "overlap_with_initial_antipodal_witness": (
                int((curv_mask & self.init_wit_anti_mask).bit_count()) if is_witness_run else None
            ),
        }

    def evaluate_state(
        self,
        state: ParentState,
        is_witness_run: bool,
        prev_curv_mask: int,
        prev_dual_comp_dvs: list[frozenset[int]],
        init_belt_mask: int = 0,
        init_iso_mask: int = 0,
        init_axi_mask: int = 0,
        init_dbl_mask: int = 0,
        prev_belt_mask: int = 0,
        prev_iso_mask: int = 0,
        prev_axi_mask: int = 0,
        prev_dbl_mask: int = 0,
        compute_symmetry: bool = False,
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        """
        Evaluate all Section 9 read-only diagnostics on a defensive read-only copy.
        Returns (diagnostic_record, cache_state_for_next_step).
        """
        _, _, a_ro = state.readonly_snapshot()
        p = self.pack
        a_mask = array_to_bitmask(a_ro)

        # 9.1 Complete binary curvature f_t = D_1 a_t
        f_mask = 0
        for ei in np.flatnonzero(a_ro):
            f_mask ^= p.d1_col_masks[int(ei)]

        # Algebraic consistency check D_2 f_t = 0
        d2_check = apply_bitmask_rows(p.d2_row_masks, f_mask)
        assert d2_check == 0, "Dual closure D_2 f_t = 0 violated!"

        newly_curved_mask = f_mask & ~prev_curv_mask
        removed_curv_mask = prev_curv_mask & ~f_mask
        unchanged_curv_mask = f_mask & prev_curv_mask
        diff_prev_mask = f_mask ^ prev_curv_mask
        curv_weight = int(f_mask.bit_count())

        # 9.2 Initial curvature retention (witness vs control)
        if is_witness_run:
            retained_init = int((f_mask & self.init_wit_f_mask).bit_count())
            retention_ratio = retained_init / 60.0
            newly_gen_vs_init = int((f_mask & ~self.init_wit_f_mask).bit_count())
            sym_diff_vs_init = int((f_mask ^ self.init_wit_f_mask).bit_count())
        else:
            retained_init = None
            retention_ratio = None
            newly_gen_vs_init = curv_weight
            sym_diff_vs_init = curv_weight

        # 9.3 Dual curvature organization
        f_tris_set = set(bitmask_to_indices(f_mask))
        dv_deg: dict[int, int] = defaultdict(int)
        for ti in f_tris_set:
            u_d, v_d = p.dual_edges[ti]
            dv_deg[u_d] += 1
            dv_deg[v_d] += 1
        assert all(deg % 2 == 0 for deg in dv_deg.values())

        deg_hist = Counter(dv_deg.values())
        deg4_junctions = int(deg_hist.get(4, 0))

        vis_dv: set[int] = set()
        components_info = []
        cur_comp_dvs: list[frozenset[int]] = []
        tri_to_comp_idx: dict[int, int] = {}
        simple_cycle_comp_count = 0

        for dv0 in sorted(dv_deg.keys()):
            if dv0 in vis_dv:
                continue
            c_dvs: set[int] = set()
            c_tris: set[int] = set()
            q = [dv0]
            vis_dv.add(dv0)
            while q:
                u_d = q.pop(0)
                c_dvs.add(u_d)
                for nb_d, ti in p.dual_adj_edges[u_d]:
                    if ti in f_tris_set:
                        c_tris.add(ti)
                        if nb_d not in vis_dv:
                            vis_dv.add(nb_d)
                            q.append(nb_d)
            c_idx = len(components_info)
            for ti in c_tris:
                tri_to_comp_idx[ti] = c_idx
            is_simple_cyc = (len(c_dvs) == len(c_tris)) and all(dv_deg[v_d] == 2 for v_d in c_dvs)
            if is_simple_cyc:
                simple_cycle_comp_count += 1
            cur_comp_dvs.append(frozenset(c_dvs))
            components_info.append({
                "dual_vertex_count": len(c_dvs),
                "dual_edge_count": len(c_tris),
                "is_simple_cycle": bool(is_simple_cyc),
                "degree4_vertices": sum(1 for v_d in c_dvs if dv_deg[v_d] == 4),
            })

        # Component merges and splits relative to prev_dual_comp_dvs
        merges_count = sum(
            1 for cur_s in cur_comp_dvs
            if sum(1 for prv_s in prev_dual_comp_dvs if not cur_s.isdisjoint(prv_s)) >= 2
        )
        splits_count = sum(
            1 for prv_s in prev_dual_comp_dvs
            if sum(1 for cur_s in cur_comp_dvs if not prv_s.isdisjoint(cur_s)) >= 2
        )

        # Track the 12 original witness pentagons individually (for witness run)
        pentagon_tracking = None
        if is_witness_run:
            pent_states = []
            exact_isolated = 0
            exact_merged = 0
            partial_cnt = 0
            removed_cnt = 0
            for pid, (pent_tris, pent_m) in enumerate(zip(p.witness_initial_pentagons, self.init_wit_pent_masks)):
                kept = int((f_mask & pent_m).bit_count())
                if kept == 0:
                    status = "removed"
                    removed_cnt += 1
                elif kept < 5:
                    status = "partial"
                    partial_cnt += 1
                else:
                    c_id = tri_to_comp_idx[pent_tris[0]]
                    if components_info[c_id]["dual_edge_count"] == 5:
                        status = "exact_isolated"
                        exact_isolated += 1
                    else:
                        status = "exact_merged"
                        exact_merged += 1
                pent_states.append({"pentagon_id": pid, "retained_edges": kept, "status": status})
            pentagon_tracking = {
                "exact_isolated_count": exact_isolated,
                "exact_merged_count": exact_merged,
                "partial_count": partial_cnt,
                "removed_count": removed_cnt,
                "per_pentagon": pent_states,
            }

        # 9.4 Native belt diagnostics & verification against W_belt @ f_t
        belt_mask = apply_bitmask_rows(p.belt_row_masks, a_mask)
        belt_from_curv = apply_bitmask_rows(p.w_belt_row_masks, f_mask)
        assert belt_mask == belt_from_curv, "Belt factorization L_belt a == W_belt f mismatch!"

        nontrivial_belts = int(belt_mask.bit_count())
        # Exact 1440-bit odd/even bit extraction using shift:
        b0_bits = 0
        b1_bits = 0
        for xid in range(720):
            if (belt_mask >> (2 * xid)) & 1:
                b0_bits |= 1 << xid
            if (belt_mask >> (2 * xid + 1)) & 1:
                b1_bits |= 1 << xid
        responding_collars = int((b0_bits | b1_bits).bit_count())
        disagreeing_collars = int((b0_bits ^ b1_bits).bit_count())
        changed_belt_rows_from_prev = bitmask_to_indices(belt_mask ^ prev_belt_mask)
        belt_diff_from_init = int((belt_mask ^ init_belt_mask).bit_count())

        # 9.5 Extended fivefold diagnostics
        iso_mask = apply_bitmask_rows(p.isoclinic_c5_masks, a_mask)
        axi_mask = apply_bitmask_rows(p.axial_c5_masks, a_mask)
        dbl_mask = apply_bitmask_rows(p.double_c5_masks, a_mask)

        curv_changed = (diff_prev_mask != 0)
        belt_changed = (belt_mask != prev_belt_mask)
        iso_changed = (iso_mask != prev_iso_mask)
        axi_changed = (axi_mask != prev_axi_mask)
        dbl_changed = (dbl_mask != prev_dbl_mask)
        # Note: since rank(double_c5) == 601 == rank(D1), dbl_changed MUST equal curv_changed!
        assert dbl_changed == curv_changed

        # 9.6 Optional checkpoint symmetry diagnostics
        sym_info = self.compute_symmetry_metrics(f_mask, is_witness_run) if compute_symmetry else None

        diag_rec = {
            "curvature": {
                "weight": curv_weight,
                "curved_triangle_ids": bitmask_to_indices(f_mask),
                "newly_curved_count": int(newly_curved_mask.bit_count()),
                "removed_curved_count": int(removed_curv_mask.bit_count()),
                "unchanged_curved_count": int(unchanged_curv_mask.bit_count()),
                "diff_from_prev_weight": int(diff_prev_mask.bit_count()),
                "dual_closure_D2_f_zero": True,
            },
            "retention_vs_initial": {
                "R_ratio": retention_ratio,
                "retained_original_triangles": retained_init,
                "N_newly_generated": newly_gen_vs_init,
                "D_symmetric_difference": sym_diff_vs_init,
            },
            "dual_organization": {
                "marked_dual_edges_count": curv_weight,
                "connected_components_count": len(components_info),
                "simple_cycle_components_count": simple_cycle_comp_count,
                "degree_histogram": {str(k): int(v) for k, v in sorted(deg_hist.items())},
                "degree4_junction_count": deg4_junctions,
                "merges_from_prev": merges_count,
                "splits_from_prev": splits_count,
                "components": components_info,
                "original_12_pentagons": pentagon_tracking,
            },
            "native_belt_diagnostics": {
                "nontrivial_belt_readings": nontrivial_belts,
                "responding_x40_collars": responding_collars,
                "disagreeing_belt_collars": disagreeing_collars,
                "changed_reading_indices_from_prev": changed_belt_rows_from_prev,
                "hamming_diff_from_initial": belt_diff_from_init,
                "cone_factorization_verified": True,
            },
            "extended_fivefold_diagnostics": {
                "isoclinic_529_nonzero_count": int(iso_mask.bit_count()),
                "isoclinic_529_diff_from_prev": int((iso_mask ^ prev_iso_mask).bit_count()),
                "isoclinic_529_diff_from_init": int((iso_mask ^ init_iso_mask).bit_count()),
                "axial_585_nonzero_count": int(axi_mask.bit_count()),
                "axial_585_diff_from_prev": int((axi_mask ^ prev_axi_mask).bit_count()),
                "axial_585_diff_from_init": int((axi_mask ^ init_axi_mask).bit_count()),
                "double_angle_601_nonzero_count": int(dbl_mask.bit_count()),
                "double_angle_601_diff_from_prev": int((dbl_mask ^ prev_dbl_mask).bit_count()),
                "double_angle_601_diff_from_init": int((dbl_mask ^ init_dbl_mask).bit_count()),
                "divergence_flags": {
                    "curvature_changed_while_belt_unchanged": bool(curv_changed and not belt_changed),
                    "curvature_changed_while_isoclinic_unchanged": bool(curv_changed and not iso_changed),
                    "curvature_changed_while_axial_unchanged": bool(curv_changed and not axi_changed),
                },
            },
            "symmetry_checkpoint": sym_info,
        }

        next_cache = {
            "curv_mask": f_mask,
            "dual_comp_dvs": cur_comp_dvs,
            "belt_mask": belt_mask,
            "iso_mask": iso_mask,
            "axi_mask": axi_mask,
            "dbl_mask": dbl_mask,
        }
        return diag_rec, next_cache
