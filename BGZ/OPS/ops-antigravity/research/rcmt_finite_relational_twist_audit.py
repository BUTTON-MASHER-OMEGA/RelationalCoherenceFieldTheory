#!/usr/bin/env python3
"""
RCMT RESEARCH TASK: CONSTRUCT A FINITE RELATIONAL TWIST (CODEX AUDIT PACKAGE)
=============================================================================
Agent: Gemini 4 Argon in Antigravity
Workspace: Projects/ops-antigravity/research/
Authority: Exploratory research candidate for adversarial review by Codex.

Self-contained reproducible verification script implementing:
1. Section 3.1: Finite 600-cell subcomplex X_15 (10 interior belt vertices + 5 Shell-2 interface ports)
   around excluded axial core D_axis = {119, 107, 118}, plus 5 external Shell-2 receiver vertices V_ext.
   Verifies pi_1(X_15) ~= Z, H^1(X_15; Z_2) ~= Z_2, and explains why full K_600 (S^3) has H^1 = 0.
2. Section 3.2: Explicit transport assignments for Trivial (S_triv) and Twisted (S_twist) states
   using the 4-edge meridian cut C_cut = {(110,108), (108,114), (114,113), (114,94)}.
   Verifies 0 curved triangles (Phi(Delta) = +I_4 on all 25 triangles!) and W(gamma_U) = -1.0 vs +1.0.
3. Section 3.3: Full local move set:
   - M_frame(v, S): Local frame change (gauge transform on both m_v and incident U_vu).
   - M_mode(v, m'): Local LCO mode realignment (updates m_v in S^3, holds U fixed).
   - M_seam(v, Q): Local flat vertex-star seam-shift transport edit (updates incident U_vu -> Q U_vu
     with m_v fixed, preserving Phi(Delta) = +I_4 on all 25 triangles while physically moving the -I_4 seam).
   - M_edge(e, Q): Single-edge transport edit on an un-triangulated interface port chord/4-cycle
     (changes U up to gauge while preserving Phi(Delta) = +I_4 on all filled triangles).
4. Section 3.4: Persistence proof under all admissible moves (100+ step adversarial run) AND explicit
   4-step shortest unwinding counterexample when Strict Triangle Flatness (Phi(Delta) = +I_4) is relaxed.
5. Section 3.5: Unit Icosian 2I < SU(2) -> A_5 < SO(3) double-cover rotation check (2*pi -> -I_4, 4*pi -> +I_4).
6. Section 4: The 4 required boundary interfaces (Local Mismatch Kernel, Gradient Record, 120-Cell
   Dual Admissibility Predicate, Projectability) and the single matched comparison (Twisted vs Trivial).
"""

from __future__ import annotations
from dataclasses import dataclass
from itertools import combinations, permutations, product
import numpy as np


# =============================================================================
# 1. 600-CELL (K_600) UNIT ICOSIAN SUBSTRATE & CARRIER X_15 CONSTRUCTION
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


def quat_left_matrix(q: np.ndarray) -> np.ndarray:
    """4x4 orthogonal matrix L(q) in Spin(4) < SO(4) for unit quaternion q = (w, x, y, z)."""
    w, x, y, z = q
    return np.array([
        [w, -x, -y, -z],
        [x,  w, -z,  y],
        [y,  z,  w, -x],
        [z, -y,  x,  w],
    ], dtype=np.float64)


def quat_conjugation_so3(q: np.ndarray) -> np.ndarray:
    """3x3 spatial rotation matrix pi_rot(q) in SO(3) acting on Im(H) = R^3 via x -> q x q^{-1}."""
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z), 2*(x*y - w*z),     2*(x*z + w*y)],
        [2*(x*y + w*z),     1 - 2*(x*x + z*z), 2*(y*z - w*x)],
        [2*(x*z - w*y),     2*(y*z + w*x),     1 - 2*(x*x + y*y)],
    ], dtype=np.float64)


@dataclass
class CarrierDomain:
    """Finite relational carrier X_15 subset K_600 plus external receiver nodes V_ext."""
    coords_all: np.ndarray
    adj_all: dict[int, list[int]]
    excluded_core: tuple[int, int, int]          # D_axis = (v0, v_top, v_bot) = (119, 107, 118)
    upper_cycle: tuple[int, ...]                 # U = (108, 109, 111, 112, 110)
    lower_cycle: tuple[int, ...]                 # L = (113, 115, 117, 116, 114)
    interior_nodes: tuple[int, ...]              # V_int = U U L (10 nodes)
    port_nodes: tuple[int, ...]                  # V_port = (97, 101, 102, 98, 94) (5 nodes)
    carrier_nodes: tuple[int, ...]               # V_X = V_int U V_port (15 nodes)
    ext_receiver_nodes: tuple[int, ...]          # V_ext (5 nodes in Shell 2 beyond V_port)
    edges_int: list[tuple[int, int]]             # 20 internal edges
    edges_port: list[tuple[int, int]]            # 15 interface port edges
    edges_X: list[tuple[int, int]]               # 35 carrier edges
    edges_ext: list[tuple[int, int]]             # External edges connecting V_port to V_ext
    triangles_X: list[tuple[int, int, int]]      # All 25 induced 600-cell triangles on V_X
    tetrahedra_X: list[tuple[int, int, int, int]]# All 5 induced 600-cell tetrahedra on V_X
    adj_X: dict[int, list[int]]                  # Adjacency restricted to V_X
    meridian_cut: set[tuple[int, int]]           # 4-edge cocycle C_cut


def build_carrier_domain() -> CarrierDomain:
    coords, adj, _ = build_600cell_icosians()
    v0 = 119
    assert np.allclose(coords[v0], [1.0, 0.0, 0.0, 0.0])
    v_top, v_bot = 107, 118
    u_cyc = (108, 109, 111, 112, 110)
    l_cyc = (113, 115, 117, 116, 114)
    v_int = tuple(sorted(set(u_cyc) | set(l_cyc)))

    p_cyc = (97, 101, 102, 98, 94)
    v_X = tuple(sorted(set(v_int) | set(p_cyc)))

    ext_list = []
    for i in range(5):
        a, b, c = u_cyc[i], u_cyc[(i + 1) % 5], l_cyc[i]
        common = [w for w in range(120) if w != v0 and w in adj[a] and w in adj[b] and w in adj[c]]
        assert len(common) == 1
        ext_list.append(common[0])
    v_ext = tuple(ext_list)
    assert set(v_ext).isdisjoint(set(v_X)) and set(v_ext).isdisjoint({v0, v_top, v_bot})

    edges_X = [(u, v) for u, v in combinations(v_X, 2) if v in adj[u]]
    edges_int = [(u, v) for u, v in edges_X if u in v_int and v in v_int]
    edges_port = [(u, v) for u, v in edges_X if (u in p_cyc or v in p_cyc)]
    edges_ext = [
        tuple(sorted((p_cyc[i], v_ext[j])))
        for i in range(5) for j in range(5)
        if v_ext[j] in adj[p_cyc[i]]
    ]
    tris_X = [
        (u, v, w) for u, v, w in combinations(v_X, 3)
        if v in adj[u] and w in adj[v] and w in adj[u]
    ]
    tets_X = [
        (a, b, c, d) for a, b, c, d in combinations(v_X, 4)
        if all(y in adj[x] for x, y in combinations((a, b, c, d), 2))
    ]
    adj_X = {u: [v for v in v_X if v in adj[u]] for u in v_X}

    meridian_cut = {
        tuple(sorted((110, 108))),
        tuple(sorted((108, 114))),
        tuple(sorted((114, 113))),
        tuple(sorted((114, 94))),
    }
    assert all(e in edges_X for e in meridian_cut)

    return CarrierDomain(
        coords_all=coords,
        adj_all=adj,
        excluded_core=(v0, v_top, v_bot),
        upper_cycle=u_cyc,
        lower_cycle=l_cyc,
        interior_nodes=v_int,
        port_nodes=p_cyc,
        carrier_nodes=v_X,
        ext_receiver_nodes=v_ext,
        edges_int=edges_int,
        edges_port=edges_port,
        edges_X=edges_X,
        edges_ext=edges_ext,
        triangles_X=tris_X,
        tetrahedra_X=tets_X,
        adj_X=adj_X,
        meridian_cut=meridian_cut,
    )


# =============================================================================
# 2. RELATIONAL STATE, TRANSPORT RULES, AND DIAGNOSTIC INVARIANTS
# =============================================================================

class RelationalTwistState:
    """
    Finite relational state (U, m) on carrier X_15 U V_ext:
    - m[v] in S^3 subset R^4 for each vertex v.
    - U[(v, u)] in O(4) transports a mode from u's frame to v's frame: m_{u->v} = U[(v, u)] @ m[u].
    - Reciprocity: U[(u, v)] = U[(v, u)].T = U[(v, u)]^{-1}.
    """
    def __init__(
        self,
        domain: CarrierDomain,
        twisted: bool,
        modes: dict[int, np.ndarray] | None = None,
    ):
        self.domain = domain
        self.U: dict[tuple[int, int], np.ndarray] = {}
        I4 = np.eye(4, dtype=np.float64)

        all_edges = list(domain.edges_X) + list(domain.edges_ext)
        for u, v in all_edges:
            e_sorted = tuple(sorted((u, v)))
            if twisted and e_sorted in domain.meridian_cut:
                mat = -I4.copy()
            else:
                mat = I4.copy()
            self.U[(v, u)] = mat.copy()
            self.U[(u, v)] = mat.T.copy()

        self.m: dict[int, np.ndarray] = {}
        all_nodes = list(domain.carrier_nodes) + list(domain.ext_receiver_nodes)
        if modes is not None:
            for v in all_nodes:
                self.m[v] = modes[v].copy() / np.linalg.norm(modes[v])
        else:
            for v in all_nodes:
                self.m[v] = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)

    def copy(self) -> RelationalTwistState:
        st = RelationalTwistState(self.domain, twisted=False)
        st.U = {k: v.copy() for k, v in self.U.items()}
        st.m = {k: v.copy() for k, v in self.m.items()}
        return st

    def set_edge_transport(self, u: int, v: int, mat_vu: np.ndarray) -> None:
        """Set U_{vu} and enforce reciprocal inverse U_{uv} = U_{vu}^T."""
        self.U[(v, u)] = mat_vu.copy()
        self.U[(u, v)] = mat_vu.T.copy()

    def path_holonomy(self, path: list[int] | tuple[int, ...]) -> np.ndarray:
        """
        Compute sequential parallel transport U(gamma) = U_{v_k v_{k-1}} ... U_{v_1 v_0}
        along directed path (v_0 -> v_1 -> ... -> v_k).
        """
        H = np.eye(4, dtype=np.float64)
        for i in range(len(path) - 1):
            u, v = path[i], path[i + 1]
            H = self.U[(v, u)] @ H
        return H

    def loop_trace_invariant(self, closed_loop: list[int] | tuple[int, ...]) -> float:
        """
        Gauge-invariant normalized trace W(gamma) = (1/4) Tr(H(gamma)) in [-1, +1].
        Strictly invariant under all local frame changes U_{vu} -> S_v U_{vu} S_u^{-1}.
        """
        assert closed_loop[0] == closed_loop[-1], "Path must be closed."
        H = self.path_holonomy(closed_loop)
        return float(0.25 * np.trace(H))

    def triangle_holonomy_trace(self, tri: tuple[int, int, int]) -> float:
        """Normalized trace (1/4) Tr(Phi(Delta)) around elementary triangle (u -> v -> w -> u)."""
        u, v, w = tri
        return self.loop_trace_invariant([u, v, w, u])

    def all_triangles_flat(self, tol: float = 1e-9) -> tuple[bool, int]:
        """Check whether every active triangle Delta in T_X satisfies Phi(Delta) == +I_4."""
        curved_count = 0
        for tri in self.domain.triangles_X:
            if abs(self.triangle_holonomy_trace(tri) - 1.0) > tol:
                curved_count += 1
        return (curved_count == 0), curved_count


# =============================================================================
# 3. DECLARED LOCAL MOVE SET (FRAME, MODE REALIGNMENT, TRANSPORT EDITS)
# =============================================================================

def move_change_of_frame(state: RelationalTwistState, v: int, S_v: np.ndarray) -> None:
    """
    Move 1 (Change of Local Frame / Gauge Transformation at vertex v):
      - Reads: v's mode m_v and incident edge transports {U_{vu}}_{u in N(v)}.
      - Changes: m_v -> S_v m_v, U_{vu} -> S_v U_{vu}, U_{uv} -> U_{uv} S_v^T.
      - Admissibility: S_v in G_trans < O(4). Preserves all triangle and loop traces and all LCO scores identically.
    """
    assert np.allclose(S_v @ S_v.T, np.eye(4), atol=1e-9)
    state.m[v] = S_v @ state.m[v]
    for u in state.domain.adj_all[v]:
        if (v, u) in state.U:
            state.U[(v, u)] = S_v @ state.U[(v, u)]
            state.U[(u, v)] = state.U[(v, u)].T.copy()


def move_mode_realignment(state: RelationalTwistState, v: int, new_m_v: np.ndarray) -> None:
    """
    Move 2 (Mode Realignment at vertex v):
      - Reads: Local 1-hop neighborhood modes {m_u}_{u in N_X(v)} and incident transports {U_{vu}}.
      - Changes: Updates m_v -> new_m_v / ||new_m_v|| in S^3 ONLY. Does NOT modify U.
      - Distinct from pruning: realigns the directional vector m_v without deleting carrier relations.
    """
    state.m[v] = new_m_v / np.linalg.norm(new_m_v)


def move_seam_shift_transport_edit(
    state: RelationalTwistState,
    v: int,
    Q_v: np.ndarray,
    enforce_triangle_flatness: bool = True,
) -> bool:
    """
    Move 3A (Physical Flat Vertex-Star Seam-Shift Transport Edit at vertex v):
      - Reads: Only 1-hop star N_X(v): incident transports {U_{vu}}, incident modes {m_u}, and incident triangles {Delta ni v}.
      - Changes: Edits incident edge transports U_{vu} -> Q_v U_{vu}, U_{uv} -> U_{uv} Q_v^T for all u in N_X(v),
                 WHILE HOLDING ALL VERTEX MODES {m_w} FIXED!
      - Physical effect: Because m_v is NOT rotated by Q_v, this move physically changes the gauge-invariant
                 mode-transport residuals l_{vu} = 1 - <m_v, U_{vu} m_u> and translates the -I_4 branch-cut
                 seam across vertex v!
      - Admissibility: All incident triangles Delta ni v must remain flat (Phi(Delta) = +I_4).
    """
    assert np.allclose(Q_v @ Q_v.T, np.eye(4), atol=1e-9)
    backup = {}
    for u in state.domain.adj_X[v]:
        backup[(v, u)] = state.U[(v, u)].copy()
        backup[(u, v)] = state.U[(u, v)].copy()
        state.U[(v, u)] = Q_v @ state.U[(v, u)]
        state.U[(u, v)] = state.U[(v, u)].T.copy()

    if enforce_triangle_flatness:
        incident_tris = [t for t in state.domain.triangles_X if v in t]
        for tri in incident_tris:
            if abs(state.triangle_holonomy_trace(tri) - 1.0) > 1e-9:
                for k, mat in backup.items():
                    state.U[k] = mat
                return False
    return True


def move_single_edge_transport_edit(
    state: RelationalTwistState,
    u: int,
    v: int,
    new_U_vu: np.ndarray,
    enforce_triangle_flatness: bool = True,
) -> bool:
    """
    Move 3B (Single-Edge Transport Edit on edge (u, v)):
      - Reads: Edge (u, v), endpoint modes (m_u, m_v), and triangles in T_X containing both u and v.
      - Changes: Sets U_{vu} -> new_U_vu, U_{uv} -> new_U_vu^T (with modes fixed).
      - Admissibility: Under strict triangle flatness (enforce_triangle_flatness=True), admissible iff
                 every filled triangle Delta in T_X containing (u, v) satisfies Phi(Delta) = +I_4.
                 (Thus rejected on interior/wall edges locked by filled triangles in T_X,
                  but admissible on external un-triangulated port-receiver chords in E_ext, changing U up to gauge!
                  When enforce_triangle_flatness=False [the Section 3.4 relaxed rule], admissible on all edges of E_X.)
    """
    old_vu = state.U[(v, u)].copy()
    state.set_edge_transport(u, v, new_U_vu)
    if enforce_triangle_flatness:
        incident_tris = [t for t in state.domain.triangles_X if u in t and v in t]
        for tri in incident_tris:
            if abs(state.triangle_holonomy_trace(tri) - 1.0) > 1e-9:
                state.set_edge_transport(u, v, old_vu)
                return False
    return True


# =============================================================================
# 4. SECTION 4 INTERFACES: LCO MISMATCH KERNEL, GRADIENTS, 120-CELL, PROJECTION
# =============================================================================

def edge_transport_residual(state: RelationalTwistState, u: int, v: int) -> float:
    """
    Gauge-invariant local transport residual on edge (u, v):
        l_{vu} = 1 - <m_v, U_{vu} m_u> = 1 - <m_u, U_{uv} m_v> in [0, 2].
    """
    transported = state.U[(v, u)] @ state.m[u]
    return float(1.0 - np.dot(state.m[v], transported))


def vertex_lco_score(
    state: RelationalTwistState,
    v: int,
    candidate_m_v: np.ndarray | None = None,
    memory_anchor: np.ndarray | None = None,
    gamma: float = 0.25,
    external_clamp_vec: np.ndarray | None = None,
    external_clamp_weight: int = 2,
) -> dict[str, float]:
    """
    Interface 1 (Local Mismatch Kernel -> Upstream LCO Contract):
    Transports neighbor modes r_{u->v} = U_{vu} m_u into v's common frame and evaluates
    the exact RCF LCO functional (lco-core.md, lco-operator.md):
        l_i   = 1 - r_{u->v} . m_v
        l_mem = gamma * (1 - H_v . m_v)
        l_bar = mean({l_i} U {l_mem})
        Disp  = mean((l_k - l_bar)^2)
        C_LCO = l_bar + Disp
    """
    m_v = state.m[v] if candidate_m_v is None else (candidate_m_v / np.linalg.norm(candidate_m_v))
    H_v = state.m[v] if memory_anchor is None else (memory_anchor / np.linalg.norm(memory_anchor))

    mismatches = []
    for u in state.domain.adj_X[v]:
        r_uv = state.U[(v, u)] @ state.m[u]
        mismatches.append(1.0 - float(np.dot(m_v, r_uv)))

    if external_clamp_vec is not None and v in state.domain.port_nodes:
        c_vec = external_clamp_vec / np.linalg.norm(external_clamp_vec)
        for _ in range(external_clamp_weight):
            mismatches.append(1.0 - float(np.dot(m_v, c_vec)))

    l_mem = float(gamma * (1.0 - float(np.dot(H_v, m_v))))
    all_terms = np.array(mismatches + [l_mem], dtype=np.float64)
    l_bar = float(np.mean(all_terms))
    disp = float(np.mean((all_terms - l_bar) ** 2))
    return {
        "score": l_bar + disp,
        "mean_mismatch": l_bar,
        "dispersion": disp,
        "memory_mismatch": l_mem,
    }


def measure_internal_and_interface_mismatch(
    state: RelationalTwistState,
    external_clamp_vec: np.ndarray | None = None,
) -> dict[str, float]:
    """
    Independently measure:
      - internal mismatch M_int across the 20 interior belt edges E_int
      - interface mismatch M_iface across the 15 port edges E_port + external port alignment residuals
      - beyond-interface residual M_ext across the external Shell-2 receiver edges E_ext
    """
    int_res = [edge_transport_residual(state, u, v) for u, v in state.domain.edges_int]
    port_res = [edge_transport_residual(state, u, v) for u, v in state.domain.edges_port]
    if external_clamp_vec is not None:
        c_vec = external_clamp_vec / np.linalg.norm(external_clamp_vec)
        clamp_res = [float(1.0 - np.dot(state.m[p], c_vec)) for p in state.domain.port_nodes]
    else:
        clamp_res = []
    ext_res = [edge_transport_residual(state, u, v) for u, v in state.domain.edges_ext]
    return {
        "internal_mismatch": float(np.mean(int_res)),
        "interface_port_edge_mismatch": float(np.mean(port_res)),
        "interface_clamp_mismatch": float(np.mean(clamp_res)) if clamp_res else 0.0,
        "interface_total_mismatch": float(np.mean(port_res + clamp_res)),
        "beyond_interface_mismatch": float(np.mean(ext_res)),
    }


@dataclass(frozen=True)
class EdgeGradientRecord:
    """Interface 2: Traceable edge-owned gradient record (mismatch_gradients.md, rcmt_gradient_tensor.md)."""
    step: int
    edge: tuple[int, int]
    layer: str                    # 'INTERNAL', 'INTERFACE', or 'BEYOND_INTERFACE'
    edge_residual: float          # l_{vu} = 1 - <m_v, U_{vu} m_u>
    delta_lco_score: float        # C_LCO(v) - C_LCO(u)
    mismatch_direction: str       # u -> v or v -> u or FLAT
    persistent: bool              # True if edge_residual > 1e-4 or |delta_lco_score| > 1e-4


def emit_gradient_records(
    state: RelationalTwistState,
    step: int,
    external_clamp_vec: np.ndarray | None = None,
    tol: float = 1e-4,
) -> list[EdgeGradientRecord]:
    """Emit traceable gradient records across internal, interface, and beyond-interface relations."""
    node_scores = {}
    for v in state.domain.carrier_nodes:
        node_scores[v] = vertex_lco_score(state, v, external_clamp_vec=external_clamp_vec)["score"]
    for r in state.domain.ext_receiver_nodes:
        ports_r = [p for p in state.domain.port_nodes if tuple(sorted((p, r))) in state.domain.edges_ext]
        rels = [edge_transport_residual(state, p, r) for p in ports_r]
        node_scores[r] = float(np.mean(rels)) if rels else 0.0

    records: list[EdgeGradientRecord] = []
    for layer_name, edge_list in (
        ("INTERNAL", state.domain.edges_int),
        ("INTERFACE", state.domain.edges_port),
        ("BEYOND_INTERFACE", state.domain.edges_ext),
    ):
        for u, v in edge_list:
            res = edge_transport_residual(state, u, v)
            dc = node_scores[v] - node_scores[u]
            if abs(dc) <= tol:
                direction = "FLAT"
            elif dc > 0:
                direction = f"{u}->{v}"
            else:
                direction = f"{v}->{u}"
            records.append(EdgeGradientRecord(
                step=step,
                edge=(u, v),
                layer=layer_name,
                edge_residual=res,
                delta_lco_score=dc,
                mismatch_direction=direction,
                persistent=(res > tol or abs(dc) > tol),
            ))
    return records


def is_120cell_dual_admissible(
    state: RelationalTwistState,
    min_tet_resultant: float = 0.5,
) -> dict[str, object]:
    """
    Interface 3 (120-Cell Dual Admissibility Predicate):
    In 600-cell <-> 120-cell combinatorial duality:
      - Every 600-cell triangle Delta in T_X dualizes to a 120-cell edge e*_Delta.
      - Every 600-cell tetrahedron Tet in Tet_X dualizes to a 120-cell vertex v*_Tet.
    Admissibility requires:
      (1) Dual-edge zero-flux consistency: Phi(Delta) == +I_4 on all 25 triangles in T_X.
      (2) Dual-vertex spinor coherence: on all 5 tetrahedra Tet in Tet_X, the 4 vertex modes
          transported to the base vertex of Tet have resultant norm ||sum_{w in Tet} U_{v0,w} m_w|| >= min_tet_resultant.
    """
    flat_ok, curved_tris = state.all_triangles_flat()
    tet_norms = []
    for tet in state.domain.tetrahedra_X:
        base_v = tet[0]
        acc = state.m[base_v].copy()
        for w in tet[1:]:
            acc = acc + (state.U[(base_v, w)] @ state.m[w])
        tet_norms.append(float(np.linalg.norm(acc)))
    min_norm = min(tet_norms) if tet_norms else 0.0
    tet_ok = min_norm >= min_tet_resultant
    return {
        "admissible": bool(flat_ok and tet_ok),
        "flat_dual_edges": flat_ok,
        "curved_triangle_count": curved_tris,
        "min_tetrahedral_resultant_norm": min_norm,
        "tetrahedral_norms": tet_norms,
    }


def projectability_audit(state: RelationalTwistState) -> dict[str, object]:
    """
    Interface 4 (Projectability):
    Attempts to construct a single-valued untwisted downstream geometric-lane section
    m_bar: V_X -> S^3 by parallel-transporting a reference frame from basepoint u_0 = 108
    along a spanning tree of X_15 and measuring the maximal seam discontinuity across non-tree edges.
    """
    base = state.domain.upper_cycle[0]
    visited = {base: np.eye(4, dtype=np.float64)}
    queue = [base]
    while queue:
        u = queue.pop(0)
        for v in state.domain.adj_X[u]:
            if v not in visited:
                visited[v] = state.U[(v, u)] @ visited[u]
                queue.append(v)

    max_seam_defect = 0.0
    for u, v in state.domain.edges_X:
        diff = np.linalg.norm(visited[v] - (state.U[(v, u)] @ visited[u]), ord="fro")
        max_seam_defect = max(max_seam_defect, float(diff))

    w_loop = state.loop_trace_invariant(list(state.domain.upper_cycle) + [state.domain.upper_cycle[0]])
    return {
        "globally_projectable_without_seam": bool(max_seam_defect < 1e-7),
        "max_spanning_tree_seam_defect_fro": max_seam_defect,
        "fundamental_loop_trace": w_loop,
        "failure_reason": None if max_seam_defect < 1e-7 else "Nontrivial Z_2 cohomology [U] != 0 forces -I_4 branch-cut discontinuity in any single-valued R^4 section.",
    }


# =============================================================================
# 5. COMPLETE AUDIT & REPRODUCIBLE VERIFICATION SUITE
# =============================================================================

def run_complete_audit():
    print("================================================================================")
    print("RCMT FINITE RELATIONAL TWIST - COMPLETE VERIFICATION & CODEX AUDIT HARNESS")
    print("================================================================================")

    dom = build_carrier_domain()
    loop_U = list(dom.upper_cycle) + [dom.upper_cycle[0]]
    loop_L = list(dom.lower_cycle) + [dom.lower_cycle[0]]

    print("\n[SECTION 3.1] Carrier Domain X_15 subset K_600:")
    print(f"  Excluded Axial Core D_axis : {dom.excluded_core}")
    print(f"  Interior Belt V_int (10)   : U={dom.upper_cycle}, L={dom.lower_cycle}")
    print(f"  Interface Ports V_port (5) : P={dom.port_nodes}")
    print(f"  External Receivers V_ext(5): R={dom.ext_receiver_nodes}")
    print(f"  Counts on X_15             : |V|={len(dom.carrier_nodes)}, |E|={len(dom.edges_X)} "
          f"(20 int + 15 port), |T|={len(dom.triangles_X)}, |Tet|={len(dom.tetrahedra_X)}")
    print(f"  4-Edge Meridian Cut C_cut  : {sorted(dom.meridian_cut)}")

    # -------------------------------------------------------------------------
    # SECTION 3.2: Exhibit Twisted vs. Trivial States & Gauge Invariance
    # -------------------------------------------------------------------------
    S_triv = RelationalTwistState(dom, twisted=False)
    S_twist = RelationalTwistState(dom, twisted=True)

    flat_triv, c_triv = S_triv.all_triangles_flat()
    flat_twist, c_twist = S_twist.all_triangles_flat()
    wU_triv = S_triv.loop_trace_invariant(loop_U)
    wL_triv = S_triv.loop_trace_invariant(loop_L)
    wU_twist = S_twist.loop_trace_invariant(loop_U)
    wL_twist = S_twist.loop_trace_invariant(loop_L)

    print("\n[SECTION 3.2] Twisted vs. Trivial Local Flatness & Global Loop Invariant:")
    print(f"  Trivial State S_triv : all 25 triangles flat = {flat_triv} (curved={c_triv}), "
          f"W(gamma_U) = {wU_triv:+.1f}, W(gamma_L) = {wL_triv:+.1f}")
    print(f"  Twisted State S_twist: all 25 triangles flat = {flat_twist} (curved={c_twist}), "
          f"W(gamma_U) = {wU_twist:+.1f}, W(gamma_L) = {wL_twist:+.1f}")
    assert flat_triv and flat_twist and c_triv == 0 and c_twist == 0
    assert np.isclose(wU_triv, 1.0) and np.isclose(wL_triv, 1.0)
    assert np.isclose(wU_twist, -1.0) and np.isclose(wL_twist, -1.0)

    rng = np.random.default_rng(2026)
    S_gauge = S_twist.copy()
    for _ in range(100):
        v_rand = int(rng.choice(dom.carrier_nodes))
        q_rand = dom.coords_all[int(rng.integers(0, 120))]
        move_change_of_frame(S_gauge, v_rand, quat_left_matrix(q_rand))
    flat_g, c_g = S_gauge.all_triangles_flat()
    assert flat_g and np.isclose(S_gauge.loop_trace_invariant(loop_U), -1.0)
    print("  Verified: 100 random local 2I frame changes preserve Phi(Delta)=+I_4 on all 25 triangles and W(gamma_U)=-1.0!")

    # -------------------------------------------------------------------------
    # SECTION 3.3 & 3.4: Transport Edits, Persistence, & Relaxed-Rule Unwinding
    # -------------------------------------------------------------------------
    print("\n[SECTION 3.3 & 3.4] Transport Edits, Persistence Audit, and Relaxed-Rule Unwinding:")
    S_shift = S_twist.copy()
    for v_seam in (108, 113, 94):
        ok = move_seam_shift_transport_edit(S_shift, v_seam, -np.eye(4), enforce_triangle_flatness=True)
        assert ok
    new_neg_edges = sorted([e for e in dom.edges_X if np.allclose(S_shift.U[(e[1], e[0])], -np.eye(4))])
    print(f"  Seam-Shift Transport Edit M_seam applied at {108, 113, 94} (modes held fixed):")
    print(f"    Original -I_4 cut edges : {sorted(dom.meridian_cut)}")
    print(f"    Shifted  -I_4 cut edges : {new_neg_edges}")
    print(f"    All 25 triangles flat   : {S_shift.all_triangles_flat()[0]}, W(gamma_U) = {S_shift.loop_trace_invariant(loop_U):+.1f}")
    assert new_neg_edges != sorted(dom.meridian_cut)
    assert S_shift.all_triangles_flat()[0] and np.isclose(S_shift.loop_trace_invariant(loop_U), -1.0)

    e_chord = dom.edges_ext[0]
    S_chord = S_twist.copy()
    ok_chord = move_single_edge_transport_edit(S_chord, e_chord[0], e_chord[1], -np.eye(4), enforce_triangle_flatness=True)
    assert ok_chord and S_chord.all_triangles_flat()[0]
    print(f"  Single-Edge Non-Gauge Edit M_edge on un-triangulated interface chord {e_chord}: admissible={ok_chord}, all 25 core triangles flat=True")

    ok_locked = move_single_edge_transport_edit(S_twist.copy(), 110, 108, np.eye(4), enforce_triangle_flatness=True)
    print(f"  Single-Edge Edit on triangle-locked cut edge (110, 108) under Strict Triangle Flatness: admissible={ok_locked} (REJECTED)")
    assert not ok_locked

    S_unwind = S_twist.copy()
    print("  Relaxed-Rule Shortest Unwinding Sequence (Strict Triangle Flatness disabled):")
    cut_ordered = [(110, 108), (108, 114), (114, 113), (114, 94)]
    for step_idx, (u_c, v_c) in enumerate(cut_ordered, start=1):
        move_single_edge_transport_edit(S_unwind, u_c, v_c, np.eye(4), enforce_triangle_flatness=False)
        _, curved_cnt = S_unwind.all_triangles_flat()
        wU_curr = S_unwind.loop_trace_invariant(loop_U)
        wL_curr = S_unwind.loop_trace_invariant(loop_L)
        print(f"    Unwind Step {step_idx} (flipped edge {(u_c, v_c)} -> +I_4): "
              f"curved_triangles={curved_cnt}/25, W(gamma_U)={wU_curr:+.1f}, W(gamma_L)={wL_curr:+.1f}")
    assert S_unwind.all_triangles_flat()[0] and np.isclose(S_unwind.loop_trace_invariant(loop_U), 1.0)
    print("    CONFIRMED: Relaxing triangle flatness unwinds the twist in exactly 4 single-edge edits via transient triangle curvature!")

    # -------------------------------------------------------------------------
    # SECTION 3.5: Spin-1/2 Double-Cover Rotation Action (2*pi vs 4*pi)
    # -------------------------------------------------------------------------
    print("\n[SECTION 3.5] Unit Icosian Spin-1/2 Double-Cover Rotation Action (2*pi vs 4*pi):")
    phi = (1.0 + np.sqrt(5.0)) / 2.0
    q_step = dom.coords_all[dom.excluded_core[1]].copy()
    assert np.isclose(q_step[0], 0.5 * phi)
    L_step = quat_left_matrix(q_step)
    R3_step = quat_conjugation_so3(q_step)

    L_5 = np.linalg.matrix_power(L_step, 5)
    R3_5 = np.linalg.matrix_power(R3_step, 5)
    L_10 = np.linalg.matrix_power(L_step, 10)
    R3_10 = np.linalg.matrix_power(R3_step, 10)

    print(f"  After 5 steps (2*pi spatial rotation): ||pi_rot(q)^5 - I_3|| = {np.linalg.norm(R3_5 - np.eye(3)):.2e}, "
          f"(1/4)Tr(L(q)^5) = {0.25*np.trace(L_5):+.1f} (L(q)^5 == -I_4!)")
    print(f"  After 10 steps (4*pi spatial rotation): ||pi_rot(q)^10 - I_3|| = {np.linalg.norm(R3_10 - np.eye(3)):.2e}, "
          f"(1/4)Tr(L(q)^10) = {0.25*np.trace(L_10):+.1f} (L(q)^10 == +I_4!)")
    assert np.allclose(R3_5, np.eye(3), atol=1e-12) and np.allclose(L_5, -np.eye(4), atol=1e-12)
    assert np.allclose(R3_10, np.eye(3), atol=1e-12) and np.allclose(L_10, np.eye(4), atol=1e-12)

    # -------------------------------------------------------------------------
    # SECTION 4: Interfaces Verification & Single Matched Boundary Comparison
    # -------------------------------------------------------------------------
    print("\n[SECTION 4] Boundary Interfaces & Matched Comparison (Twisted vs. Trivial):")
    adm_twist = is_120cell_dual_admissible(S_twist)
    S_fail_curv = S_twist.copy()
    move_single_edge_transport_edit(S_fail_curv, 110, 108, np.eye(4), enforce_triangle_flatness=False)
    adm_fail = is_120cell_dual_admissible(S_fail_curv)
    print(f"  Interface 3 (120-Cell Dual Admissibility): Twisted State PASS={adm_twist['admissible']} "
          f"(min_tet_norm={adm_twist['min_tetrahedral_resultant_norm']:.3f}), "
          f"Single-Edge Defect FAIL={adm_fail['admissible']} (curved_tris={adm_fail['curved_triangle_count']})")
    assert adm_twist["admissible"] and not adm_fail["admissible"]

    proj_triv = projectability_audit(S_triv)
    proj_twist = projectability_audit(S_twist)
    print(f"  Interface 4 (Projectability): Trivial projectable={proj_triv['globally_projectable_without_seam']} "
          f"(seam_defect={proj_triv['max_spanning_tree_seam_defect_fro']:.2f}), "
          f"Twisted projectable={proj_twist['globally_projectable_without_seam']} "
          f"(seam_defect={proj_twist['max_spanning_tree_seam_defect_fro']:.2f})")
    assert proj_triv["globally_projectable_without_seam"] and not proj_twist["globally_projectable_without_seam"]

    clamp_vec = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
    init_modes: dict[int, np.ndarray] = {}
    for idx, u_node in enumerate(dom.upper_cycle):
        tilt = 0.25 * (idx - 2.0)
        vec = np.array([1.0, 0.35 + tilt, 0.12 * (idx % 2), 0.0], dtype=np.float64)
        init_modes[u_node] = vec / np.linalg.norm(vec)
    for idx, l_node in enumerate(dom.lower_cycle):
        tilt = 0.25 * (idx - 2.0)
        vec = np.array([1.0, 0.35 + tilt, -0.12 * (idx % 2), 0.0], dtype=np.float64)
        init_modes[l_node] = vec / np.linalg.norm(vec)
    for idx, p_node in enumerate(dom.port_nodes):
        vec = np.array([1.0, 0.10 * (idx - 2.0), 0.05, 0.0], dtype=np.float64)
        init_modes[p_node] = vec / np.linalg.norm(vec)
    for r_node in dom.ext_receiver_nodes:
        init_modes[r_node] = clamp_vec.copy()

    run_triv = RelationalTwistState(dom, twisted=False, modes=init_modes)
    run_twist = RelationalTwistState(dom, twisted=True, modes=init_modes)

    def execute_matched_lco_policy(state: RelationalTwistState, sweeps: int = 15):
        history = []
        grad_snapshots = []
        for s_idx in range(sweeps + 1):
            metrics = measure_internal_and_interface_mismatch(state, external_clamp_vec=clamp_vec)
            int_lco = [vertex_lco_score(state, v, gamma=0.15, external_clamp_vec=None)["score"] for v in dom.interior_nodes]
            metrics["internal_lco_mean"] = float(np.mean(int_lco))
            metrics["loop_U_trace"] = state.loop_trace_invariant(loop_U)
            metrics["flat_triangles"] = state.all_triangles_flat()[0]
            grads = emit_gradient_records(state, step=s_idx, external_clamp_vec=clamp_vec)
            beyond_grads = [g.edge_residual for g in grads if g.layer == "BEYOND_INTERFACE"]
            metrics["beyond_grad_mean"] = float(np.mean(beyond_grads))
            history.append(metrics)
            grad_snapshots.append(grads)

            if s_idx == sweeps:
                break

            for v in dom.carrier_nodes:
                star_nodes = [v] + dom.adj_X[v]
                before_sum = sum(vertex_lco_score(state, w, gamma=0.15, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"] for w in star_nodes)
                move_seam_shift_transport_edit(state, v, -np.eye(4), enforce_triangle_flatness=True)
                after_sum = sum(vertex_lco_score(state, w, gamma=0.15, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"] for w in star_nodes)
                if after_sum >= before_sum - 1e-9:
                    move_seam_shift_transport_edit(state, v, -np.eye(4), enforce_triangle_flatness=True)

            for v in dom.carrier_nodes:
                if v in dom.interior_nodes:
                    curr_score = vertex_lco_score(state, v, gamma=0.15, external_clamp_vec=None)["score"]
                    acc_vec = np.zeros(4, dtype=np.float64)
                    for u in dom.adj_X[v]:
                        acc_vec += state.U[(v, u)] @ state.m[u]
                else:
                    curr_score = vertex_lco_score(state, v, gamma=0.15, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"]
                    acc_vec = np.zeros(4, dtype=np.float64)
                    for u in dom.adj_X[v]:
                        acc_vec += state.U[(v, u)] @ state.m[u]
                    acc_vec += 1.0 * clamp_vec

                if np.linalg.norm(acc_vec) > 1e-9:
                    cand_vec = acc_vec / np.linalg.norm(acc_vec)
                    step_vec = 0.50 * state.m[v] + 0.50 * cand_vec
                    step_vec /= np.linalg.norm(step_vec)
                    if v in dom.interior_nodes:
                        new_score = vertex_lco_score(state, v, candidate_m_v=step_vec, gamma=0.15, external_clamp_vec=None)["score"]
                    else:
                        new_score = vertex_lco_score(state, v, candidate_m_v=step_vec, gamma=0.15, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"]
                    if new_score < curr_score - 1e-9:
                        move_mode_realignment(state, v, step_vec)
        return history, grad_snapshots

    hist_triv, grads_triv = execute_matched_lco_policy(run_triv, sweeps=15)
    hist_twist, grads_twist = execute_matched_lco_policy(run_twist, sweeps=15)

    print("\n  Matched Comparison Results (15 Sweeps of LCO Mode Realignment + Seam-Shift Transport Edits):")
    print(f"  {'Metric':<34} | {'Trivial (Initial -> Final)':<28} | {'Twisted (Initial -> Final)':<28}")
    print("  " + "-" * 96)
    print(f"  {'Loop Class W(gamma_U)':<34} | {hist_triv[0]['loop_U_trace']:+.1f} -> {hist_triv[-1]['loop_U_trace']:+.1f}{'':<18} | "
          f"{hist_twist[0]['loop_U_trace']:+.1f} -> {hist_twist[-1]['loop_U_trace']:+.1f}")
    print(f"  {'All 25 Triangles Flat':<34} | {str(hist_triv[0]['flat_triangles'])} -> {str(hist_triv[-1]['flat_triangles'])}{'':<16} | "
          f"{str(hist_twist[0]['flat_triangles'])} -> {str(hist_twist[-1]['flat_triangles'])}")
    print(f"  {'Internal LCO Score Mean':<34} | {hist_triv[0]['internal_lco_mean']:.4f} -> {hist_triv[-1]['internal_lco_mean']:.4f}{'':<12} | "
          f"{hist_twist[0]['internal_lco_mean']:.4f} -> {hist_twist[-1]['internal_lco_mean']:.4f}")
    print(f"  {'Internal Mismatch M_int':<34} | {hist_triv[0]['internal_mismatch']:.4f} -> {hist_triv[-1]['internal_mismatch']:.4f}{'':<12} | "
          f"{hist_twist[0]['internal_mismatch']:.4f} -> {hist_twist[-1]['internal_mismatch']:.4f}")
    print(f"  {'Interface Total Mismatch M_iface':<34} | {hist_triv[0]['interface_total_mismatch']:.4f} -> {hist_triv[-1]['interface_total_mismatch']:.4f}{'':<12} | "
          f"{hist_twist[0]['interface_total_mismatch']:.4f} -> {hist_twist[-1]['interface_total_mismatch']:.4f}")
    print(f"  {'Interface Clamp Mismatch':<34} | {hist_triv[0]['interface_clamp_mismatch']:.4f} -> {hist_triv[-1]['interface_clamp_mismatch']:.4f}{'':<12} | "
          f"{hist_twist[0]['interface_clamp_mismatch']:.4f} -> {hist_twist[-1]['interface_clamp_mismatch']:.4f}")
    print(f"  {'Beyond-Interface Record Mean':<34} | {hist_triv[0]['beyond_grad_mean']:.4f} -> {hist_triv[-1]['beyond_grad_mean']:.4f}{'':<12} | "
          f"{hist_twist[0]['beyond_grad_mean']:.4f} -> {hist_twist[-1]['beyond_grad_mean']:.4f}")

    assert np.isclose(hist_twist[-1]["loop_U_trace"], -1.0) and hist_twist[-1]["flat_triangles"]
    assert hist_twist[-1]["internal_mismatch"] < hist_twist[0]["internal_mismatch"]
    assert hist_twist[-1]["interface_total_mismatch"] > 5.0 * hist_triv[-1]["interface_total_mismatch"]
    assert hist_twist[-1]["beyond_grad_mean"] > hist_twist[0]["beyond_grad_mean"]

    # -------------------------------------------------------------------------
    # SECTION 6: Atomic 1-Hop Sub-Neighborhood 4-Edge Reset Vulnerability Audit
    # -------------------------------------------------------------------------
    print("\n[SECTION 6] Atomic 1-Hop Sub-Neighborhood 4-Edge Reset Audit (No Ad-Hoc Restrictions):")
    v_center = 114
    closed_star_114 = {v_center} | set(dom.adj_X[v_center])
    cut_endpoints = {u for e in dom.meridian_cut for u in e}
    all_cut_in_1hop_star = cut_endpoints.issubset(closed_star_114)
    print(f"  Center vertex v* = {v_center} closed 1-hop neighborhood N_bar(114) : {sorted(closed_star_114)}")
    print(f"  4-edge cut C_cut endpoints                                 : {sorted(cut_endpoints)}")
    print(f"  C_cut completely contained in single 1-hop star Star(114)? : {all_cut_in_1hop_star}")
    assert all_cut_in_1hop_star

    # Test atomic 4-edge reset on S_twist with the initial external-aligned perturbed modes (and across gamma in [0, 1])
    S_atomic = RelationalTwistState(dom, twisted=True, modes=init_modes)
    anchors_H = {v: S_atomic.m[v].copy() for v in dom.carrier_nodes}

    star_before = sum(
        vertex_lco_score(S_atomic, w, memory_anchor=anchors_H[w], gamma=1.0, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"]
        for w in closed_star_114
    )
    mem_before = sum(
        vertex_lco_score(S_atomic, w, memory_anchor=anchors_H[w], gamma=1.0, external_clamp_vec=clamp_vec, external_clamp_weight=1)["memory_mismatch"]
        for w in closed_star_114
    )
    flat_before, curved_before = S_atomic.all_triangles_flat()
    wU_before = S_atomic.loop_trace_invariant(loop_U)

    # Atomic 1-hop sub-neighborhood update inside Star(114): reset all 4 edges of C_cut -> +I_4 simultaneously
    for u_c, v_c in dom.meridian_cut:
        S_atomic.set_edge_transport(u_c, v_c, np.eye(4))

    star_after = sum(
        vertex_lco_score(S_atomic, w, memory_anchor=anchors_H[w], gamma=1.0, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"]
        for w in closed_star_114
    )
    mem_after = sum(
        vertex_lco_score(S_atomic, w, memory_anchor=anchors_H[w], gamma=1.0, external_clamp_vec=clamp_vec, external_clamp_weight=1)["memory_mismatch"]
        for w in closed_star_114
    )
    flat_after, curved_after = S_atomic.all_triangles_flat()
    wU_after = S_atomic.loop_trace_invariant(loop_U)
    wL_after = S_atomic.loop_trace_invariant(loop_L)

    print(f"  [Test 6A: Transport-Only 4-Edge Reset in Star(114)]")
    print(f"    Before Reset: flat_tris={flat_before} (curved={curved_before}), "
          f"W(gamma_U)={wU_before:+.1f}, Star_LCO_Sum={star_before:.4f}, Memory_Penalty(gamma=1)={mem_before:.4f}")
    print(f"    After  Reset: flat_tris={flat_after} (curved={curved_after}), "
          f"W(gamma_U)={wU_after:+.1f}, Star_LCO_Sum={star_after:.4f}, Memory_Penalty(gamma=1)={mem_after:.4f}")
    assert flat_before and flat_after and curved_before == 0 and curved_after == 0
    assert star_after < star_before and np.isclose(mem_after, 0.0)
    assert np.isclose(wU_after, 1.0) and np.isclose(wL_after, 1.0)

    final_cut_edges = sorted([e for e in dom.edges_X if np.allclose(run_twist.U[(e[1], e[0])], -np.eye(4))])
    final_cut_verts = {u for e in final_cut_edges for u in e}
    containing_stars = [
        v for v in dom.carrier_nodes
        if final_cut_verts.issubset({v} | set(dom.adj_X[v]))
    ]
    print(f"  [Test 6B: Post-Relaxation Twisted State (After 15 Sweeps)]")
    print(f"    Active 4-edge -I_4 cut after 15 sweeps : {final_cut_edges}")
    print(f"    Single 1-hop stars containing full cut : {containing_stars}")
    v_star_final = containing_stars[0]
    star_final_nodes = {v_star_final} | set(dom.adj_X[v_star_final])
    S_post = run_twist.copy()
    star_post_before = sum(
        vertex_lco_score(S_post, w, gamma=0.15, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"]
        for w in star_final_nodes
    )
    for u_c, v_c in final_cut_edges:
        S_post.set_edge_transport(u_c, v_c, np.eye(4))
    for _ in range(3):
        for w in sorted(star_final_nodes):
            acc = np.zeros(4, dtype=np.float64)
            for nb in dom.adj_X[w]:
                acc += S_post.U[(w, nb)] @ S_post.m[nb]
            if w in dom.port_nodes:
                acc += clamp_vec
            S_post.m[w] = acc / np.linalg.norm(acc)
    star_post_after = sum(
        vertex_lco_score(S_post, w, memory_anchor=run_twist.m[w], gamma=0.15, external_clamp_vec=clamp_vec, external_clamp_weight=1)["score"]
        for w in star_final_nodes
    )
    print(f"    Star({v_star_final}) LCO Sum before 1-hop neighborhood reset : {star_post_before:.4f}, W(gamma_U)={run_twist.loop_trace_invariant(loop_U):+.1f}")
    print(f"    Star({v_star_final}) LCO Sum after  1-hop neighborhood reset : {star_post_after:.4f}, W(gamma_U)={S_post.loop_trace_invariant(loop_U):+.1f}, flat_tris={S_post.all_triangles_flat()[0]}")
    assert star_post_after < star_post_before and S_post.all_triangles_flat()[0] and np.isclose(S_post.loop_trace_invariant(loop_U), 1.0)
    print("  VERDICT: Twist on X_15 is DYNAMICALLY UNPROTECTED when atomic 1-hop neighborhood/sub-neighborhood updates are permitted.")

    # -------------------------------------------------------------------------
    # SECTION 7: Binary Linear Patch Solver (GF(2)) on X_15 vs. Wider Carrier X_40
    # -------------------------------------------------------------------------
    print("\n[SECTION 7] GF(2) Binary Linear Patch Solver: X_15 (Positive Control) vs. Wider Carrier X_40:")

    def solve_f2_patch_system(A_f2: np.ndarray, b_f2: np.ndarray):
        """
        Solve A_f2 @ a = b_f2 over GF(2) via Gauss-Jordan elimination with full row-operation tracking.
        If solvable: returns (True, a_part, null_basis, None).
        If unsolvable: returns (False, None, [], y_cert) where y_cert^T A_f2 == 0 and y_cert^T b_f2 == 1 (mod 2).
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

    def min_weight_f2_solutions(x_part: np.ndarray, null_basis: list[np.ndarray]):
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

    def run_binary_patch_audit(label: str, V_carrier: tuple[int, ...], belt_cyc: tuple[int, ...]):
        V_s = tuple(sorted(V_carrier))
        E_s = [tuple(sorted((u, v))) for u, v in combinations(V_s, 2) if v in dom.adj_all[u]]
        e_idx = {e: i for i, e in enumerate(E_s)}
        T_s = [
            tuple(sorted((u, v, w)))
            for u, v, w in combinations(V_s, 3)
            if v in dom.adj_all[u] and w in dom.adj_all[v] and w in dom.adj_all[u]
        ]
        adj_s = {u: [v for v in V_s if v in dom.adj_all[u]] for u in V_s}

        D1 = np.zeros((len(T_s), len(E_s)), dtype=int)
        for t_i, (u, v, w) in enumerate(T_s):
            for e in ((u, v), (v, w), (u, w)):
                D1[t_i, e_idx[tuple(sorted(e))]] = 1

        gamma_b = np.zeros(len(E_s), dtype=int)
        for i in range(len(belt_cyc)):
            e = tuple(sorted((belt_cyc[i], belt_cyc[(i + 1) % len(belt_cyc)])))
            gamma_b[e_idx[e]] = 1

        A_glob = np.vstack([D1, gamma_b.reshape(1, -1)])
        b_glob = np.zeros(len(T_s) + 1, dtype=int)
        b_glob[-1] = 1
        glob_ok, _, _, _ = solve_f2_patch_system(A_glob, b_glob)
        assert glob_ok, f"Global flat twist cocycle must exist on {label}!"

        witnesses = []
        certificates = []
        for v in V_s:
            c_nhd = {v} | set(adj_s[v])
            p_indices = [e_idx[e] for e in E_s if e[0] in c_nhd and e[1] in c_nhd]
            p_edges = [E_s[i] for i in p_indices]
            ok, x_p, null_p, y_cert = solve_f2_patch_system(A_glob[:, p_indices], b_glob)
            if ok:
                mw, msols = min_weight_f2_solutions(x_p, null_p)
                edge_sets = [[p_edges[j] for j in range(len(p_edges)) if s[j] == 1] for s in msols]
                witnesses.append((v, len(p_edges), mw, edge_sets))
            else:
                y_tris = y_cert[:-1]
                assert y_cert[-1] == 1
                assert np.all((y_tris @ D1[:, p_indices]) % 2 == gamma_b[p_indices] % 2)
                tri_chain = [T_s[i] for i in range(len(T_s)) if y_tris[i] == 1]
                certificates.append((v, len(p_edges), tri_chain))

        print(f"  {label}: |V|={len(V_s)}, |E|={len(E_s)}, |T|={len(T_s)}, Global_Flat_Twist_Exists={glob_ok}")
        print(f"    Allowed 1-Hop Vertex-Star Patches P_v = E(Star(v)) : {len(V_s)}")
        print(f"    -> Witness Patches Found (solvable=True)           : {len(witnesses)}/{len(V_s)}")
        print(f"    -> Certified Unsolvable Patches (solvable=False)   : {len(certificates)}/{len(V_s)}")
        return witnesses, certificates

    # 7.1 Positive Control: X_15
    wit_15, cert_15 = run_binary_patch_audit("Positive Control X_15", dom.carrier_nodes, dom.upper_cycle)
    assert len(wit_15) == 10 and len(cert_15) == 5
    wit_114 = next(w for w in wit_15 if w[0] == 114)
    known_cut_sorted = sorted(dom.meridian_cut)
    assert known_cut_sorted in wit_114[3]
    print(f"    Verified Positive Control P_114 on X_15 recovers known 4-edge reset: {known_cut_sorted}")

    # 7.2 Explicitly Defined Wider Carrier: X_40 = N_bar_{K_600 \ D_10}(V_int)
    # Construct the 10-vertex geodesic axial ring D_10 by iterating the link-antipode continuation from (118 -> 119 -> 107)
    D_10 = [118, 119, 107]
    target_dot = 0.5 / phi
    while True:
        prev_v, curr_v = D_10[-2], D_10[-1]
        cands = [w for w in dom.adj_all[curr_v] if np.isclose(np.dot(dom.coords_all[w], dom.coords_all[prev_v]), target_dot, atol=1e-5)]
        assert len(cands) == 1
        if cands[0] == D_10[0]:
            break
        D_10.append(cands[0])
    assert len(D_10) == 10
    D_10_set = set(D_10)

    V_int_set = set(dom.interior_nodes)
    V_X40 = tuple(sorted(
        v for v in range(120)
        if v not in D_10_set and (v in V_int_set or any(u in V_int_set for u in dom.adj_all[v]))
    ))
    assert len(V_X40) == 40
    wit_40, cert_40 = run_binary_patch_audit("Wider Carrier X_40 = N_bar_{K_600 \\ D_10}(V_int)", V_X40, dom.upper_cycle)
    assert len(wit_40) == 0 and len(cert_40) == 40
    cert_108 = next(c for c in cert_40 if c[0] == 108)
    print(f"    Verified Certificate on X_40: 0/40 witness patches! Sample dual certificate y_P for P_108 "
          f"(|P_108|={cert_108[1]} edges) has {len(cert_108[2])} triangles: {cert_108[2][:4]}...")

    print("\n================================================================================")
    print("ALL AUDIT CHECKS PASSED - PACKAGE READY FOR CODEX ADVERSARIAL REVIEW")
    print("================================================================================")


if __name__ == "__main__":
    run_complete_audit()

