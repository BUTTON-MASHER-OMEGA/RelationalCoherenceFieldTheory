"""
Post-run observational diagnostics, candidate-region registration, explicit lost-edge
denominators, locking checks, and exact combinatorial incidence classification
(`lco_p3b_core/postrun_taxonomy.py`).

STRICT NON-TELEOLOGY BOUNDARY:
  - This module is purely post-hoc / observational and is NEVER imported by `state.py`
    or `operators.py`.
  - Contains zero golden-ratio constants, target cell counts, or fuzzy resemblance scores.
  - Named polyhedral labels (`tetrahedral_K4`, `octahedral_K222`, `cubical_Q3`,
    `cuboctahedral`, `icosahedral`) require exact graph isomorphism (`nx.is_isomorphic`);
    all ordinary or irregular survivors are classified on equal terms.
"""

from __future__ import annotations

from collections import deque
import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import networkx as nx
import numpy as np

from .operators import (
    DEFAULT_STRICT_TOL,
    evaluate_refinement_proposal,
    evaluate_single_mode_batch_at_vertex,
    generate_connected_two_write_bank_for_edge,
    generate_single_mode_bank_for_vertex,
    generate_single_transport_bank_for_edge,
)
from .state import VariableAdjacencyState, VertexId


def _build_exact_reference_skeletons() -> dict[str, nx.Graph]:
    q3 = nx.hypercube_graph(3)
    cuboct = nx.convert_node_labels_to_integers(nx.line_graph(q3))
    return {
        "tetrahedral_K4": nx.complete_graph(4),
        "octahedral_K222": nx.complete_multipartite_graph(2, 2, 2),
        "cubical_Q3": nx.convert_node_labels_to_integers(q3),
        "cuboctahedral": cuboct,
        "icosahedral": nx.icosahedral_graph(),
    }


_EXACT_SKELETONS: dict[str, nx.Graph] = _build_exact_reference_skeletons()


def build_internal_nx_graph(
    state: VariableAdjacencyState,
    vertex_subset: tuple[VertexId, ...] | list[VertexId] | None = None,
) -> nx.Graph:
    g = nx.Graph()
    v_allow = set(state.internal_vertices if vertex_subset is None else vertex_subset)
    for v in (state.internal_vertices if vertex_subset is None else vertex_subset):
        if v in v_allow:
            g.add_node(v)
    for cid in state.internal_edge_ids:
        e = state.edge(cid)
        if e.u in v_allow and e.v in v_allow:
            g.add_edge(e.u, e.v, cid=cid, mismatch=state.edge_mismatch(cid))
    return g


def algebraic_connectivity_lcc(g: nx.Graph) -> float:
    if g.number_of_nodes() < 2 or g.number_of_edges() == 0:
        return 0.0
    if not nx.is_connected(g):
        return 0.0
    lap = nx.laplacian_matrix(g).toarray().astype(np.float64)
    evals = np.linalg.eigvalsh(lap)
    evals_sorted = np.sort(evals)
    return float(max(0.0, evals_sorted[1]))


def compute_tree_pulled_back_gram(
    state: VariableAdjacencyState,
    ordered_vertices: list[VertexId] | tuple[VertexId, ...],
) -> tuple[np.ndarray, list[VertexId]]:
    """
    Compute gauge-invariant and collective-rotation-invariant internal Gram matrix
        G_{ij} = (T_{root <- v_i} m_{v_i}) . (T_{root <- v_j} m_{v_j})
    on the largest connected component of `ordered_vertices` using live internal edges.
    """
    v_set = set(ordered_vertices)
    if not ordered_vertices:
        return np.zeros((0, 0), dtype=np.float64), []

    # Find largest connected component preserving order in `ordered_vertices`
    visited_all: set[VertexId] = set()
    best_comp: list[VertexId] = []
    best_tree: dict[VertexId, np.ndarray] = {}
    d = state.mode_dim

    for root in ordered_vertices:
        if root in visited_all:
            continue
        tree_f: dict[VertexId, np.ndarray] = {root: np.eye(d, dtype=np.float64)}
        comp: list[VertexId] = [root]
        visited_all.add(root)
        q: deque[VertexId] = deque([root])
        while q:
            cur = q.popleft()
            for cid in state.incident_internal_edge_ids(cur):
                e = state.edge(cid)
                nxt = e.other_endpoint(cur)
                if nxt in v_set and nxt not in visited_all:
                    visited_all.add(nxt)
                    comp.append(nxt)
                    tree_f[nxt] = tree_f[cur] @ e.matrix_into(cur)
                    q.append(nxt)
        if len(comp) > len(best_comp):
            best_comp = comp
            best_tree = tree_f

    comp_in_reg_order = [v for v in ordered_vertices if v in set(best_comp)]
    pulled = np.stack([best_tree[v] @ state.mode(v) for v in comp_in_reg_order], axis=0)
    gram = pulled @ pulled.T
    return gram, comp_in_reg_order


def classify_survivor_component_exact(g_comp: nx.Graph) -> dict[str, Any]:
    """
    Assign a survivor taxonomy class using ONLY exact combinatorial graph invariants
    and exact graph isomorphism (`nx.is_isomorphic`) for named polyhedral skeletons.
    """
    n_v = g_comp.number_of_nodes()
    n_e = g_comp.number_of_edges()
    if n_v < 3 or n_e == 0:
        return {
            "taxonomy_class": "dissolved",
            "exact_polyhedral_match": None,
            "n_vertices": n_v,
            "n_edges": n_e,
            "degree_sequence": sorted((d for _, d in g_comp.degree()), reverse=True),
            "n_triangles": 0,
            "two_core_size": 0,
            "mean_clustering": 0.0,
        }

    deg_seq = sorted((d for _, d in g_comp.degree()), reverse=True)
    n_tri = int(sum(nx.triangles(g_comp).values()) // 3)
    core_nums = nx.core_number(g_comp)
    two_core_size = int(sum(1 for c in core_nums.values() if c >= 2))
    avg_clust = float(nx.average_clustering(g_comp))

    exact_match: str | None = None
    for skel_name, skel_g in _EXACT_SKELETONS.items():
        if n_v == skel_g.number_of_nodes() and n_e == skel_g.number_of_edges():
            skel_deg = sorted((d for _, d in skel_g.degree()), reverse=True)
            if deg_seq == skel_deg and nx.is_isomorphic(g_comp, skel_g):
                exact_match = skel_name
                break

    if exact_match is not None:
        tax = f"exact_polyhedral:{exact_match}"
    elif two_core_size == 0 or n_e <= n_v - 1:
        tax = "tree_or_forest"
    elif two_core_size <= 4 and n_e <= n_v + 1:
        tax = "unicyclic_or_sparse_1core"
    elif n_e >= int(round(1.75 * n_v)) and two_core_size >= int(math.ceil(0.75 * n_v)):
        tax = "dense_irregular_core"
    elif n_tri >= max(3, n_v // 2) and avg_clust >= 0.35:
        tax = "clustered_modular_2core"
    else:
        tax = "ordinary_irregular_2core"

    return {
        "taxonomy_class": tax,
        "exact_polyhedral_match": exact_match,
        "n_vertices": n_v,
        "n_edges": n_e,
        "degree_sequence": deg_seq,
        "n_triangles": n_tri,
        "two_core_size": two_core_size,
        "mean_clustering": round(avg_clust, 6),
    }


def register_candidate_regions(
    state: VariableAdjacencyState,
    fallback_initial_edges: list[tuple[VertexId, VertexId]] | None = None,
) -> dict[str, Any]:
    """
    Register candidate regions at the end of Stage I (`t = T_form`) BEFORE Stage II
    rotational disturbance begins. Never drops fragmented/dissolved states from tables.
    """
    g = build_internal_nx_graph(state)
    comps = sorted(nx.connected_components(g), key=lambda s: (-len(s), min(str(x) for x in s)))

    candidate_regions: list[dict[str, Any]] = []
    for idx, c_set in enumerate(comps):
        if len(c_set) < 3:
            continue
        ordered_v = [v for v in state.internal_vertices if v in c_set]
        sub_g = g.subgraph(ordered_v).copy()
        reg_pairs = [
            (state.edge(cid).u, state.edge(cid).v)
            for cid in state.internal_edge_ids
            if state.edge(cid).u in c_set and state.edge(cid).v in c_set
        ]
        gram_mat, gram_verts = compute_tree_pulled_back_gram(state, ordered_v)
        cls_info = classify_survivor_component_exact(sub_g)
        edge_ells = [state.edge_mismatch(cid) for cid in state.internal_edge_ids if state.edge(cid).u in c_set and state.edge(cid).v in c_set]
        candidate_regions.append(
            {
                "region_id": f"reg_{idx}",
                "pre_dissolved": False,
                "registered_vertices": ordered_v,
                "registered_edge_pairs": reg_pairs,
                "n_registered_vertices": len(ordered_v),
                "n_registered_edges": len(reg_pairs),
                "registered_mean_mismatch": float(np.mean(edge_ells)) if edge_ells else None,
                "algebraic_connectivity_lambda2": round(algebraic_connectivity_lcc(sub_g), 6),
                "gram_vertices": gram_verts,
                "gram_matrix": gram_mat.tolist(),
                "reference_modes": {str(v): state.mode(v).tolist() for v in ordered_v},
                "taxonomy_at_registration": cls_info,
            }
        )

    if not candidate_regions:
        # Pre-dissolved during Stage I: keep in all denominators using full internal vertex set!
        ordered_v = list(state.internal_vertices)
        fb_pairs = list(fallback_initial_edges) if fallback_initial_edges is not None else [
            (state.edge(cid).u, state.edge(cid).v) for cid in state.internal_edge_ids
        ]
        candidate_regions.append(
            {
                "region_id": "reg_0_predissolved",
                "pre_dissolved": True,
                "registered_vertices": ordered_v,
                "registered_edge_pairs": fb_pairs,
                "n_registered_vertices": len(ordered_v),
                "n_registered_edges": len(fb_pairs),
                "registered_mean_mismatch": None,
                "algebraic_connectivity_lambda2": 0.0,
                "gram_vertices": [],
                "gram_matrix": [],
                "reference_modes": {str(v): state.mode(v).tolist() for v in ordered_v},
                "taxonomy_at_registration": {
                    "taxonomy_class": "dissolved",
                    "exact_polyhedral_match": None,
                    "n_vertices": len(ordered_v),
                    "n_edges": state.n_internal_edges,
                    "degree_sequence": [],
                    "n_triangles": 0,
                    "two_core_size": 0,
                    "mean_clustering": 0.0,
                },
            }
        )

    return {
        "n_candidate_regions_ge3": sum(1 for r in candidate_regions if not r["pre_dissolved"]),
        "total_internal_edges_at_registration": state.n_internal_edges,
        "primary_region": candidate_regions[0],
        "all_regions": candidate_regions,
    }


def evaluate_registered_region_retention(
    state: VariableAdjacencyState,
    primary_reg: dict[str, Any],
    theta_elim: float = 0.75,
) -> dict[str, Any]:
    """
    Evaluate structural retention, explicit lost-edge denominators, gauge-invariant
    internal Gram preservation, boundary-contact mismatch, and exact survivor taxonomy
    of `primary_reg` on `state`.
    """
    reg_verts: list[VertexId] = list(primary_reg["registered_vertices"])
    reg_v_set = set(reg_verts)
    reg_pairs: list[tuple[VertexId, VertexId]] = [tuple(p) for p in primary_reg["registered_edge_pairs"]]  # type: ignore[misc]
    n_reg_edges = len(reg_pairs)

    retained_count = 0
    retained_mismatch_sum = 0.0
    for u, v in reg_pairs:
        cid = state.live_cid_between(u, v)
        if cid is not None:
            retained_count += 1
            retained_mismatch_sum += state.edge_mismatch(cid)

    lost_count = max(0, n_reg_edges - retained_count)
    denom = max(1, n_reg_edges)
    reg_edge_retention = float(retained_count) / float(denom)
    loss_penalized_mismatch = float(retained_mismatch_sum + float(theta_elim) * lost_count) / float(denom)

    # Live internal edges within V_reg (includes newly born edges during Stage II!)
    sub_g = build_internal_nx_graph(state, vertex_subset=reg_verts)
    n_live_in_reg = sub_g.number_of_edges()
    live_ells = [float(d["mismatch"]) for _, _, d in sub_g.edges(data=True)]
    live_mean_ell = float(np.mean(live_ells)) if live_ells else None

    comps = sorted(nx.connected_components(sub_g), key=lambda s: -len(s))
    n_comps = len(comps)
    lcc_nodes = comps[0] if comps else set()
    lcc_size = len(lcc_nodes)
    lcc_frac = float(lcc_size) / float(max(1, len(reg_verts)))
    dissolved = bool(primary_reg["pre_dissolved"] or lcc_size < 3 or n_live_in_reg == 0)

    lcc_sub = sub_g.subgraph([v for v in reg_verts if v in lcc_nodes]).copy()
    tax_info = classify_survivor_component_exact(lcc_sub) if not dissolved else {
        "taxonomy_class": "dissolved",
        "exact_polyhedral_match": None,
        "n_vertices": lcc_size,
        "n_edges": lcc_sub.number_of_edges(),
        "degree_sequence": sorted((d for _, d in lcc_sub.degree()), reverse=True),
        "n_triangles": 0,
        "two_core_size": 0,
        "mean_clustering": 0.0,
    }

    # Gauge-invariant & collective-rotation-invariant Gram RMS on surviving LCC
    gram_rms: float | None = None
    ref_gram_verts = list(primary_reg.get("gram_vertices", []))
    if (not dissolved) and len(ref_gram_verts) >= 3:
        cur_gram, cur_g_verts = compute_tree_pulled_back_gram(state, [v for v in reg_verts if v in lcc_nodes])
        if len(cur_g_verts) >= 3:
            ref_idx_map = {v: idx for idx, v in enumerate(ref_gram_verts)}
            shared = [v for v in cur_g_verts if v in ref_idx_map]
            if len(shared) >= 3:
                cur_map = {v: idx for idx, v in enumerate(cur_g_verts)}
                ref_mat = np.asarray(primary_reg["gram_matrix"], dtype=np.float64)
                r_idx = [ref_idx_map[v] for v in shared]
                c_idx = [cur_map[v] for v in shared]
                sub_ref = ref_mat[np.ix_(r_idx, r_idx)]
                sub_cur = cur_gram[np.ix_(c_idx, c_idx)]
                gram_rms = float(np.sqrt(np.mean((sub_cur - sub_ref) ** 2)))

    # External boundary contact mismatch & angular displacement from t = T_form
    ext_cids = state.external_contact_ids
    if len(ext_cids) > 0:
        b_ells = [state.edge_mismatch(cid) for cid in ext_cids]
        boundary_mean_ell: float | None = float(np.mean(b_ells))
    else:
        boundary_mean_ell = None

    ref_modes_map = primary_reg.get("reference_modes", {})
    ang_shifts_deg: list[float] = []
    for v in lcc_nodes:
        s_key = str(v)
        if s_key in ref_modes_map:
            m0 = np.asarray(ref_modes_map[s_key], dtype=np.float64)
            mt = state.mode(v)
            dot = float(np.clip(np.dot(m0, mt), -1.0, 1.0))
            ang_shifts_deg.append(math.degrees(math.acos(dot)))
    mean_mode_shift_deg = float(np.mean(ang_shifts_deg)) if ang_shifts_deg else 0.0

    return {
        "n_registered_edges": n_reg_edges,
        "retained_registered_edges": retained_count,
        "lost_registered_edges": lost_count,
        "registered_edge_retention": round(reg_edge_retention, 6),
        "live_internal_edges_in_region": n_live_in_reg,
        "live_mean_mismatch": (round(live_mean_ell, 6) if live_mean_ell is not None else None),
        "loss_penalized_registered_mismatch": round(loss_penalized_mismatch, 6),
        "component_count": n_comps,
        "lcc_size": lcc_size,
        "lcc_fraction": round(lcc_frac, 6),
        "algebraic_connectivity_lcc": round(algebraic_connectivity_lcc(lcc_sub), 6),
        "dissolved": dissolved,
        "transported_gram_rms_on_lcc": (round(gram_rms, 6) if gram_rms is not None else None),
        "boundary_contact_mean_mismatch": (round(boundary_mean_ell, 6) if boundary_mean_ell is not None else None),
        "mean_mode_angular_shift_deg": round(mean_mode_shift_deg, 4),
        "survivor_taxonomy": tax_info,
    }


def compute_coherence_degree_association(state: VariableAdjacencyState) -> dict[str, Any]:
    """
    Compute conditional association between internal vertex degree `deg(v)` and vertex
    mean relational coherence `1 - mean_ell(v)` across internal vertices with `deg(v) >= 1`.
    """
    degs: list[float] = []
    cohs: list[float] = []
    for v in state.internal_vertices:
        cids = state.incident_internal_edge_ids(v)
        if not cids:
            continue
        degs.append(float(len(cids)))
        mean_ell = float(np.mean([state.edge_mismatch(cid) for cid in cids]))
        cohs.append(1.0 - mean_ell)

    if len(degs) < 3 or float(np.std(degs)) < 1e-12 or float(np.std(cohs)) < 1e-12:
        return {
            "n_active_vertices": len(degs),
            "pearson_r_degree_vs_coherence": 0.0,
            "mean_degree": float(np.mean(degs)) if degs else 0.0,
            "mean_coherence": float(np.mean(cohs)) if cohs else 0.0,
            "conditional_note": "Association conditional on active bilateral admission/elimination law.",
        }

    r_val = float(np.corrcoef(np.asarray(degs), np.asarray(cohs))[0, 1])
    return {
        "n_active_vertices": len(degs),
        "pearson_r_degree_vs_coherence": round(r_val, 6),
        "mean_degree": round(float(np.mean(degs)), 4),
        "mean_coherence": round(float(np.mean(cohs)), 6),
        "conditional_note": "Association conditional on active bilateral admission/elimination law.",
    }


def check_finer_or_two_write_unlocking(
    state: VariableAdjacencyState,
    policy: str = "R2",
    tol: float = DEFAULT_STRICT_TOL,
) -> dict[str, int]:
    """
    Diagnostic check on any post-cycle or resting state: count how many moves in
    `B_coarse`, `B_default`, and `B_two_write` are currently strictly admissible.
    Isolates coarse-proposal-bank locking (`B_coarse == 0` while `B_default > 0`).
    """
    coarse_adm = 0
    default_adm = 0
    two_write_adm = 0

    for v in state.internal_vertices:
        c_cands = generate_single_mode_bank_for_vertex(state, v, bank_name="B_coarse")
        for _, r2_ok, r1_ok, p2_ok, _, _, _ in evaluate_single_mode_batch_at_vertex(state, v, c_cands, tol=tol):
            if (r2_ok if policy == "R2" else (r1_ok if policy == "R1" else p2_ok)):
                coarse_adm += 1
        d_cands = generate_single_mode_bank_for_vertex(state, v, bank_name="B_default")
        for _, r2_ok, r1_ok, p2_ok, _, _, _ in evaluate_single_mode_batch_at_vertex(state, v, d_cands, tol=tol):
            if (r2_ok if policy == "R2" else (r1_ok if policy == "R1" else p2_ok)):
                default_adm += 1

    for cid in state.internal_edge_ids:
        for p in generate_single_transport_bank_for_edge(state, cid, bank_name="B_default"):
            if evaluate_refinement_proposal(state, p, tol=tol).accepted_for_policy(policy):
                default_adm += 1
        for p in generate_connected_two_write_bank_for_edge(state, cid):
            if evaluate_refinement_proposal(state, p, tol=tol).accepted_for_policy(policy):
                two_write_adm += 1

    return {
        "admissible_in_B_coarse": coarse_adm,
        "admissible_in_B_default": default_adm,
        "admissible_connected_two_writes": two_write_adm,
    }
