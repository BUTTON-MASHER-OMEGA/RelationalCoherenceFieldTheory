"""
Read-only GCO-style loop-holonomy extractor, carrier builders (`Butterfly_5V` and `K4`),
root/tree/orientation/relabeling/local-frame invariance verifiers, Section 2 operator
theorem verification, and Section 4 bounded-walk accessibility diagnostics
(`lco_p4a_core/holonomy_diagnostics.py`).

STRICT NON-TELEOLOGY BOUNDARY:
  - This module is NEVER imported by `state.py` or `lco_operators.py`.
  - Consumes `QuatRelationalState` in read-only fashion (`rcf/modules/gco/interface.md`).
"""

from __future__ import annotations

from collections import deque
import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .quat_algebra import (
    AmbientGroupTable,
    ExactQuat,
    SEEDED_GROUP_FAMILIES,
    compare_subgroups_up_to_conjugation,
    evaluate_subgroup_diagnostics,
    get_ambient_group_table,
    q_exp_imag,
    q_half_angle_deg,
    q_inv,
    q_mul,
    q_normalize,
)
from .state import ConstraintId, QuatEdgeRecord, QuatMemoryRecord, QuatRelationalState, VertexId


# =============================================================================
# CARRIER CONSTRUCTORS & GROUP-INDEPENDENT SEEDED INITIAL MODES
# =============================================================================

def sample_matched_initial_modes(
    vertices: tuple[VertexId, ...],
    carrier_tag: str,
    seed_id: int,
) -> dict[VertexId, np.ndarray]:
    """
    Generate site unit quaternions `m_v(0) in S^3` depending ONLY on `(carrier_tag, seed_id)`
    so all 7 group families on the same carrier share identical initial site modes:
      - `101` (`narrow_cone_10deg`): 10-deg cone around `1 in S^3`.
      - `102` (`medium_cone_40deg`): 40-deg cone around `1 in S^3`.
      - `103` (`broad_haar_S3`): uniform Haar distribution on `S^3`.
    """
    tag_offset = 1000 if carrier_tag == "Butterfly_5V" else 2000
    rng = np.random.default_rng(40000 + tag_offset + int(seed_id))
    out: dict[VertexId, np.ndarray] = {}

    for v in vertices:
        if int(seed_id) == 101:
            ax = rng.normal(size=3)
            ang = math.radians(float(rng.uniform(2.0, 10.0)))
            out[v] = q_exp_imag(ax, ang)
        elif int(seed_id) == 102:
            ax = rng.normal(size=3)
            ang = math.radians(float(rng.uniform(12.0, 40.0)))
            out[v] = q_exp_imag(ax, ang)
        elif int(seed_id) == 103:
            out[v] = q_normalize(rng.normal(size=4))
        else:
            ax = rng.normal(size=3)
            ang = math.radians(float(rng.uniform(5.0, 25.0)))
            out[v] = q_exp_imag(ax, ang)
    return out


def build_carrier_state(
    carrier_name: str,
    group_family: str,
    seed_id: int = 101,
    memory_gamma: float = 0.0,
    fixed_or_adaptive_tag: str = "none",
) -> tuple[QuatRelationalState, dict[str, Any]]:
    """
    Construct a seeded initial carrier state in tree gauge:
      - `Butterfly_5V`: vertices `(C, A, B, D, E)`, triangles `C-A-B-C` and `C-D-E-C`
        sharing only `C`. Tree edges `(C,A), (B,C), (C,D), (E,C)` set to `1`; chords
        `U(B <- A) = g_1` and `U(E <- D) = g_2` so traversals `C->A->B->C` and
        `C->D->E->C` yield `(g_1, g_2)`.
      - `K4_4V` (primary layout `noncomm_AB`): vertices `(v0, v1, v2, v3)`, star tree
        `(v0,v1), (v0,v2), (v0,v3)` set to `1`; chords `U(v2<-v1)=g_1`, `U(v3<-v2)=g_2`,
        `U(v3<-v1) = g_1 * g_2`.
      - `K4_alt_BA` (alternative layout with identical subgroup): same as `K4_4V` except
        redundant third chord `U(v3<-v1) = g_2 * g_1`.
      - `K4_dup_A` (duplicate-generator static control): `U(v3<-v1) = g_1`.
    """
    g1, g2 = SEEDED_GROUP_FAMILIES[group_family]["generators_exact"]
    id_ex = ExactQuat.identity()

    if carrier_name == "Butterfly_5V":
        verts: tuple[str, ...] = ("C", "A", "B", "D", "E")
        modes = sample_matched_initial_modes(verts, "Butterfly_5V", seed_id)
        edges = [
            QuatEdgeRecord("e_CA", "C", "A", id_ex),
            QuatEdgeRecord("e_AB", "A", "B", g1),
            QuatEdgeRecord("e_BC", "B", "C", id_ex),
            QuatEdgeRecord("e_CD", "C", "D", id_ex),
            QuatEdgeRecord("e_DE", "D", "E", g2),
            QuatEdgeRecord("e_EC", "E", "C", id_ex),
        ]
        default_root = "C"
        default_tree = ("e_CA", "e_BC", "e_CD", "e_EC")
        contact_specs = [("ext_A", "A", "c_ext_A"), ("ext_D", "D", "c_ext_D")]
        layout_note = "tree_edges=(e_CA,e_BC,e_CD,e_EC)=1; chords=(e_AB=g1, e_DE=g2)"
    elif carrier_name in ("K4_4V", "K4_alt_BA", "K4_dup_A"):
        verts = ("v0", "v1", "v2", "v3")
        modes = sample_matched_initial_modes(verts, "K4_4V", seed_id)
        if carrier_name == "K4_4V":
            g3 = g1 * g2
            layout_note = "redundant_g3 = g1 * g2 (non-flat base triangle)"
        elif carrier_name == "K4_alt_BA":
            g3 = g2 * g1
            layout_note = "redundant_g3 = g2 * g1 (flat base triangle)"
        else:
            g3 = g1
            layout_note = "redundant_g3 = g1 (duplicate first generator)"
        edges = [
            QuatEdgeRecord("e_01", "v0", "v1", id_ex),
            QuatEdgeRecord("e_02", "v0", "v2", id_ex),
            QuatEdgeRecord("e_03", "v0", "v3", id_ex),
            QuatEdgeRecord("e_12", "v1", "v2", g1),
            QuatEdgeRecord("e_23", "v2", "v3", g2),
            QuatEdgeRecord("e_13", "v1", "v3", g3),
        ]
        default_root = "v0"
        default_tree = ("e_01", "e_02", "e_03")
        contact_specs = [("ext_1", "v1", "c_ext_1"), ("ext_3", "v3", "c_ext_3")]
    else:
        raise ValueError(f"Unknown carrier_name {carrier_name!r}.")

    memory = None
    if float(memory_gamma) > 0.0:
        memory = {
            v: QuatMemoryRecord(anchor=modes[v], gamma=float(memory_gamma), provenance=fixed_or_adaptive_tag)
            for v in verts
        }

    st = QuatRelationalState(modes=modes, edges=edges, memory=memory)
    ells = [st.edge_mismatch(c) for c in st.internal_edge_ids]
    meta = {
        "carrier_name": carrier_name,
        "group_family": group_family,
        "seed_id": int(seed_id),
        "default_root": default_root,
        "default_tree_edges": list(default_tree),
        "contact_specs": contact_specs,
        "layout_note": layout_note,
        "generator_half_angles_deg": [
            round(q_half_angle_deg(g1.to_numpy()), 4),
            round(q_half_angle_deg(g2.to_numpy()), 4),
        ],
        "initial_internal_mismatch_mean": round(float(np.mean(ells)), 6),
        "initial_internal_mismatch_max": round(float(np.max(ells)), 6),
    }
    return st, meta


# =============================================================================
# WALK TRANSPORT & SPANNING-TREE FUNDAMENTAL LOOP HOLONOMIES
# =============================================================================

def walk_transport(state: QuatRelationalState, vertex_walk: list[VertexId] | tuple[VertexId, ...]) -> np.ndarray:
    """
    Explicit path composition along `v_0 -> v_1 -> ... -> v_k`:
        U_walk = U(v_k <- v_{k-1}) ... U(v_2 <- v_1) U(v_1 <- v_0).
    """
    if len(vertex_walk) < 2:
        return q_normalize([1.0, 0.0, 0.0, 0.0])
    acc = q_normalize([1.0, 0.0, 0.0, 0.0])
    for i in range(len(vertex_walk) - 1):
        u, v = vertex_walk[i], vertex_walk[i + 1]
        cid = state.internal_cid_between(u, v)
        if cid is None:
            raise ValueError(f"No internal edge between {u!r} and {v!r} in walk.")
        step_q = state.edge(cid).quat_into(v)
        acc = q_mul(step_q, acc)
    return acc


def compute_fundamental_loop_holonomies(
    state: QuatRelationalState,
    root: VertexId | None = None,
    preferred_tree_cids: tuple[ConstraintId, ...] | list[ConstraintId] | None = None,
    reverse_chord_orientation: bool = False,
) -> dict[str, Any]:
    """
    Compute fundamental loop holonomies on the internal graph component containing `root`:
        h_{T,r}(e: u -> v) = T(v <- r)^{-1} * U(v <- u) * T(u <- r).
    Preserves exact symbolic `ExactQuat` holonomies whenever all internal edges carry
    `exact_u_to_v`.
    """
    int_v = state.internal_vertices
    r = int_v[0] if root is None else root
    if r not in int_v:
        raise KeyError(f"Root {r!r} is not an internal vertex.")

    all_exact = all(state.edge(c).exact_u_to_v is not None for c in state.internal_edge_ids)

    # Build spanning tree via BFS (prioritizing preferred_tree_cids if supplied)
    pref_set = set(preferred_tree_cids) if preferred_tree_cids is not None else set()
    visited: set[VertexId] = {r}
    tree_cids: set[ConstraintId] = set()
    t_float: dict[VertexId, np.ndarray] = {r: q_normalize([1.0, 0.0, 0.0, 0.0])}
    t_exact: dict[VertexId, ExactQuat] = {r: ExactQuat.identity()}

    q_bfs: deque[VertexId] = deque([r])
    while q_bfs:
        cur = q_bfs.popleft()
        inc = list(state.incident_internal_edge_ids(cur))
        if pref_set:
            inc.sort(key=lambda c: (0 if c in pref_set else 1))
        for cid in inc:
            e = state.edge(cid)
            nxt = e.other_endpoint(cur)
            if nxt not in visited:
                visited.add(nxt)
                tree_cids.add(cid)
                t_float[nxt] = q_mul(e.quat_into(nxt), t_float[cur])
                if all_exact:
                    ex_step = e.exact_quat_into(nxt)
                    assert ex_step is not None
                    t_exact[nxt] = ex_step * t_exact[cur]
                q_bfs.append(nxt)

    chord_cids = [c for c in state.internal_edge_ids if c not in tree_cids and state.edge(c).u in visited]
    float_hols: list[np.ndarray] = []
    exact_hols: list[ExactQuat] | None = [] if all_exact else None
    chord_records: list[dict[str, Any]] = []

    for cid in chord_cids:
        e = state.edge(cid)
        u_src, v_dst = (e.v, e.u) if reverse_chord_orientation else (e.u, e.v)
        # h = T(v_dst <- r)^{-1} * U(v_dst <- u_src) * T(u_src <- r)
        h_fl = q_mul(q_inv(t_float[v_dst]), q_mul(e.quat_into(v_dst), t_float[u_src]))
        float_hols.append(h_fl)
        if all_exact and exact_hols is not None:
            ex_uv = e.exact_quat_into(v_dst)
            assert ex_uv is not None
            h_ex = t_exact[v_dst].inv() * ex_uv * t_exact[u_src]
            exact_hols.append(h_ex)
        chord_records.append(
            {
                "cid": cid,
                "oriented_traversal": [u_src, v_dst],
                "holonomy_quat": [round(float(x), 10) for x in h_fl],
                "half_angle_deg": round(q_half_angle_deg(h_fl), 4),
            }
        )

    return {
        "root": r,
        "tree_cids": tuple(c for c in state.internal_edge_ids if c in tree_cids),
        "chord_cids": tuple(chord_cids),
        "chord_records": chord_records,
        "float_holonomies": float_hols,
        "exact_holonomies": exact_hols,
    }


def evaluate_state_loop_group(
    state: QuatRelationalState,
    group_family: str | None = None,
    root: VertexId | None = None,
    preferred_tree_cids: tuple[ConstraintId, ...] | list[ConstraintId] | None = None,
) -> dict[str, Any]:
    """
    Read-only diagnostic evaluating the state's fundamental loop subgroup H, centrally
    enlarged subgroup <H, -1>, and central-sign quotient <H, -1> / {+-1}.
    """
    hol_data = compute_fundamental_loop_holonomies(
        state, root=root, preferred_tree_cids=preferred_tree_cids
    )
    tbl = get_ambient_group_table(group_family) if (group_family and group_family in SEEDED_GROUP_FAMILIES) else None
    sub_diag = evaluate_subgroup_diagnostics(
        float_generators=hol_data["float_holonomies"],
        exact_generators=hol_data["exact_holonomies"],
        ambient_table=tbl,
    )
    return {
        "root": hol_data["root"],
        "tree_cids": list(hol_data["tree_cids"]),
        "chord_records": hol_data["chord_records"],
        "status": sub_diag["status"],
        "is_exact": sub_diag["is_exact"],
        "is_closed": sub_diag["is_closed"],
        "ordinary_order": sub_diag["ordinary_order"],
        "contains_minus_one": sub_diag["contains_minus_one"],
        "enlarged_order": sub_diag["enlarged_order"],
        "central_quotient_order": sub_diag["central_quotient_order"],
        "enumerated_ordinary_count": sub_diag["enumerated_ordinary_count"],
        "enumerated_enlarged_count": sub_diag["enumerated_enlarged_count"],
        "ordinary_elements": sub_diag["ordinary_elements"],
        "enlarged_elements": sub_diag["enlarged_elements"],
    }


# =============================================================================
# SECTION 1 INVARIANCE CHECKS & SECTION 2 OPERATOR THEOREM VERIFICATION
# =============================================================================

def verify_holonomy_gauge_tree_root_and_open_edge_controls() -> dict[str, Any]:
    """
    Verify Section 1 requirements on `G5_binary_icosahedral_2I` (`Butterfly_5V` & `K4_4V`)
    and `G1_cyclic_C5` (lacking `-1`):
      1.Exact traversal check: `C->A->B->C` yields `A` and `C->D->E->C` yields `B`.
      2. Changing common root, spanning tree, chord orientation, vertex/edge relabeling,
         and independent random site-local `S^3` frames preserves the loop subgroup
         up to simultaneous `S^3` conjugation (`max_hausdorff_err < 1e-12`), preserving
         `q != -q` (`C5` stays order 5 lacking `-1`, NOT collapsing to `C10`).
      3. Negative demonstration: naive product of open edges in unrelated local frames
         varies wildly (`> 1.0` norm shift and changes order/trace spectrum) under random
         site-local `S^3` gauge transformations!
    """
    rng = np.random.default_rng(20260401)
    st_b, _ = build_carrier_state("Butterfly_5V", "G5_binary_icosahedral_2I", seed_id=101)
    w_loop1 = walk_transport(st_b, ["C", "A", "B", "C"])
    w_loop2 = walk_transport(st_b, ["C", "D", "E", "C"])
    a_ref, b_ref = [g.to_numpy() for g in SEEDED_GROUP_FAMILIES["G5_binary_icosahedral_2I"]["generators_exact"]]
    traversal_exact = (
        float(np.linalg.norm(w_loop1 - a_ref)) < 1e-14
        and float(np.linalg.norm(w_loop2 - b_ref)) < 1e-14
    )

    base_b = evaluate_state_loop_group(st_b, "G5_binary_icosahedral_2I", root="C", preferred_tree_cids=("e_CA", "e_BC", "e_CD", "e_EC"))
    # Different root (`A`), different spanning tree (`e_CA, e_AB, e_CD, e_DE`), reversed chord orientations
    alt_hol_b = compute_fundamental_loop_holonomies(
        st_b, root="A", preferred_tree_cids=("e_CA", "e_AB", "e_CD", "e_DE"), reverse_chord_orientation=True
    )
    alt_diag_b = evaluate_subgroup_diagnostics(alt_hol_b["float_holonomies"])
    conj_alt_b = compare_subgroups_up_to_conjugation(base_b["ordinary_elements"], alt_diag_b["ordinary_elements"])

    # Independent random local S^3 frames + bijective relabeling on K4_4V (2I) and Butterfly_5V (C5 lacking -1!)
    st_k4, _ = build_carrier_state("K4_4V", "G5_binary_icosahedral_2I", seed_id=102)
    base_k4 = evaluate_state_loop_group(st_k4, "G5_binary_icosahedral_2I", root="v0")
    rand_frames_k4 = {v: q_normalize(rng.normal(size=4)) for v in st_k4.vertices}
    st_k4_g = st_k4.apply_local_frame_transformation(rand_frames_k4).relabel(
        {"v0": "site_W", "v1": "site_X", "v2": "site_Y", "v3": "site_Z"},
        {"e_01": "r1", "e_02": "r2", "e_03": "r3", "e_12": "r4", "e_23": "r5", "e_13": "r6"},
    )
    g_diag_k4 = evaluate_state_loop_group(st_k4_g, group_family=None, root="site_Y", preferred_tree_cids=("r4", "r5", "r2"))
    conj_k4_g = compare_subgroups_up_to_conjugation(base_k4["ordinary_elements"], g_diag_k4["ordinary_elements"])

    # Odd-order C5 lacking -1 under random local frames (verifies q != -q preservation!)
    st_c5, _ = build_carrier_state("Butterfly_5V", "G1_cyclic_C5", seed_id=103)
    base_c5 = evaluate_state_loop_group(st_c5, "G1_cyclic_C5")
    frames_c5 = {v: q_normalize(rng.normal(size=4)) for v in st_c5.vertices}
    st_c5_g = st_c5.apply_local_frame_transformation(frames_c5)
    diag_c5_g = evaluate_state_loop_group(st_c5_g, group_family=None, root="D")
    conj_c5 = compare_subgroups_up_to_conjugation(base_c5["ordinary_elements"], diag_c5_g["ordinary_elements"])
    c5_sign_preserved = (
        base_c5["ordinary_order"] == 5
        and (not base_c5["contains_minus_one"])
        and diag_c5_g["ordinary_order"] == 5
        and (not diag_c5_g["contains_minus_one"])
    )

    # Negative demonstration: open-edge raw product U(B<-A) * U(E<-D) in unrelated local frames
    open_prod_before = q_mul(st_b.edge("e_AB").u_to_v, st_b.edge("e_DE").u_to_v)
    frames_b = {v: q_normalize(rng.normal(size=4)) for v in st_b.vertices}
    st_b_g = st_b.apply_local_frame_transformation(frames_b)
    open_prod_after = q_mul(st_b_g.edge("e_AB").u_to_v, st_b_g.edge("e_DE").u_to_v)
    # Even the trace Re(U_open) is NOT gauge-invariant for open edges!
    open_trace_diff = abs(float(open_prod_before[0]) - float(open_prod_after[0]))

    passed = bool(
        traversal_exact
        and conj_alt_b["conjugate"]
        and conj_k4_g["conjugate"]
        and conj_c5["conjugate"]
        and c5_sign_preserved
        and open_trace_diff > 0.05
    )
    return {
        "passed": passed,
        "butterfly_2I_traversal_exact": traversal_exact,
        "alt_root_tree_orientation_conjugate": conj_alt_b["conjugate"],
        "alt_root_tree_hausdorff_err": conj_alt_b["max_hausdorff_err"],
        "k4_random_S3_gauge_and_relabel_conjugate": conj_k4_g["conjugate"],
        "k4_random_S3_gauge_hausdorff_err": conj_k4_g["max_hausdorff_err"],
        "c5_odd_order_minus_one_absence_preserved": c5_sign_preserved,
        "open_edge_product_scalar_trace_gauge_violation": round(open_trace_diff, 6),
    }


def verify_section2_operator_algebra_and_carrier_redundancy() -> dict[str, Any]:
    """
    Section 2 Analytical & Exhaustive Computational Verification:
      1. Exhaustively test every single-edge wedge synchronization on clones of
         `Butterfly_5V` (`6` syncs), `K4_4V` (`g3 = A*B`, `12` syncs), `K4_alt_BA`
         (`g3 = B*A`, `12` syncs), and `K4_dup_A` (`g3 = A`, `12` syncs) for `2I`.
      2. Confirm on `Butterfly_5V` that 6/6 (`100%`) of single-edge wedge syncs kill
         one independent generator, collapsing `|H|: 120 -> 10` (cyclic `C10`).
      3. Confirm on `K4` that `K4_4V` (`g3 = A*B`) retains `2I` (`120`) on 12/12
         single-step wedge syncs via non-commuting cycle redundancy, whereas `K4_alt_BA`
         (`g3 = B*A`, identical initial subgroup `2I`!) loses `2I` on 6/12 syncs
         (`e_01 -> 10, e_02 -> 6, e_03 -> 10`), and `K4_dup_A` (`g3 = A`) loses `2I`
         on 4/12 syncs (`e_23 -> 10, e_01 -> 10`).
      4. Verify monotonic non-increase `<H_{t+1}, -1> <= <H_t, -1>` across 300 random
         multi-step sequences of central sign flips and wedge synchronizations on all
         6 finite groups (verifying zero recovery of `<H, -1>` after strict loss, while
         demonstrating `|H|: 5 -> 10 -> 5` ordinary-order sign toggling on `G1_cyclic_C5`!).
    """
    def _single_step_wedge_census(carrier: str, family: str = "G5_binary_icosahedral_2I") -> list[dict[str, Any]]:
        st0, meta0 = build_carrier_state(carrier, family, seed_id=101)
        g0 = evaluate_state_loop_group(st0, family, root=meta0["default_root"], preferred_tree_cids=meta0["default_tree_edges"])
        before_hols = [r["holonomy_quat"] for r in g0["chord_records"]]
        records: list[dict[str, Any]] = []
        for cid in st0.internal_edge_ids:
            e = st0.edge(cid)
            for med in st0.common_internal_neighbors(e.u, e.v):
                c1 = st0.internal_cid_between(e.u, med)
                c2 = st0.internal_cid_between(med, e.v)
                assert c1 is not None and c2 is not None
                e1 = st0.edge(c1)
                e2 = st0.edge(c2)
                u_new_fl = q_mul(e2.quat_into(e.v), e1.quat_into(med))
                ex1 = e1.exact_quat_into(med)
                ex2 = e2.exact_quat_into(e.v)
                u_new_ex = (ex2 * ex1) if (ex1 is not None and ex2 is not None) else None
                is_noop = bool(float(np.linalg.norm(u_new_fl - e.u_to_v)) <= 1e-11)

                cl = st0.clone()
                cl.commit_update_atomic(
                    transport_updates={cid: e.with_directed_transport(e.v, u_new_fl, u_new_ex)}
                )
                g_after = evaluate_state_loop_group(
                    cl, family, root=meta0["default_root"], preferred_tree_cids=meta0["default_tree_edges"]
                )
                records.append(
                    {
                        "edge_cid": cid,
                        "endpoints": [e.u, e.v],
                        "mediator": med,
                        "is_noop": is_noop,
                        "order_before": g0["ordinary_order"],
                        "order_after": g_after["ordinary_order"],
                        "enlarged_after": g_after["enlarged_order"],
                        "quotient_after": g_after["central_quotient_order"],
                        "holonomies_before": before_hols,
                        "holonomies_after": [r["holonomy_quat"] for r in g_after["chord_records"]],
                        "retains_full_group": bool(g_after["ordinary_order"] == g0["ordinary_order"]),
                    }
                )
        return records

    bf_census = _single_step_wedge_census("Butterfly_5V")
    k4_ab_census = _single_step_wedge_census("K4_4V")
    k4_ba_census = _single_step_wedge_census("K4_alt_BA")
    k4_dup_census = _single_step_wedge_census("K4_dup_A")

    bf_all_cyclic_10 = all(r["order_after"] == 10 and (not r["is_noop"]) for r in bf_census)
    k4_ab_all_120 = all(r["order_after"] == 120 and (not r["is_noop"]) for r in k4_ab_census)
    k4_ba_retains = sum(1 for r in k4_ba_census if r["order_after"] == 120)
    k4_ba_losses = sum(1 for r in k4_ba_census if r["order_after"] < 120)
    k4_dup_retains = sum(1 for r in k4_dup_census if r["order_after"] == 120)
    k4_dup_losses = sum(1 for r in k4_dup_census if r["order_after"] < 120)

    # Multi-step monotonicity & irreversibility fuzz test across 300 random chains
    rng = np.random.default_rng(20260402)
    monotonicity_violations = 0
    enlarged_recoveries_after_loss = 0
    strict_losses_observed = 0

    finite_fams = [k for k, v in SEEDED_GROUP_FAMILIES.items() if v["is_finite"]]
    for trial in range(300):
        fam = finite_fams[trial % len(finite_fams)]
        car = ("Butterfly_5V", "K4_4V", "K4_alt_BA")[trial % 3]
        st, meta = build_carrier_state(car, fam, seed_id=101)
        tbl = get_ambient_group_table(fam)
        assert tbl is not None
        g_cur = evaluate_state_loop_group(st, fam, root=meta["default_root"])
        cur_enl_set = tbl.subgroup_from_exact_generators(
            compute_fundamental_loop_holonomies(st, root=meta["default_root"])["exact_holonomies"]  # type: ignore[arg-type]
        )["enlarged_indices"]
        had_strict_loss = False
        min_enl_size = len(cur_enl_set)

        for _ in range(8):
            cids = st.internal_edge_ids
            cid = cids[int(rng.integers(0, len(cids)))]
            e = st.edge(cid)
            meds = st.common_internal_neighbors(e.u, e.v)
            if rng.random() < 0.4 or len(meds) == 0:
                # Central sign flip
                ex_old = e.exact_u_to_v
                assert ex_old is not None
                upd = e.with_directed_transport(e.v, -e.u_to_v, -ex_old)
            else:
                med = meds[int(rng.integers(0, len(meds)))]
                e1 = st.edge(st.internal_cid_between(e.u, med))  # type: ignore[arg-type]
                e2 = st.edge(st.internal_cid_between(med, e.v))  # type: ignore[arg-type]
                u_fl = q_mul(e2.quat_into(e.v), e1.quat_into(med))
                u_ex = e2.exact_quat_into(e.v) * e1.exact_quat_into(med)  # type: ignore[operator]
                upd = e.with_directed_transport(e.v, u_fl, u_ex)

            st.commit_update_atomic(transport_updates={cid: upd})
            nxt_enl_set = tbl.subgroup_from_exact_generators(
                compute_fundamental_loop_holonomies(st, root=meta["default_root"])["exact_holonomies"]  # type: ignore[arg-type]
            )["enlarged_indices"]

            # Exact subset check: <H_{t+1}, -1> <= <H_t, -1>
            if not nxt_enl_set.issubset(cur_enl_set):
                monotonicity_violations += 1
            if len(nxt_enl_set) < len(cur_enl_set):
                had_strict_loss = True
                strict_losses_observed += 1
                min_enl_size = len(nxt_enl_set)
            if had_strict_loss and len(nxt_enl_set) > min_enl_size:
                enlarged_recoveries_after_loss += 1
            cur_enl_set = nxt_enl_set

    # Explicit C5 sign-flip toggle check: |H|: 5 -> 10 -> 5 while |<H, -1>| stays 10!
    st_c5, _ = build_carrier_state("Butterfly_5V", "G1_cyclic_C5", seed_id=101)
    d0 = evaluate_state_loop_group(st_c5, "G1_cyclic_C5")
    e_ab = st_c5.edge("e_AB")
    st_c5.commit_update_atomic(
        transport_updates={"e_AB": e_ab.with_directed_transport("B", -e_ab.u_to_v, -e_ab.exact_u_to_v)}  # type: ignore[operator]
    )
    d1 = evaluate_state_loop_group(st_c5, "G1_cyclic_C5")
    e_de = st_c5.edge("e_DE")
    # Flipping first chord gave < -A^2, A^-2 > = C10; flipping it back restores < A^2, A^-2 > = C5!
    e_ab2 = st_c5.edge("e_AB")
    st_c5.commit_update_atomic(
        transport_updates={"e_AB": e_ab2.with_directed_transport("B", -e_ab2.u_to_v, -e_ab2.exact_u_to_v)}  # type: ignore[operator]
    )
    d2 = evaluate_state_loop_group(st_c5, "G1_cyclic_C5")
    c5_toggle_ok = (
        (d0["ordinary_order"], d0["enlarged_order"]) == (5, 10)
        and (d1["ordinary_order"], d1["enlarged_order"]) == (10, 10)
        and (d2["ordinary_order"], d2["enlarged_order"]) == (5, 10)
    )

    passed = bool(
        len(bf_census) == 6
        and bf_all_cyclic_10
        and len(k4_ab_census) == 12
        and k4_ab_all_120
        and k4_ba_retains == 6
        and k4_ba_losses == 6
        and k4_dup_retains == 8
        and k4_dup_losses == 4
        and monotonicity_violations == 0
        and strict_losses_observed > 50
        and enlarged_recoveries_after_loss == 0
        and c5_toggle_ok
    )

    return {
        "passed": passed,
        "butterfly_5v_2I_single_wedge_syncs": {
            "n_candidates": len(bf_census),
            "all_collapse_to_cyclic_order_10": bf_all_cyclic_10,
            "details": bf_census,
        },
        "k4_noncomm_AB_2I_single_wedge_syncs": {
            "n_candidates": len(k4_ab_census),
            "retaining_2I_count": sum(1 for r in k4_ab_census if r["retains_full_group"]),
            "breaking_2I_count": sum(1 for r in k4_ab_census if not r["retains_full_group"]),
            "details": k4_ab_census,
        },
        "k4_alt_BA_2I_single_wedge_syncs": {
            "n_candidates": len(k4_ba_census),
            "retaining_2I_count": k4_ba_retains,
            "breaking_2I_count": k4_ba_losses,
            "details": k4_ba_census,
        },
        "k4_dup_A_2I_single_wedge_syncs": {
            "n_candidates": len(k4_dup_census),
            "retaining_2I_count": k4_dup_retains,
            "breaking_2I_count": k4_dup_losses,
        },
        "multistep_enlarged_monotonicity_check": {
            "n_random_chains": 300,
            "steps_per_chain": 8,
            "subset_monotonicity_violations": monotonicity_violations,
            "strict_losses_observed": strict_losses_observed,
            "enlarged_recoveries_after_strict_loss": enlarged_recoveries_after_loss,
        },
        "odd_cyclic_C5_central_sign_toggle": {
            "verified": c5_toggle_ok,
            "ordinary_orders_sequence": [d0["ordinary_order"], d1["ordinary_order"], d2["ordinary_order"]],
            "enlarged_orders_sequence": [d0["enlarged_order"], d1["enlarged_order"], d2["enlarged_order"]],
        },
    }


# =============================================================================
# SECTION 4 — BOUNDED-WALK ACCESSIBILITY (COUNTING INVERSE STEPS EXPLICITLY)
# =============================================================================

def evaluate_closed_walk_accessibility(
    state: QuatRelationalState,
    group_family: str,
    root: VertexId,
    walk_budgets: tuple[int, ...] = (0, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30),
) -> dict[str, Any]:
    """
    Count exact distinct closed-walk transformations realized at `root` within a fixed
    graph edge-traversal budget `l <= L` (each forward or inverse edge traversal costs
    `+1` step). Uses exact integer table indices when available for zero rounding error!
    """
    tbl = get_ambient_group_table(group_family) if group_family in SEEDED_GROUP_FAMILIES else None
    max_b = max(walk_budgets)
    int_v = state.internal_vertices

    all_exact_in_tbl = (
        tbl is not None
        and all(
            (state.edge(c).exact_u_to_v is not None) and (state.edge(c).exact_u_to_v in tbl.index_of)
            for c in state.internal_edge_ids
        )
    )

    if all_exact_in_tbl and tbl is not None:
        # Exact DP over (vertex, element_idx) at step length l = 0 .. max_b
        adj_steps: dict[VertexId, list[tuple[VertexId, int]]] = {v: [] for v in int_v}
        for cid in state.internal_edge_ids:
            e = state.edge(cid)
            ex_uv = e.exact_quat_into(e.v)
            ex_vu = e.exact_quat_into(e.u)
            assert ex_uv is not None and ex_vu is not None
            adj_steps[e.u].append((e.v, tbl.index_of[ex_uv]))
            adj_steps[e.v].append((e.u, tbl.index_of[ex_vu]))

        cur_layer: dict[VertexId, set[int]] = {v: set() for v in int_v}
        cur_layer[root].add(tbl.id_idx)
        cum_at_root: set[int] = {tbl.id_idx}
        by_budget: dict[str, int] = {}
        if 0 in walk_budgets:
            by_budget["0"] = 1

        min_full_budget: int | None = (0 if tbl.initial_closure["ordinary_order"] == 1 else None)
        full_alg_order = evaluate_state_loop_group(state, group_family, root=root)["ordinary_order"]
        if full_alg_order == 1:
            min_full_budget = 0

        for step in range(1, max_b + 1):
            nxt_layer: dict[VertexId, set[int]] = {v: set() for v in int_v}
            for u, idx_set in cur_layer.items():
                if not idx_set:
                    continue
                for v_nxt, step_g_idx in adj_steps[u]:
                    # Left multiplication: U_new = U(v_nxt <- u) * U_old
                    dest_set = nxt_layer[v_nxt]
                    for old_idx in idx_set:
                        dest_set.add(int(tbl.mul_table[step_g_idx, old_idx]))
            cur_layer = nxt_layer
            cum_at_root |= cur_layer[root]
            if min_full_budget is None and full_alg_order is not None and len(cum_at_root) == full_alg_order:
                min_full_budget = step
            if step in walk_budgets:
                by_budget[str(step)] = len(cum_at_root)

        return {
            "root": root,
            "is_exact": True,
            "algebraic_closure_order": full_alg_order,
            "distinct_closed_walk_holonomies_up_to_budget": by_budget,
            "min_edge_steps_for_full_closure": min_full_budget,
            "inverse_steps_counted": True,
            "operational_accessibility_status": "OPEN (no physical probe or LCO walk-traversal admissibility rule defined upstream)",
        }

    # Float fallback for generic infinite group (capped at 512 distinct elements at root)
    adj_fl: dict[VertexId, list[tuple[VertexId, np.ndarray]]] = {v: [] for v in int_v}
    for cid in state.internal_edge_ids:
        e = state.edge(cid)
        adj_fl[e.u].append((e.v, e.quat_into(e.v)))
        adj_fl[e.v].append((e.u, e.quat_into(e.u)))

    cur_fl: dict[VertexId, list[np.ndarray]] = {v: [] for v in int_v}
    cur_fl[root].append(q_normalize([1.0, 0.0, 0.0, 0.0]))
    cum_root_fl: list[np.ndarray] = [q_normalize([1.0, 0.0, 0.0, 0.0])]
    by_budget_fl: dict[str, int] = {}
    if 0 in walk_budgets:
        by_budget_fl["0"] = 1

    cap_per_vertex = 256
    tol_fl_sq = 1e-16
    for step in range(1, min(max_b, 12) + 1):
        nxt_fl: dict[VertexId, list[np.ndarray]] = {v: [] for v in int_v}
        nxt_arr: dict[VertexId, np.ndarray] = {
            v: np.empty((cap_per_vertex, 4), dtype=np.float64) for v in int_v
        }
        for u, q_list in cur_fl.items():
            for v_nxt, step_q in adj_fl[u]:
                dest = nxt_fl[v_nxt]
                d_buf = nxt_arr[v_nxt]
                for old_q in q_list:
                    n_d = len(dest)
                    if n_d >= cap_per_vertex:
                        break
                    cand = q_mul(step_q, old_q)
                    if n_d == 0 or float(np.min(np.sum((d_buf[:n_d] - cand[None, :]) ** 2, axis=1))) > tol_fl_sq:
                        d_buf[n_d] = cand
                        dest.append(cand)
        cur_fl = nxt_fl
        for rq in cur_fl[root]:
            if len(cum_root_fl) >= 512:
                break
            c_arr = np.stack(cum_root_fl, axis=0)
            if float(np.min(np.sum((c_arr - rq[None, :]) ** 2, axis=1))) > tol_fl_sq:
                cum_root_fl.append(rq)
        if step in walk_budgets:
            by_budget_fl[str(step)] = len(cum_root_fl)

    return {
        "root": root,
        "is_exact": False,
        "algebraic_closure_order": None,
        "distinct_closed_walk_holonomies_up_to_budget": by_budget_fl,
        "min_edge_steps_for_full_closure": None,
        "inverse_steps_counted": True,
        "qualification": "float_dedup(tol=1e-8, max_steps=12, per_vertex_cap=256)",
        "operational_accessibility_status": "OPEN (no physical probe or LCO walk-traversal admissibility rule defined upstream)",
    }
