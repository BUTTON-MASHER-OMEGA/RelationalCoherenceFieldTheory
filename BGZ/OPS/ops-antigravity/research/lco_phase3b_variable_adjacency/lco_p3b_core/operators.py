"""
Variable-adjacency LCO operators, participant-binding refinement evaluator (`R2` default
with `R1` and `P2` shadow observables), connected two-write `D1` decomposition checker,
open-wedge encounter/birth gate, consecutive-examination elimination gate, and
deterministic replayable event ledger (`lco_p3b_core/operators.py`).

Strict separation of concerns:
  - `EXAMINE_ELIMINATE` is an explicit topology-examination atomic event; unevaluated
    edges accrue zero examinations.
  - `BIRTH_WEDGE` is an explicit topology-addition atomic event across a locally sampled
    open two-hop wedge `u -> mediator -> w` with path-composed transport.
  - `REFINEMENT` updates modes and/or existing edge transports without altering topology
    or examination counters.
  - Zero sorting by vertex/edge string or integer labels anywhere in proposal generation,
    mediator sampling, or scheduling.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import gzip
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from typing import Any, Mapping

import numpy as np

from .state import (
    ConstraintId,
    EdgeRecord,
    MemoryRecord,
    VariableAdjacencyState,
    VertexId,
    check_representational_equivalence,
    compose_wedge_transport,
    normalize_unit_vector,
    project_to_orthogonal,
)

DEFAULT_STRICT_TOL: float = 1e-10


# =============================================================================
# LOCAL PHASE-B1 VERTEX SCORE & PARTICIPANT REFINEMENT EVALUATOR
# =============================================================================

def _vertex_b1_stats_raw(
    state: VariableAdjacencyState,
    vid: VertexId,
    mode_overrides: Mapping[VertexId, np.ndarray] | None = None,
    transport_overrides: Mapping[ConstraintId, EdgeRecord] | None = None,
    memory_overrides: Mapping[VertexId, MemoryRecord | None] | None = None,
) -> tuple[int, float, float, float]:
    """Return `(n_terms, s1, s2, b1_score)` using exact float64 sums without NumPy dispatch overhead."""
    m_v = mode_overrides[vid] if (mode_overrides and vid in mode_overrides) else state.mode(vid)
    mv0, mv1 = float(m_v[0]), float(m_v[1])
    is_3d = (state.mode_dim == 3)
    mv2 = float(m_v[2]) if is_3d else 0.0

    cids = state._incident_all[vid]
    k = len(cids)
    s1 = 0.0
    s2 = 0.0

    for cid in cids:
        e = transport_overrides[cid] if (transport_overrides and cid in transport_overrides) else state._edges[cid]
        u_other = e.v if vid == e.u else e.u
        m_u = mode_overrides[u_other] if (mode_overrides and u_other in mode_overrides) else state._modes[u_other]
        t_vec = e.transport_into(vid, m_u)
        if is_3d:
            dot = mv0 * float(t_vec[0]) + mv1 * float(t_vec[1]) + mv2 * float(t_vec[2])
        else:
            dot = float(np.dot(m_v, t_vec))
        if dot > 1.0:
            dot = 1.0
        elif dot < -1.0:
            dot = -1.0
        ell = 1.0 - dot
        s1 += ell
        s2 += ell * ell

    mrec = memory_overrides[vid] if (memory_overrides is not None and vid in memory_overrides) else state._memory.get(vid, None)
    if mrec is not None and mrec.gamma != 0.0:
        anc = mrec.anchor
        if is_3d:
            dot_m = mv0 * float(anc[0]) + mv1 * float(anc[1]) + mv2 * float(anc[2])
        else:
            dot_m = float(np.dot(m_v, anc))
        if dot_m > 1.0:
            dot_m = 1.0
        elif dot_m < -1.0:
            dot_m = -1.0
        ell_m = float(mrec.gamma) * (1.0 - dot_m)
        s1 += ell_m
        s2 += ell_m * ell_m

    inv_n = 1.0 / float(k + 1)
    mean_val = s1 * inv_n
    disp_val = s2 * inv_n - mean_val * mean_val
    if disp_val < 0.0:
        disp_val = 0.0
    return k + 1, s1, s2, mean_val + disp_val


def vertex_b1_score(
    state: VariableAdjacencyState,
    vid: VertexId,
    mode_overrides: Mapping[VertexId, np.ndarray] | None = None,
    transport_overrides: Mapping[ConstraintId, EdgeRecord] | None = None,
    memory_overrides: Mapping[VertexId, MemoryRecord | None] | None = None,
) -> float:
    """
    Exact Phase 1–3 local `B1` vertex score at `vid`:
        comb_terms = [ell_1, ..., ell_k, ell_mem]   (length k + 1)
        C_B1(v) = mean(comb_terms) + var(comb_terms).
    """
    return _vertex_b1_stats_raw(state, vid, mode_overrides, transport_overrides, memory_overrides)[3]


def vertex_transported_resultant(state: VariableAdjacencyState, vid: VertexId) -> np.ndarray:
    """Sum of neighbor modes transported into `vid`'s local frame over all live incident relations."""
    r_vec = np.zeros(state.mode_dim, dtype=np.float64)
    for cid in state.incident_constraint_ids(vid):
        e = state.edge(cid)
        u_other = e.other_endpoint(vid)
        r_vec += e.transport_into(vid, state.mode(u_other))
    return r_vec


@dataclass(frozen=True)
class RefinementProposal:
    family: str
    label: str
    mode_updates: dict[VertexId, np.ndarray] = field(default_factory=dict)
    transport_updates: dict[ConstraintId, EdgeRecord] = field(default_factory=dict)
    constituent_a: "RefinementProposal | None" = None
    constituent_b: "RefinementProposal | None" = None


@dataclass(frozen=True)
class RefinementEvaluation:
    proposal: RefinementProposal
    natural_participants: tuple[VertexId, ...]
    affected_vertices: tuple[VertexId, ...]
    per_participant_deltas: dict[VertexId, float]
    per_affected_deltas: dict[VertexId, float]
    r2_accepted: bool
    r1_sum_delta: float
    r1_would_accept: bool
    p2_affected_sum_delta: float
    p2_would_accept: bool
    r1_r2_diverged: bool

    def accepted_for_policy(self, policy: str) -> bool:
        if policy == "R2":
            return self.r2_accepted
        if policy == "R1":
            return self.r1_would_accept
        if policy == "P2":
            return self.p2_would_accept
        raise ValueError(f"Unknown refinement policy {policy!r}; expected 'R2', 'R1', or 'P2'.")


def derive_natural_and_affected_vertices(
    state: VariableAdjacencyState,
    proposal: RefinementProposal,
) -> tuple[tuple[VertexId, ...], tuple[VertexId, ...]]:
    """
    Derive binding participants strictly from proposed writes (`Decision 1`):
      - Mode write on `v` binds `{v}`.
      - Transport write on `e = (u, v)` binds `{u, v}`.
      - Joint write binds their union.
    Preserve creation/state vertex order (zero label sorting!).
    """
    nat_set: set[VertexId] = set(proposal.mode_updates.keys())
    for cid in proposal.transport_updates:
        e = state.edge(cid)
        nat_set.add(e.u)
        nat_set.add(e.v)

    aff_set: set[VertexId] = set(nat_set)
    for vid in proposal.mode_updates:
        for cid in state.incident_constraint_ids(vid):
            aff_set.add(state.edge(cid).other_endpoint(vid))

    nat_ordered = tuple(v for v in state.vertices if v in nat_set)
    aff_ordered = tuple(v for v in state.vertices if v in aff_set)
    return nat_ordered, aff_ordered


def evaluate_refinement_proposal(
    state: VariableAdjacencyState,
    proposal: RefinementProposal,
    tol: float = DEFAULT_STRICT_TOL,
) -> RefinementEvaluation:
    """
    Evaluate a candidate refinement move on `state`, computing:
      - `per_participant_deltas` on `V_nat`
      - `R2` decision (`max <= +tol` and `min < -tol`)
      - `R1` natural-written sum (`sum_{V_nat} Delta C_B1`)
      - `P2` complete affected-region sum (`sum_{V_aff} Delta C_B1`)
    """
    mode_ov: dict[VertexId, np.ndarray] = {
        v: normalize_unit_vector(vec, norm_eps=state.norm_eps)
        for v, vec in proposal.mode_updates.items()
    }
    trans_ov: dict[ConstraintId, EdgeRecord] = dict(proposal.transport_updates)
    for cid, upd_e in trans_ov.items():
        if upd_e.cid != cid:
            raise ValueError(f"EdgeRecord.cid {upd_e.cid!r} != key {cid!r}.")

    nat_verts, aff_verts = derive_natural_and_affected_vertices(state, proposal)
    per_aff: dict[VertexId, float] = {}
    for v in aff_verts:
        before_c = vertex_b1_score(state, v)
        after_c = vertex_b1_score(state, v, mode_overrides=mode_ov, transport_overrides=trans_ov)
        per_aff[v] = float(after_c - before_c)

    per_nat = {v: per_aff[v] for v in nat_verts}
    if len(nat_verts) == 0:
        r2_ok = False
        r1_sum = 0.0
        r1_ok = False
    else:
        vals = [per_nat[v] for v in nat_verts]
        r2_ok = bool((max(vals) <= tol) and (min(vals) < -tol))
        r1_sum = float(sum(vals))
        r1_ok = bool(r1_sum < -tol)

    p2_sum = float(sum(per_aff.values()))
    p2_ok = bool(p2_sum < -tol)

    return RefinementEvaluation(
        proposal=proposal,
        natural_participants=nat_verts,
        affected_vertices=aff_verts,
        per_participant_deltas=per_nat,
        per_affected_deltas=per_aff,
        r2_accepted=r2_ok,
        r1_sum_delta=r1_sum,
        r1_would_accept=r1_ok,
        p2_affected_sum_delta=p2_sum,
        p2_would_accept=p2_ok,
        r1_r2_diverged=bool(r1_ok != r2_ok),
    )


def evaluate_single_mode_batch_at_vertex(
    state: VariableAdjacencyState,
    vid: VertexId,
    candidates: list[RefinementProposal],
    tol: float = DEFAULT_STRICT_TOL,
) -> list[tuple[RefinementProposal, bool, bool, bool, bool, float, float]]:
    """
    Exact batch evaluation of single-mode proposals `{vid: cand}` at `vid`, reusing
    neighbor `B1` baseline moments `(n_w, s1_w, s2_w)` across all candidates at `vid`.
    Returns `(prop, r2_ok, r1_ok, p2_ok, diverged, r1_sum_delta, p2_sum_delta)`.
    """
    if not candidates:
        return []
    cids = state._incident_all[vid]
    k = len(cids)
    n_v = k + 1
    inv_nv = 1.0 / float(n_v)
    m_v0 = state._modes[vid]

    # Precompute transported neighbor vectors into vid's frame + baseline neighbor moments
    t_into_v: list[np.ndarray] = []
    old_ells: list[float] = []
    nbr_stats: list[tuple[float, float, float, float]] = []  # (inv_nw, s1_w, s2_w, before_w)

    s1_v0 = 0.0
    s2_v0 = 0.0
    for cid in cids:
        e = state._edges[cid]
        w = e.v if vid == e.u else e.u
        tv = e.transport_into(vid, state._modes[w])
        t_into_v.append(tv)
        dot0 = float(np.dot(m_v0, tv))
        if dot0 > 1.0:
            dot0 = 1.0
        elif dot0 < -1.0:
            dot0 = -1.0
        ell0 = 1.0 - dot0
        old_ells.append(ell0)
        s1_v0 += ell0
        s2_v0 += ell0 * ell0
        nw, s1w, s2w, bw = _vertex_b1_stats_raw(state, w)
        nbr_stats.append((1.0 / float(nw), s1w, s2w, bw))

    mrec = state._memory.get(vid, None)
    has_mem = (mrec is not None and mrec.gamma != 0.0)
    anc = mrec.anchor if has_mem else None  # type: ignore[union-attr]
    gam = float(mrec.gamma) if has_mem else 0.0  # type: ignore[union-attr]
    if has_mem:
        dm0 = float(np.dot(m_v0, anc))  # type: ignore[arg-type]
        dm0 = 1.0 if dm0 > 1.0 else (-1.0 if dm0 < -1.0 else dm0)
        em0 = gam * (1.0 - dm0)
        s1_v0 += em0
        s2_v0 += em0 * em0

    mean_v0 = s1_v0 * inv_nv
    disp_v0 = max(0.0, s2_v0 * inv_nv - mean_v0 * mean_v0)
    before_v = mean_v0 + disp_v0

    out: list[tuple[RefinementProposal, bool, bool, bool, bool, float, float]] = []
    for prop in candidates:
        cand = prop.mode_updates[vid]
        c0, c1 = float(cand[0]), float(cand[1])
        c2 = float(cand[2]) if state.mode_dim == 3 else 0.0
        is_3d = (state.mode_dim == 3)

        s1_v = 0.0
        s2_v = 0.0
        passive_delta_sum = 0.0

        for idx in range(k):
            tv = t_into_v[idx]
            dot = (c0 * float(tv[0]) + c1 * float(tv[1]) + c2 * float(tv[2])) if is_3d else float(np.dot(cand, tv))
            if dot > 1.0:
                dot = 1.0
            elif dot < -1.0:
                dot = -1.0
            ell_new = 1.0 - dot
            s1_v += ell_new
            s2_v += ell_new * ell_new

            ell_old = old_ells[idx]
            inv_nw, s1w, s2w, bw = nbr_stats[idx]
            s1w_new = s1w + (ell_new - ell_old)
            s2w_new = s2w + (ell_new * ell_new - ell_old * ell_old)
            mw_new = s1w_new * inv_nw
            dw_new = s2w_new * inv_nw - mw_new * mw_new
            if dw_new < 0.0:
                dw_new = 0.0
            passive_delta_sum += (mw_new + dw_new) - bw

        if has_mem:
            dm = (c0 * float(anc[0]) + c1 * float(anc[1]) + c2 * float(anc[2])) if is_3d else float(np.dot(cand, anc))  # type: ignore[index,arg-type]
            dm = 1.0 if dm > 1.0 else (-1.0 if dm < -1.0 else dm)
            em = gam * (1.0 - dm)
            s1_v += em
            s2_v += em * em

        mv_new = s1_v * inv_nv
        dv_new = s2_v * inv_nv - mv_new * mv_new
        if dv_new < 0.0:
            dv_new = 0.0
        dv_delta = (mv_new + dv_new) - before_v
        p2_sum = dv_delta + passive_delta_sum

        # For single-mode write, V_nat = {vid}, so R1 and R2 coincide (`dv_delta < -tol`)!
        r2_ok = bool(dv_delta < -tol)
        r1_ok = r2_ok
        p2_ok = bool(p2_sum < -tol)
        out.append((prop, r2_ok, r1_ok, p2_ok, False, dv_delta, p2_sum))
    return out


def compute_ema_memory_updates_for_written_modes(
    state: VariableAdjacencyState,
    mode_updates: Mapping[VertexId, np.ndarray],
    memory_eta: float,
) -> dict[VertexId, MemoryRecord]:
    """
    Compute post-commit adaptive EMA anchor updates for vertices whose modes changed:
        h'_v = normalize((1 - eta) h_v + eta m'_v)   when 0 < eta <= 1.
    Identically O(d) frame-covariant.
    """
    out: dict[VertexId, MemoryRecord] = {}
    eta = float(memory_eta)
    if eta <= 0.0:
        return out
    for vid, new_m in mode_updates.items():
        rec = state.memory_record(vid)
        if rec is None or rec.gamma <= 0.0:
            continue
        m_unit = normalize_unit_vector(new_m, norm_eps=state.norm_eps)
        blended = (1.0 - eta) * rec.anchor + eta * m_unit
        if float(np.linalg.norm(blended)) <= 1e-11:
            new_h = m_unit
        else:
            new_h = normalize_unit_vector(blended, norm_eps=state.norm_eps)
        out[vid] = MemoryRecord(
            anchor=new_h,
            gamma=rec.gamma,
            provenance="adaptive_ema",
            strict_upstream_bounds=state.strict_upstream_gamma_bounds,
            norm_eps=state.norm_eps,
        )
    return out


def commit_accepted_refinement_with_ema(
    state: VariableAdjacencyState,
    proposal: RefinementProposal,
    memory_eta: float = 0.0,
) -> dict[VertexId, MemoryRecord]:
    """Commit an accepted refinement proposal and apply post-event EMA anchor update if active."""
    mem_upd = compute_ema_memory_updates_for_written_modes(state, proposal.mode_updates, memory_eta)
    state.commit_refinement_atomic(
        mode_updates=proposal.mode_updates,
        transport_updates=proposal.transport_updates,
        memory_updates=mem_upd if mem_upd else None,
    )
    return mem_upd


# =============================================================================
# FINITE PROPOSAL BANKS (`B_default`, `B_coarse`, `B_two_write`) & D1 CHECKER
# =============================================================================

BANK_SPECIFICATIONS: dict[str, dict[str, Any]] = {
    "B_default": {
        "neighbor_mix_alphas": [0.15, 0.35, 0.65, 1.0],
        "resultant_mix_alphas": [0.50, 1.0],
        "single_transport_proposals": ["central_sign_flip", "triangle_wedge_sync"],
        "connected_two_write": False,
    },
    "B_coarse": {
        "neighbor_mix_alphas": [0.50, 1.0],
        "resultant_mix_alphas": [],
        "single_transport_proposals": [],
        "connected_two_write": False,
    },
    "B_two_write": {
        "neighbor_mix_alphas": [0.15, 0.35, 0.65, 1.0],
        "resultant_mix_alphas": [0.50, 1.0],
        "single_transport_proposals": ["central_sign_flip", "triangle_wedge_sync"],
        "connected_two_write": True,
        "two_write_families": ["adjacent_two_mode_shared", "coupled_mode_and_transport"],
    },
}


def generate_single_mode_bank_for_vertex(
    state: VariableAdjacencyState,
    vid: VertexId,
    bank_name: str = "B_default",
) -> list[RefinementProposal]:
    """
    Generate ordered finite single-mode candidate proposals at `vid` using creation-slot
    incident order (zero sorting on vertex/edge labels).
    """
    if bank_name not in BANK_SPECIFICATIONS:
        raise ValueError(f"Unknown bank_name {bank_name!r}.")
    spec = BANK_SPECIFICATIONS[bank_name]
    m_v = state.mode(vid)
    proposals: list[RefinementProposal] = []

    # 1. Neighbor interpolation in incident creation order
    for cid in state.incident_constraint_ids(vid):
        e = state.edge(cid)
        u_other = e.other_endpoint(vid)
        t_mode = e.transport_into(vid, state.mode(u_other))
        for alpha in spec["neighbor_mix_alphas"]:
            a_fl = float(alpha)
            raw = t_mode if a_fl >= 1.0 - 1e-12 else ((1.0 - a_fl) * m_v + a_fl * t_mode)
            if float(np.linalg.norm(raw)) <= 1e-9:
                continue
            cand = normalize_unit_vector(raw, norm_eps=state.norm_eps)
            if float(np.linalg.norm(cand - m_v)) <= 1e-11:
                continue
            proposals.append(
                RefinementProposal(
                    family="SINGLE_MODE_NEIGHBOR_MIX",
                    label=f"nbr_mix_a{a_fl:.2f}",
                    mode_updates={vid: cand},
                )
            )

    # 2. Local resultant interpolation
    res_alphas = spec["resultant_mix_alphas"]
    if res_alphas:
        r_vec = vertex_transported_resultant(state, vid)
        r_nrm = float(np.linalg.norm(r_vec))
        if r_nrm > 1e-9:
            r_hat = r_vec / r_nrm
            for alpha in res_alphas:
                a_fl = float(alpha)
                raw = r_hat if a_fl >= 1.0 - 1e-12 else ((1.0 - a_fl) * m_v + a_fl * r_hat)
                if float(np.linalg.norm(raw)) <= 1e-9:
                    continue
                cand = normalize_unit_vector(raw, norm_eps=state.norm_eps)
                if float(np.linalg.norm(cand - m_v)) <= 1e-11:
                    continue
                proposals.append(
                    RefinementProposal(
                        family="SINGLE_MODE_RESULTANT",
                        label=f"resultant_a{a_fl:.2f}",
                        mode_updates={vid: cand},
                    )
                )
    return proposals


def generate_single_transport_bank_for_edge(
    state: VariableAdjacencyState,
    cid: ConstraintId,
    bank_name: str = "B_default",
) -> list[RefinementProposal]:
    """
    Generate ordered finite single-edge transport proposals on internal edge `cid`:
      1. Central sign flip `U_{vu} -> -U_{vu}`.
      2. Triangle-wedge synchronization `U_{vu} -> U_{vw} U_{wu}` across each live
         common internal mediator `w in M(u, v)` in incident creation order at `u`.
    """
    spec = BANK_SPECIFICATIONS[bank_name]
    if not spec["single_transport_proposals"]:
        return []
    e = state.edge(cid)
    if e.is_external_contact:
        return []

    proposals: list[RefinementProposal] = [
        RefinementProposal(
            family="SINGLE_TRANSPORT_FLIP",
            label="central_sign_flip",
            transport_updates={cid: e.with_transport(-e.u_to_v)},
        )
    ]

    for med in state.common_internal_mediators_in_creation_order(e.u, e.v):
        cid_1 = state.live_cid_between(e.u, med)
        cid_2 = state.live_cid_between(med, e.v)
        if cid_1 is None or cid_2 is None:
            continue
        u_sync = compose_wedge_transport(state.edge(cid_1), state.edge(cid_2), u=e.u, mediator=med, w=e.v)
        if float(np.max(np.abs(u_sync - e.u_to_v))) <= 1e-10:
            continue
        proposals.append(
            RefinementProposal(
                family="SINGLE_TRANSPORT_WEDGE_SYNC",
                label="triangle_wedge_sync",
                transport_updates={cid: e.with_transport(u_sync)},
            )
        )
    return proposals


def generate_connected_two_write_bank_for_edge(
    state: VariableAdjacencyState,
    cid: ConstraintId,
) -> list[RefinementProposal]:
    """
    Generate connected two-write proposals on live internal edge `e = (u, v)`, each
    carrying explicit constituent proposals `(constituent_a, constituent_b)` so sequential
    orderings `A -> B` and `B -> A` can be tested with adaptive EMA updates included.
    """
    e = state.edge(cid)
    if e.is_external_contact:
        return []
    u, v = e.u, e.v
    m_u = state.mode(u)
    m_v = state.mode(v)
    proposals: list[RefinementProposal] = []

    # 1a. Shared external resultant alignment across edge e=(u, v)
    r_u_ext = vertex_transported_resultant(state, u) - e.transport_into(u, m_v)
    r_v_ext = vertex_transported_resultant(state, v) - e.transport_into(v, m_u)
    shared_in_v = r_v_ext + e.transport_into(v, r_u_ext)
    if float(np.linalg.norm(shared_in_v)) > 1e-9:
        target_v = normalize_unit_vector(shared_in_v, norm_eps=state.norm_eps)
        target_u = normalize_unit_vector(e.transport_into(u, target_v), norm_eps=state.norm_eps)
        if float(np.linalg.norm(target_u - m_u)) > 1e-10 and float(np.linalg.norm(target_v - m_v)) > 1e-10:
            ca = RefinementProposal("SINGLE_MODE_CONSTITUENT", "const_u_shared", mode_updates={u: target_u})
            cb = RefinementProposal("SINGLE_MODE_CONSTITUENT", "const_v_shared", mode_updates={v: target_v})
            proposals.append(
                RefinementProposal(
                    family="TWO_WRITE_ADJACENT_MODES",
                    label="shared_external_resultant",
                    mode_updates={u: target_u, v: target_v},
                    constituent_a=ca,
                    constituent_b=cb,
                )
            )

    # 1b. Bilateral geodesic midpoint alignment across edge e=(u, v)
    mid_in_v = m_v + e.transport_into(v, m_u)
    if float(np.linalg.norm(mid_in_v)) > 1e-9:
        mv_mid = normalize_unit_vector(mid_in_v, norm_eps=state.norm_eps)
        mu_mid = normalize_unit_vector(e.transport_into(u, mv_mid), norm_eps=state.norm_eps)
        if float(np.linalg.norm(mu_mid - m_u)) > 1e-10 and float(np.linalg.norm(mv_mid - m_v)) > 1e-10:
            ca2 = RefinementProposal("SINGLE_MODE_CONSTITUENT", "const_u_mid", mode_updates={u: mu_mid})
            cb2 = RefinementProposal("SINGLE_MODE_CONSTITUENT", "const_v_mid", mode_updates={v: mv_mid})
            proposals.append(
                RefinementProposal(
                    family="TWO_WRITE_ADJACENT_MODES",
                    label="bilateral_midpoint",
                    mode_updates={u: mu_mid, v: mv_mid},
                    constituent_a=ca2,
                    constituent_b=cb2,
                )
            )

    # 2. Coupled mode + incident transport flip (u -> -m_u, e -> -U) and (v -> -m_v, e -> -U)
    flipped_edge = e.with_transport(-e.u_to_v)
    ct = RefinementProposal("SINGLE_TRANSPORT_CONSTITUENT", "const_e_flip", transport_updates={cid: flipped_edge})

    cu_flip = RefinementProposal("SINGLE_MODE_CONSTITUENT", "const_u_flip", mode_updates={u: -m_u})
    proposals.append(
        RefinementProposal(
            family="TWO_WRITE_MODE_AND_TRANSPORT",
            label="coupled_u_and_edge_flip",
            mode_updates={u: -m_u},
            transport_updates={cid: flipped_edge},
            constituent_a=cu_flip,
            constituent_b=ct,
        )
    )

    cv_flip = RefinementProposal("SINGLE_MODE_CONSTITUENT", "const_v_flip", mode_updates={v: -m_v})
    proposals.append(
        RefinementProposal(
            family="TWO_WRITE_MODE_AND_TRANSPORT",
            label="coupled_v_and_edge_flip",
            mode_updates={v: -m_v},
            transport_updates={cid: flipped_edge},
            constituent_a=cv_flip,
            constituent_b=ct,
        )
    )
    return proposals


def test_two_write_d1_irreducibility(
    pre_state: VariableAdjacencyState,
    proposal: RefinementProposal,
    policy: str = "R2",
    memory_eta: float = 0.0,
    tol: float = DEFAULT_STRICT_TOL,
) -> dict[str, Any]:
    """
    Test both sequential constituent orders `A -> B` and `B -> A` from cloned states,
    re-evaluating the second constituent AFTER committing the first (including any
    adaptive EMA anchor update!). Counts a joint move as `d1_irreducible` ONLY relative
    to the specified constituent pair and frame-equivalence endpoint check (`Decision 2`).
    """
    ev_joint = evaluate_refinement_proposal(pre_state, proposal, tol=tol)
    if not ev_joint.accepted_for_policy(policy):
        return {
            "joint_accepted": False,
            "order_a_then_b_completes": False,
            "order_b_then_a_completes": False,
            "d1_irreducible": False,
        }

    if proposal.constituent_a is None or proposal.constituent_b is None:
        raise ValueError("Connected two-write proposal missing constituent_a / constituent_b.")

    st_joint = pre_state.clone()
    commit_accepted_refinement_with_ema(st_joint, proposal, memory_eta=memory_eta)

    def _run_order(first_p: RefinementProposal, second_p: RefinementProposal) -> dict[str, Any]:
        st_seq = pre_state.clone()
        ev1 = evaluate_refinement_proposal(st_seq, first_p, tol=tol)
        if not ev1.accepted_for_policy(policy):
            return {"step1_accepted": False, "step2_accepted": False, "equivalent_to_joint": False}
        commit_accepted_refinement_with_ema(st_seq, first_p, memory_eta=memory_eta)
        ev2 = evaluate_refinement_proposal(st_seq, second_p, tol=tol)
        if not ev2.accepted_for_policy(policy):
            return {"step1_accepted": True, "step2_accepted": False, "equivalent_to_joint": False}
        commit_accepted_refinement_with_ema(st_seq, second_p, memory_eta=memory_eta)
        eq = check_representational_equivalence(st_joint, st_seq, include_memory=True, tol=1e-8)
        return {
            "step1_accepted": True,
            "step2_accepted": True,
            "equivalent_to_joint": bool(eq["equivalent"]),
            "equivalence_status": eq["status"],
        }

    ab = _run_order(proposal.constituent_a, proposal.constituent_b)
    ba = _run_order(proposal.constituent_b, proposal.constituent_a)
    ab_ok = bool(ab["step1_accepted"] and ab["step2_accepted"] and ab["equivalent_to_joint"])
    ba_ok = bool(ba["step1_accepted"] and ba["step2_accepted"] and ba["equivalent_to_joint"])

    return {
        "joint_accepted": True,
        "order_a_then_b": ab,
        "order_b_then_a": ba,
        "order_a_then_b_completes": ab_ok,
        "order_b_then_a_completes": ba_ok,
        "d1_irreducible": bool(not ab_ok and not ba_ok),
    }


# =============================================================================
# OPEN-WEDGE ENCOUNTER / BIRTH & CONSECUTIVE-EXAMINATION ELIMINATION
# =============================================================================

@dataclass
class CycleFunnelCounters:
    examinations_performed: int = 0
    examinations_exceeded_threshold: int = 0
    eliminations_committed: int = 0

    encounter_draws: int = 0
    two_hop_walks_valid: int = 0
    open_wedges_found: int = 0
    blocked_by_eliminated_ledger: int = 0
    blocked_by_slot_capacity: int = 0
    capacity_and_ledger_eligible: int = 0
    prospective_threshold_proposals: int = 0
    blocked_by_birth_r2_gate: int = 0
    births_committed: int = 0

    refinement_proposals_evaluated: int = 0
    refinement_accepts: int = 0
    refinement_r1_would_accept: int = 0
    refinement_p2_would_accept: int = 0
    refinement_r1_r2_divergences: int = 0
    two_write_proposals_evaluated: int = 0
    two_write_accepts: int = 0
    two_write_d1_irreducible_accepts: int = 0

    def to_dict(self) -> dict[str, int]:
        return {k: int(v) for k, v in self.__dict__.items()}


def count_exhaustion_diagnostics(
    state: VariableAdjacencyState,
    theta_birth: float,
    forbid_rebirth: bool = True,
) -> dict[str, Any]:
    """
    Scan all unordered non-adjacent internal pairs `{u, w}` (read-only diagnostic; never
    used to pick runtime events!) to record exact candidate exhaustion:
      - `total_open_wedge_pairs`: pairs with >= 1 live common internal mediator.
      - `capacity_and_ledger_eligible_pairs`: open-wedge pairs with spare slots at both
        endpoints and not blocked by `eliminated_pairs`.
      - `threshold_admissible_open_wedge_pairs`: eligible pairs where >= 1 mediator path
        gives `ell_prosp < theta_birth`.
    """
    int_v = state.internal_vertices
    n_v = len(int_v)
    open_pairs = 0
    cap_led_ok = 0
    thresh_ok = 0

    for i in range(n_v):
        u = int_v[i]
        for j in range(i + 1, n_v):
            w = int_v[j]
            if state.has_live_internal_edge_between(u, w):
                continue
            meds = state.common_internal_mediators_in_creation_order(u, w)
            if not meds:
                continue
            open_pairs += 1
            if forbid_rebirth and state.is_pair_eliminated(u, w):
                continue
            if state.spare_slots(u) < 1 or state.spare_slots(w) < 1:
                continue
            cap_led_ok += 1
            any_pass = False
            for med in meds:
                c1 = state.live_cid_between(u, med)
                c2 = state.live_cid_between(med, w)
                if c1 is None or c2 is None:
                    continue
                u_init = compose_wedge_transport(state.edge(c1), state.edge(c2), u=u, mediator=med, w=w)
                dot = float(np.clip(np.dot(state.mode(w), u_init @ state.mode(u)), -1.0, 1.0))
                if (1.0 - dot) < theta_birth:
                    any_pass = True
                    break
            if any_pass:
                thresh_ok += 1

    return {
        "total_open_wedge_pairs": open_pairs,
        "capacity_and_ledger_eligible_pairs": cap_led_ok,
        "threshold_admissible_open_wedge_pairs": thresh_ok,
        "birth_candidates_exhausted": bool(thresh_ok == 0),
    }


def evaluate_and_maybe_commit_wedge_encounter(
    state: VariableAdjacencyState,
    u: VertexId,
    step1_slot: int,
    step2_slot: int,
    mediator_choice_draw: float,
    theta_birth: float,
    forbid_rebirth: bool = True,
    birth_requires_r2_descent: bool = False,
    cycle: int = 0,
    counters: CycleFunnelCounters | None = None,
    tol: float = DEFAULT_STRICT_TOL,
) -> dict[str, Any]:
    """
    Execute one local open-wedge encounter draw starting at `u`:
      1. Follow `step1_slot` on `u`'s live internal edges to neighbor `v_walk`,
         then `step2_slot` on `v_walk`'s live internal edges (excluding `u`) to `w`.
      2. Verify `{u, w}` has no live internal edge (`open wedge`).
      3. Collect all live mediators `M(u, w)` in `u`'s creation-slot order and select
         `mediator = M(u, w)[int(mediator_choice_draw * len(M))]`.
      4. Check bilateral eligibility (`eliminated_pairs`, spare slots at `u` and `w`,
         and prospective composed mismatch `ell_prosp < theta_birth`, plus optional
         `birth_requires_r2_descent` comparator).
      5. If eligible, commit atomic wedge birth and return event record.
    """
    if counters is not None:
        counters.encounter_draws += 1

    inc_u = state.incident_internal_edge_ids(u)
    if len(inc_u) == 0:
        return {"outcome": "isolated_u", "accepted": False}

    e1_walk = state.edge(inc_u[step1_slot % len(inc_u)])
    v_walk = e1_walk.other_endpoint(u)
    inc_v_other = [cid for cid in state.incident_internal_edge_ids(v_walk) if state.edge(cid).other_endpoint(v_walk) != u]
    if len(inc_v_other) == 0:
        return {"outcome": "dead_end_two_hop", "accepted": False}

    e2_walk = state.edge(inc_v_other[step2_slot % len(inc_v_other)])
    w = e2_walk.other_endpoint(v_walk)
    if counters is not None:
        counters.two_hop_walks_valid += 1

    if state.has_live_internal_edge_between(u, w):
        return {"outcome": "already_closed_triangle", "u": u, "w": w, "accepted": False}

    if counters is not None:
        counters.open_wedges_found += 1

    meds = state.common_internal_mediators_in_creation_order(u, w)
    if len(meds) == 0:
        return {"outcome": "no_mediator", "u": u, "w": w, "accepted": False}

    med_idx = min(len(meds) - 1, int(mediator_choice_draw * len(meds)))
    mediator = meds[med_idx]

    if forbid_rebirth and state.is_pair_eliminated(u, w):
        if counters is not None:
            counters.blocked_by_eliminated_ledger += 1
        return {"outcome": "blocked_eliminated_ledger", "u": u, "mediator": mediator, "w": w, "accepted": False}

    if state.spare_slots(u) < 1 or state.spare_slots(w) < 1:
        if counters is not None:
            counters.blocked_by_slot_capacity += 1
        return {"outcome": "blocked_slot_capacity", "u": u, "mediator": mediator, "w": w, "accepted": False}

    if counters is not None:
        counters.capacity_and_ledger_eligible += 1

    cid_1 = state.live_cid_between(u, mediator)
    cid_2 = state.live_cid_between(mediator, w)
    assert cid_1 is not None and cid_2 is not None
    u_init = compose_wedge_transport(state.edge(cid_1), state.edge(cid_2), u=u, mediator=mediator, w=w)
    dot = float(np.clip(np.dot(state.mode(w), u_init @ state.mode(u)), -1.0, 1.0))
    ell_prosp = 1.0 - dot

    if not (ell_prosp < float(theta_birth)):
        return {
            "outcome": "rejected_birth_threshold",
            "u": u,
            "mediator": mediator,
            "w": w,
            "n_mediators": len(meds),
            "prospective_mismatch": ell_prosp,
            "accepted": False,
        }

    if counters is not None:
        counters.prospective_threshold_proposals += 1

    if birth_requires_r2_descent:
        c_u_before = vertex_b1_score(state, u)
        c_w_before = vertex_b1_score(state, w)
        tmp = state.clone()
        tmp.commit_birth_wedge_atomic(u=u, mediator=mediator, w=w, forbid_rebirth=forbid_rebirth, cycle=cycle)
        du = vertex_b1_score(tmp, u) - c_u_before
        dw = vertex_b1_score(tmp, w) - c_w_before
        if not (max(du, dw) <= tol and min(du, dw) < -tol):
            if counters is not None:
                counters.blocked_by_birth_r2_gate += 1
            return {
                "outcome": "rejected_birth_r2_gate",
                "u": u,
                "mediator": mediator,
                "w": w,
                "prospective_mismatch": ell_prosp,
                "delta_b1_u": du,
                "delta_b1_w": dw,
                "accepted": False,
            }

    born = state.commit_birth_wedge_atomic(
        u=u,
        mediator=mediator,
        w=w,
        forbid_rebirth=forbid_rebirth,
        cycle=cycle,
    )
    if counters is not None:
        counters.births_committed += 1

    return {
        "outcome": "accepted_birth",
        "accepted": True,
        "cid": born.cid,
        "u": u,
        "mediator": mediator,
        "w": w,
        "e1_cid": cid_1,
        "e2_cid": cid_2,
        "n_mediators": len(meds),
        "prospective_mismatch": ell_prosp,
    }


# =============================================================================
# DETERMINISTIC REPLAYABLE EVENT LEDGER (`LedgerRecorder` & `replay_episode`)
# =============================================================================

def serialize_state_snapshot(state: VariableAdjacencyState) -> dict[str, Any]:
    """Lossless JSON-serializable snapshot of `VariableAdjacencyState`."""
    return {
        "mode_dim": state.mode_dim,
        "internal_vertices": list(state.internal_vertices),
        "external_vertices": list(state.external_vertices),
        "modes": {str(v): state.mode(v).tolist() for v in state.vertices},
        "vertex_types": {str(v): ("int" if isinstance(v, int) else "str") for v in state.vertices},
        "slot_capacity": {str(v): int(state.slot_capacity(v)) for v in state.internal_vertices},
        "edges": [
            {
                "cid": e.cid,
                "cid_type": "int" if isinstance(e.cid, int) else "str",
                "u": e.u,
                "v": e.v,
                "u_to_v": e.u_to_v.tolist(),
                "consec_exceed": int(e.consec_exceed),
                "is_initial": bool(e.is_initial),
                "is_external_contact": bool(e.is_external_contact),
                "birth_provenance": e.birth_provenance,
            }
            for e in (state.edge(cid) for cid in state.constraint_ids)
        ],
        "memory": {
            str(v): {
                "anchor": state.memory_record(v).anchor.tolist(),  # type: ignore[union-attr]
                "gamma": float(state.memory_record(v).gamma),  # type: ignore[union-attr]
                "provenance": str(state.memory_record(v).provenance),  # type: ignore[union-attr]
            }
            for v in state.vertices
            if state.has_memory(v)
        },
        "eliminated_pairs": [
            {"u": u, "v": v, "meta": meta}
            for u, v, meta in state.eliminated_pairs_log()
        ],
        "next_born_seq": int(state.next_born_seq),
        "canonical_sha256": state.canonical_sha256(),
    }


def deserialize_state_snapshot(snap: Mapping[str, Any]) -> VariableAdjacencyState:
    """Reconstruct exact `VariableAdjacencyState` from `serialize_state_snapshot`."""
    vtypes = snap["vertex_types"]

    def _restore_vid(raw_v: Any) -> VertexId:
        s = str(raw_v)
        if vtypes.get(s) == "int":
            return int(s)
        return raw_v

    all_ordered = [_restore_vid(v) for v in snap["internal_vertices"]] + [
        _restore_vid(v) for v in snap["external_vertices"]
    ]
    modes = {v: np.asarray(snap["modes"][str(v)], dtype=np.float64) for v in all_ordered}
    ext_v = [_restore_vid(v) for v in snap["external_vertices"]]
    caps = {_restore_vid(k): int(val) for k, val in snap["slot_capacity"].items()}

    edges: list[EdgeRecord] = []
    for ed in snap["edges"]:
        cid = int(ed["cid"]) if ed.get("cid_type") == "int" else ed["cid"]
        edges.append(
            EdgeRecord(
                cid=cid,
                u=_restore_vid(ed["u"]),
                v=_restore_vid(ed["v"]),
                dim=int(snap["mode_dim"]),
                u_to_v=np.asarray(ed["u_to_v"], dtype=np.float64),
                consec_exceed=int(ed["consec_exceed"]),
                is_initial=bool(ed["is_initial"]),
                is_external_contact=bool(ed["is_external_contact"]),
                birth_provenance=ed.get("birth_provenance"),
            )
        )

    mem: dict[VertexId, MemoryRecord] = {}
    for k_str, md in snap["memory"].items():
        vid = int(k_str) if vtypes.get(k_str) == "int" else k_str
        mem[vid] = MemoryRecord(
            anchor=np.asarray(md["anchor"], dtype=np.float64),
            gamma=float(md["gamma"]),
            provenance=str(md["provenance"]),
        )

    elim = [
        (_restore_vid(item["u"]), _restore_vid(item["v"]), dict(item["meta"]))
        for item in snap.get("eliminated_pairs", [])
    ]

    st = VariableAdjacencyState(
        mode_dim=int(snap["mode_dim"]),
        modes=modes,
        edges=edges,
        slot_capacity=caps,
        memory=mem,
        external_vertices=ext_v,
        eliminated_pairs=elim,
        next_born_seq=int(snap["next_born_seq"]),
    )
    return st


class EpisodeLedgerRecorder:
    """
    Records an initial state snapshot plus every state-mutating atomic event (`EXAMINE`,
    `BIRTH_WEDGE`, `REFINEMENT`, `ATTACH_CONTACTS`, `BOUNDARY_DRIVE`) so any episode can
    be deterministically replayed from scratch and verified against `final_sha256`.
    """

    def __init__(self, episode_id: str, initial_state: VariableAdjacencyState, metadata: Mapping[str, Any] | None = None):
        self.episode_id: str = str(episode_id)
        self.metadata: dict[str, Any] = dict(metadata) if metadata is not None else {}
        self.initial_snapshot: dict[str, Any] = serialize_state_snapshot(initial_state)
        self.events: list[dict[str, Any]] = []
        self.final_sha256: str | None = None

    def record_examine(self, cid: ConstraintId, theta_elim: float, k_persist: int, cycle: int, result: Mapping[str, Any]) -> None:
        self.events.append(
            {
                "op": "EXAMINE",
                "cycle": int(cycle),
                "cid": cid,
                "theta_elim": float(theta_elim),
                "k_persist": int(k_persist),
                "eliminated": bool(result["eliminated"]),
                "consec_exceed_after": int(result["consec_exceed_after"]),
            }
        )

    def record_birth(self, u: VertexId, mediator: VertexId, w: VertexId, cid: ConstraintId, forbid_rebirth: bool, cycle: int, ell_prosp: float) -> None:
        self.events.append(
            {
                "op": "BIRTH_WEDGE",
                "cycle": int(cycle),
                "u": u,
                "mediator": mediator,
                "w": w,
                "cid": cid,
                "forbid_rebirth": bool(forbid_rebirth),
                "prospective_mismatch": float(ell_prosp),
            }
        )

    def record_refinement(
        self,
        cycle: int,
        family: str,
        label: str,
        mode_updates: Mapping[VertexId, np.ndarray],
        transport_updates: Mapping[ConstraintId, EdgeRecord],
        memory_updates: Mapping[VertexId, MemoryRecord],
        eval_summary: Mapping[str, Any] | None = None,
    ) -> None:
        self.events.append(
            {
                "op": "REFINEMENT",
                "cycle": int(cycle),
                "family": family,
                "label": label,
                "mode_updates": [[v, vec.tolist()] for v, vec in mode_updates.items()],
                "transport_updates": [[cid, e.u_to_v.tolist()] for cid, e in transport_updates.items()],
                "memory_updates": [
                    [v, rec.anchor.tolist(), float(rec.gamma), str(rec.provenance)]
                    for v, rec in memory_updates.items()
                ],
                "eval": dict(eval_summary) if eval_summary is not None else None,
            }
        )

    def record_attach_contacts(
        self,
        contacts: list[tuple[VertexId, np.ndarray, VertexId, ConstraintId, np.ndarray | None]],
    ) -> None:
        self.events.append(
            {
                "op": "ATTACH_CONTACTS",
                "contacts": [
                    [
                        ext_v,
                        np.asarray(ext_m, dtype=np.float64).tolist(),
                        int_v,
                        c_cid,
                        (None if u_to_v is None else np.asarray(u_to_v, dtype=np.float64).tolist()),
                    ]
                    for ext_v, ext_m, int_v, c_cid, u_to_v in contacts
                ],
            }
        )

    def record_boundary_drive(self, period: int, ext_mode_updates: Mapping[VertexId, np.ndarray]) -> None:
        self.events.append(
            {
                "op": "BOUNDARY_DRIVE",
                "period": int(period),
                "mode_updates": [[v, np.asarray(vec, dtype=np.float64).tolist()] for v, vec in ext_mode_updates.items()],
            }
        )

    def finalize(self, final_state: VariableAdjacencyState) -> dict[str, Any]:
        self.final_sha256 = final_state.canonical_sha256()
        return self.to_dict()

    def to_dict(self) -> dict[str, Any]:
        return {
            "episode_id": self.episode_id,
            "metadata": self.metadata,
            "initial_snapshot": self.initial_snapshot,
            "n_events": len(self.events),
            "events": self.events,
            "final_sha256": self.final_sha256,
        }


def replay_episode_ledger(episode_record: Mapping[str, Any]) -> dict[str, Any]:
    """
    Deterministically replay all recorded atomic events on `initial_snapshot` and verify
    exact `canonical_sha256` equality with `episode_record['final_sha256']`.
    """
    st = deserialize_state_snapshot(episode_record["initial_snapshot"])
    init_hash_ok = (st.canonical_sha256() == episode_record["initial_snapshot"]["canonical_sha256"])

    for ev in episode_record["events"]:
        op = ev["op"]
        if op == "EXAMINE":
            res = st.commit_examination_atomic(
                cid=ev["cid"],
                theta_elim=float(ev["theta_elim"]),
                k_persist=int(ev["k_persist"]),
                cycle=int(ev["cycle"]),
            )
            if bool(res["eliminated"]) != bool(ev["eliminated"]):
                raise RuntimeError(f"Ledger replay mismatch on EXAMINE {ev['cid']!r}.")
        elif op == "BIRTH_WEDGE":
            born = st.commit_birth_wedge_atomic(
                u=ev["u"],
                mediator=ev["mediator"],
                w=ev["w"],
                new_cid=ev["cid"],
                forbid_rebirth=bool(ev["forbid_rebirth"]),
                cycle=int(ev["cycle"]),
            )
            if born.cid != ev["cid"]:
                raise RuntimeError(f"Ledger replay cid mismatch {born.cid!r} != {ev['cid']!r}.")
        elif op == "REFINEMENT":
            m_upd = {v: np.asarray(vec, dtype=np.float64) for v, vec in ev["mode_updates"]}
            t_upd = {cid: np.asarray(mat, dtype=np.float64) for cid, mat in ev["transport_updates"]}
            mem_upd = {
                v: MemoryRecord(anchor=np.asarray(anc, dtype=np.float64), gamma=float(g), provenance=str(prov))
                for v, anc, g, prov in ev["memory_updates"]
            }
            st.commit_refinement_atomic(
                mode_updates=m_upd if m_upd else None,
                transport_updates=t_upd if t_upd else None,
                memory_updates=mem_upd if mem_upd else None,
            )
        elif op == "ATTACH_CONTACTS":
            contacts = [
                (
                    ext_v,
                    np.asarray(ext_m, dtype=np.float64),
                    int_v,
                    c_cid,
                    (None if utv is None else np.asarray(utv, dtype=np.float64)),
                )
                for ext_v, ext_m, int_v, c_cid, utv in ev["contacts"]
            ]
            st = st.attach_external_contacts_atomic(contacts)
        elif op == "BOUNDARY_DRIVE":
            m_upd = {v: np.asarray(vec, dtype=np.float64) for v, vec in ev["mode_updates"]}
            st.commit_refinement_atomic(mode_updates=m_upd)
        else:
            raise ValueError(f"Unknown ledger op {op!r}.")

    replayed_sha = st.canonical_sha256()
    expected_sha = episode_record["final_sha256"]
    return {
        "episode_id": episode_record["episode_id"],
        "initial_sha_verified": bool(init_hash_ok),
        "final_sha_verified": bool(replayed_sha == expected_sha),
        "expected_final_sha256": expected_sha,
        "replayed_final_sha256": replayed_sha,
        "n_events_replayed": len(episode_record["events"]),
        "replayed_state": st,
    }


def write_episodes_jsonl_gz(path: Path, episodes: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as gz:
        for ep in episodes:
            gz.write(json.dumps(ep, separators=(",", ":")) + "\n")


def load_episodes_jsonl_gz(path: Path) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    with gzip.open(path, "rt", encoding="utf-8") as gz:
        for line in gz:
            s = line.strip()
            if s:
                out.append(json.loads(s))
    return out


# =============================================================================
# MACRO-CYCLE EXECUTION ENGINE (COVARIANT UNDER BIJECTIVE RELABELING)
# =============================================================================

@dataclass(frozen=True)
class MacroCycleConfig:
    enable_topology_changes: bool = True
    bank_name: str = "B_default"
    refinement_policy: str = "R2"
    theta_birth: float = 0.25
    theta_elim: float = 0.75
    k_persist: int = 2
    forbid_rebirth: bool = True
    birth_requires_r2_descent: bool = False
    n_encounter_draws: int = 16
    memory_eta: float = 0.0
    reverse_opportunity_order: bool = False
    tol: float = DEFAULT_STRICT_TOL


def run_macro_cycle(
    state: VariableAdjacencyState,
    rng: np.random.Generator,
    cycle: int,
    cfg: MacroCycleConfig,
    ledger: EpisodeLedgerRecorder | None = None,
) -> dict[str, Any]:
    """
    Execute one bounded variable-adjacency macro-cycle:
      Phase 1 (if `enable_topology_changes`): Explicit edge examination pass over current
              live internal edges in creation-slot order (or reversed for order sensitivity).
      Phase 2 (if `enable_topology_changes`): `n_encounter_draws` local open-wedge birth
              encounter draws using index positions in `internal_vertices` (zero label dependence!).
      Phase 3: Seeded permutation of internal vertices and internal edges for refinement
              (`B_default`, `B_coarse`, or `B_two_write` with live `D1` decomposition checks).
    """
    counters = CycleFunnelCounters()
    int_verts = state.internal_vertices
    n_int = len(int_verts)

    # 1. Explicit examination pass
    if cfg.enable_topology_changes:
        exam_cids = list(state.internal_edge_ids)
        if cfg.reverse_opportunity_order:
            exam_cids.reverse()
        for cid in exam_cids:
            if not state.has_constraint(cid):
                continue
            res = state.commit_examination_atomic(
                cid=cid,
                theta_elim=cfg.theta_elim,
                k_persist=cfg.k_persist,
                cycle=cycle,
            )
            counters.examinations_performed += 1
            if res["exceeded"]:
                counters.examinations_exceeded_threshold += 1
            if res["eliminated"]:
                counters.eliminations_committed += 1
            if ledger is not None:
                ledger.record_examine(cid, cfg.theta_elim, cfg.k_persist, cycle, res)

    # 2. Local open-wedge birth encounter draws
    if cfg.enable_topology_changes and cfg.n_encounter_draws > 0 and n_int >= 3:
        draws = [
            (
                int(rng.integers(0, n_int)),
                int(rng.integers(0, 64)),
                int(rng.integers(0, 64)),
                float(rng.random()),
            )
            for _ in range(cfg.n_encounter_draws)
        ]
        if cfg.reverse_opportunity_order:
            draws.reverse()
        for u_pos, s1_slot, s2_slot, med_draw in draws:
            u_vid = int_verts[u_pos]
            b_res = evaluate_and_maybe_commit_wedge_encounter(
                state=state,
                u=u_vid,
                step1_slot=s1_slot,
                step2_slot=s2_slot,
                mediator_choice_draw=med_draw,
                theta_birth=cfg.theta_birth,
                forbid_rebirth=cfg.forbid_rebirth,
                birth_requires_r2_descent=cfg.birth_requires_r2_descent,
                cycle=cycle,
                counters=counters,
                tol=cfg.tol,
            )
            if b_res.get("accepted") and ledger is not None:
                ledger.record_birth(
                    u=b_res["u"],
                    mediator=b_res["mediator"],
                    w=b_res["w"],
                    cid=b_res["cid"],
                    forbid_rebirth=cfg.forbid_rebirth,
                    cycle=cycle,
                    ell_prosp=float(b_res["prospective_mismatch"]),
                )

    # 3a. Single-mode refinement pass (seeded permutation of vertex positions)
    v_perm = rng.permutation(n_int).tolist()
    if cfg.reverse_opportunity_order:
        v_perm.reverse()
    for v_pos in v_perm:
        vid = int_verts[v_pos]
        candidates = generate_single_mode_bank_for_vertex(state, vid, bank_name=cfg.bank_name)
        batch_evals = evaluate_single_mode_batch_at_vertex(state, vid, candidates, tol=cfg.tol)
        for prop, r2_ok, r1_ok, p2_ok, diverged, r1_sum, p2_sum in batch_evals:
            counters.refinement_proposals_evaluated += 1
            if r1_ok:
                counters.refinement_r1_would_accept += 1
            if p2_ok:
                counters.refinement_p2_would_accept += 1
            if diverged:
                counters.refinement_r1_r2_divergences += 1
            pol_ok = r2_ok if cfg.refinement_policy == "R2" else (r1_ok if cfg.refinement_policy == "R1" else p2_ok)
            if pol_ok:
                mem_upd = commit_accepted_refinement_with_ema(state, prop, memory_eta=cfg.memory_eta)
                counters.refinement_accepts += 1
                if ledger is not None:
                    ledger.record_refinement(
                        cycle=cycle,
                        family=prop.family,
                        label=prop.label,
                        mode_updates=prop.mode_updates,
                        transport_updates=prop.transport_updates,
                        memory_updates=mem_upd,
                        eval_summary={
                            "r2": r2_ok,
                            "r1_sum": round(r1_sum, 8),
                            "p2_sum": round(p2_sum, 8),
                        },
                    )
                break  # First strictly admissible move at this vertex opportunity commits

    # 3b. Single-edge transport + optional connected two-write pass (seeded permutation of edge positions)
    spec = BANK_SPECIFICATIONS[cfg.bank_name]
    if spec["single_transport_proposals"] or spec["connected_two_write"]:
        cur_edges = list(state.internal_edge_ids)
        if len(cur_edges) > 0:
            e_perm = rng.permutation(len(cur_edges)).tolist()
            if cfg.reverse_opportunity_order:
                e_perm.reverse()
            for e_pos in e_perm:
                cid = cur_edges[e_pos]
                if not state.has_constraint(cid):
                    continue
                edge_cands = generate_single_transport_bank_for_edge(state, cid, bank_name=cfg.bank_name)
                committed_here = False
                for prop in edge_cands:
                    ev = evaluate_refinement_proposal(state, prop, tol=cfg.tol)
                    counters.refinement_proposals_evaluated += 1
                    if ev.r1_would_accept:
                        counters.refinement_r1_would_accept += 1
                    if ev.p2_would_accept:
                        counters.refinement_p2_would_accept += 1
                    if ev.r1_r2_diverged:
                        counters.refinement_r1_r2_divergences += 1
                    if ev.accepted_for_policy(cfg.refinement_policy):
                        mem_upd = commit_accepted_refinement_with_ema(state, prop, memory_eta=cfg.memory_eta)
                        counters.refinement_accepts += 1
                        committed_here = True
                        if ledger is not None:
                            ledger.record_refinement(
                                cycle=cycle,
                                family=prop.family,
                                label=prop.label,
                                mode_updates=prop.mode_updates,
                                transport_updates=prop.transport_updates,
                                memory_updates=mem_upd,
                                eval_summary={
                                    "r2": ev.r2_accepted,
                                    "r1_sum": round(ev.r1_sum_delta, 8),
                                    "p2_sum": round(ev.p2_affected_sum_delta, 8),
                                },
                            )
                        break

                if (not committed_here) and spec["connected_two_write"]:
                    tw_cands = generate_connected_two_write_bank_for_edge(state, cid)
                    for tw_prop in tw_cands:
                        ev = evaluate_refinement_proposal(state, tw_prop, tol=cfg.tol)
                        counters.refinement_proposals_evaluated += 1
                        counters.two_write_proposals_evaluated += 1
                        if ev.r1_would_accept:
                            counters.refinement_r1_would_accept += 1
                        if ev.p2_would_accept:
                            counters.refinement_p2_would_accept += 1
                        if ev.r1_r2_diverged:
                            counters.refinement_r1_r2_divergences += 1
                        if ev.accepted_for_policy(cfg.refinement_policy):
                            d1_info = test_two_write_d1_irreducibility(
                                pre_state=state,
                                proposal=tw_prop,
                                policy=cfg.refinement_policy,
                                memory_eta=cfg.memory_eta,
                                tol=cfg.tol,
                            )
                            mem_upd = commit_accepted_refinement_with_ema(state, tw_prop, memory_eta=cfg.memory_eta)
                            counters.refinement_accepts += 1
                            counters.two_write_accepts += 1
                            if d1_info["d1_irreducible"]:
                                counters.two_write_d1_irreducible_accepts += 1
                            if ledger is not None:
                                ledger.record_refinement(
                                    cycle=cycle,
                                    family=tw_prop.family,
                                    label=tw_prop.label,
                                    mode_updates=tw_prop.mode_updates,
                                    transport_updates=tw_prop.transport_updates,
                                    memory_updates=mem_upd,
                                    eval_summary={
                                        "r2": ev.r2_accepted,
                                        "r1_sum": round(ev.r1_sum_delta, 8),
                                        "p2_sum": round(ev.p2_affected_sum_delta, 8),
                                        "d1_irreducible": bool(d1_info["d1_irreducible"]),
                                    },
                                )
                            break

    return counters.to_dict()
