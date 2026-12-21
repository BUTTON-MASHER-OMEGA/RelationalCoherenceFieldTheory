"""
Geometry- and group-blind LCO evaluation, elementary quaternion mode and transport
proposal banks, Phase 3 `R2` baseline acceptance (with `R1` and `P2` side diagnostics
and diagnostic-blind transport comparator), reversible external boundary drive, and
deterministic witness-trace replay (`lco_p4a_core/lco_operators.py`).

STRICT NON-TELEOLOGY INVARIANT:
  - Imports ONLY `state.py` and elementary quaternion arithmetic from `quat_algebra.py`.
  - Never imports `holonomy_diagnostics.py`, group tables, closure checks, or target polytope
    references. All decisions depend strictly on local `B1` scores (or valid non-noop
    status in the diagnostic-blind control).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
import sys
sys.dont_write_bytecode = True
from typing import Any, Mapping

import numpy as np

from .quat_algebra import ExactQuat, q_dot, q_inv, q_mul, q_normalize
from .state import (
    ConstraintId,
    QuatEdgeRecord,
    QuatMemoryRecord,
    QuatRelationalState,
    VertexId,
)

DEFAULT_STRICT_TOL: float = 1e-10

MODE_BANK_SPECS: dict[str, dict[str, list[float]]] = {
    "M_fine": {
        "neighbor_interp_alphas": [0.15, 0.35, 0.65, 1.0],
        "resultant_alphas": [0.50, 1.0],
    },
    "M_coarse": {
        "neighbor_interp_alphas": [0.50, 1.0],
        "resultant_alphas": [],
    },
}

TRANSPORT_BANK_SPECS: tuple[str, ...] = ("T_full", "T_sign_only", "T_none")


# =============================================================================
# EXECUTABLE B1 VERTEX SCORE (MEAN + POPULATION VARIANCE WITH MEMORY SLOT)
# =============================================================================

def vertex_b1_score(
    state: QuatRelationalState,
    vid: VertexId,
    mode_overrides: Mapping[VertexId, np.ndarray] | None = None,
    transport_overrides: Mapping[ConstraintId, QuatEdgeRecord] | None = None,
) -> float:
    """
    Exact executable Phase 1–3B `B1` local score at internal site `vid`:
        terms = [ell_1, ..., ell_k, ell_mem]   (length k + 1)
        C_B1(v) = mean(terms) + var_pop(terms),
    keeping memory anchor `H_v` fixed during scoring.
    """
    m_v = mode_overrides[vid] if (mode_overrides and vid in mode_overrides) else state._modes[vid]
    cids = state._incident_all[vid]
    k = len(cids)
    s1 = 0.0
    s2 = 0.0

    for cid in cids:
        e = transport_overrides[cid] if (transport_overrides and cid in transport_overrides) else state._edges[cid]
        u_other = e.v if vid == e.u else e.u
        m_u = mode_overrides[u_other] if (mode_overrides and u_other in mode_overrides) else state._modes[u_other]
        t_vec = e.transport_mode_into(vid, m_u)
        ell = 1.0 - q_dot(m_v, t_vec)
        s1 += ell
        s2 += ell * ell

    mrec = state._memory.get(vid, None)
    if mrec is not None and mrec.gamma > 0.0:
        ell_m = float(mrec.gamma) * (1.0 - q_dot(m_v, mrec.anchor))
        s1 += ell_m
        s2 += ell_m * ell_m

    inv_n = 1.0 / float(k + 1)
    mean_val = s1 * inv_n
    disp_val = s2 * inv_n - mean_val * mean_val
    if disp_val < 0.0:
        disp_val = 0.0
    return mean_val + disp_val


def vertex_transported_resultant_quat(state: QuatRelationalState, vid: VertexId) -> np.ndarray:
    """R^4 vector sum of neighbor modes transported into `vid`'s local spinor frame."""
    r_vec = np.zeros(4, dtype=np.float64)
    for cid in state._incident_all[vid]:
        e = state._edges[cid]
        u_other = e.other_endpoint(vid)
        r_vec += e.transport_mode_into(vid, state._modes[u_other])
    return r_vec


# =============================================================================
# ELEMENTARY MODE & TRANSPORT PROPOSALS + EVALUATION
# =============================================================================

@dataclass(frozen=True)
class ElementaryProposal:
    kind: str  # 'MODE' | 'TRANSPORT'
    family: str  # 'NEIGHBOR_INTERP' | 'LOCAL_RESULTANT' | 'CENTRAL_SIGN_FLIP' | 'WEDGE_SYNC'
    label: str
    target_vertex: VertexId | None = None
    target_edge_cid: ConstraintId | None = None
    mediator_vertex: VertexId | None = None
    raw_candidate_quat: np.ndarray | None = None
    mode_updates: dict[VertexId, np.ndarray] = field(default_factory=dict)
    transport_updates: dict[ConstraintId, QuatEdgeRecord] = field(default_factory=dict)


@dataclass(frozen=True)
class ProposalEvaluation:
    proposal: ElementaryProposal
    is_noop: bool
    numerically_valid: bool
    binding_participants: tuple[VertexId, ...]
    affected_internal_vertices: tuple[VertexId, ...]
    endpoint_score_deltas: dict[VertexId, float]
    affected_score_deltas: dict[VertexId, float]
    resolved_benefit_B: float
    generated_mismatch_R: float
    net_mismatch_delta_L: float
    r2_accepted: bool
    r1_sum_delta: float
    r1_would_accept: bool
    p2_affected_sum_delta: float
    p2_would_accept: bool
    r1_r2_disagree: bool
    p2_r2_disagree: bool

    def accepted_under(self, policy: str) -> bool:
        if policy == "R2":
            return self.r2_accepted
        if policy == "R1":
            return self.r1_would_accept
        if policy == "P2":
            return self.p2_would_accept
        if policy == "diagnostic_blind_transport":
            if self.proposal.kind == "TRANSPORT":
                return bool((not self.is_noop) and self.numerically_valid)
            return self.r2_accepted
        raise ValueError(f"Unknown policy {policy!r}.")


def generate_mode_proposals_for_vertex(
    state: QuatRelationalState,
    vid: VertexId,
    mode_bank: str = "M_fine",
) -> list[ElementaryProposal]:
    spec = MODE_BANK_SPECS[mode_bank]
    m_v = state.mode(vid)
    out: list[ElementaryProposal] = []

    for cid in state.incident_edge_ids(vid):
        e = state.edge(cid)
        u_other = e.other_endpoint(vid)
        t_mode = e.transport_mode_into(vid, state.mode(u_other))
        for alpha in spec["neighbor_interp_alphas"]:
            a_fl = float(alpha)
            raw = t_mode if a_fl >= 1.0 - 1e-12 else ((1.0 - a_fl) * m_v + a_fl * t_mode)
            if float(np.linalg.norm(raw)) <= 1e-9:
                continue
            cand = q_normalize(raw)
            if float(np.linalg.norm(cand - m_v)) <= 1e-11:
                continue
            out.append(
                ElementaryProposal(
                    kind="MODE",
                    family="NEIGHBOR_INTERP",
                    label=f"nbr_{cid}_a{a_fl:.2f}",
                    target_vertex=vid,
                    raw_candidate_quat=cand,
                    mode_updates={vid: cand},
                )
            )

    if spec["resultant_alphas"]:
        r_vec = vertex_transported_resultant_quat(state, vid)
        rn = float(np.linalg.norm(r_vec))
        if rn > 1e-9:
            r_hat = r_vec / rn
            for alpha in spec["resultant_alphas"]:
                a_fl = float(alpha)
                raw = r_hat if a_fl >= 1.0 - 1e-12 else ((1.0 - a_fl) * m_v + a_fl * r_hat)
                if float(np.linalg.norm(raw)) <= 1e-9:
                    continue
                cand = q_normalize(raw)
                if float(np.linalg.norm(cand - m_v)) <= 1e-11:
                    continue
                out.append(
                    ElementaryProposal(
                        kind="MODE",
                        family="LOCAL_RESULTANT",
                        label=f"res_a{a_fl:.2f}",
                        target_vertex=vid,
                        raw_candidate_quat=cand,
                        mode_updates={vid: cand},
                    )
                )
    return out


def generate_transport_proposals_for_edge(
    state: QuatRelationalState,
    cid: ConstraintId,
    transport_bank: str = "T_full",
    include_noops_for_census: bool = False,
) -> list[ElementaryProposal]:
    """
    Generate elementary transport candidates on internal edge `e = (u, v)`:
      1. `CENTRAL_SIGN_FLIP`: `U(v <- u) -> -U(v <- u)`
      2. `WEDGE_SYNC`: `U(v <- u) -> U(v <- med) * U(med <- u)` for each common
         internal neighbor `med` in creation-slot order at `u`.
    """
    if transport_bank == "T_none":
        return []
    if transport_bank not in ("T_sign_only", "T_full"):
        raise ValueError(f"Unknown transport_bank {transport_bank!r}.")

    e = state.edge(cid)
    if e.is_external_contact:
        return []

    out: list[ElementaryProposal] = []

    # 1. Central sign flip
    fl_neg = -e.u_to_v
    ex_neg = (-e.exact_u_to_v) if e.exact_u_to_v is not None else None
    upd_flip = e.with_directed_transport(e.v, fl_neg, ex_neg)
    out.append(
        ElementaryProposal(
            kind="TRANSPORT",
            family="CENTRAL_SIGN_FLIP",
            label=f"sign_flip_{cid}",
            target_edge_cid=cid,
            raw_candidate_quat=upd_flip.u_to_v,
            transport_updates={cid: upd_flip},
        )
    )

    if transport_bank == "T_full":
        for med in state.common_internal_neighbors(e.u, e.v):
            c1 = state.internal_cid_between(e.u, med)
            c2 = state.internal_cid_between(med, e.v)
            assert c1 is not None and c2 is not None
            e1 = state.edge(c1)
            e2 = state.edge(c2)
            u_fl = q_mul(e2.quat_into(e.v), e1.quat_into(med))
            ex1 = e1.exact_quat_into(med)
            ex2 = e2.exact_quat_into(e.v)
            u_ex = (ex2 * ex1) if (ex1 is not None and ex2 is not None) else None
            is_noop = bool(float(np.linalg.norm(u_fl - e.u_to_v)) <= 1e-11)
            if is_noop and (not include_noops_for_census):
                continue
            upd_sync = e.with_directed_transport(e.v, u_fl, u_ex)
            out.append(
                ElementaryProposal(
                    kind="TRANSPORT",
                    family="WEDGE_SYNC",
                    label=f"wedge_sync_{cid}_via_{med}",
                    target_edge_cid=cid,
                    mediator_vertex=med,
                    raw_candidate_quat=upd_sync.u_to_v,
                    transport_updates={cid: upd_sync},
                )
            )
    return out


def evaluate_lco_proposal(
    state: QuatRelationalState,
    proposal: ElementaryProposal,
    tol: float = DEFAULT_STRICT_TOL,
) -> ProposalEvaluation:
    """
    Evaluate `proposal` on frozen `state` without mutation:
      - Computes binding endpoint score changes (`R2` veto), `R1` sum, `P2` complete
        internal affected sum, and single-counted edge mismatch `B`, `R`, `delta_L`.
    """
    int_set = frozenset(state.internal_vertices)

    if proposal.kind == "MODE":
        vid = proposal.target_vertex
        assert vid is not None
        cand_q = proposal.mode_updates[vid]
        num_valid = bool(np.all(np.isfinite(cand_q)) and abs(float(np.linalg.norm(cand_q)) - 1.0) <= 1e-10)
        is_noop = bool(float(np.linalg.norm(cand_q - state.mode(vid))) <= 1e-11)
        binding = (vid,)
        aff_set = {vid}
        b_gain = 0.0
        r_loss = 0.0
        for cid in state.incident_edge_ids(vid):
            e = state.edge(cid)
            nbr = e.other_endpoint(vid)
            if nbr in int_set:
                aff_set.add(nbr)
            ell_before = state.edge_mismatch(cid)
            t_nbr = e.transport_mode_into(vid, state.mode(nbr))
            ell_after = 1.0 - q_dot(cand_q, t_nbr)
            d_ell = ell_after - ell_before
            if d_ell < 0.0:
                b_gain += -d_ell
            elif d_ell > 0.0:
                r_loss += d_ell
        aff_ordered = tuple(v for v in state.internal_vertices if v in aff_set)
        aff_deltas = {
            v: float(vertex_b1_score(state, v, mode_overrides=proposal.mode_updates) - vertex_b1_score(state, v))
            for v in aff_ordered
        }
        bind_deltas = {vid: aff_deltas[vid]}
    elif proposal.kind == "TRANSPORT":
        cid = proposal.target_edge_cid
        assert cid is not None
        old_e = state.edge(cid)
        new_e = proposal.transport_updates[cid]
        q_c = new_e.u_to_v
        num_valid = bool(
            (new_e.cid == cid)
            and (not old_e.is_external_contact)
            and np.all(np.isfinite(q_c))
            and abs(float(np.linalg.norm(q_c)) - 1.0) <= 1e-10
        )
        is_noop = bool(float(np.linalg.norm(q_c - old_e.u_to_v)) <= 1e-11)
        binding = tuple(v for v in state.internal_vertices if v in (old_e.u, old_e.v))
        aff_ordered = binding
        ell_before = state.edge_mismatch(cid)
        ell_after = 1.0 - q_dot(state.mode(old_e.v), q_mul(new_e.u_to_v, state.mode(old_e.u)))
        d_ell = ell_after - ell_before
        b_gain = max(0.0, -d_ell)
        r_loss = max(0.0, d_ell)
        aff_deltas = {
            v: float(
                vertex_b1_score(state, v, transport_overrides=proposal.transport_updates)
                - vertex_b1_score(state, v)
            )
            for v in aff_ordered
        }
        bind_deltas = dict(aff_deltas)
    else:
        raise ValueError(f"Unknown proposal kind {proposal.kind!r}.")

    vals_nat = [bind_deltas[v] for v in binding]
    r2_ok = bool((not is_noop) and num_valid and (max(vals_nat) <= tol) and (min(vals_nat) < -tol))
    r1_sum = float(sum(vals_nat))
    r1_ok = bool((not is_noop) and num_valid and (r1_sum < -tol))
    p2_sum = float(sum(aff_deltas.values()))
    p2_ok = bool((not is_noop) and num_valid and (p2_sum < -tol))

    return ProposalEvaluation(
        proposal=proposal,
        is_noop=is_noop,
        numerically_valid=num_valid,
        binding_participants=binding,
        affected_internal_vertices=aff_ordered,
        endpoint_score_deltas=bind_deltas,
        affected_score_deltas=aff_deltas,
        resolved_benefit_B=float(b_gain),
        generated_mismatch_R=float(r_loss),
        net_mismatch_delta_L=float(r_loss - b_gain),
        r2_accepted=r2_ok,
        r1_sum_delta=r1_sum,
        r1_would_accept=r1_ok,
        p2_affected_sum_delta=p2_sum,
        p2_would_accept=p2_ok,
        r1_r2_disagree=bool(r1_ok != r2_ok),
        p2_r2_disagree=bool(p2_ok != r2_ok),
    )


def commit_proposal_with_ema(
    state: QuatRelationalState,
    proposal: ElementaryProposal,
    memory_eta: float = 0.0,
) -> dict[VertexId, QuatMemoryRecord]:
    """Commit accepted proposal atomically and apply declared post-commit EMA anchor update."""
    mem_upd: dict[VertexId, QuatMemoryRecord] = {}
    eta = float(memory_eta)
    if eta > 0.0 and proposal.mode_updates:
        for vid, new_m in proposal.mode_updates.items():
            rec = state.memory_record(vid)
            if rec is not None and rec.gamma > 0.0:
                blended = (1.0 - eta) * rec.anchor + eta * new_m
                new_h = q_normalize(blended) if float(np.linalg.norm(blended)) > 1e-11 else q_normalize(new_m)
                mem_upd[vid] = QuatMemoryRecord(anchor=new_h, gamma=rec.gamma, provenance="adaptive_ema")

    state.commit_update_atomic(
        mode_updates=proposal.mode_updates if proposal.mode_updates else None,
        transport_updates=proposal.transport_updates if proposal.transport_updates else None,
        memory_updates=mem_upd if mem_upd else None,
    )
    return mem_upd


# =============================================================================
# REVERSIBLE EXTERNAL BOUNDARY DRIVE (COVARIANT UNDER LOCAL S^3 FRAMES)
# =============================================================================

REVERSIBLE_DRIVE_SCHEDULE_DEG: tuple[float, ...] = (
    20.0, 40.0, 60.0, 80.0,  # Sweeps 1..4: forward turn
    60.0, 40.0, 20.0, 0.0,   # Sweeps 5..8: reverse return to 0 deg
    0.0, 0.0, 0.0, 0.0,      # Sweeps 9..12: recovery hold at 0 deg
)


def compute_covariant_boundary_drive_modes(
    state: QuatRelationalState,
    base_external_modes: Mapping[VertexId, np.ndarray],
    angle_deg: float,
) -> dict[VertexId, np.ndarray]:
    """
    External intervention rotor at each boundary contact site `x`:
        D_x(theta) = g_x * (cos(theta) + sin(theta) * j) * g_x^{-1}
        m_x(theta) = D_x(theta) * m_x(0).
    Satisfies exact S^3 local frame covariance `m'_x(theta) = g_x m_x^{(0)}(theta)` and
    exact angle displacement `Re(conj(m_x(0)) m_x(theta)) = cos(theta)`.
    """
    rad = math.radians(float(angle_deg))
    rot_ref = q_normalize([math.cos(rad), 0.0, math.sin(rad), 0.0])
    out: dict[VertexId, np.ndarray] = {}
    for ext_v, m0 in base_external_modes.items():
        gx = state.external_frame(ext_v)
        d_cov = q_mul(q_mul(gx, rot_ref), q_inv(gx))
        out[ext_v] = q_mul(d_cov, m0)
    return out


# =============================================================================
# SERIALIZATION & DETERMINISTIC WITNESS-TRACE REPLAY
# =============================================================================

def serialize_quat_state(state: QuatRelationalState) -> dict[str, Any]:
    return {
        "internal_vertices": list(state.internal_vertices),
        "external_vertices": list(state.external_vertices),
        "modes": {str(v): state.mode(v).tolist() for v in state.vertices},
        "external_frames": {str(ev): state.external_frame(ev).tolist() for ev in state.external_vertices},
        "edges": [
            {
                "cid": e.cid,
                "u": e.u,
                "v": e.v,
                "u_to_v": e.u_to_v.tolist(),
                "is_external_contact": bool(e.is_external_contact),
            }
            for e in (state.edge(c) for c in state.edge_ids)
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
        "canonical_sha256": state.canonical_sha256(),
    }


def deserialize_quat_state(snap: Mapping[str, Any]) -> QuatRelationalState:
    ordered_v = list(snap["internal_vertices"]) + list(snap["external_vertices"])
    modes = {v: np.asarray(snap["modes"][str(v)], dtype=np.float64) for v in ordered_v}
    ext_f = {ev: np.asarray(snap["external_frames"][str(ev)], dtype=np.float64) for ev in snap["external_vertices"]}
    edges = [
        QuatEdgeRecord(
            cid=ed["cid"],
            u=ed["u"],
            v=ed["v"],
            u_to_v=np.asarray(ed["u_to_v"], dtype=np.float64),
            exact_u_to_v=None,
            is_external_contact=bool(ed["is_external_contact"]),
        )
        for ed in snap["edges"]
    ]
    mem = {
        v: QuatMemoryRecord(
            anchor=np.asarray(snap["memory"][str(v)]["anchor"], dtype=np.float64),
            gamma=float(snap["memory"][str(v)]["gamma"]),
            provenance=str(snap["memory"][str(v)]["provenance"]),
        )
        for v in ordered_v
        if str(v) in snap["memory"]
    }
    return QuatRelationalState(
        modes=modes,
        edges=edges,
        memory=mem,
        external_vertices=list(snap["external_vertices"]),
        external_frames=ext_f,
    )


class WitnessTraceRecorder:
    def __init__(self, arm_id: str, initial_state: QuatRelationalState, metadata: Mapping[str, Any] | None = None):
        self.arm_id: str = arm_id
        self.metadata: dict[str, Any] = dict(metadata) if metadata else {}
        self.initial_snapshot: dict[str, Any] = serialize_quat_state(initial_state)
        self.events: list[dict[str, Any]] = []
        self.final_sha256: str | None = None

    def record_boundary_drive(self, sweep: int, angle_deg: float, ext_updates: Mapping[VertexId, np.ndarray]) -> None:
        self.events.append(
            {
                "op": "BOUNDARY_DRIVE",
                "sweep": int(sweep),
                "angle_deg": float(angle_deg),
                "ext_modes": {str(k): v.tolist() for k, v in ext_updates.items()},
            }
        )

    def record_lco_commit(
        self,
        sweep: int,
        proposal: ElementaryProposal,
        mem_updates: Mapping[VertexId, QuatMemoryRecord],
        diag: Mapping[str, Any] | None = None,
    ) -> None:
        self.events.append(
            {
                "op": "LCO_COMMIT",
                "sweep": int(sweep),
                "kind": proposal.kind,
                "family": proposal.family,
                "label": proposal.label,
                "mode_updates": [[v, q.tolist()] for v, q in proposal.mode_updates.items()],
                "transport_updates": [[cid, e.u_to_v.tolist()] for cid, e in proposal.transport_updates.items()],
                "memory_updates": [
                    [v, rec.anchor.tolist(), float(rec.gamma), str(rec.provenance)]
                    for v, rec in mem_updates.items()
                ],
                "diag": dict(diag) if diag else None,
            }
        )

    def finalize(self, final_state: QuatRelationalState) -> dict[str, Any]:
        self.final_sha256 = final_state.canonical_sha256()
        return {
            "arm_id": self.arm_id,
            "metadata": self.metadata,
            "initial_snapshot": self.initial_snapshot,
            "n_events": len(self.events),
            "events": self.events,
            "final_sha256": self.final_sha256,
        }


def replay_witness_trace(trace_record: Mapping[str, Any]) -> dict[str, Any]:
    st = deserialize_quat_state(trace_record["initial_snapshot"])
    init_ok = (st.canonical_sha256() == trace_record["initial_snapshot"]["canonical_sha256"])

    for ev in trace_record["events"]:
        op = ev["op"]
        if op == "BOUNDARY_DRIVE":
            upd = {k: np.asarray(v, dtype=np.float64) for k, v in ev["ext_modes"].items()}
            st.commit_update_atomic(mode_updates=upd)
        elif op == "LCO_COMMIT":
            m_upd = {v: np.asarray(q, dtype=np.float64) for v, q in ev["mode_updates"]}
            t_upd = {
                cid: QuatEdgeRecord(cid, st.edge(cid).u, st.edge(cid).v, np.asarray(q, dtype=np.float64))
                for cid, q in ev["transport_updates"]
            }
            mem_upd = {
                v: QuatMemoryRecord(np.asarray(anc, dtype=np.float64), float(g), str(prov))
                for v, anc, g, prov in ev["memory_updates"]
            }
            st.commit_update_atomic(
                mode_updates=m_upd if m_upd else None,
                transport_updates=t_upd if t_upd else None,
                memory_updates=mem_upd if mem_upd else None,
            )
        else:
            raise ValueError(f"Unknown witness op {op!r}.")

    final_sha = st.canonical_sha256()
    return {
        "arm_id": trace_record["arm_id"],
        "initial_sha_verified": bool(init_ok),
        "final_sha_verified": bool(final_sha == trace_record["final_sha256"]),
        "n_events_replayed": len(trace_record["events"]),
        "expected_sha256": trace_record["final_sha256"],
        "replayed_sha256": final_sha,
    }
