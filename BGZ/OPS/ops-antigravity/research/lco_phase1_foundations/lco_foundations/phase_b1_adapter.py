"""
Phase B1 reference adapter and cross-metric frozen proposal comparator (Section 14).

Preserves Phase B1's exact candidate generation and vertex scoring formula (`C_v = ell_bar + Disp`
over `k + 1` terms) as a standalone reference adapter applicable to ANY `RelationalState`
(arbitrary graph topology and variable degree), without importing any 600-cell structures.
"""

from __future__ import annotations

import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .neighborhood import NeighborhoodEvaluator
from .policies import (
    CompleteAffectedRegionPolicy,
    MeanMismatchAndDispersionPolicy,
    PhaseB1InitiatingRegionPolicy,
    ResolvedTotalMismatchPolicy,
    ZeroCollateralResistancePolicy,
)
from .proposal_evaluator import ProposedEvent, ProposedEventEvaluation, ProposedEventEvaluator
from .state import ConstraintId, RelationalState, VertexId


class PhaseB1ReferenceAdapter:
    """
    Reference adapter reproducing Phase B1's exact local scoring and candidate construction
    (`MODE_VERTEX`, `TRANSPORT_EDGE`, `JOINT_EDGE`) on any `RelationalState`.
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
        self.nbr_evaluator = NeighborhoodEvaluator()

    @staticmethod
    def exact_b1_vertex_score_components(
        m_v: np.ndarray,
        h_v: np.ndarray | None,
        transported_nbr_modes: np.ndarray,  # (k, d)
        gamma: float,
    ) -> tuple[float, float, float, float]:
        """
        Direct reference implementation matching `phase_b1_engine.py` lines 521-539
        generalized from k=12 to arbitrary degree k >= 0.
        Returns `(total_C, ell_bar, disp, ell_mem)`.
        """
        k = int(transported_nbr_modes.shape[0])
        ell_rel = 1.0 - (transported_nbr_modes @ m_v) if k > 0 else np.empty(0, dtype=np.float64)
        ell_mem = float(gamma * (1.0 - float(np.dot(h_v, m_v)))) if h_v is not None else 0.0
        all_terms = np.empty(k + 1, dtype=np.float64)
        if k > 0:
            all_terms[:k] = ell_rel
        all_terms[k] = ell_mem
        ell_bar = float(np.mean(all_terms))
        diff = all_terms - ell_bar
        disp = float(np.mean(diff * diff))
        return ell_bar + disp, ell_bar, disp, ell_mem

    def propose_mode_vertex(
        self,
        state: RelationalState,
        vid: VertexId,
        ignore_state_memory: bool = False,
    ) -> ProposedEvent | None:
        """
        Construct Phase B1's `MODE_VERTEX` resultant candidate for vertex `vid`.
        Returns `None` if resultant norm <= norm_eps.
        """
        m_cur = state.mode(vid)
        mem_rec = None if ignore_state_memory else state.memory_record(vid)
        h_cur = mem_rec.anchor if mem_rec is not None else None
        gamma = mem_rec.gamma if mem_rec is not None else 0.0

        cids = state.incident_constraint_ids(vid)
        k = len(cids)
        trans_modes = np.zeros((k, state.mode_dim), dtype=np.float64)
        for idx, cid in enumerate(cids):
            c = state.constraint(cid)
            u = c.other_endpoint(vid)
            trans_modes[idx] = c.transport_into(vid, state.mode(u))

        w = trans_modes.sum(axis=0) + (gamma * h_cur if h_cur is not None else 0.0)
        wnorm = float(np.linalg.norm(w))
        if wnorm <= self.norm_eps:
            return None
        w_hat = w / wnorm

        best_m = None
        best_alpha = None
        best_c = None
        for alpha in sorted(self.step_alphas, reverse=True):
            raw = (1.0 - alpha) * m_cur + alpha * w_hat
            rnorm = float(np.linalg.norm(raw))
            if rnorm <= self.norm_eps:
                continue
            cand = raw / rnorm
            c_tot, _, _, _ = self.exact_b1_vertex_score_components(cand, h_cur, trans_modes, gamma)
            if best_c is None or c_tot < best_c:
                best_c = c_tot
                best_m = cand
                best_alpha = alpha

        if best_m is None:
            return None
        return ProposedEvent(
            event_family="SINGLE_MODE",
            initiating_vertices=(vid,),
            mode_updates={vid: best_m},
            label=f"B1_MODE_VERTEX({vid},alpha={best_alpha})",
            metadata={"alpha": best_alpha, "b1_event_type": "MODE_VERTEX"},
        )

    def propose_transport_edge(
        self,
        state: RelationalState,
        cid: ConstraintId,
    ) -> ProposedEvent:
        """Construct Phase B1's `TRANSPORT_EDGE` central-sign flip on constraint `cid`."""
        c = state.constraint(cid)
        if c.central_sign_bit is not None:
            upd: int | np.ndarray = 1 - c.central_sign_bit
        else:
            upd = -c.u_to_v
        return ProposedEvent(
            event_family="SINGLE_TRANSPORT",
            initiating_vertices=(c.u, c.v),
            initiating_constraints=(cid,),
            transport_updates={cid: upd},
            label=f"B1_TRANSPORT_EDGE({cid})",
            metadata={"b1_event_type": "TRANSPORT_EDGE"},
        )

    def propose_joint_edge(
        self,
        state: RelationalState,
        cid: ConstraintId,
        ignore_state_memory: bool = False,
    ) -> tuple[ProposedEvent | None, ProposedEvent | None]:
        """
        Construct Phase B1's `JOINT_EDGE` proposal and its matched mode-only `keep` baseline
        on endpoints `(u, v)` of constraint `cid`.
        """
        c = state.constraint(cid)
        u, v = c.u, c.v
        flip_upd: int | np.ndarray = (1 - c.central_sign_bit) if c.central_sign_bit is not None else (-c.u_to_v)
        flipped_state_view = state.with_updates(transport_updates={cid: flip_upd})

        def best_pair_for(st_view: RelationalState) -> tuple[np.ndarray, np.ndarray, float] | None:
            mu_cur = st_view.mode(u)
            mv_cur = st_view.mode(v)
            mem_u = None if ignore_state_memory else st_view.memory_record(u)
            mem_v = None if ignore_state_memory else st_view.memory_record(v)
            hu, gu = (mem_u.anchor, mem_u.gamma) if mem_u is not None else (None, 0.0)
            hv, gv = (mem_v.anchor, mem_v.gamma) if mem_v is not None else (None, 0.0)

            cu_ids = st_view.incident_constraint_ids(u)
            cv_ids = st_view.incident_constraint_ids(v)
            tu = np.array(
                [st_view.constraint(ec).transport_into(u, st_view.mode(st_view.constraint(ec).other_endpoint(u))) for ec in cu_ids],
                dtype=np.float64,
            ).reshape(len(cu_ids), st_view.mode_dim)
            tv = np.array(
                [st_view.constraint(ec).transport_into(v, st_view.mode(st_view.constraint(ec).other_endpoint(v))) for ec in cv_ids],
                dtype=np.float64,
            ).reshape(len(cv_ids), st_view.mode_dim)

            wu = tu.sum(axis=0) + (gu * hu if hu is not None else 0.0)
            wv = tv.sum(axis=0) + (gv * hv if hv is not None else 0.0)
            nu_nrm, nv_nrm = float(np.linalg.norm(wu)), float(np.linalg.norm(wv))
            if nu_nrm <= self.norm_eps or nv_nrm <= self.norm_eps:
                return None
            wu_hat, wv_hat = wu / nu_nrm, wv / nv_nrm

            best_pair = None
            best_score = None
            best_a = None
            for alpha in sorted(self.step_alphas, reverse=True):
                ru = (1.0 - alpha) * mu_cur + alpha * wu_hat
                rv = (1.0 - alpha) * mv_cur + alpha * wv_hat
                if np.linalg.norm(ru) <= self.norm_eps or np.linalg.norm(rv) <= self.norm_eps:
                    continue
                mu_c = ru / np.linalg.norm(ru)
                mv_c = rv / np.linalg.norm(rv)
                # Evaluate C_u + C_v when BOTH mu_c and mv_c are applied simultaneously!
                tu_sim = tu.copy()
                tv_sim = tv.copy()
                for idx_e, ec in enumerate(cu_ids):
                    if st_view.constraint(ec).other_endpoint(u) == v:
                        tu_sim[idx_e] = st_view.constraint(ec).transport_into(u, mv_c)
                for idx_e, ec in enumerate(cv_ids):
                    if st_view.constraint(ec).other_endpoint(v) == u:
                        tv_sim[idx_e] = st_view.constraint(ec).transport_into(v, mu_c)
                cu_val, _, _, _ = self.exact_b1_vertex_score_components(mu_c, hu, tu_sim, gu)
                cv_val, _, _, _ = self.exact_b1_vertex_score_components(mv_c, hv, tv_sim, gv)
                tot = cu_val + cv_val
                if best_score is None or tot < best_score:
                    best_score = tot
                    best_pair = (mu_c, mv_c, alpha)
                    best_a = alpha
            return best_pair

        flip_res = best_pair_for(flipped_state_view)
        keep_res = best_pair_for(state)
        prop_flip = (
            ProposedEvent(
                event_family="COORDINATED_JOINT",
                initiating_vertices=(u, v),
                initiating_constraints=(cid,),
                mode_updates={u: flip_res[0], v: flip_res[1]},
                transport_updates={cid: flip_upd},
                label=f"B1_JOINT_EDGE({cid},alpha={flip_res[2]})",
                metadata={"alpha": flip_res[2], "b1_event_type": "JOINT_EDGE"},
            )
            if flip_res is not None
            else None
        )
        prop_keep = (
            ProposedEvent(
                event_family="COORDINATED_MODES",
                initiating_vertices=(u, v),
                initiating_constraints=(cid,),
                mode_updates={u: keep_res[0], v: keep_res[1]},
                label=f"B1_KEEP_BASELINE({cid},alpha={keep_res[2]})",
                metadata={"alpha": keep_res[2], "b1_event_type": "JOINT_EDGE_KEEP_BASELINE"},
            )
            if keep_res is not None
            else None
        )
        return prop_flip, prop_keep


def compare_proposal_across_metrics(
    state: RelationalState,
    proposal: ProposedEvent,
    alternative_keep_proposal: ProposedEvent | None = None,
    evaluator: ProposedEventEvaluator | None = None,
    ignore_state_memory: bool = False,
) -> dict[str, Any]:
    """
    Evaluate an identical frozen proposal across all eight diagnostic families required
    by Section 14 and all five experimental acceptance policies (Section 15).
    """
    ev = evaluator if evaluator is not None else ProposedEventEvaluator()
    res = ev.evaluate(state, proposal, ignore_state_memory=ignore_state_memory)
    res_keep = (
        ev.evaluate(state, alternative_keep_proposal, ignore_state_memory=ignore_state_memory)
        if alternative_keep_proposal is not None
        else None
    )

    k_aff = res.affected_constraint_count
    mean_aff_delta = (res.net_resolved_mismatch_delta_L / k_aff) if k_aff > 0 else 0.0

    disp_init_delta = sum(
        res.neighborhoods_after[v].relational_dispersion - res.neighborhoods_before[v].relational_dispersion
        for v in res.initiating_vertices
    )
    disp_aff_delta = sum(
        res.neighborhoods_after[v].relational_dispersion - res.neighborhoods_before[v].relational_dispersion
        for v in res.affected_neighborhood_vertices
    )
    comb_disp_init_delta = sum(
        res.neighborhoods_after[v].combined_dispersion - res.neighborhoods_before[v].combined_dispersion
        for v in res.initiating_vertices
    )
    comb_disp_aff_delta = sum(
        res.neighborhoods_after[v].combined_dispersion - res.neighborhoods_before[v].combined_dispersion
        for v in res.affected_neighborhood_vertices
    )

    policies = [
        PhaseB1InitiatingRegionPolicy(),
        CompleteAffectedRegionPolicy(),
        ResolvedTotalMismatchPolicy(include_memory=(not ignore_state_memory)),
        MeanMismatchAndDispersionPolicy(use_complete_affected_region=True),
        ZeroCollateralResistancePolicy(),
    ]
    policy_decisions = {
        pol.name: pol.decide(res, alternative_keep_evaluation=res_keep).to_dict()
        for pol in policies
    }

    accepted_flags = [d["accepted"] for d in policy_decisions.values()]
    unanimous = len(set(accepted_flags)) == 1

    return {
        "label": proposal.label,
        "event_family": proposal.event_family,
        "initiating_vertices": list(res.initiating_vertices),
        "affected_neighborhood_vertices": list(res.affected_neighborhood_vertices),
        "affected_constraint_count": k_aff,
        "metrics": {
            "1_phase_b1_initiating_score_delta": res.initiating_phase_b1_score_delta,
            "2_resolved_total_mismatch_delta_L": res.net_resolved_mismatch_delta_L,
            "3_resolved_mean_mismatch_delta": mean_aff_delta,
            "4a_pure_relational_dispersion_initiating_delta": disp_init_delta,
            "4b_pure_relational_dispersion_affected_delta": disp_aff_delta,
            "4c_b1_combined_dispersion_initiating_delta": comb_disp_init_delta,
            "4d_b1_combined_dispersion_affected_delta": comb_disp_aff_delta,
            "5_initiating_pure_relational_score_delta": res.initiating_pure_rel_score_delta,
            "6a_complete_affected_b1_score_delta": res.affected_phase_b1_score_delta,
            "6b_complete_affected_pure_rel_score_delta": res.affected_pure_rel_score_delta,
            "7_explicit_memory_delta_L_mem": res.net_memory_delta_L_mem,
            "8_resolved_resistance_diagnostics": {
                "B_improvement": res.resolved_benefit_B,
                "R_resistance": res.resolved_resistance_R,
                "delta_L": res.net_resolved_mismatch_delta_L,
                "shared_vertex_sum_delta_on_V_aff": res.affected_vertex_rel_sum_delta,
            },
        },
        "policy_decisions": policy_decisions,
        "policies_unanimous": unanimous,
    }
