"""
Non-collapsed neighborhood coherence evaluator (Section 5.3).

Preserves the distinction between:
  1. Quality of local coherence (intensive means, population dispersion, resultant concentration).
  2. Total burden of disturbing established coherence (extensive total mismatch, constraint count,
     resultant norm ||r_v||).
  3. Purely relational statistics (k terms) vs. upstream `lco-core.md` / Phase B1 combined
     statistics (k + 1 terms including ell_mem).
"""

from __future__ import annotations

from dataclasses import dataclass
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .mismatch import DotProductMismatch, MismatchPrimitive, evaluate_memory_mismatch
from .state import ConstraintId, MemoryRecord, RelationalState, VertexId


@dataclass(frozen=True)
class NeighborhoodEvaluation:
    """Complete, non-collapsed coherence diagnostics for a resolved vertex neighborhood."""

    vertex: VertexId
    constraint_ids: tuple[ConstraintId, ...]
    neighbors: tuple[VertexId, ...]
    individual_mismatches: dict[ConstraintId, float]

    # Extensive relational quantities
    constraint_count: int
    has_resolved_relations: bool
    total_relational_mismatch: float
    transported_resultant: np.ndarray
    resultant_norm: float
    analytical_resultant_mismatch: float  # k - <m_v, r_v>

    # Intensive pure-relational quality quantities (over k relations)
    mean_relational_mismatch: float
    relational_dispersion: float
    relational_concentration: float       # ||r_v|| / k in [0, 1] when k >= 1 else 0.0
    pure_relational_score: float          # mean_relational_mismatch + relational_dispersion

    # Explicit memory quantities
    has_explicit_memory: bool
    gamma: float
    raw_anchor_mismatch: float
    memory_mismatch: float                # gamma * (1 - <H_v, m_v>)
    total_mismatch_with_memory: float     # total_relational_mismatch + memory_mismatch

    # Upstream `lco-core.md` / Phase B1 combined (k + 1)-term quantities
    combined_term_count: int
    combined_mean_mismatch: float
    combined_dispersion: float
    phase_b1_lco_score: float             # combined_mean_mismatch + combined_dispersion

    def to_dict(self) -> dict[str, Any]:
        return {
            "vertex": self.vertex,
            "constraint_ids": list(self.constraint_ids),
            "neighbors": list(self.neighbors),
            "individual_mismatches": {str(k): v for k, v in self.individual_mismatches.items()},
            "constraint_count": self.constraint_count,
            "has_resolved_relations": self.has_resolved_relations,
            "total_relational_mismatch": self.total_relational_mismatch,
            "transported_resultant": self.transported_resultant.tolist(),
            "resultant_norm": self.resultant_norm,
            "analytical_resultant_mismatch": self.analytical_resultant_mismatch,
            "mean_relational_mismatch": self.mean_relational_mismatch,
            "relational_dispersion": self.relational_dispersion,
            "relational_concentration": self.relational_concentration,
            "pure_relational_score": self.pure_relational_score,
            "has_explicit_memory": self.has_explicit_memory,
            "gamma": self.gamma,
            "raw_anchor_mismatch": self.raw_anchor_mismatch,
            "memory_mismatch": self.memory_mismatch,
            "total_mismatch_with_memory": self.total_mismatch_with_memory,
            "combined_term_count": self.combined_term_count,
            "combined_mean_mismatch": self.combined_mean_mismatch,
            "combined_dispersion": self.combined_dispersion,
            "phase_b1_lco_score": self.phase_b1_lco_score,
        }


class NeighborhoodEvaluator:
    """Evaluates a vertex neighborhood without mutating state or collapsing statistics."""

    def __init__(self, mismatch_primitive: MismatchPrimitive | None = None):
        self.mismatch_primitive: MismatchPrimitive = (
            mismatch_primitive if mismatch_primitive is not None else DotProductMismatch()
        )

    def evaluate_vertex(
        self,
        state: RelationalState,
        vid: VertexId,
        mode_override: np.ndarray | None = None,
        neighbor_mode_overrides: dict[VertexId, np.ndarray] | None = None,
        transport_overrides: dict[ConstraintId, Any] | None = None,
        memory_override: MemoryRecord | None = None,
        ignore_state_memory: bool = False,
    ) -> NeighborhoodEvaluation:
        """
        Evaluate neighborhood of `vid` on `state` (or under frozen hypothetical overrides
        without mutating `state`).
        """
        m_v = state.mode(vid) if mode_override is None else mode_override
        cids = state.incident_constraint_ids(vid)
        k = len(cids)
        nbrs: list[VertexId] = []
        indiv: dict[ConstraintId, float] = {}
        ell_list = np.empty(k, dtype=np.float64)
        r_vec = np.zeros(state.mode_dim, dtype=np.float64)

        for idx, cid in enumerate(cids):
            c = (
                transport_overrides[cid]
                if (transport_overrides is not None and cid in transport_overrides)
                else state.constraint(cid)
            )
            u = c.other_endpoint(vid)
            nbrs.append(u)
            m_u = (
                neighbor_mode_overrides[u]
                if (neighbor_mode_overrides is not None and u in neighbor_mode_overrides)
                else state.mode(u)
            )
            r_vu = c.transport_into(vid, m_u)
            r_vec += r_vu
            ell = self.mismatch_primitive.directional_mismatch(m_v, r_vu)
            indiv[cid] = ell
            ell_list[idx] = ell

        r_vec_ro = r_vec.copy()
        r_vec_ro.flags.writeable = False
        r_norm = float(np.linalg.norm(r_vec_ro))
        total_rel = float(np.sum(ell_list)) if k > 0 else 0.0
        analytic_rel = float(k - np.dot(m_v, r_vec_ro))

        if k > 0:
            mean_rel = total_rel / k
            diff_rel = ell_list - mean_rel
            disp_rel = float(np.mean(diff_rel * diff_rel))
            conc_rel = r_norm / k
        else:
            mean_rel = 0.0
            disp_rel = 0.0
            conc_rel = 0.0

        pure_rel_score = mean_rel + disp_rel

        if ignore_state_memory:
            mem_rec = None
        elif memory_override is not None:
            mem_rec = memory_override
        else:
            mem_rec = state.memory_record(vid)

        has_mem = mem_rec is not None
        gamma = float(mem_rec.gamma) if mem_rec is not None else 0.0
        ell_mem, raw_mem = evaluate_memory_mismatch(m_v, mem_rec, self.mismatch_primitive)

        # Upstream `lco-core.md` §3–§4 appends ell_mem as the (k + 1)-th mismatch term
        comb_terms = np.empty(k + 1, dtype=np.float64)
        if k > 0:
            comb_terms[:k] = ell_list
        comb_terms[k] = ell_mem
        comb_mean = float(np.mean(comb_terms))
        diff_comb = comb_terms - comb_mean
        comb_disp = float(np.mean(diff_comb * diff_comb))
        b1_score = comb_mean + comb_disp

        return NeighborhoodEvaluation(
            vertex=vid,
            constraint_ids=cids,
            neighbors=tuple(nbrs),
            individual_mismatches=indiv,
            constraint_count=k,
            has_resolved_relations=(k > 0),
            total_relational_mismatch=total_rel,
            transported_resultant=r_vec_ro,
            resultant_norm=r_norm,
            analytical_resultant_mismatch=analytic_rel,
            mean_relational_mismatch=mean_rel,
            relational_dispersion=disp_rel,
            relational_concentration=conc_rel,
            pure_relational_score=pure_rel_score,
            has_explicit_memory=has_mem,
            gamma=gamma,
            raw_anchor_mismatch=raw_mem,
            memory_mismatch=ell_mem,
            total_mismatch_with_memory=total_rel + ell_mem,
            combined_term_count=k + 1,
            combined_mean_mismatch=comb_mean,
            combined_dispersion=comb_disp,
            phase_b1_lco_score=b1_score,
        )
