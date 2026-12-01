"""
Pluggable experimental acceptance policies & atomic execution wrapper (Sections 5.5 & 15).

Acceptance policies are strictly separated from `ProposedEventEvaluator` and consume
only `ProposedEventEvaluation` (plus optional baseline comparison evaluations such as
Phase B1's mode-only keep baseline for `JOINT_EDGE`).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
import sys
sys.dont_write_bytecode = True
from typing import Any

from .proposal_evaluator import ProposedEvent, ProposedEventEvaluation, ProposedEventEvaluator
from .state import MemoryRecord, RelationalState, normalize_unit_vector


@dataclass(frozen=True)
class AcceptanceDecision:
    """Explicit policy decision record."""

    policy_name: str
    accepted: bool
    reason: str
    deciding_scalar_before: float
    deciding_scalar_after: float
    deciding_scalar_delta: float
    baseline_comparison_scalar: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "policy_name": self.policy_name,
            "accepted": self.accepted,
            "reason": self.reason,
            "deciding_scalar_before": self.deciding_scalar_before,
            "deciding_scalar_after": self.deciding_scalar_after,
            "deciding_scalar_delta": self.deciding_scalar_delta,
            "baseline_comparison_scalar": self.baseline_comparison_scalar,
        }


class AcceptancePolicy(ABC):
    """Abstract interface for experimental LCO acceptance policies."""

    @property
    @abstractmethod
    def name(self) -> str:
        pass

    @abstractmethod
    def decide(
        self,
        evaluation: ProposedEventEvaluation,
        alternative_keep_evaluation: ProposedEventEvaluation | None = None,
    ) -> AcceptanceDecision:
        pass


class PhaseB1InitiatingRegionPolicy(AcceptancePolicy):
    """
    Policy 1 — Original Phase B1 initiating-region strict descent:
      - Evaluates `initiating_phase_b1_score_delta < -descent_eps` (using C_v = ell_bar_comb + disp_comb
        summed ONLY over `initiating_vertices`).
      - When `alternative_keep_evaluation` is supplied (as in `JOINT_EDGE`), also requires
        strict improvement over `alternative_keep_evaluation.initiating_phase_b1_score_after`.
    """

    def __init__(self, descent_eps: float = 1e-9):
        self.descent_eps = float(descent_eps)

    @property
    def name(self) -> str:
        return "phase_b1_initiating_region"

    def decide(
        self,
        evaluation: ProposedEventEvaluation,
        alternative_keep_evaluation: ProposedEventEvaluation | None = None,
    ) -> AcceptanceDecision:
        if not evaluation.admissible:
            return AcceptanceDecision(
                self.name, False, f"inadmissible:{evaluation.inadmissibility_reason}", 0.0, 0.0, 0.0
            )
        bef = evaluation.initiating_phase_b1_score_before
        aft = evaluation.initiating_phase_b1_score_after
        delta = evaluation.initiating_phase_b1_score_delta
        if delta >= -self.descent_eps:
            return AcceptanceDecision(
                self.name, False, "rejected_insufficient_initiating_descent", bef, aft, delta
            )
        if alternative_keep_evaluation is not None and alternative_keep_evaluation.admissible:
            keep_aft = alternative_keep_evaluation.initiating_phase_b1_score_after
            if aft >= keep_aft - self.descent_eps:
                return AcceptanceDecision(
                    self.name,
                    False,
                    "rejected_dominated_by_mode_only_keep",
                    bef,
                    aft,
                    delta,
                    baseline_comparison_scalar=keep_aft,
                )
            return AcceptanceDecision(
                self.name,
                True,
                "accepted_strict_initiating_descent_and_beats_keep",
                bef,
                aft,
                delta,
                baseline_comparison_scalar=keep_aft,
            )
        return AcceptanceDecision(self.name, True, "accepted_strict_initiating_descent", bef, aft, delta)


class CompleteAffectedRegionPolicy(AcceptancePolicy):
    """
    Policy 2 — Complete affected neighborhood-score region strict descent:
      - Evaluates sum_{w in V_aff} Delta C_w < -descent_eps across ALL vertices whose
        neighborhood scores are affected (including 1-hop neighbors of modified modes!).
    """

    def __init__(self, descent_eps: float = 1e-9):
        self.descent_eps = float(descent_eps)

    @property
    def name(self) -> str:
        return "complete_affected_region"

    def decide(
        self,
        evaluation: ProposedEventEvaluation,
        alternative_keep_evaluation: ProposedEventEvaluation | None = None,
    ) -> AcceptanceDecision:
        if not evaluation.admissible:
            return AcceptanceDecision(
                self.name, False, f"inadmissible:{evaluation.inadmissibility_reason}", 0.0, 0.0, 0.0
            )
        bef = evaluation.affected_phase_b1_score_before
        aft = evaluation.affected_phase_b1_score_after
        delta = evaluation.affected_phase_b1_score_delta
        if delta >= -self.descent_eps:
            return AcceptanceDecision(
                self.name, False, "rejected_insufficient_affected_region_descent", bef, aft, delta
            )
        if alternative_keep_evaluation is not None and alternative_keep_evaluation.admissible:
            keep_aft = alternative_keep_evaluation.affected_phase_b1_score_after
            if aft >= keep_aft - self.descent_eps:
                return AcceptanceDecision(
                    self.name,
                    False,
                    "rejected_dominated_by_mode_only_keep_on_affected_region",
                    bef,
                    aft,
                    delta,
                    baseline_comparison_scalar=keep_aft,
                )
            return AcceptanceDecision(
                self.name, True, "accepted_strict_affected_region_descent", bef, aft, delta, keep_aft
            )
        return AcceptanceDecision(self.name, True, "accepted_strict_affected_region_descent", bef, aft, delta)


class ResolvedTotalMismatchPolicy(AcceptancePolicy):
    """
    Policy 3 — Resolved single-counted total mismatch descent:
      - Evaluates extensive single-counted Delta L = R - B (plus Delta L_mem if `include_memory=True`).
      - Preserves full constraint-count scaling without 1/(k+1) averaging dilution.
    """

    def __init__(self, include_memory: bool = True, descent_eps: float = 1e-9):
        self.include_memory = bool(include_memory)
        self.descent_eps = float(descent_eps)

    @property
    def name(self) -> str:
        return "resolved_total_mismatch_with_mem" if self.include_memory else "resolved_total_mismatch_pure_rel"

    def decide(
        self,
        evaluation: ProposedEventEvaluation,
        alternative_keep_evaluation: ProposedEventEvaluation | None = None,
    ) -> AcceptanceDecision:
        if not evaluation.admissible:
            return AcceptanceDecision(
                self.name, False, f"inadmissible:{evaluation.inadmissibility_reason}", 0.0, 0.0, 0.0
            )
        bef = evaluation.resolved_before_total
        delta = (
            evaluation.net_total_with_memory_delta
            if self.include_memory
            else evaluation.net_resolved_mismatch_delta_L
        )
        aft = bef + delta
        if delta >= -self.descent_eps:
            return AcceptanceDecision(
                self.name, False, "rejected_non_decreasing_resolved_mismatch", bef, aft, delta
            )
        if alternative_keep_evaluation is not None and alternative_keep_evaluation.admissible:
            keep_delta = (
                alternative_keep_evaluation.net_total_with_memory_delta
                if self.include_memory
                else alternative_keep_evaluation.net_resolved_mismatch_delta_L
            )
            if delta >= keep_delta - self.descent_eps:
                return AcceptanceDecision(
                    self.name,
                    False,
                    "rejected_dominated_by_mode_only_keep_total_mismatch",
                    bef,
                    aft,
                    delta,
                    baseline_comparison_scalar=bef + keep_delta,
                )
        return AcceptanceDecision(self.name, True, "accepted_resolved_total_mismatch_descent", bef, aft, delta)


class MeanMismatchAndDispersionPolicy(AcceptancePolicy):
    """
    Policy 4 — Pure relational mean-mismatch + dispersion descent across affected region
    (removing the dummy (k+1)-th memory-slot dilution when explicit memory is absent).
    """

    def __init__(self, use_complete_affected_region: bool = True, descent_eps: float = 1e-9):
        self.use_complete_affected_region = bool(use_complete_affected_region)
        self.descent_eps = float(descent_eps)

    @property
    def name(self) -> str:
        scope = "affected" if self.use_complete_affected_region else "initiating"
        return f"pure_mean_plus_dispersion_{scope}"

    def decide(
        self,
        evaluation: ProposedEventEvaluation,
        alternative_keep_evaluation: ProposedEventEvaluation | None = None,
    ) -> AcceptanceDecision:
        if not evaluation.admissible:
            return AcceptanceDecision(
                self.name, False, f"inadmissible:{evaluation.inadmissibility_reason}", 0.0, 0.0, 0.0
            )
        if self.use_complete_affected_region:
            bef = evaluation.affected_pure_rel_score_before
            aft = evaluation.affected_pure_rel_score_after
            delta = evaluation.affected_pure_rel_score_delta
        else:
            bef = evaluation.initiating_pure_rel_score_before
            aft = evaluation.initiating_pure_rel_score_after
            delta = evaluation.initiating_pure_rel_score_delta

        if delta >= -self.descent_eps:
            return AcceptanceDecision(
                self.name, False, "rejected_insufficient_pure_mean_disp_descent", bef, aft, delta
            )
        if alternative_keep_evaluation is not None and alternative_keep_evaluation.admissible:
            keep_aft = (
                alternative_keep_evaluation.affected_pure_rel_score_after
                if self.use_complete_affected_region
                else alternative_keep_evaluation.initiating_pure_rel_score_after
            )
            if aft >= keep_aft - self.descent_eps:
                return AcceptanceDecision(
                    self.name,
                    False,
                    "rejected_dominated_by_mode_only_keep_pure_score",
                    bef,
                    aft,
                    delta,
                    baseline_comparison_scalar=keep_aft,
                )
        return AcceptanceDecision(self.name, True, "accepted_pure_mean_disp_descent", bef, aft, delta)


class ZeroCollateralResistancePolicy(AcceptancePolicy):
    """
    Policy 5 — Strict Pareto / Bounded-Collateral Resistance Policy (motivated by Section 6):
      Accepts iff net resolved mismatch improves (`Delta L < -descent_eps`) AND newly
      introduced/increased mismatch `R` does not exceed `max_resistance_R` (default `0.0`,
      accepting only proposals that resolve incompatibility without worsening any established relation).
    """

    def __init__(self, max_resistance_R: float = 1e-11, descent_eps: float = 1e-9):
        self.max_resistance_R = float(max_resistance_R)
        self.descent_eps = float(descent_eps)

    @property
    def name(self) -> str:
        return f"bounded_collateral_resistance_R_le_{self.max_resistance_R:g}"

    def decide(
        self,
        evaluation: ProposedEventEvaluation,
        alternative_keep_evaluation: ProposedEventEvaluation | None = None,
    ) -> AcceptanceDecision:
        if not evaluation.admissible:
            return AcceptanceDecision(
                self.name, False, f"inadmissible:{evaluation.inadmissibility_reason}", 0.0, 0.0, 0.0
            )
        bef = evaluation.resolved_before_total
        aft = evaluation.resolved_after_total
        delta = evaluation.net_resolved_mismatch_delta_L
        if evaluation.resolved_resistance_R > self.max_resistance_R:
            return AcceptanceDecision(
                self.name,
                False,
                "rejected_collateral_resistance_exceeds_bound",
                bef,
                aft,
                delta,
                baseline_comparison_scalar=evaluation.resolved_resistance_R,
            )
        if delta >= -self.descent_eps:
            return AcceptanceDecision(
                self.name, False, "rejected_insufficient_resolved_descent", bef, aft, delta
            )
        return AcceptanceDecision(
            self.name,
            True,
            "accepted_pareto_resolved_descent",
            bef,
            aft,
            delta,
            baseline_comparison_scalar=evaluation.resolved_resistance_R,
        )


class AtomicProposalExecutor:
    """
    Separates frozen evaluation, acceptance policy decision, and atomic commit / rollback.
    Supports optional adaptive anchor EMA updates upon accepted mode changes.
    """

    def __init__(
        self,
        evaluator: ProposedEventEvaluator,
        policy: AcceptancePolicy,
        adaptive_anchor_eta: float = 0.0,
    ):
        self.evaluator = evaluator
        self.policy = policy
        self.adaptive_anchor_eta = float(adaptive_anchor_eta)

    def step(
        self,
        state: RelationalState,
        proposal: ProposedEvent,
        alternative_keep_proposal: ProposedEvent | None = None,
        ignore_state_memory: bool = False,
    ) -> tuple[ProposedEventEvaluation, AcceptanceDecision]:
        ev_main = self.evaluator.evaluate(state, proposal, ignore_state_memory=ignore_state_memory)
        ev_keep = (
            self.evaluator.evaluate(state, alternative_keep_proposal, ignore_state_memory=ignore_state_memory)
            if alternative_keep_proposal is not None
            else None
        )
        decision = self.policy.decide(ev_main, alternative_keep_evaluation=ev_keep)
        if decision.accepted:
            mem_updates = dict(proposal.memory_updates)
            if self.adaptive_anchor_eta > 0.0 and not ignore_state_memory:
                for vid in ev_main.write_vertices:
                    old_rec = state.memory_record(vid)
                    if old_rec is not None and vid not in mem_updates:
                        m_new = normalize_unit_vector(proposal.mode_updates[vid], norm_eps=state.norm_eps)
                        blended = (1.0 - self.adaptive_anchor_eta) * old_rec.anchor + self.adaptive_anchor_eta * m_new
                        try:
                            h_new = normalize_unit_vector(blended, norm_eps=state.norm_eps)
                        except ValueError:
                            h_new = m_new
                        mem_updates[vid] = MemoryRecord(
                            anchor=h_new,
                            gamma=old_rec.gamma,
                            provenance="adaptive_ema",
                            strict_upstream_bounds=state.strict_upstream_gamma_bounds,
                            norm_eps=state.norm_eps,
                        )
            state.apply_in_place_atomic(
                mode_updates=proposal.mode_updates,
                transport_updates=proposal.transport_updates,
                memory_updates=mem_updates,
            )
        return ev_main, decision
