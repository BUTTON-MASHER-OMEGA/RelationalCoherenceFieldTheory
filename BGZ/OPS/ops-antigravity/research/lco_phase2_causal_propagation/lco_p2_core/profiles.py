"""
Exact audited admissibility profiles P1–P6 and separated atomic commitment (`lco_p2_core/profiles.py`).

Preserves the exact definitions of P1–P6 from the Phase 1 independent Codex audit
(`refinement_experiments.py` & `refinement-behavior.md`, strict tolerance `1e-10`):
  - `P1_initiating_B1`: Initiating B1 combined mean + population variance decreases.
  - `P2_complete_B1`: Complete affected-region B1 score sum decreases.
  - `P3_total_relational`: Single-counted relational total mismatch decreases (`Delta L < -tol`).
  - `P4_P1_and_B_positive`: `P1` holds AND relational `B > tol` (experimental comparator).
  - `P5_initiating_mean`: Initiating combined mean decreases (same `(k+1)` denominator as P1).
  - `P6_initiating_pure`: Initiating pure relational mean + population variance decreases (no dummy memory slot).

Also includes an optional `TotalWithMemoryComparator` (`P3_with_memory`) with corrected
memory-inclusive before/after score reporting (`affected_total_with_memory_before/after`)
to verify preflight Defect 3a.
"""

from __future__ import annotations

from dataclasses import dataclass
import sys
sys.dont_write_bytecode = True
from typing import Any

from .evaluator import ProposedEvent, ProposedEventEvaluation, ProposedEventEvaluator
from .state import MemoryRecord, RelationalState, normalize_unit_vector

DEFAULT_STRICT_TOL: float = 1e-10

AUDITED_PROFILES_P1_P6: tuple[str, ...] = (
    "P1_initiating_B1",
    "P2_complete_B1",
    "P3_total_relational",
    "P4_P1_and_B_positive",
    "P5_initiating_mean",
    "P6_initiating_pure",
)


@dataclass(frozen=True)
class AcceptanceDecision:
    profile_name: str
    accepted: bool
    reason: str
    objective_kind: str  # 'relational_only', 'memory_inclusive_combined', or 'hybrid_gate'
    scalar_before: float
    scalar_after: float
    scalar_delta: float

    def to_dict(self) -> dict[str, Any]:
        return {
            "profile_name": self.profile_name,
            "accepted": self.accepted,
            "reason": self.reason,
            "objective_kind": self.objective_kind,
            "scalar_before": self.scalar_before,
            "scalar_after": self.scalar_after,
            "scalar_delta": self.scalar_delta,
        }


class AcceptanceProfile:
    """Explicitly named local admissibility/acceptance profile."""

    def __init__(self, profile_name: str, tol: float = DEFAULT_STRICT_TOL):
        valid = set(AUDITED_PROFILES_P1_P6) | {"P3_total_with_memory"}
        if profile_name not in valid:
            raise ValueError(f"Unknown profile {profile_name!r}; expected one of {sorted(valid)}.")
        self.name = profile_name
        self.tol = float(tol)

    def decide(self, ev: ProposedEventEvaluation) -> AcceptanceDecision:
        if not ev.admissible:
            return AcceptanceDecision(
                self.name,
                False,
                f"inadmissible:{ev.inadmissibility_reason}",
                "inadmissible",
                0.0,
                0.0,
                0.0,
            )

        if self.name == "P1_initiating_B1":
            bef = ev.initiating_phase_b1_score_before
            aft = ev.initiating_phase_b1_score_after
            d = ev.initiating_phase_b1_score_delta
            acc = d < -self.tol
            return AcceptanceDecision(
                self.name, acc, "accepted_strict_P1" if acc else "rejected_no_strict_descent",
                "memory_inclusive_combined", bef, aft, d,
            )

        if self.name == "P2_complete_B1":
            bef = ev.affected_phase_b1_score_before
            aft = ev.affected_phase_b1_score_after
            d = ev.affected_phase_b1_score_delta
            acc = d < -self.tol
            return AcceptanceDecision(
                self.name, acc, "accepted_strict_P2" if acc else "rejected_no_strict_descent",
                "memory_inclusive_combined", bef, aft, d,
            )

        if self.name == "P3_total_relational":
            bef = ev.resolved_relational_before_total
            aft = ev.resolved_relational_after_total
            d = ev.net_resolved_mismatch_delta_L
            acc = d < -self.tol
            return AcceptanceDecision(
                self.name, acc, "accepted_strict_P3" if acc else "rejected_no_strict_descent",
                "relational_only", bef, aft, d,
            )

        if self.name == "P4_P1_and_B_positive":
            bef = ev.initiating_phase_b1_score_before
            aft = ev.initiating_phase_b1_score_after
            d = ev.initiating_phase_b1_score_delta
            if d >= -self.tol:
                return AcceptanceDecision(
                    self.name, False, "rejected_no_strict_descent", "hybrid_gate", bef, aft, d
                )
            if ev.resolved_benefit_B <= self.tol:
                return AcceptanceDecision(
                    self.name, False, "rejected_B_zero", "hybrid_gate", bef, aft, d
                )
            return AcceptanceDecision(
                self.name, True, "accepted_strict_P4", "hybrid_gate", bef, aft, d
            )

        if self.name == "P5_initiating_mean":
            bef = ev.initiating_combined_mean_before
            aft = ev.initiating_combined_mean_after
            d = ev.initiating_combined_mean_delta
            acc = d < -self.tol
            return AcceptanceDecision(
                self.name, acc, "accepted_strict_P5" if acc else "rejected_no_strict_descent",
                "memory_inclusive_combined", bef, aft, d,
            )

        if self.name == "P6_initiating_pure":
            bef = ev.initiating_pure_rel_score_before
            aft = ev.initiating_pure_rel_score_after
            d = ev.initiating_pure_rel_score_delta
            acc = d < -self.tol
            return AcceptanceDecision(
                self.name, acc, "accepted_strict_P6" if acc else "rejected_no_strict_descent",
                "relational_only", bef, aft, d,
            )

        # P3_total_with_memory (repaired unambiguous memory-inclusive before/after labels!)
        bef = ev.affected_total_with_memory_before
        aft = ev.affected_total_with_memory_after
        d = ev.net_total_with_memory_delta
        acc = d < -self.tol
        return AcceptanceDecision(
            self.name, acc, "accepted_strict_total_with_memory" if acc else "rejected_no_strict_descent",
            "memory_inclusive_extensive", bef, aft, d,
        )


def get_profile(profile_name: str, tol: float = DEFAULT_STRICT_TOL) -> AcceptanceProfile:
    return AcceptanceProfile(profile_name, tol=tol)


def evaluate_all_p1_p6(
    ev: ProposedEventEvaluation,
    tol: float = DEFAULT_STRICT_TOL,
) -> dict[str, AcceptanceDecision]:
    return {pname: AcceptanceProfile(pname, tol=tol).decide(ev) for pname in AUDITED_PROFILES_P1_P6}


class AtomicEventCommitter:
    """
    Separates proposal evaluation, profile acceptance decision, and atomic state commitment
    (including optional post-acceptance adaptive EMA anchor updates).
    """

    def __init__(
        self,
        evaluator: ProposedEventEvaluator,
        profile: AcceptanceProfile,
        adaptive_anchor_eta: float = 0.0,
    ):
        self.evaluator = evaluator
        self.profile = profile
        self.adaptive_anchor_eta = float(adaptive_anchor_eta)

    def evaluate_and_maybe_commit(
        self,
        state: RelationalState,
        proposal: ProposedEvent,
        ignore_state_memory: bool = False,
        force_skip_commit: bool = False,
    ) -> tuple[ProposedEventEvaluation, AcceptanceDecision, bool]:
        """
        Evaluate `proposal`, apply `profile.decide`, and commit atomically iff
        `decision.accepted and not force_skip_commit`.
        Returns `(evaluation, decision, committed_bool)`.
        """
        ev = self.evaluator.evaluate(state, proposal, ignore_state_memory=ignore_state_memory)
        dec = self.profile.decide(ev)
        if dec.accepted and not force_skip_commit:
            mem_updates = dict(proposal.memory_updates)
            if self.adaptive_anchor_eta > 0.0 and not ignore_state_memory:
                for vid in ev.write_vertices:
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
                initiating_vertices=tuple(proposal.initiating_vertices),
                initiating_constraints=tuple(proposal.initiating_constraints),
            )
            return ev, dec, True
        return ev, dec, False
