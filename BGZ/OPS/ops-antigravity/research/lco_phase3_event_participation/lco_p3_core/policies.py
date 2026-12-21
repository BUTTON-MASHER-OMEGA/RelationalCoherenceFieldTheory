"""
Audited Reference Acceptance Policies (`P1–P6`) and Explicit Event-Participation
Research Policies (`R1–R6`, `R2s`) for LCO Phase 3 (`lco_p3_core/policies.py`).

Separates:
  1. WHICH local vertex evaluations participate (`initiating`, `natural_written`,
     `declared_participants`, `complete_affected`, `score_changed`),
  2. HOW participating evaluations are combined (`sum_strict_descent`,
     `pareto_veto_nonincrease_plus_strict`, `strict_unanimous_descent`),
  3. WHICH local score primitive is evaluated (`phase_b1_combined`, `combined_mean`,
     `pure_relational`, `single_counted_relational`).
"""

from __future__ import annotations

from dataclasses import dataclass
import sys
sys.dont_write_bytecode = True
from typing import Any

from .evaluator import ProposedEvent, ProposedEventEvaluation, ProposedEventEvaluator
from .state import MemoryRecord, RelationalState, VertexId, normalize_unit_vector

DEFAULT_STRICT_TOL: float = 1e-10

AUDITED_POLICIES_P1_P6: tuple[str, ...] = (
    "P1_initiating_B1",
    "P2_complete_B1",
    "P3_total_relational",
    "P4_P1_and_B_positive",
    "P5_initiating_mean",
    "P6_initiating_pure",
)

RESEARCH_POLICIES_R1_R6: tuple[str, ...] = (
    "R1_natural_written_sum_B1",
    "R2_natural_written_veto_B1",
    "R2s_natural_strict_unanimous_B1",
    "R3_declared_participant_sum_B1",
    "R4_declared_participant_veto_B1",
    "R5_complete_affected_veto_B1",
    "R6_score_changed_sum_B1",
)

ALL_PHASE3_POLICIES: tuple[str, ...] = (
    *AUDITED_POLICIES_P1_P6,
    "P3_total_with_memory",
    *RESEARCH_POLICIES_R1_R6,
)

POLICY_SPECIFICATIONS: dict[str, dict[str, Any]] = {
    "P1_initiating_B1": {
        "category": "audited_reference",
        "binding_scope": "initiating_vertices",
        "combination_rule": "sum_strict_descent",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\sum_{v \in V_{\mathrm{init}}} \Delta C_{\mathrm{B1}}(v) < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "initiating_vertices (defaults to natural_participants)",
        "upstream_compatibility": "Compatible experimental policy; initiating scope not uniquely mandated upstream.",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "P2_complete_B1": {
        "category": "audited_reference",
        "binding_scope": "affected_neighborhood_vertices",
        "combination_rule": "sum_strict_descent",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\sum_{v \in V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}}(v) < -\tau",
        "read_radius_beyond_writes": 2,
        "requires_caller_metadata": "none (auto-derived from affected constraints)",
        "upstream_compatibility": "Compatible bounded local policy; reads 2 hops from written modes to score neighbors' dispersions.",
        "reads_beyond_declared_event_neighborhood": True,
    },
    "P3_total_relational": {
        "category": "audited_reference",
        "binding_scope": "affected_constraints",
        "combination_rule": "single_counted_edge_sum_descent",
        "score_primitive": "pure_relational_edge_mismatch",
        "predicate_latex": r"\Delta L = R - B < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "none",
        "upstream_compatibility": "Compatible explicit pure-relational comparator (omits memory and dispersion).",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "P3_total_with_memory": {
        "category": "audited_reference_extension",
        "binding_scope": "affected_constraints_and_vertices",
        "combination_rule": "single_counted_edge_plus_memory_descent",
        "score_primitive": "relational_plus_memory_mismatch",
        "predicate_latex": r"\Delta L + \Delta L_{\mathrm{mem}} < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "none",
        "upstream_compatibility": "Compatible explicit local mismatch-plus-memory comparator (omits dispersion).",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "P4_P1_and_B_positive": {
        "category": "audited_reference",
        "binding_scope": "initiating_vertices_plus_affected_constraints",
        "combination_rule": "sum_strict_descent_and_positive_benefit_gate",
        "score_primitive": "phase_b1_combined_plus_B_gate",
        "predicate_latex": r"\left(\sum_{v \in V_{\mathrm{init}}} \Delta C_{\mathrm{B1}}(v) < -\tau\right) \land (B > \tau)",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "initiating_vertices",
        "upstream_compatibility": "Compatible declared local gate; excludes B=0 benefit-free pathways by policy choice.",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "P5_initiating_mean": {
        "category": "audited_reference",
        "binding_scope": "initiating_vertices",
        "combination_rule": "sum_strict_descent",
        "score_primitive": "combined_mean_only",
        "predicate_latex": r"\sum_{v \in V_{\mathrm{init}}} \Delta \bar{\ell}_{\mathrm{comb}}(v) < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "initiating_vertices",
        "upstream_compatibility": "Compatible alternative local score (mean-only without variance).",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "P6_initiating_pure": {
        "category": "audited_reference",
        "binding_scope": "initiating_vertices",
        "combination_rule": "sum_strict_descent",
        "score_primitive": "pure_relational_mean_plus_variance",
        "predicate_latex": r"\sum_{v \in V_{\mathrm{init}}} \Delta C_{\mathrm{pure}}(v) < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "initiating_vertices",
        "upstream_compatibility": "Compatible pure-relational comparator (omits memory slot entirely).",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "R1_natural_written_sum_B1": {
        "category": "phase3_research",
        "binding_scope": "natural_participants",
        "combination_rule": "sum_strict_descent",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\sum_{v \in V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}}(v) < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "none (derived strictly from V_write U endpoints(E_write))",
        "upstream_compatibility": "Compatible; closes caller-metadata omission loophole on transport/joint writes.",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "R2_natural_written_veto_B1": {
        "category": "phase3_research",
        "binding_scope": "natural_participants",
        "combination_rule": "pareto_veto_nonincrease_plus_strict",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\left(\max_{v \in V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}}(v) \le \tau\right) \land \left(\min_{v \in V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}}(v) < -\tau\right)",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "none (derived strictly from V_write U endpoints(E_write))",
        "upstream_compatibility": "Compatible; prevents one written/endpoint participant's gain from masking another's loss.",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "R2s_natural_strict_unanimous_B1": {
        "category": "phase3_research",
        "binding_scope": "natural_participants",
        "combination_rule": "strict_unanimous_descent",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\max_{v \in V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}}(v) < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "none (derived strictly from V_write U endpoints(E_write))",
        "upstream_compatibility": "Compatible; requires every natural participant to strictly improve.",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "R3_declared_participant_sum_B1": {
        "category": "phase3_research",
        "binding_scope": "declared_participants",
        "combination_rule": "sum_strict_descent",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\sum_{v \in V_{\mathrm{part}}} \Delta C_{\mathrm{B1}}(v) < -\tau",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "declared_participants",
        "upstream_compatibility": "Compatible ONLY if declared_participants >= natural_participants is enforced; otherwise vulnerable to participant manipulation.",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "R4_declared_participant_veto_B1": {
        "category": "phase3_research",
        "binding_scope": "declared_participants",
        "combination_rule": "pareto_veto_nonincrease_plus_strict",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\left(\max_{v \in V_{\mathrm{part}}} \Delta C_{\mathrm{B1}}(v) \le \tau\right) \land \left(\min_{v \in V_{\mathrm{part}}} \Delta C_{\mathrm{B1}}(v) < -\tau\right)",
        "read_radius_beyond_writes": 1,
        "requires_caller_metadata": "declared_participants",
        "upstream_compatibility": "Compatible bilateral/multilateral consent rule over declared event participants.",
        "reads_beyond_declared_event_neighborhood": False,
    },
    "R5_complete_affected_veto_B1": {
        "category": "phase3_research",
        "binding_scope": "affected_neighborhood_vertices",
        "combination_rule": "pareto_veto_nonincrease_plus_strict",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\left(\max_{v \in V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}}(v) \le \tau\right) \land \left(\min_{v \in V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}}(v) < -\tau\right)",
        "read_radius_beyond_writes": 2,
        "requires_caller_metadata": "none",
        "upstream_compatibility": "Compatible bounded local Pareto rule; requires 2-hop read neighborhood and blocks all mismatch externalization onto passive neighbors.",
        "reads_beyond_declared_event_neighborhood": True,
    },
    "R6_score_changed_sum_B1": {
        "category": "phase3_research",
        "binding_scope": "score_changed_vertices",
        "combination_rule": "sum_strict_descent",
        "score_primitive": "phase_b1_combined_mean_plus_variance",
        "predicate_latex": r"\sum_{v \in V_{\Delta C}} \Delta C_{\mathrm{B1}}(v) < -\tau",
        "read_radius_beyond_writes": 2,
        "requires_caller_metadata": "none",
        "upstream_compatibility": "Algebraically equal to P2_complete_B1 for sums; isolates bystander-invariance of sums vs veto rules.",
        "reads_beyond_declared_event_neighborhood": True,
    },
}


@dataclass(frozen=True)
class AcceptanceDecision:
    policy_name: str
    accepted: bool
    reason: str
    binding_vertices: tuple[VertexId, ...]
    binding_vertex_deltas: dict[VertexId, float]
    scalar_before: float
    scalar_after: float
    scalar_delta: float
    benefit_B: float
    generated_R: float
    net_delta_L: float


class AcceptancePolicy:
    def __init__(self, name: str, tol: float = DEFAULT_STRICT_TOL):
        if name not in POLICY_SPECIFICATIONS:
            raise ValueError(f"Unknown policy {name!r}; supported: {list(POLICY_SPECIFICATIONS)}")
        self.name = name
        self.tol = float(tol)
        self.spec = POLICY_SPECIFICATIONS[name]

    def _sum_b1(self, ev: ProposedEventEvaluation, verts: tuple[VertexId, ...]) -> AcceptanceDecision:
        if not verts:
            return AcceptanceDecision(
                self.name, False, "empty_binding_vertex_set", (), {}, 0.0, 0.0, 0.0,
                ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
            )
        bef = sum(ev.vertex_score_deltas[v].b1_score_before for v in verts)
        aft = sum(ev.vertex_score_deltas[v].b1_score_after for v in verts)
        dlt = aft - bef
        vmap = {v: ev.vertex_score_deltas[v].b1_score_delta for v in verts}
        ok = dlt < -self.tol
        return AcceptanceDecision(
            self.name, ok, "accepted" if ok else "sum_not_strictly_decreased",
            verts, vmap, bef, aft, dlt,
            ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
        )

    def _pareto_veto_b1(
        self, ev: ProposedEventEvaluation, verts: tuple[VertexId, ...], strict_all: bool = False
    ) -> AcceptanceDecision:
        if not verts:
            return AcceptanceDecision(
                self.name, False, "empty_binding_vertex_set", (), {}, 0.0, 0.0, 0.0,
                ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
            )
        bef = sum(ev.vertex_score_deltas[v].b1_score_before for v in verts)
        aft = sum(ev.vertex_score_deltas[v].b1_score_after for v in verts)
        vmap = {v: ev.vertex_score_deltas[v].b1_score_delta for v in verts}
        max_d = max(vmap.values())
        min_d = min(vmap.values())
        if strict_all:
            ok = max_d < -self.tol
            reason = "accepted" if ok else "participant_not_strictly_improved"
            rep_delta = max_d
        else:
            no_worsen = max_d <= self.tol
            strict_imp = min_d < -self.tol
            ok = no_worsen and strict_imp
            reason = "accepted" if ok else ("participant_veto_worsened" if not no_worsen else "no_strict_improvement")
            rep_delta = max_d if not no_worsen else min_d
        return AcceptanceDecision(
            self.name, ok, reason, verts, vmap, bef, aft, rep_delta,
            ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
        )

    def decide(self, ev: ProposedEventEvaluation) -> AcceptanceDecision:
        if not ev.admissible:
            return AcceptanceDecision(
                self.name, False, f"inadmissible:{ev.inadmissibility_reason}", (), {},
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            )

        if self.name == "P1_initiating_B1":
            return self._sum_b1(ev, ev.initiating_vertices)

        if self.name == "P2_complete_B1":
            return self._sum_b1(ev, ev.affected_neighborhood_vertices)

        if self.name == "P3_total_relational":
            bef = ev.resolved_relational_before_total
            aft = ev.resolved_relational_after_total
            dlt = ev.net_resolved_mismatch_delta_L
            ok = dlt < -self.tol
            return AcceptanceDecision(
                self.name, ok, "accepted" if ok else "relational_L_not_strictly_decreased",
                (), {}, bef, aft, dlt, ev.resolved_benefit_B, ev.resolved_generated_R, dlt,
            )

        if self.name == "P3_total_with_memory":
            bef = ev.affected_total_with_memory_before
            aft = ev.affected_total_with_memory_after
            dlt = ev.net_total_with_memory_delta
            ok = dlt < -self.tol
            return AcceptanceDecision(
                self.name, ok, "accepted" if ok else "total_with_memory_not_strictly_decreased",
                ev.affected_neighborhood_vertices,
                {v: ev.vertex_score_deltas[v].memory_delta for v in ev.affected_neighborhood_vertices},
                bef, aft, dlt, ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
            )

        if self.name == "P4_P1_and_B_positive":
            base = self._sum_b1(ev, ev.initiating_vertices)
            has_b = ev.resolved_benefit_B > self.tol
            ok = base.accepted and has_b
            rsn = "accepted" if ok else ("zero_resolved_benefit_B" if base.accepted else base.reason)
            return AcceptanceDecision(
                self.name, ok, rsn, base.binding_vertices, base.binding_vertex_deltas,
                base.scalar_before, base.scalar_after, base.scalar_delta,
                ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
            )

        if self.name == "P5_initiating_mean":
            verts = ev.initiating_vertices
            if not verts:
                return AcceptanceDecision(self.name, False, "empty_binding_vertex_set", (), {}, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            bef = sum(ev.vertex_score_deltas[v].comb_mean_before for v in verts)
            aft = sum(ev.vertex_score_deltas[v].comb_mean_after for v in verts)
            dlt = aft - bef
            vmap = {v: ev.vertex_score_deltas[v].comb_mean_delta for v in verts}
            ok = dlt < -self.tol
            return AcceptanceDecision(
                self.name, ok, "accepted" if ok else "mean_not_strictly_decreased",
                verts, vmap, bef, aft, dlt,
                ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
            )

        if self.name == "P6_initiating_pure":
            verts = ev.initiating_vertices
            if not verts:
                return AcceptanceDecision(self.name, False, "empty_binding_vertex_set", (), {}, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            bef = sum(ev.vertex_score_deltas[v].pure_rel_score_before for v in verts)
            aft = sum(ev.vertex_score_deltas[v].pure_rel_score_after for v in verts)
            dlt = aft - bef
            vmap = {v: ev.vertex_score_deltas[v].pure_rel_score_delta for v in verts}
            ok = dlt < -self.tol
            return AcceptanceDecision(
                self.name, ok, "accepted" if ok else "pure_score_not_strictly_decreased",
                verts, vmap, bef, aft, dlt,
                ev.resolved_benefit_B, ev.resolved_generated_R, ev.net_resolved_mismatch_delta_L,
            )

        if self.name == "R1_natural_written_sum_B1":
            return self._sum_b1(ev, ev.natural_participants)

        if self.name == "R2_natural_written_veto_B1":
            return self._pareto_veto_b1(ev, ev.natural_participants, strict_all=False)

        if self.name == "R2s_natural_strict_unanimous_B1":
            return self._pareto_veto_b1(ev, ev.natural_participants, strict_all=True)

        if self.name == "R3_declared_participant_sum_B1":
            return self._sum_b1(ev, ev.declared_participants)

        if self.name == "R4_declared_participant_veto_B1":
            return self._pareto_veto_b1(ev, ev.declared_participants, strict_all=False)

        if self.name == "R5_complete_affected_veto_B1":
            return self._pareto_veto_b1(ev, ev.affected_neighborhood_vertices, strict_all=False)

        if self.name == "R6_score_changed_sum_B1":
            return self._sum_b1(ev, ev.score_changed_vertices)

        raise AssertionError(f"Unhandled policy: {self.name}")


def evaluate_all_policies(
    ev: ProposedEventEvaluation,
    policy_names: tuple[str, ...] = ALL_PHASE3_POLICIES,
    tol: float = DEFAULT_STRICT_TOL,
) -> dict[str, AcceptanceDecision]:
    return {pname: AcceptancePolicy(pname, tol=tol).decide(ev) for pname in policy_names}


class AtomicEventCommitter:
    """Separates proposal evaluation and policy decision from atomic state commit."""

    def __init__(
        self,
        evaluator: ProposedEventEvaluator,
        policy: AcceptancePolicy,
        adaptive_anchor_eta: float = 0.0,
    ):
        self.evaluator = evaluator
        self.policy = policy
        self.adaptive_anchor_eta = float(adaptive_anchor_eta)

    def evaluate_and_maybe_commit(
        self,
        state: RelationalState,
        proposal: ProposedEvent,
        ignore_state_memory: bool = False,
        force_skip_commit: bool = False,
    ) -> tuple[ProposedEventEvaluation, AcceptanceDecision, bool]:
        ev = self.evaluator.evaluate(state, proposal, ignore_state_memory=ignore_state_memory)
        dec = self.policy.decide(ev)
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
                declared_participants=tuple(proposal.declared_participants),
            )
            return ev, dec, True
        return ev, dec, False
