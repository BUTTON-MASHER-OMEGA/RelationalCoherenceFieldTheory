"""
LCO Phase 3 Core Library (`lco_p3_core`) — Event Participation, Dynamic
Accommodation, and Structural Persistence Foundations on Fixed Finite Graphs.
"""

from __future__ import annotations

import sys
sys.dont_write_bytecode = True

from .state import (
    ConstraintId,
    EquivalenceVerdict,
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
    VertexId,
    check_representational_equivalence,
    normalize_unit_vector,
    validate_orthogonal_matrix,
)
from .evaluator import (
    ConstraintDeltaRecord,
    DotProductMismatch,
    MismatchPrimitive,
    NeighborhoodEvaluation,
    NeighborhoodEvaluator,
    ProposedEvent,
    ProposedEventEvaluation,
    ProposedEventEvaluator,
    VertexScoreDeltaRecord,
    classify_transition_category,
    evaluate_memory_mismatch,
)
from .policies import (
    ALL_PHASE3_POLICIES,
    AUDITED_POLICIES_P1_P6,
    DEFAULT_STRICT_TOL,
    RESEARCH_POLICIES_R1_R6,
    AcceptanceDecision,
    AcceptancePolicy,
    AtomicEventCommitter,
    POLICY_SPECIFICATIONS,
    evaluate_all_policies,
)

__all__ = [
    "ALL_PHASE3_POLICIES",
    "AUDITED_POLICIES_P1_P6",
    "AcceptanceDecision",
    "AcceptancePolicy",
    "AtomicEventCommitter",
    "ConstraintDeltaRecord",
    "ConstraintId",
    "DEFAULT_STRICT_TOL",
    "DotProductMismatch",
    "EquivalenceVerdict",
    "MemoryRecord",
    "MismatchPrimitive",
    "NeighborhoodEvaluation",
    "NeighborhoodEvaluator",
    "POLICY_SPECIFICATIONS",
    "ProposedEvent",
    "ProposedEventEvaluation",
    "ProposedEventEvaluator",
    "RESEARCH_POLICIES_R1_R6",
    "RelationalConstraint",
    "RelationalState",
    "VertexId",
    "VertexScoreDeltaRecord",
    "check_representational_equivalence",
    "classify_transition_category",
    "evaluate_all_policies",
    "evaluate_memory_mismatch",
    "normalize_unit_vector",
    "validate_orthogonal_matrix",
]
