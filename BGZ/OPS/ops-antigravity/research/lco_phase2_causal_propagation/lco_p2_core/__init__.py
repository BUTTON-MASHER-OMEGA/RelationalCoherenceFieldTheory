"""
Phase 2 standalone geometry-agnostic LCO core library (`lco_p2_core`),
incorporating all preflight repairs identified in the Phase 1 independent audit.
"""

from __future__ import annotations

import sys
sys.dont_write_bytecode = True

from .state import (
    EquivalenceVerdict,
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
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
    PathRefinementEvaluation,
    ProposedEvent,
    ProposedEventEvaluation,
    ProposedEventEvaluator,
    classify_transition_category,
    evaluate_memory_mismatch,
    evaluate_refinement_sequence,
)
from .profiles import (
    AUDITED_PROFILES_P1_P6,
    DEFAULT_STRICT_TOL,
    AcceptanceDecision,
    AcceptanceProfile,
    AtomicEventCommitter,
    evaluate_all_p1_p6,
    get_profile,
)

__all__ = [
    "EquivalenceVerdict",
    "MemoryRecord",
    "RelationalConstraint",
    "RelationalState",
    "check_representational_equivalence",
    "normalize_unit_vector",
    "validate_orthogonal_matrix",
    "ConstraintDeltaRecord",
    "DotProductMismatch",
    "MismatchPrimitive",
    "NeighborhoodEvaluation",
    "NeighborhoodEvaluator",
    "PathRefinementEvaluation",
    "ProposedEvent",
    "ProposedEventEvaluation",
    "ProposedEventEvaluator",
    "classify_transition_category",
    "evaluate_memory_mismatch",
    "evaluate_refinement_sequence",
    "AUDITED_PROFILES_P1_P6",
    "DEFAULT_STRICT_TOL",
    "AcceptanceDecision",
    "AcceptanceProfile",
    "AtomicEventCommitter",
    "evaluate_all_p1_p6",
    "get_profile",
]
