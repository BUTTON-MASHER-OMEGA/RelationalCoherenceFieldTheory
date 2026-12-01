"""Standalone, geometry-agnostic Local Coherence Operator (LCO) research library."""

from __future__ import annotations

import sys
sys.dont_write_bytecode = True

from .state import (
    MemoryRecord,
    RelationalConstraint,
    RelationalState,
    check_representational_equivalence,
)
from .mismatch import (
    DotProductMismatch,
    MismatchPrimitive,
    evaluate_memory_mismatch,
)
from .neighborhood import (
    NeighborhoodEvaluation,
    NeighborhoodEvaluator,
)
from .proposal_evaluator import (
    ConstraintDeltaRecord,
    PathRefinementEvaluation,
    ProposedEvent,
    ProposedEventEvaluation,
    ProposedEventEvaluator,
    evaluate_refinement_sequence,
)
from .policies import (
    AcceptanceDecision,
    AcceptancePolicy,
    AtomicProposalExecutor,
    CompleteAffectedRegionPolicy,
    MeanMismatchAndDispersionPolicy,
    PhaseB1InitiatingRegionPolicy,
    ResolvedTotalMismatchPolicy,
    ZeroCollateralResistancePolicy,
)
from .phase_b1_adapter import (
    PhaseB1ReferenceAdapter,
    compare_proposal_across_metrics,
)

__all__ = [
    "MemoryRecord",
    "RelationalConstraint",
    "RelationalState",
    "check_representational_equivalence",
    "MismatchPrimitive",
    "DotProductMismatch",
    "evaluate_memory_mismatch",
    "NeighborhoodEvaluation",
    "NeighborhoodEvaluator",
    "ConstraintDeltaRecord",
    "ProposedEvent",
    "ProposedEventEvaluation",
    "ProposedEventEvaluator",
    "PathRefinementEvaluation",
    "evaluate_refinement_sequence",
    "AcceptanceDecision",
    "AcceptancePolicy",
    "AtomicProposalExecutor",
    "PhaseB1InitiatingRegionPolicy",
    "CompleteAffectedRegionPolicy",
    "ResolvedTotalMismatchPolicy",
    "MeanMismatchAndDispersionPolicy",
    "ZeroCollateralResistancePolicy",
    "PhaseB1ReferenceAdapter",
    "compare_proposal_across_metrics",
]
