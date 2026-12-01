"""
Replaceable relational mismatch evaluator (Section 5.2).

Compatible with `rcf/modules/lco/lco-mismatch.md` and `lco-memory.md`:
    ell_{vu} = 1 - <m_v, U_{vu} m_u> in [0, 2]
    ell_mem  = gamma * (1 - <H_v, m_v>) in [0, 2*gamma].
"""

from __future__ import annotations

from abc import ABC, abstractmethod
import sys
sys.dont_write_bytecode = True

import numpy as np

from .state import MemoryRecord, RelationalConstraint


class MismatchPrimitive(ABC):
    """Abstract interface for pairwise directional mismatch evaluation."""

    @property
    @abstractmethod
    def name(self) -> str:
        pass

    @abstractmethod
    def directional_mismatch(self, vec_a: np.ndarray, vec_b: np.ndarray) -> float:
        """Mismatch between two unit vectors in the same local computational frame."""
        pass

    def evaluate_constraint(
        self,
        constraint: RelationalConstraint,
        mode_u: np.ndarray,
        mode_v: np.ndarray,
    ) -> float:
        """
        Evaluate relational mismatch across `constraint` connecting `u` and `v`.
        Transports `mode_u` into `v`'s frame via `U_{vu}` and compares with `mode_v`.
        """
        transported_u = constraint.transport_into(constraint.v, mode_u)
        return self.directional_mismatch(mode_v, transported_u)


class DotProductMismatch(MismatchPrimitive):
    """
    Canonical upstream LCO mismatch (`rcf/modules/lco/lco-mismatch.md` §2):
        ell(a, b) = 1 - a . b.

    For unit vectors ||a|| = ||b|| = 1 and orthogonal reciprocal transport U_{uv} = U_{vu}^T:
        1 - <m_v, U_{vu} m_u> = 1 - <m_u, U_{uv} m_v>,
    so the constraint mismatch is strictly symmetric between endpoints and invariant
    under simultaneous local orthogonal frame transformations.
    """

    @property
    def name(self) -> str:
        return "dot_product_affine_1_minus_cos"

    def directional_mismatch(self, vec_a: np.ndarray, vec_b: np.ndarray) -> float:
        dot = float(np.dot(vec_a, vec_b))
        # Clamp tiny IEEE-754 rounding drift beyond [-1, 1] for exact non-negativity
        if dot > 1.0 and dot < 1.0 + 1e-12:
            dot = 1.0
        elif dot < -1.0 and dot > -1.0 - 1e-12:
            dot = -1.0
        return 1.0 - dot


def evaluate_memory_mismatch(
    mode_v: np.ndarray,
    memory_rec: MemoryRecord | None,
    mismatch_primitive: MismatchPrimitive | None = None,
) -> tuple[float, float]:
    """
    Return `(weighted_ell_mem, raw_anchor_mismatch)`.
    Matches `rcf/modules/lco/lco-memory.md` §2:
        ell_mem = gamma * (1 - H . m).
    If `memory_rec` is None, returns `(0.0, 0.0)`.
    """
    if memory_rec is None:
        return 0.0, 0.0
    prim = mismatch_primitive if mismatch_primitive is not None else DotProductMismatch()
    raw = prim.directional_mismatch(mode_v, memory_rec.anchor)
    return float(memory_rec.gamma * raw), float(raw)
