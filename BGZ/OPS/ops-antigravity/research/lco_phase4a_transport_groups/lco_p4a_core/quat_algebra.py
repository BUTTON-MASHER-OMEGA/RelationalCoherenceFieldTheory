"""
Scalar-first Hamilton unit-quaternion algebra, exact symbolic biquadratic arithmetic
over Q(sqrt(5), sqrt(2)), cached finite multiplication tables (always including both
central signs +-1), constructive S^3-conjugacy subgroup comparison, bounded generic
word enumeration, and 600-cell positive-control verification (`lco_p4a_core/quat_algebra.py`).

STRICT NON-TELEOLOGY BOUNDARY:
  - Group tables, subgroup orders, conjugacy checks, and 600-cell isomorphism functions
    in this module are strictly observational diagnostics (`rcf/modules/gco/interface.md`).
  - Only pure quaternion arithmetic (`q_mul`, `q_conj`, `q_normalize`, `q_dot`,
    `q_exp_imag`, `ExactQuat` multiplication/negation) is used by state/transport storage.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, permutations, product
import math
from pathlib import Path
import sys
sys.dont_write_bytecode = True
from typing import Any

import networkx as nx
import numpy as np

SQRT5: float = math.sqrt(5.0)
SQRT2: float = math.sqrt(2.0)
SQRT10: float = math.sqrt(10.0)
PHI_FLOAT: float = 0.5 * (1.0 + SQRT5)


# =============================================================================
# FLOAT64 SCALAR-FIRST HAMILTON QUATERNION PRIMITIVES
# =============================================================================

def q_normalize(q: np.ndarray | list[float], norm_eps: float = 1e-12) -> np.ndarray:
    arr = np.asarray(q, dtype=np.float64)
    if arr.shape != (4,):
        raise ValueError(f"Quaternion must have shape (4,); got {arr.shape}.")
    if not np.all(np.isfinite(arr)):
        raise ValueError("Quaternion contains NaN or Inf.")
    nrm = float(np.linalg.norm(arr))
    if nrm <= norm_eps:
        raise ValueError(f"Quaternion norm {nrm:.3e} <= {norm_eps:.1e} cannot be normalized.")
    out = arr.copy() if abs(nrm - 1.0) <= 4.5e-16 else (arr / nrm)
    out.flags.writeable = False
    return out


def q_conj(q: np.ndarray) -> np.ndarray:
    out = np.array([q[0], -q[1], -q[2], -q[3]], dtype=np.float64)
    out.flags.writeable = False
    return out


def q_inv(q: np.ndarray) -> np.ndarray:
    """Inverse of a unit quaternion q in S^3 (equals conj(q))."""
    return q_conj(q)


def q_mul(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Scalar-first Hamilton product p * q."""
    w1, x1, y1, z1 = float(p[0]), float(p[1]), float(p[2]), float(p[3])
    w2, x2, y2, z2 = float(q[0]), float(q[1]), float(q[2]), float(q[3])
    out = np.array(
        [
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        ],
        dtype=np.float64,
    )
    nrm = float(np.linalg.norm(out))
    if abs(nrm - 1.0) > 1e-15 and nrm > 1e-12:
        out = out / nrm
    out.flags.writeable = False
    return out


def q_dot(p: np.ndarray, q: np.ndarray) -> float:
    """Euclidean R^4 inner product Re(conj(p) * q), preserving q != -q."""
    val = float(p[0] * q[0] + p[1] * q[1] + p[2] * q[2] + p[3] * q[3])
    if val > 1.0:
        return 1.0
    if val < -1.0:
        return -1.0
    return val


def q_half_angle_deg(q: np.ndarray) -> float:
    """Geodesic angle arccos(Re(q)) in [0, 180] deg on S^3 (distinguishing q and -q)."""
    w = float(np.clip(q[0], -1.0, 1.0))
    return math.degrees(math.acos(w))


def q_exp_imag(unit_imag_3: np.ndarray | list[float], theta_rad: float) -> np.ndarray:
    """Unit quaternion cos(theta) + sin(theta) * n_hat."""
    v = np.asarray(unit_imag_3, dtype=np.float64)
    vn = float(np.linalg.norm(v))
    if vn <= 1e-12:
        return q_normalize([1.0, 0.0, 0.0, 0.0])
    v_hat = v / vn
    c = math.cos(float(theta_rad))
    s = math.sin(float(theta_rad))
    return q_normalize([c, s * float(v_hat[0]), s * float(v_hat[1]), s * float(v_hat[2])])


def q_to_so3_matrix(q: np.ndarray) -> np.ndarray:
    """Adjoint SO(3) rotation matrix R(q) acting on pure-imaginary 3-vectors: q v q^{-1}."""
    w, x, y, z = float(q[0]), float(q[1]), float(q[2]), float(q[3])
    return np.array(
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
            [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
            [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
        ],
        dtype=np.float64,
    )


def so3_matrix_to_unit_quat(rot: np.ndarray) -> np.ndarray:
    """Shepperd lift from R in SO(3) (det = +1) to unit quaternion q in S^3 (up to +-q)."""
    r = np.asarray(rot, dtype=np.float64)
    tr = float(r[0, 0] + r[1, 1] + r[2, 2])
    if tr > 0.0:
        s = math.sqrt(tr + 1.0) * 2.0
        w = 0.25 * s
        x = (r[2, 1] - r[1, 2]) / s
        y = (r[0, 2] - r[2, 0]) / s
        z = (r[1, 0] - r[0, 1]) / s
    elif r[0, 0] > r[1, 1] and r[0, 0] > r[2, 2]:
        s = math.sqrt(1.0 + r[0, 0] - r[1, 1] - r[2, 2]) * 2.0
        w = (r[2, 1] - r[1, 2]) / s
        x = 0.25 * s
        y = (r[0, 1] + r[1, 0]) / s
        z = (r[0, 2] + r[2, 0]) / s
    elif r[1, 1] > r[2, 2]:
        s = math.sqrt(1.0 + r[1, 1] - r[0, 0] - r[2, 2]) * 2.0
        w = (r[0, 2] - r[2, 0]) / s
        x = (r[0, 1] + r[1, 0]) / s
        y = 0.25 * s
        z = (r[1, 2] + r[2, 1]) / s
    else:
        s = math.sqrt(1.0 + r[2, 2] - r[0, 0] - r[1, 1]) * 2.0
        w = (r[1, 0] - r[0, 1]) / s
        x = (r[0, 2] + r[2, 0]) / s
        y = (r[1, 2] + r[2, 1]) / s
        z = 0.25 * s
    return q_normalize([w, x, y, z])


# =============================================================================
# EXACT SYMBOLIC BIQUADRATIC ARITHMETIC OVER Q(sqrt(5), sqrt(2))
# =============================================================================

@dataclass(frozen=True)
class BiquadScalar:
    """Exact element `a + b*sqrt(5) + c*sqrt(2) + d*sqrt(10)` with `a, b, c, d in Q`."""

    a: Fraction = Fraction(0, 1)
    b: Fraction = Fraction(0, 1)
    c: Fraction = Fraction(0, 1)
    d: Fraction = Fraction(0, 1)

    @staticmethod
    def from_int(n: int) -> "BiquadScalar":
        return BiquadScalar(Fraction(n, 1))

    @staticmethod
    def from_frac(num: int, den: int = 1) -> "BiquadScalar":
        return BiquadScalar(Fraction(num, den))

    def __add__(self, other: "BiquadScalar") -> "BiquadScalar":
        return BiquadScalar(self.a + other.a, self.b + other.b, self.c + other.c, self.d + other.d)

    def __sub__(self, other: "BiquadScalar") -> "BiquadScalar":
        return BiquadScalar(self.a - other.a, self.b - other.b, self.c - other.c, self.d - other.d)

    def __neg__(self) -> "BiquadScalar":
        return BiquadScalar(-self.a, -self.b, -self.c, -self.d)

    def __mul__(self, other: "BiquadScalar") -> "BiquadScalar":
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = other.a, other.b, other.c, other.d
        return BiquadScalar(
            a=a1 * a2 + 5 * b1 * b2 + 2 * c1 * c2 + 10 * d1 * d2,
            b=a1 * b2 + b1 * a2 + 2 * c1 * d2 + 2 * d1 * c2,
            c=a1 * c2 + 5 * b1 * d2 + c1 * a2 + 5 * d1 * b2,
            d=a1 * d2 + b1 * c2 + c1 * b2 + d1 * a2,
        )

    def scale_frac(self, f: Fraction) -> "BiquadScalar":
        return BiquadScalar(self.a * f, self.b * f, self.c * f, self.d * f)

    def to_float(self) -> float:
        return float(self.a) + float(self.b) * SQRT5 + float(self.c) * SQRT2 + float(self.d) * SQRT10


BQ_ZERO = BiquadScalar()
BQ_ONE = BiquadScalar(Fraction(1, 1))
BQ_HALF = BiquadScalar(Fraction(1, 2))
# phi = (1 + sqrt(5))/2 => phi/2 = 1/4 + (1/4)*sqrt(5)
# 1/phi = (-1 + sqrt(5))/2 => 1/(2*phi) = -1/4 + (1/4)*sqrt(5)
BQ_HALF_PHI = BiquadScalar(Fraction(1, 4), Fraction(1, 4))
BQ_HALF_INV_PHI = BiquadScalar(Fraction(-1, 4), Fraction(1, 4))
BQ_INV_SQRT2 = BiquadScalar(Fraction(0, 1), Fraction(0, 1), Fraction(1, 2), Fraction(0, 1))


@dataclass(frozen=True)
class ExactQuat:
    """Exact unit quaternion over Q(sqrt(5), sqrt(2)) in scalar-first Hamilton form."""

    w: BiquadScalar
    x: BiquadScalar
    y: BiquadScalar
    z: BiquadScalar

    def __post_init__(self) -> None:
        nsq = self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z
        if nsq != BQ_ONE:
            raise ValueError(f"ExactQuat is not unit norm: norm_sq = {nsq} != 1.")

    @staticmethod
    def identity() -> "ExactQuat":
        return ExactQuat(BQ_ONE, BQ_ZERO, BQ_ZERO, BQ_ZERO)

    @staticmethod
    def minus_identity() -> "ExactQuat":
        return ExactQuat(-BQ_ONE, BQ_ZERO, BQ_ZERO, BQ_ZERO)

    def conj(self) -> "ExactQuat":
        return ExactQuat(self.w, -self.x, -self.y, -self.z)

    def inv(self) -> "ExactQuat":
        return self.conj()

    def __neg__(self) -> "ExactQuat":
        return ExactQuat(-self.w, -self.x, -self.y, -self.z)

    def __mul__(self, other: "ExactQuat") -> "ExactQuat":
        w1, x1, y1, z1 = self.w, self.x, self.y, self.z
        w2, x2, y2, z2 = other.w, other.x, other.y, other.z
        return ExactQuat(
            w=w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            x=w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            y=w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            z=w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        )

    def pow_int(self, n: int) -> "ExactQuat":
        if n == 0:
            return ExactQuat.identity()
        base = self if n > 0 else self.inv()
        exp = abs(int(n))
        out = ExactQuat.identity()
        for _ in range(exp):
            out = out * base
        return out

    def to_numpy(self) -> np.ndarray:
        return q_normalize([self.w.to_float(), self.x.to_float(), self.y.to_float(), self.z.to_float()])


# =============================================================================
# CACHED EXACT FINITE MULTIPLICATION TABLES (WITH CENTRAL +-1 INCLUDED)
# =============================================================================

class AmbientGroupTable:
    """
    Exact finite multiplication table for `<generators, -1>` over Q(sqrt(5), sqrt(2)).
    Always includes both `+1` and `-1` in the ambient table even when the initial
    seeded subgroup lacks `-1` (Section 1 requirement).
    """

    def __init__(self, family_name: str, initial_generators: tuple[ExactQuat, ...]):
        self.family_name: str = family_name
        self.initial_generators: tuple[ExactQuat, ...] = tuple(initial_generators)

        id_q = ExactQuat.identity()
        neg_id_q = ExactQuat.minus_identity()

        elems: list[ExactQuat] = [id_q, neg_id_q]
        index_of: dict[ExactQuat, int] = {id_q: 0, neg_id_q: 1}
        pool: list[ExactQuat] = [neg_id_q]
        for g in initial_generators:
            pool.append(g)
            pool.append(g.inv())
            pool.append(-g)
            pool.append((-g).inv())

        q_bfs: deque[ExactQuat] = deque(elems)
        while q_bfs:
            cur = q_bfs.popleft()
            for g in pool:
                nxt = cur * g
                if nxt not in index_of:
                    if len(elems) >= 512:
                        raise ValueError(f"Group {family_name!r} exceeded finite ambient cap 512.")
                    index_of[nxt] = len(elems)
                    elems.append(nxt)
                    q_bfs.append(nxt)

        n = len(elems)
        self.elements: tuple[ExactQuat, ...] = tuple(elems)
        self.float_elements: np.ndarray = np.stack([e.to_numpy() for e in elems], axis=0)
        self.index_of: dict[ExactQuat, int] = index_of
        self.id_idx: int = 0
        self.minus_id_idx: int = 1
        self.size: int = n

        self.mul_table: np.ndarray = np.empty((n, n), dtype=np.int32)
        self.inv_table: np.ndarray = np.empty(n, dtype=np.int32)
        self.neg_table: np.ndarray = np.empty(n, dtype=np.int32)

        for i, ei in enumerate(elems):
            self.inv_table[i] = index_of[ei.inv()]
            self.neg_table[i] = index_of[-ei]
            for j, ej in enumerate(elems):
                self.mul_table[i, j] = index_of[ei * ej]

        self.initial_gen_indices: tuple[int, ...] = tuple(index_of[g] for g in initial_generators)
        self.initial_closure: dict[str, Any] = self.subgroup_from_exact_generators(initial_generators)

    def subgroup_from_indices(self, gen_indices: list[int] | tuple[int, ...]) -> dict[str, Any]:
        seen = {self.id_idx}
        step_gens: set[int] = set()
        for gi in gen_indices:
            step_gens.add(int(gi))
            step_gens.add(int(self.inv_table[gi]))
        q_idx: deque[int] = deque([self.id_idx])
        while q_idx:
            cur = q_idx.popleft()
            for g in step_gens:
                nxt = int(self.mul_table[cur, g])
                if nxt not in seen:
                    seen.add(nxt)
                    q_idx.append(nxt)

        enlarged = set(seen)
        for idx in list(seen):
            enlarged.add(int(self.neg_table[idx]))

        has_neg1 = (self.minus_id_idx in seen)
        ord_h = len(seen)
        enl_h = len(enlarged)
        quot_h = enl_h // 2
        return {
            "status": "closed_exact_table",
            "is_exact": True,
            "is_closed": True,
            "ordinary_order": ord_h,
            "contains_minus_one": has_neg1,
            "enlarged_order": enl_h,
            "central_quotient_order": quot_h,
            "ordinary_indices": frozenset(seen),
            "enlarged_indices": frozenset(enlarged),
        }

    def subgroup_from_exact_generators(self, gens: list[ExactQuat] | tuple[ExactQuat, ...]) -> dict[str, Any]:
        idxs = [self.index_of[g] for g in gens]
        return self.subgroup_from_indices(idxs)


# =============================================================================
# SEVEN SEEDED QUATERNIONIC GROUP FAMILIES & CACHE
# =============================================================================

# Canonical positive-control 2I generators (Dechant / H4 / 600-cell):
# A = (phi, 0, 1/phi, 1)/2, B = (phi, 0, -1/phi, 1)/2
EXACT_A_2I = ExactQuat(BQ_HALF_PHI, BQ_ZERO, BQ_HALF_INV_PHI, BQ_HALF)
EXACT_B_2I = ExactQuat(BQ_HALF_PHI, BQ_ZERO, -BQ_HALF_INV_PHI, BQ_HALF)
EXACT_I_UNIT = ExactQuat(BQ_ZERO, BQ_ONE, BQ_ZERO, BQ_ZERO)
EXACT_TET_1 = ExactQuat(BQ_HALF, BQ_HALF, BQ_HALF, BQ_HALF)
EXACT_TET_2 = ExactQuat(BQ_HALF, BQ_HALF, BQ_HALF, -BQ_HALF)
EXACT_OCT_1 = ExactQuat(BQ_INV_SQRT2, BQ_INV_SQRT2, BQ_ZERO, BQ_ZERO)

# Angle-matched infinite Pythagorean rational unit quaternions (`w = 4/5 = 0.8000` vs `phi/2 = 0.8090`):
EXACT_GEN_INF_1 = ExactQuat(
    BiquadScalar.from_frac(4, 5),
    BQ_ZERO,
    BiquadScalar.from_frac(9, 25),
    BiquadScalar.from_frac(12, 25),
)
EXACT_GEN_INF_2 = ExactQuat(
    BiquadScalar.from_frac(4, 5),
    BQ_ZERO,
    BiquadScalar.from_frac(-9, 25),
    BiquadScalar.from_frac(12, 25),
)

SEEDED_GROUP_FAMILIES: dict[str, dict[str, Any]] = {
    "G0_trivial": {
        "is_finite": True,
        "expected_ordinary_order": 1,
        "expected_enlarged_order": 2,
        "expected_quotient_order": 1,
        "generators_exact": (ExactQuat.identity(), ExactQuat.identity()),
        "description": "Trivial group {1}; ambient central table {+1, -1} of order 2.",
    },
    "G1_cyclic_C5": {
        "is_finite": True,
        "expected_ordinary_order": 5,
        "expected_enlarged_order": 10,
        "expected_quotient_order": 5,
        "generators_exact": (EXACT_A_2I.pow_int(2), EXACT_A_2I.pow_int(-2)),
        "description": "Odd-order cyclic group C5 (lacks -1); ambient central table C10 of order 10.",
    },
    "G2_dicyclic_2D5": {
        "is_finite": True,
        "expected_ordinary_order": 20,
        "expected_enlarged_order": 20,
        "expected_quotient_order": 10,
        "generators_exact": (EXACT_A_2I, EXACT_I_UNIT),
        "description": "Binary dihedral / dicyclic group Dic_5 = 2D_5 of order 20.",
    },
    "G3_binary_tetrahedral_2T": {
        "is_finite": True,
        "expected_ordinary_order": 24,
        "expected_enlarged_order": 24,
        "expected_quotient_order": 12,
        "generators_exact": (EXACT_TET_1, EXACT_TET_2),
        "description": "Binary tetrahedral group 2T (24-cell / D4 spinors) of order 24.",
    },
    "G4_binary_octahedral_2O": {
        "is_finite": True,
        "expected_ordinary_order": 48,
        "expected_enlarged_order": 48,
        "expected_quotient_order": 24,
        "generators_exact": (EXACT_OCT_1, EXACT_TET_1),
        "description": "Binary octahedral group 2O (F4 spinors) of order 48.",
    },
    "G5_binary_icosahedral_2I": {
        "is_finite": True,
        "expected_ordinary_order": 120,
        "expected_enlarged_order": 120,
        "expected_quotient_order": 60,
        "generators_exact": (EXACT_A_2I, EXACT_B_2I),
        "description": "Binary icosahedral group 2I (600-cell / H4 spinors) of order 120.",
    },
    "G6_generic_quaternionic": {
        "is_finite": False,
        "expected_ordinary_order": None,
        "expected_enlarged_order": None,
        "expected_quotient_order": None,
        "generators_exact": (EXACT_GEN_INF_1, EXACT_GEN_INF_2),
        "description": "Angle-matched infinite rational quaternionic subgroup (w=4/5, half-angle 36.87 deg).",
    },
}

_AMBIENT_TABLE_CACHE: dict[str, AmbientGroupTable] = {}


def get_ambient_group_table(family_name: str) -> AmbientGroupTable | None:
    spec = SEEDED_GROUP_FAMILIES[family_name]
    if not spec["is_finite"]:
        return None
    if family_name not in _AMBIENT_TABLE_CACHE:
        _AMBIENT_TABLE_CACHE[family_name] = AmbientGroupTable(family_name, spec["generators_exact"])
    return _AMBIENT_TABLE_CACHE[family_name]


# =============================================================================
# BOUNDED FLOAT / GENERIC CLOSURE & CONSTRUCTIVE S^3 CONJUGACY COMPARISON
# =============================================================================

def enumerate_float_closure_bounded(
    generators: list[np.ndarray] | tuple[np.ndarray, ...],
    include_minus_one: bool = False,
    max_word_depth: int = 10,
    max_elements: int = 512,
    dedup_tol: float = 1e-8,
) -> dict[str, Any]:
    """
    Bounded BFS word enumeration in S^3 for arbitrary float64 generators (used after
    continuous local frame transformations or for `G6_generic_quaternionic`).
    Explicitly verifies multiplicative closure at termination so truncated infinite
    cyclic or non-abelian sets are NEVER misreported as closed finite groups!
    """
    id_q = q_normalize([1.0, 0.0, 0.0, 0.0])
    elems: list[np.ndarray] = [id_q]
    depths: list[int] = [0]

    step_gens: list[np.ndarray] = []
    for g in generators:
        gu = q_normalize(g)
        step_gens.append(gu)
        step_gens.append(q_inv(gu))
    if include_minus_one:
        step_gens.append(q_normalize([-1.0, 0.0, 0.0, 0.0]))

    buf = np.empty((max_elements + 4, 4), dtype=np.float64)
    buf[0] = elems[0]
    tol_sq = float(dedup_tol * dedup_tol)

    def _find_idx(cand: np.ndarray) -> int:
        n_cur = len(elems)
        d2 = np.sum((buf[:n_cur] - cand[None, :]) ** 2, axis=1)
        min_i = int(np.argmin(d2))
        return min_i if float(d2[min_i]) <= tol_sq else -1

    hit_element_cap = False
    q_bfs: deque[int] = deque([0])
    while q_bfs:
        cur_i = q_bfs.popleft()
        cur_d = depths[cur_i]
        if cur_d >= max_word_depth:
            continue
        cur_q = elems[cur_i]
        for sg in step_gens:
            nxt = q_mul(cur_q, sg)
            if _find_idx(nxt) < 0:
                if len(elems) >= max_elements:
                    hit_element_cap = True
                    break
                buf[len(elems)] = nxt
                elems.append(nxt)
                depths.append(cur_d + 1)
                q_bfs.append(len(elems) - 1)
        if hit_element_cap:
            break

    # Explicit multiplicative closure check across all enumerated elements and generators!
    is_closed = not hit_element_cap
    if is_closed:
        arr_e = np.stack(elems, axis=0)
        for cur_q in elems:
            for sg in step_gens:
                nxt = q_mul(cur_q, sg)
                dists = np.linalg.norm(arr_e - nxt[None, :], axis=1)
                if float(np.min(dists)) > dedup_tol * 5.0:
                    is_closed = False
                    break
            if not is_closed:
                break

    neg_id = np.array([-1.0, 0.0, 0.0, 0.0], dtype=np.float64)
    has_neg1 = any(float(np.linalg.norm(e - neg_id)) <= dedup_tol * 5.0 for e in elems)

    if is_closed:
        status = "closed_finite_float_qualified"
    elif hit_element_cap:
        status = "unresolved_exceeded_cap"
    else:
        status = "unclosed_at_word_depth_budget"

    return {
        "status": status,
        "is_exact": False,
        "is_closed": is_closed,
        "hit_element_cap": hit_element_cap,
        "enumerated_count": len(elems),
        "ordinary_order": (len(elems) if is_closed else None),
        "contains_minus_one": has_neg1,
        "max_word_depth": max_word_depth,
        "max_elements_cap": max_elements,
        "dedup_tol": dedup_tol,
        "elements": np.stack(elems, axis=0),
    }


def evaluate_subgroup_diagnostics(
    float_generators: list[np.ndarray] | tuple[np.ndarray, ...],
    exact_generators: list[ExactQuat] | tuple[ExactQuat, ...] | None = None,
    ambient_table: AmbientGroupTable | None = None,
    max_word_depth: int = 10,
    max_elements: int = 512,
    dedup_tol: float = 1e-8,
) -> dict[str, Any]:
    """
    Evaluate ordinary subgroup H, centrally enlarged subgroup <H, -1>, and central-sign
    quotient <H, -1> / {+-1}. Uses exact integer multiplication table whenever exact
    generators lie in `ambient_table`; otherwise uses bounded float BFS with explicit
    closure verification and tolerance qualification.
    """
    if exact_generators is not None and ambient_table is not None:
        if all(g in ambient_table.index_of for g in exact_generators):
            ex_res = ambient_table.subgroup_from_exact_generators(exact_generators)
            ord_idx = sorted(ex_res["ordinary_indices"])
            enl_idx = sorted(ex_res["enlarged_indices"])
            return {
                "status": "closed_exact_table",
                "is_exact": True,
                "is_closed": True,
                "ordinary_order": ex_res["ordinary_order"],
                "contains_minus_one": ex_res["contains_minus_one"],
                "enlarged_order": ex_res["enlarged_order"],
                "central_quotient_order": ex_res["central_quotient_order"],
                "enumerated_ordinary_count": ex_res["ordinary_order"],
                "enumerated_enlarged_count": ex_res["enlarged_order"],
                "ordinary_elements": ambient_table.float_elements[ord_idx],
                "enlarged_elements": ambient_table.float_elements[enl_idx],
                "ordinary_indices": ex_res["ordinary_indices"],
                "enlarged_indices": ex_res["enlarged_indices"],
            }

    ord_bfs = enumerate_float_closure_bounded(
        float_generators,
        include_minus_one=False,
        max_word_depth=max_word_depth,
        max_elements=max_elements,
        dedup_tol=dedup_tol,
    )
    enl_bfs = enumerate_float_closure_bounded(
        float_generators,
        include_minus_one=True,
        max_word_depth=max_word_depth,
        max_elements=max_elements,
        dedup_tol=dedup_tol,
    )
    both_closed = bool(ord_bfs["is_closed"] and enl_bfs["is_closed"])
    enl_ord = enl_bfs["ordinary_order"] if enl_bfs["is_closed"] else None
    quot_ord = (enl_ord // 2) if enl_ord is not None else None

    return {
        "status": ord_bfs["status"],
        "is_exact": False,
        "is_closed": both_closed,
        "ordinary_order": ord_bfs["ordinary_order"],
        "contains_minus_one": ord_bfs["contains_minus_one"],
        "enlarged_order": enl_ord,
        "central_quotient_order": quot_ord,
        "enumerated_ordinary_count": ord_bfs["enumerated_count"],
        "enumerated_enlarged_count": enl_bfs["enumerated_count"],
        "ordinary_elements": ord_bfs["elements"],
        "enlarged_elements": enl_bfs["elements"],
        "qualification": f"float_bfs(depth={max_word_depth}, cap={max_elements}, tol={dedup_tol:.1e})",
    }


def compare_subgroups_up_to_conjugation(
    elems_a: np.ndarray,
    elems_b: np.ndarray,
    tol: float = 1e-7,
) -> dict[str, Any]:
    """
    Constructively test whether finite unit-quaternion sets `elems_a` and `elems_b`
    (shape `(M, 4)`) are conjugate in S^3: `elems_b = q * elems_a * q^{-1}` for some `q in S^3`.
    """
    a = np.asarray(elems_a, dtype=np.float64)
    b = np.asarray(elems_b, dtype=np.float64)
    if a.shape != b.shape or a.ndim != 2 or a.shape[1] != 4:
        return {"conjugate": False, "reason": "cardinality_mismatch", "max_hausdorff_err": None}

    m = a.shape[0]
    tr_a = np.sort(a[:, 0])
    tr_b = np.sort(b[:, 0])
    if float(np.max(np.abs(tr_a - tr_b))) > tol * 10.0:
        return {"conjugate": False, "reason": "scalar_trace_spectrum_mismatch", "max_hausdorff_err": None}

    def _verify_q(q_cand: np.ndarray) -> float:
        r_mat = q_to_so3_matrix(q_cand)
        conj_a = np.empty_like(a)
        conj_a[:, 0] = a[:, 0]
        conj_a[:, 1:] = a[:, 1:] @ r_mat.T
        # Pairwise distance matrix (M x M)
        diffs = conj_a[:, None, :] - b[None, :, :]
        dists = np.linalg.norm(diffs, axis=2)
        err_ab = float(np.max(np.min(dists, axis=1)))
        err_ba = float(np.max(np.min(dists, axis=0)))
        return max(err_ab, err_ba)

    # Check identity q = 1 first
    q_id = q_normalize([1.0, 0.0, 0.0, 0.0])
    err0 = _verify_q(q_id)
    if err0 <= tol:
        return {"conjugate": True, "reason": "verified_identity_frame", "witness_q": q_id.tolist(), "max_hausdorff_err": err0}

    # Extract non-central imaginary 3-vectors
    imag_norms_a = np.linalg.norm(a[:, 1:], axis=1)
    noncentral_a = np.where(imag_norms_a > 1e-5)[0]
    if len(noncentral_a) == 0:
        return {"conjugate": False, "reason": "central_mismatch", "max_hausdorff_err": err0}

    i1 = int(noncentral_a[0])
    v1_a = a[i1, 1:] / imag_norms_a[i1]
    w1_a = a[i1, 0]

    # Check if all imaginary vectors in A are collinear (cyclic / abelian subgroup!)
    cross_norms = [float(np.linalg.norm(np.cross(v1_a, a[idx, 1:]))) for idx in noncentral_a]
    if max(cross_norms) <= 1e-5:
        for j in range(m):
            if abs(float(b[j, 0]) - float(w1_a)) <= tol * 10.0 and float(np.linalg.norm(b[j, 1:])) > 1e-5:
                v1_b = b[j, 1:] / float(np.linalg.norm(b[j, 1:]))
                # Construct proper SO(3) rotation mapping v1_a -> v1_b
                cr = np.cross(v1_a, v1_b)
                cn = float(np.linalg.norm(cr))
                dt = float(np.clip(np.dot(v1_a, v1_b), -1.0, 1.0))
                if cn <= 1e-10:
                    if dt > 0.0:
                        q_c = q_id
                    else:
                        perp = np.array([1.0, 0.0, 0.0]) if abs(v1_a[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                        ax = np.cross(v1_a, perp)
                        q_c = q_exp_imag(ax, math.pi / 2.0)
                else:
                    ang = math.atan2(cn, dt)
                    q_c = q_exp_imag(cr, 0.5 * ang)
                err_c = _verify_q(q_c)
                if err_c <= tol:
                    return {
                        "conjugate": True,
                        "reason": "verified_cyclic_axis_conjugacy",
                        "witness_q": q_c.tolist(),
                        "max_hausdorff_err": err_c,
                    }
        return {"conjugate": False, "reason": "no_cyclic_conjugator", "max_hausdorff_err": None}

    # Non-abelian case: pick second element i2 non-collinear with i1
    i2 = int(noncentral_a[int(np.argmax(cross_norms))])
    v2_a_raw = a[i2, 1:] / imag_norms_a[i2]
    w2_a = a[i2, 0]
    dot12_a = float(np.dot(v1_a, v2_a_raw))

    e1_a = v1_a
    e2_a = v2_a_raw - np.dot(v2_a_raw, e1_a) * e1_a
    e2_a = e2_a / float(np.linalg.norm(e2_a))
    e3_a = np.cross(e1_a, e2_a)
    basis_a = np.column_stack([e1_a, e2_a, e3_a])  # in SO(3)

    cand_j1 = [
        j for j in range(m)
        if abs(float(b[j, 0]) - float(w1_a)) <= tol * 10.0 and abs(float(np.linalg.norm(b[j, 1:])) - float(imag_norms_a[i1])) <= tol * 10.0
    ]
    cand_j2 = [
        j for j in range(m)
        if abs(float(b[j, 0]) - float(w2_a)) <= tol * 10.0 and abs(float(np.linalg.norm(b[j, 1:])) - float(imag_norms_a[i2])) <= tol * 10.0
    ]

    best_err = float("inf")
    for j1 in cand_j1:
        v1_b = b[j1, 1:] / float(np.linalg.norm(b[j1, 1:]))
        for j2 in cand_j2:
            v2_b_raw = b[j2, 1:] / float(np.linalg.norm(b[j2, 1:]))
            if abs(float(np.dot(v1_b, v2_b_raw)) - dot12_a) > tol * 20.0:
                continue
            rem = v2_b_raw - np.dot(v2_b_raw, v1_b) * v1_b
            rn = float(np.linalg.norm(rem))
            if rn <= 1e-7:
                continue
            e1_b = v1_b
            e2_b = rem / rn
            e3_b = np.cross(e1_b, e2_b)
            basis_b = np.column_stack([e1_b, e2_b, e3_b])  # in SO(3)
            rot_cand = basis_b @ basis_a.T
            q_cand = so3_matrix_to_unit_quat(rot_cand)
            err = _verify_q(q_cand)
            if err < best_err:
                best_err = err
            if err <= tol:
                return {
                    "conjugate": True,
                    "reason": "verified_nonabelian_so3_lift_witness",
                    "witness_q": q_cand.tolist(),
                    "max_hausdorff_err": err,
                }

    return {"conjugate": False, "reason": "no_so3_conjugator_matched", "max_hausdorff_err": best_err}


# =============================================================================
# POSITIVE CONTROL: 2I GENERATORS & REPOSITORY 600-CELL ISOMORPHISM
# =============================================================================

def build_independent_standard_600cell_graph() -> tuple[nx.Graph, np.ndarray]:
    """
    Independent standard 600-cell construction (`rcf/modules/geometry/discrete/600-cell/coordinates.md`):
      - 8 permutations of (+-1, 0, 0, 0)
      - 16 signs of (+-1/2, +-1/2, +-1/2, +-1/2)
      - 96 even permutations of (+-phi/2, +-1/2, +-1/(2*phi), 0)
    """
    phi = PHI_FLOAT
    inv_phi = 1.0 / phi
    verts: set[tuple[float, float, float, float]] = set()

    for p in set(permutations([1.0, 0.0, 0.0, 0.0])):
        for s in (1.0, -1.0):
            verts.add(tuple(round(s * x, 12) for x in p))  # type: ignore[arg-type]

    for s4 in product([0.5, -0.5], repeat=4):
        verts.add(tuple(round(x, 12) for x in s4))  # type: ignore[arg-type]

    even_perms = [
        p for p in permutations([0, 1, 2, 3])
        if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0
    ]
    base = [0.5 * phi, 0.5, 0.5 * inv_phi, 0.0]
    for ep in even_perms:
        b = [base[i] for i in ep]
        for sgns in product([1.0, -1.0], repeat=4):
            verts.add(tuple(round(b[i] * sgns[i], 12) for i in range(4)))  # type: ignore[arg-type]

    coords = np.array(sorted(verts), dtype=np.float64)
    dots = coords @ coords.T
    g = nx.Graph()
    g.add_nodes_from(range(coords.shape[0]))
    target_dot = 0.5 * phi
    for i in range(coords.shape[0]):
        for j in range(i + 1, coords.shape[0]):
            if abs(float(dots[i, j]) - target_dot) < 1e-6:
                g.add_edge(i, j)
    return g, coords


def verify_2i_and_600cell_positive_control(rcf_repo_root: Path) -> dict[str, Any]:
    """
    Verify Section 1 positive-control requirements on `A = (phi, 0, 1/phi, 1)/2` and
    `B = (phi, 0, -1/phi, 1)/2`:
      1. Exact symbolic power identities `A^5 = B^5 = (AB)^3 = -1`.
      2. Exact 120-element closure in `Q(sqrt(5))`.
      3. Nearest-neighbor graph has 120 vertices, uniform degree 12, 720 edges, and
         nearest distinct inner product `phi / 2 = 0.809016994375`.
      4. Direct graph isomorphism against BOTH repository 600-cell references
         (`rcf_core.geometry.polytopes.regular_4d.SixHundredCell` and
         `rcf/src/existing_python/600cell_adjacency.txt`) AND the independent
         standard coordinate embedding.
    """
    neg_one = ExactQuat.minus_identity()
    a5_exact = (EXACT_A_2I.pow_int(5) == neg_one)
    b5_exact = (EXACT_B_2I.pow_int(5) == neg_one)
    ab3_exact = ((EXACT_A_2I * EXACT_B_2I).pow_int(3) == neg_one)

    tbl_2i = get_ambient_group_table("G5_binary_icosahedral_2I")
    assert tbl_2i is not None
    closure_2i = tbl_2i.initial_closure
    coords_2i = tbl_2i.float_elements
    dots = coords_2i @ coords_2i.T

    off_diag_dots = dots[~np.eye(coords_2i.shape[0], dtype=bool)]
    nearest_dot = float(np.max(off_diag_dots))
    nearest_dot_err = abs(nearest_dot - 0.5 * PHI_FLOAT)

    g_2i = nx.Graph()
    g_2i.add_nodes_from(range(coords_2i.shape[0]))
    for i in range(coords_2i.shape[0]):
        for j in range(i + 1, coords_2i.shape[0]):
            if abs(float(dots[i, j]) - 0.5 * PHI_FLOAT) < 1e-7:
                g_2i.add_edge(i, j)

    degs = sorted(set(dict(g_2i.degree()).values()))

    # 1. Independent standard coordinate 600-cell
    g_std, _ = build_independent_standard_600cell_graph()
    iso_std = bool(nx.is_isomorphic(g_2i, g_std))

    # 2. Repository rcf_core SixHundredCell
    rcf_py = rcf_repo_root / "src" / "python"
    iso_rcf_poly = False
    rcf_poly_path = rcf_py / "rcf_core" / "geometry" / "polytopes" / "regular_4d.py"
    if rcf_poly_path.is_file():
        if str(rcf_py) not in sys.path:
            sys.path.insert(0, str(rcf_py))
        from rcf_core.geometry.polytopes.regular_4d import SixHundredCell  # type: ignore[import-not-found]
        p600 = SixHundredCell()
        g_poly = nx.from_numpy_array(p600.adjacency_matrix())
        iso_rcf_poly = bool(nx.is_isomorphic(g_2i, g_poly))

    # 3. Repository rcf/src/existing_python/600cell_adjacency.txt
    adj_txt_path = rcf_repo_root / "src" / "existing_python" / "600cell_adjacency.txt"
    iso_rcf_txt = False
    if adj_txt_path.is_file():
        adj_mat = np.zeros((120, 120), dtype=int)
        for line in adj_txt_path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if "(" in s and ")" in s:
                src_s, nbr_s = s.split("(")
                src = int(src_s.strip()) - 1
                for tok in nbr_s.split(","):
                    dst = int(tok.strip(" ,)")) - 1
                    adj_mat[src, dst] = 1
                    adj_mat[dst, src] = 1
        g_txt = nx.from_numpy_array(adj_mat)
        iso_rcf_txt = bool(nx.is_isomorphic(g_2i, g_txt))

    # Verify all 6 finite seeded group orders & properties
    family_verifications: dict[str, Any] = {}
    all_families_ok = True
    for fname, spec in SEEDED_GROUP_FAMILIES.items():
        g1, g2 = spec["generators_exact"]
        ha1 = round(q_half_angle_deg(g1.to_numpy()), 4)
        ha2 = round(q_half_angle_deg(g2.to_numpy()), 4)
        if spec["is_finite"]:
            tbl = get_ambient_group_table(fname)
            assert tbl is not None
            cl = tbl.initial_closure
            ok_f = (
                cl["ordinary_order"] == spec["expected_ordinary_order"]
                and cl["enlarged_order"] == spec["expected_enlarged_order"]
                and cl["central_quotient_order"] == spec["expected_quotient_order"]
            )
            all_families_ok = all_families_ok and ok_f
            family_verifications[fname] = {
                "is_finite": True,
                "ordinary_order": cl["ordinary_order"],
                "contains_minus_one": cl["contains_minus_one"],
                "enlarged_order": cl["enlarged_order"],
                "central_quotient_order": cl["central_quotient_order"],
                "ambient_table_size": tbl.size,
                "generator_half_angles_deg": [ha1, ha2],
                "verified": ok_f,
            }
        else:
            diag_inf = evaluate_subgroup_diagnostics([g1.to_numpy(), g2.to_numpy()])
            ok_inf = (not diag_inf["is_closed"]) and (diag_inf["enumerated_ordinary_count"] == 512)
            all_families_ok = all_families_ok and ok_inf
            family_verifications[fname] = {
                "is_finite": False,
                "status": diag_inf["status"],
                "is_closed": diag_inf["is_closed"],
                "enumerated_ordinary_count_at_cap": diag_inf["enumerated_ordinary_count"],
                "generator_half_angles_deg": [ha1, ha2],
                "qualification": diag_inf["qualification"],
                "verified": ok_inf,
            }

    passed = bool(
        a5_exact
        and b5_exact
        and ab3_exact
        and closure_2i["ordinary_order"] == 120
        and g_2i.number_of_nodes() == 120
        and g_2i.number_of_edges() == 720
        and degs == [12]
        and nearest_dot_err < 1e-12
        and iso_std
        and iso_rcf_poly
        and iso_rcf_txt
        and all_families_ok
    )

    return {
        "passed": passed,
        "exact_A5_eq_minus1": a5_exact,
        "exact_B5_eq_minus1": b5_exact,
        "exact_AB3_eq_minus1": ab3_exact,
        "closure_distinct_elements": closure_2i["ordinary_order"],
        "nn_graph_vertices": g_2i.number_of_nodes(),
        "nn_graph_edges": g_2i.number_of_edges(),
        "nn_graph_degrees": degs,
        "nearest_distinct_inner_product": round(nearest_dot, 12),
        "expected_phi_over_2": round(0.5 * PHI_FLOAT, 12),
        "nearest_inner_product_abs_err": nearest_dot_err,
        "isomorphic_to_rcf_SixHundredCell": iso_rcf_poly,
        "isomorphic_to_rcf_600cell_adjacency_txt": iso_rcf_txt,
        "isomorphic_to_independent_standard_600cell": iso_std,
        "rcf_reference_paths_checked": [
            str(rcf_poly_path),
            str(adj_txt_path),
            str(rcf_repo_root / "modules" / "geometry" / "discrete" / "600-cell" / "coordinates.md"),
        ],
        "seeded_group_families": family_verifications,
    }
