
#!/usr/bin/env python3
"""SIM17.6 — Root-weight adjacency, Fano transport, and OPS selection audit.

RCFT / Operational Phase Space — executable review build, 30 November 2026.
Standard-library Python >=3.10.

PREDECLARED LANES
 P0: 16D Cayley-Dickson multiplication, chosen 8+8 coordinate projector.
 P1: P0 + DECLARED SIM17.4 octavian support code and coordinate conversion.
 P2: frozen SIM14 targets (strictly diagnostic; NO P2 graph selection).

A complete OPS reconstruction, physical dynamics, selection of the arithmetic
order from the 16D algebra, and an E8->H4 projection are NOT asserted.
The 744->24 antipodal result is explicitly a CONDITIONAL filter.

Outputs a JSON truth packet when file writing is available.
Exit with nonzero status on a failed exact regression certificate.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
import json
import sys

N8 = tuple(range(8))
N16 = tuple(range(16))
IDENTITY = tuple(N8)

REPORT = {
    'sim': 'SIM17.6',
    'date': '2026-11-30',
    'version': 'research-run-1',
    'scope': 'exact finite-algebra / root-geometry experiment; no dynamics',
    'provenance': {
        'P0': '16D signed Cayley-Dickson multiplication, selected coordinate 8+8 projector',
        'P1': 'P0 plus declared octavian support code (historically SIM14/SIM17.1-dependent)',
        'P2': 'frozen SIM14/SIM16 OPS data ONLY for labeled diagnostics, not candidate selection'
    },
    'gates': {}
}


def gate(name, title, data, status='PASS', provenance='P1'):
    REPORT['gates'][name] = {
        'status': status,
        'title': title,
        'provenance': provenance,
        **data
    }
    print(f'[{name}] {status}: {title}')
    for key, val in data.items():
        if key in ('first_failure', 'witness') and val is not None:
            continue
        st = str(val)
        if len(st) > 170:
            st = st[:167] + '...'
        print('    ', key, st)


def require(condition, message):
    if not condition:
        raise AssertionError('CERTIFICATE FAILED: ' + message)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def binary_dot(a, b):
    return (a & b).bit_count() & 1


# ============================================================
# R0 — PARENT ALGEBRA
# ============================================================

def cd(i, j, n=16):
    """Exact recursive signed Cayley-Dickson convention from SIM17.5."""
    if n == 1:
        return 1, 0

    k = n // 2

    if i < k and j < k:
        return cd(i, j, k)

    if i < k and j >= k:
        s, t = cd(j-k, i, k)
        return s, t+k

    if i >= k and j < k:
        s, t = cd(i-k, j, k)
        return s * (1 if j == 0 else -1), t+k

    s, t = cd(j-k, i-k, k)
    return -s * (1 if j-k == 0 else -1), t


SIG = tuple(
    tuple(cd(i, j)[0] for j in N16)
    for i in N16
)

require(
    all(cd(i, j)[1] == (i ^ j) for i, j in product(N16, repeat=2)),
    'P0 Cayley-Dickson XOR indices'
)

require(
    all(SIG[i][0] == SIG[0][i] == 1 for i in N16),
    'P0 unit'
)

require(
    all(SIG[i][i] == -1 for i in range(1, 16)),
    'P0 imaginary squares'
)


def Pmul(i, j):
    k = i ^ j
    return ((SIG[i][j], k) if k < 8 else (0, None))


BLOCK_RANK = {}

for name, A, B in [
    ('WW', range(8), range(8)),
    ('WU', range(8), range(8, 16)),
    ('UW', range(8, 16), range(8)),
    ('UU', range(8, 16), range(8, 16))
]:
    BLOCK_RANK[name] = len({
        Pmul(i, j)[1]
        for i, j in product(A, B)
        if Pmul(i, j)[0]
    })

require(
    BLOCK_RANK == {'WW': 8, 'WU': 0, 'UW': 0, 'UU': 8},
    'P0 projected bilinear blocks'
)

require(
    all(
        SIG[8+i][8+j] == (-1 if j == 0 else 1) * SIG[j][i]
        for i, j in product(N8, N8)
    ),
    'P0 UU equals -conj(d)b'
)

gate(
    'R0',
    'Selected parent projector and projected bilinear blocks',
    {
        'parent_dimension': 16,
        'projector_rank': 8,
        'complementary_rank': 8,
        'projected_output_ranks': BLOCK_RANK,
        'projector_intrinsically_unique': False,
        'moving_parent_projector_covariance': 'NOT_TESTED_IN_THIS_EXECUTABLE'
    },
    provenance='P0'
)


# ============================================================
# R1 — OCTAVIAN ARITHMETIC, FANO SECTORS, AND ROOTS
# ============================================================

CONVERT = (0, 4, 1, 5, 7, 3, 6, 2)

OLD_SUPPORTS = (
    (0, 1, 2, 3),
    (0, 1, 4, 5),
    (0, 1, 6, 7),
    (0, 2, 4, 7),
    (0, 2, 5, 6),
    (0, 3, 4, 6),
    (0, 3, 5, 7),
    (1, 2, 4, 6),
    (1, 2, 5, 7),
    (1, 3, 4, 7),
    (1, 3, 5, 6),
    (2, 3, 4, 5),
    (2, 3, 6, 7),
    (4, 5, 6, 7)
)

SUPPORTS = frozenset(
    frozenset(CONVERT[i] for i in s)
    for s in OLD_SUPPORTS
)

FANO = frozenset(
    frozenset((0, a, b, a ^ b))
    for a, b in combinations(range(1, 8), 2)
)

RICH = FANO & SUPPORTS
PLAIN = FANO - RICH

require(
    (len(SUPPORTS), len(FANO), len(RICH), len(PLAIN)) == (14, 7, 3, 4),
    'P1 supports and distinct Fano families'
)


def mask(s):
    return sum(1 << i for i in s)


CODE = {0, 255} | {mask(s) for s in SUPPORTS}

require(
    len(CODE) == 16
    and all((a ^ b) in CODE for a, b in product(CODE, repeat=2)),
    'P1 16-word doubly-even linear support code'
)

ROOTS = set()

for i in N8:
    for v in (-2, 2):
        r = [0] * 8
        r[i] = v
        ROOTS.add(tuple(r))

for s in SUPPORTS:
    for signs in product((-1, 1), repeat=4):
        r = [0] * 8
        for i, v in zip(sorted(s), signs):
            r[i] = v
        ROOTS.add(tuple(r))

require(
    len(ROOTS) == 240 and all(dot(r, r) == 4 for r in ROOTS),
    'P1 240 norm-four doubled roots'
)

ROOTS = tuple(sorted(ROOTS))
ROOT_SET = set(ROOTS)

for r in ROOTS:
    for s in ROOTS:
        d = dot(r, s)
        require(d % 2 == 0, 'E8 reflection integrality')
        reflected = tuple(
            x - (d // 2) * y
            for x, y in zip(r, s)
        )
        require(reflected in ROOT_SET, 'E8 reflection closure')

root0 = ROOTS[0]
DOT_HIST = Counter(dot(root0, r) for r in ROOTS)

require(
    dict(DOT_HIST) == {-4: 1, -2: 56, 0: 126, 2: 56, 4: 1},
    'E8 root dot histogram'
)

GLOBAL_ADJ = {
    r: frozenset(
        s for s in ROOTS
        if r != s and dot(r, s) == 2
    )
    for r in ROOTS
}

require(
    {len(n) for n in GLOBAL_ADJ.values()} == {56},
    'full 240-root degree 56'
)


def weight_class(z):
    """Unordered pair of complementary coordinate supports in 4D."""
    idx = tuple(i for i, a in enumerate(z) if a)

    require(
        len(idx) == 2 and all(abs(z[i]) == 1 for i in idx),
        'mixed weight type'
    )

    comp = tuple(i for i in range(4) if i not in idx)
    return min(idx, comp)


def part_weights(r, idx):
    return tuple(r[i] for i in sorted(idx))


PARTITIONS = []

for H in sorted(
    (s for s in SUPPORTS if 0 in s),
    key=lambda s: tuple(sorted(s))
):
    HH = set(H)
    HC = set(N8) - HH

    require(
        frozenset(HC) in SUPPORTS,
        'complementary support code'
    )

    DA = {
        r for r in ROOTS
        if all(r[i] == 0 for i in HC)
    }

    DB = {
        r for r in ROOTS
        if all(r[i] == 0 for i in HH)
    }

    MIX = ROOT_SET - DA - DB

    require(
        (len(DA), len(DB), len(MIX)) == (24, 24, 192),
        'D4+D4 split'
    )

    require(
        all(dot(a, b) == 0 for a, b in product(DA, DB)),
        'D4 orthogonality'
    )

    mixed_blocks = defaultdict(set)

    for r in MIX:
        x = part_weights(r, HH)
        y = part_weights(r, HC)
        mixed_blocks[(weight_class(x), weight_class(y))].add(r)

    require(
        len(mixed_blocks) == 3,
        'three mixed gluing classes'
    )

    block_data = []

    for block_key, block in sorted(mixed_blocks.items()):
        WA = sorted({part_weights(r, HH) for r in block})
        WB = sorted({part_weights(r, HC) for r in block})

        require(
            (len(block), len(WA), len(WB)) == (64, 8, 8),
            '8x8 weight product'
        )

        pairs = {
            (part_weights(r, HH), part_weights(r, HC))
            for r in block
        }

        require(
            pairs == set(product(WA, WB)),
            'complete 8x8 pairing'
        )

        induced = {
            r: {
                s for s in block
                if s != r and dot(r, s) == 2
            }
            for r in block
        }

        require(
            all(len(ns) == 12 for ns in induced.values()),
            'mixed block degree12'
        )

        require(
            sum(map(len, induced.values())) // 2 == 384,
            'mixed block 384 edges'
        )

        # Literal Cartesian adjacency certificate.
        for r, s in combinations(sorted(block), 2):
            a, b = part_weights(r, HH), part_weights(r, HC)
            c, d = part_weights(s, HH), part_weights(s, HC)

            cart = (
                (a == c and dot(b, d) == 0)
                or
                (b == d and dot(a, c) == 0)
            )

            require(
                (s in induced[r]) == cart,
                'root graph literal Cartesian factorization'
            )

        for W in (WA, WB):
            require(
                all(dot(w, w) == 2 for w in W),
                'weight norm2'
            )

            require(
                all(
                    sum(dot(w, v) == 0 for v in W) == 6
                    for w in W
                ),
                'weight graph is K8 minus antipodal matching'
            )

            require(
                all(tuple(-a for a in w) in W for w in W),
                'antipodal pairing'
            )

        block_data.append({
            'key': str(block_key),
            'roots': 64,
            'factor_weights': (WA, WB),
            'root_set': frozenset(block)
        })

    PARTITIONS.append({
        'H': tuple(sorted(H)),
        'Hc': tuple(sorted(HC)),
        'is_unital_fano': H in FANO,
        'D4_count': (24, 24),
        'glue_blocks': block_data
    })

require(
    len(PARTITIONS) == 7
    and sum(p['is_unital_fano'] for p in PARTITIONS) == 3,
    'seven root partitions, only three unital Fano partitions'
)

gate(
    'R1',
    'Seven D4+D4 partitions and arithmetic/Fano provenance',
    {
        'root_count': 240,
        'root_reflection_pairs_checked': 240 * 240,
        'root_inner_product_histogram': dict(sorted(DOT_HIST.items())),
        'root_split_each': [24, 24, 64, 64, 64],
        'coordinate_root_partitions': 7,
        'unital_Fano_partitions': 3,
        'non_unital_coordinate_partitions': 4,
        'plain_Fano_subalgebras': 4,
        'rich_intersection': sorted(
            set.intersection(*map(set, RICH))
        )
    }
)


# ============================================================
# R2 — INTRINSIC ROOT-WEIGHT ADJACENCY
# ============================================================

gate(
    'R2',
    'Intrinsic E8 and mixed-block nearest-neighbor graphs',
    {
        'full_graph_degree': 56,
        'full_graph_edges': 240 * 56 // 2,
        'factor_graph': 'K_8 minus 4 antipodal edges = K_{2,2,2,2}',
        'factor_vertices': 8,
        'factor_degree': 6,
        'factor_edges': 24,
        'glue_graph': 'Cartesian product of two factor graphs',
        'glue_vertices': 64,
        'glue_degree': 12,
        'glue_edges': 384,
        'root_adjacency_doubled': 'r dot s = 2'
    },
    provenance='P1'
)


# ============================================================
# R3 — EXACT HAMILTONIAN CYCLE ENUMERATION
# ============================================================

REP_PART = next(
    p for p in PARTITIONS
    if p['H'] == (0, 1, 4, 5)
)

REP_BLOCK = REP_PART['glue_blocks'][0]
W = REP_BLOCK['factor_weights'][0]

require(len(W) == 8, 'reference factor size')

ANTI = tuple(
    W.index(tuple(-a for a in w))
    for w in W
)

require(
    all(ANTI[ANTI[i]] == i and ANTI[i] != i for i in N8),
    'four antipodal pairs'
)

EDGES_W = frozenset(
    (i, j)
    for i, j in combinations(N8, 2)
    if dot(W[i], W[j]) == 0
)

require(
    len(EDGES_W) == 24,
    'reference weight graph edges'
)


def cyc_edges(c):
    return frozenset(
        tuple(sorted((c[i], c[(i+1) % 8])))
        for i in N8
    )


def is_cycle(c):
    return all(
        tuple(sorted((c[i], c[(i+1) % 8]))) in EDGES_W
        for i in N8
    )


CYCLES = {
    cyc_edges((0,) + tail): (0,) + tail
    for tail in permutations(range(1, 8))
    if tail[0] < tail[-1]
    and is_cycle((0,) + tail)
}

require(
    len(CYCLES) == 744,
    '744 undirected Hamiltonian cycles'
)

analytic = sum(
    (-1)**k * comb(4, k) * 2**k * factorial(7-k)
    for k in range(5)
) // 2

require(
    analytic == 744,
    'independent inclusion-exclusion count'
)


def is_anti_halfturn(c):
    return all(
        c[(i+4) % 8] == ANTI[c[i]]
        for i in N8
    )


ANTI_CYCLES = {
    e: c
    for e, c in CYCLES.items()
    if is_anti_halfturn(c)
}

require(
    len(ANTI_CYCLES) == 24,
    '24 antipodal half-turn cycles'
)

PAIRS = sorted({
    tuple(sorted((i, ANTI[i])))
    for i in N8
})

require(
    len(PAIRS) == 4,
    'antipodal pair partition'
)

AUT = []

for pair_order in permutations(range(4)):
    for flips in product((0, 1), repeat=4):
        perm = [None] * 8

        for k, (a, b) in enumerate(PAIRS):
            dst = PAIRS[pair_order[k]]
            perm[a] = dst[flips[k]]
            perm[b] = dst[1-flips[k]]

        AUT.append(tuple(perm))

require(
    len(set(AUT)) == 384,
    'full cross-polytope graph aut group size384'
)


def image_edges(e, q):
    return frozenset(
        tuple(sorted((q[a], q[b])))
        for a, b in e
    )


unseen = set(CYCLES)
orbits = []
anti_orbits = []

while unseen:
    seed = next(iter(unseen))
    orb = {
        image_edges(seed, q)
        for q in AUT
    }

    require(
        orb <= set(CYCLES),
        'automorphism preserves cycles'
    )

    require(
        orb <= unseen,
        'orbits disjoint'
    )

    if seed in ANTI_CYCLES:
        anti_orbits.append(len(orb))

    unseen -= orb
    orbits.append(len(orb))

require(
    sorted(orbits) == [24, 48, 96, 96, 96, 192, 192],
    'seven cycle orbits'
)

require(
    anti_orbits == [24],
    'antipodal cycles are one orbit'
)

gate(
    'R3',
    'Hamiltonian eight-cycle census and full graph automorphism orbits',
    {
        'cycle_count': len(CYCLES),
        'inclusion_exclusion_check': analytic,
        'orbit_sizes': sorted(orbits),
        'graph_automorphisms': len(AUT),
        'antipodal_halfturn_cycles': len(ANTI_CYCLES),
        'antipodal_orbit_size': anti_orbits[0],
        'note': (
            '744->24 is CONDITIONAL; no proof that '
            'OPS requires half-turn antipodality'
        )
    }
)


# ============================================================
# F1 — SIGNED OCTONION AUTOMORPHISMS
# ============================================================

def lin_from_cols(cols, x):
    return (
        (cols[0] if x & 1 else 0)
        ^ (cols[1] if x & 2 else 0)
        ^ (cols[2] if x & 4 else 0)
    )


GL = {
    tuple(
        lin_from_cols((a, b, c), x)
        for x in N8
    )
    for a, b, c in product(range(1, 8), repeat=3)
    if b != a and c not in (a, b, a ^ b)
}

Q = {
    q for q in GL
    if q[4] == 4
}

require(
    (len(GL), len(Q)) == (168, 24),
    'source conditional 24-element Q'
)

require(
    all(
        {
            frozenset(q[i] for i in h)
            for h in SUPPORTS
        } == SUPPORTS
        for q in Q
    ),
    'Q preserves declared code support family'
)


def chi(t):
    return tuple(
        1 - 2 * binary_dot(t, x)
        for x in N8
    )


def signed_auto(q, s):
    return all(
        SIG[i][j] * s[i ^ j]
        == s[i] * s[j] * SIG[q[i]][q[j]]
        for i, j in product(N8, repeat=2)
    )


LIFTS = {}

for q in sorted(Q):
    choices = []

    for bitset in range(128):
        signs = (1,) + tuple(
            -1 if bitset >> (i-1) & 1 else 1
            for i in range(1, 8)
        )

        if signed_auto(q, signs):
            choices.append(signs)

    require(
        len(choices) == 8,
        '8 signed autos per Q element'
    )

    LIFTS[q] = tuple(sorted(choices))

require(
    sum(map(len, LIFTS.values())) == 192,
    '192 signed arithmetic-preserving octonion autos'
)


def pcompose(a, b):
    return tuple(
        a[b[i]]
        for i in N8
    )


def pinverse(p):
    q = [0] * 8

    for i, j in enumerate(p):
        q[j] = i

    return tuple(q)


def mcompose(g, h):
    pg, sg = g
    ph, sh = h

    return (
        tuple(pg[ph[i]] for i in range(len(ph))),
        tuple(
            sh[i] * sg[ph[i]]
            for i in range(len(ph))
        )
    )


def minverse(g):
    p, s = g
    q = pinverse(p)

    return q, tuple(
        s[q[i]]
        for i in range(len(p))
    )


def T(a):
    return (
        tuple(x ^ a for x in N8),
        (1,) * 8
    )


def conjugate_shear(q, s):
    G = (q, s)
    GI = minverse(G)
    out = []

    for v in N8:
        perm, sign = mcompose(
            mcompose(G, T(v)),
            GI
        )

        require(
            perm == T(q[v])[0],
            'shear conjugation permutation'
        )

        scalar = sign[0]

        t = next(
            (
                t for t in N8
                if chi(t) == tuple(
                    z * scalar for z in sign
                )
            ),
            None
        )

        require(
            t is not None,
            'shear sign is a character up to global scalar'
        )

        out.append(t)

    return tuple(out)


F = {
    q: conjugate_shear(q, LIFTS[q][0])
    for q in Q
}

require(
    all(
        conjugate_shear(q, s) == F[q]
        for q in Q
        for s in LIFTS[q]
    ),
    'shear independent of signed lift'
)


def dual(q, t):
    inv = pinverse(q)

    return next(
        u for u in N8
        if all(
            binary_dot(u, x) == binary_dot(t, inv[x])
            for x in N8
        )
    )


def rho(q, v, t):
    return q[v], dual(q, t) ^ F[q][v]


require(
    all(
        binary_dot(t, w) ^ binary_dot(u, v)
        ==
        (
            binary_dot(rho(q, v, t)[1], rho(q, w, u)[0])
            ^
            binary_dot(rho(q, w, u)[1], rho(q, v, t)[0])
        )
        for q in Q
        for v, t, w, u in product(N8, repeat=4)
    ),
    'Q preserves binary symplectic pairing'
)


def linear_B(a, b, c):
    return tuple(
        lin_from_cols((a, b, c), x)
        for x in N8
    )


SPLITS = 0

for a, b, c in product(N8, repeat=3):
    B = linear_B(a, b, c)

    if all(
        F[q][v]
        ==
        (B[q[v]] ^ dual(q, B[v]))
        for q in Q
        for v in N8
    ):
        SPLITS += 1

require(
    SPLITS == 0,
    'nonsplit module: 512 linear sections fail'
)

gate(
    'F1',
    'Signed octonion automorphisms and nonsplit binary symplectic module',
    {
        'Q_order': len(Q),
        'signed_automorphisms': sum(map(len, LIFTS.values())),
        'signed_lifts_per_Q': 8,
        'nonsplit_linear_sections': SPLITS,
        'binary_phase_space_labels': 64,
        'binary_form_invariant': True,
        'warning': (
            'binary 6D form is not '
            'the frozen real 8D Omega'
        )
    }
)


# ============================================================
# F2 — SIGNED p CLASSIFICATION
# ============================================================

RICH_INTERSECTION = set.intersection(
    *(set(x) for x in RICH)
)

require(
    RICH_INTERSECTION == {0, 4},
    'common arithmetic-rich direction'
)

common_translations = [
    a for a in N8
    if all(
        {x ^ a for x in h} == set(h)
        for h in RICH
    )
]

require(
    common_translations == [0, 4],
    'only nonzero common rich-sector translation is 4'
)

A_TRANSLATION = 4

SIGNED_LIFTS = []
SQ_HIST = Counter()
ROOT_PRES = 0

for bitset in range(256):
    s = tuple(
        -1 if (bitset >> i) & 1 else 1
        for i in N8
    )

    psq = {
        s[x] * s[x ^ A_TRANSLATION]
        for x in N8
    }

    square = (
        '+I' if psq == {1}
        else '-I' if psq == {-1}
        else 'mixed'
    )

    SQ_HIST[square] += 1
    SIGNED_LIFTS.append((s, square))

    preserve = True

    for h in SUPPORTS:
        if frozenset(
            x ^ A_TRANSLATION for x in h
        ) not in SUPPORTS:
            preserve = False
            break

    if preserve:
        ROOT_PRES += 1

require(
    SQ_HIST == {'+I': 16, '-I': 16, 'mixed': 224},
    'signed p lifts exact squares'
)

LEFT_4 = tuple(
    SIG[4][x]
    for x in N8
)

require(
    any(
        s == LEFT_4 and sq == '-I'
        for s, sq in SIGNED_LIFTS
    ),
    'octonionic imaginary left multiplication is signed, square -I'
)

gate(
    'F2',
    'Arithmetic-rich p direction and exhaustive signed-lift classification',
    {
        'rich_sectors': [
            sorted(s)
            for s in sorted(
                RICH,
                key=lambda h: tuple(sorted(h))
            )
        ],
        'common_translation_directions': common_translations,
        'unsigned_candidate_direction': 4,
        'all_signed_lifts': 256,
        'square_class_counts': dict(SQ_HIST),
        'root_support_preserving_signed_lifts': ROOT_PRES,
        'left_e4_square': '-I',
        'p_derived_from_parent_only': False
    }
)


# ============================================================
# F3 — QUATERNIONIC-SECTOR BILINEAR PRODUCTS
# ============================================================

FANO_LIST = sorted(
    FANO,
    key=lambda h: tuple(sorted(h))
)

PAIR_REPORT = []

for i, H in enumerate(FANO_LIST):
    for j, K in enumerate(FANO_LIST):

        outputs = {
            a ^ b
            for a, b in product(H, K)
        }

        rank = len(outputs)

        require(
            rank == (4 if i == j else 8),
            'quaternionic product image rank'
        )

        projected = []

        for z, C in enumerate(FANO_LIST):
            kept = len(outputs & set(C))
            leak = len(outputs - set(C))

            projected.append({
                'output_sector': z,
                'retained_rank': kept,
                'leakage_rank': leak
            })

        PAIR_REPORT.append({
            'input_sectors': [i, j],
            'image_rank': rank,
            'projected_ranks': projected
        })

require(
    len(PAIR_REPORT) == 49,
    '49 Fano bilinear sector pairs'
)


def associator_basis(i, j, k):
    ab = i ^ j
    bc = j ^ k

    return (
        SIG[i][j] * SIG[ab][k]
        -
        SIG[j][k] * SIG[i][bc]
    )


require(
    all(
        associator_basis(i, j, k) == 0
        for H in FANO_LIST
        for i, j, k in product(H, repeat=3)
    ),
    'all seven quaternionic Fano sectors associative'
)

rich_status = Counter(
    x['image_rank']
    for x in PAIR_REPORT
)

leak_summary = Counter(
    (r['retained_rank'], r['leakage_rank'])
    for x in PAIR_REPORT
    for r in x['projected_ranks']
)

gate(
    'F3',
    '49 quaternionic-sector product ranks and exact output leakage',
    {
        'sector_pairs': 49,
        'image_rank_histogram': dict(sorted(rich_status.items())),
        'output_projection_rank_pair_histogram': {
            str(k): v
            for k, v in sorted(leak_summary.items())
        },
        'full_sector_pair_table': PAIR_REPORT,
        'all_quaternionic_sectors_associative': True
    }
)


# ============================================================
# F4 — REPRESENTATION BRIDGE AND OBSTRUCTIONS
# ============================================================

def root_image(q, r):
    z = [0] * 8

    for i, a in enumerate(r):
        z[q[i]] = a

    return tuple(z)


PART_H = frozenset(REP_PART['H'])

PART_STAB = sorted(
    q for q in Q
    if frozenset(q[i] for i in PART_H) == PART_H
)

require(
    len(PART_STAB) == 8,
    'chosen rich D4 partition Q stabilizer size8'
)

blockset = REP_BLOCK['root_set']

BLOCK_STAB = sorted(
    q for q in PART_STAB
    if {
        root_image(q, r)
        for r in blockset
    } == set(blockset)
)

require(
    BLOCK_STAB,
    'glue block has identity stabilizer'
)

W_IDX = {
    w: i
    for i, w in enumerate(W)
}

H_SORT = tuple(sorted(PART_H))


def action_on_first(q):
    out = []

    for w in W:
        full = [0] * 8

        for pos, value in zip(H_SORT, w):
            full[pos] = value

        moved = root_image(q, tuple(full))
        neww = tuple(
            moved[pos]
            for pos in H_SORT
        )

        require(
            neww in W_IDX,
            'block-stabilizer factor action closed'
        )

        out.append(W_IDX[neww])

    return tuple(out)


BLOCK_ACTION = [
    action_on_first(q)
    for q in BLOCK_STAB
]

require(
    all(
        {
            tuple(sorted((g[i], g[j])))
            for i, j in EDGES_W
        } == EDGES_W
        for g in BLOCK_ACTION
    ),
    'block stabilizer acts by graph automorphisms'
)

FIXED_MISMATCH = []

for q in BLOCK_STAB:
    fix_roots = sum(
        root_image(q, r) == r
        for r in blockset
    )

    fix_binary = sum(
        rho(q, v, t) == (v, t)
        for v, t in product(N8, repeat=2)
    )

    if fix_roots != fix_binary:
        FIXED_MISMATCH.append({
            'basis_images': [q[1], q[2], q[4]],
            'fixed_roots': fix_roots,
            'fixed_binary': fix_binary
        })

bridge_status = (
    'OBSTRUCTED_FOR_THIS_ACTION'
    if FIXED_MISMATCH
    else 'OPEN'
)

gate(
    'F4',
    'Representation bridge: stabilizer action and fixed-point obstruction',
    {
        'rich_partition_Q_stabilizer_order': len(PART_STAB),
        'chosen_glue_block_Q_stabilizer_order': len(BLOCK_STAB),
        'fixed_point_mismatch_count': len(FIXED_MISMATCH),
        'first_failure': (
            FIXED_MISMATCH[0]
            if FIXED_MISMATCH
            else None
        ),
        'specific_Q_set_bijection_status': bridge_status,
        'global_transported_family_bridge': 'NOT_TESTED',
        'linear_or_symplectic_intertwiner': 'NOT_TESTED'
    },
    status='PASS' if FIXED_MISMATCH else 'OPEN'
)


# ============================================================
# R5 — ANTIPODALITY AND STABILIZER NEGATIVE CONTROL
# ============================================================

INVARIANT_CYCLES = {
    c for c in CYCLES
    if all(
        image_edges(c, g) == c
        for g in BLOCK_ACTION
    )
}

INVARIANT_ANTI = (
    INVARIANT_CYCLES & set(ANTI_CYCLES)
)

SECOND_W = REP_BLOCK['factor_weights'][1]

SECOND_IDX = {
    w: i
    for i, w in enumerate(SECOND_W)
}

HC_SORT = tuple(sorted(REP_PART['Hc']))


def action_on_second(q):
    out = []

    for w in SECOND_W:
        full = [0] * 8

        for pos, value in zip(HC_SORT, w):
            full[pos] = value

        moved = root_image(q, tuple(full))

        neww = tuple(
            moved[pos]
            for pos in HC_SORT
        )

        require(
            neww in SECOND_IDX,
            'second-factor block-stabilizer action closed'
        )

        out.append(SECOND_IDX[neww])

    return tuple(out)


SECOND_ACTION = [
    action_on_second(q)
    for q in BLOCK_STAB
]

SECOND_EDGES = frozenset(
    (i, j)
    for i, j in combinations(N8, 2)
    if dot(SECOND_W[i], SECOND_W[j]) == 0
)


def second_cycle_edges(c):
    return frozenset(
        tuple(sorted((c[i], c[(i+1) % 8])))
        for i in N8
    )


SECOND_CYCLES = {
    second_cycle_edges(c): c
    for tail in permutations(range(1, 8))
    for c in [(0,) + tail]
    if tail[0] < tail[-1]
    and all(
        tuple(sorted((c[i], c[(i+1) % 8]))) in SECOND_EDGES
        for i in N8
    )
}

require(
    len(SECOND_CYCLES) == 744,
    'second weight factor also has 744 cycles'
)

SECOND_FIXED = {
    e for e in SECOND_CYCLES
    if all(
        image_edges(e, g) == e
        for g in SECOND_ACTION
    )
}

SECOND_ANTI = {
    e for e, c in SECOND_CYCLES.items()
    if all(
        SECOND_W[c[(i+4) % 8]]
        ==
        tuple(-a for a in SECOND_W[c[i]])
        for i in N8
    )
}

require(
    len(SECOND_ANTI) == 24,
    'second factor antipodal class'
)

require(
    len(SECOND_FIXED) == 0,
    'second factor full block stabilizer has no invariant cycle'
)

gate(
    'R5',
    'Antipodality and glue-block stabilizer: negative control',
    {
        'antipodal_cycles_per_factor': 24,
        'factor_A_cycles_fixed_by_entire_block_stabilizer': len(INVARIANT_CYCLES),
        'factor_B_cycles_fixed_by_entire_block_stabilizer': len(SECOND_FIXED),
        'factor_A_antipodal_cycles_fixed': len(INVARIANT_ANTI),
        'factor_B_antipodal_cycles_fixed': len(SECOND_FIXED & SECOND_ANTI),
        'full_stabilizer_invariance_as_operational_law':
            'UNJUSTIFIED / EXCLUDES ALL FACTOR B CYCLES',
        'root_antipode_equals_frozen_h': 'NOT_TESTED'
    },
    status='PASS'
)


# ============================================================
# R4 — JOINT CYCLE SELECTION
# ============================================================

gate(
    'R4',
    'Joint geometric/algebraic cycle filtering',
    {
        'geometric_cycle_candidates': 744,
        'antipodal_conditional_candidates': 24,
        'SIM17_5_arithmetic_rich_cycle_candidates': 24,
        'justified_label_map_from_root_weights_to_binary_cycle_carrier': False,
        'common_cycle_intersection': 'NOT_TESTED',
        'actual_joint_selection': 'OPEN'
    },
    status='OPEN'
)


# ============================================================
# F5 — PARENT NECESSITY AND SIM17.5 REGRESSION
# ============================================================

def edges_of_perm(q):
    return frozenset(
        tuple(sorted((x, q[x])))
        for x in N8
    )


def connected_cycle(e):
    if len(e) != 8:
        return False

    n = {
        i: set()
        for i in N8
    }

    for a, b in e:
        n[a].add(b)
        n[b].add(a)

    if any(len(n[x]) != 2 for x in N8):
        return False

    reach = {0}
    stack = [0]

    while stack:
        for j in n[stack.pop()]:
            if j not in reach:
                reach.add(j)
                stack.append(j)

    return len(reach) == 8


RECORDS = []

for q, a, b in product(
    sorted(Q),
    range(1, 8),
    range(1, 8)
):
    g = tuple(q[x] ^ a for x in N8)
    t = tuple(x ^ b for x in N8)

    if any(g[x] == x or g[g[x]] != x for x in N8):
        continue

    ea = edges_of_perm(g)
    eb = edges_of_perm(t)

    if (
        len(ea) != 4
        or len(eb) != 4
        or ea & eb
        or not connected_cycle(ea | eb)
    ):
        continue

    RECORDS.append((q, a, b))

require(
    len(RECORDS) == 72,
    'SIM17.5 72 graph operator tuples'
)


def monomial_left(a):
    return (
        tuple(i ^ a for i in N16),
        tuple(SIG[a][i] for i in N16)
    )


def monomial_right(a):
    return (
        tuple(i ^ a for i in N16),
        tuple(SIG[i][a] for i in N16)
    )


def parent_lift(q, s):
    return (
        tuple(q[i & 7] + (i & 8) for i in N16),
        tuple(s[i & 7] for i in N16)
    )


def forced_C(A, B):
    perm = []
    sgn = []

    for i in N8:
        ai = A[0][i]
        bi = B[0][0]
        k = ai ^ bi

        if k >= 8:
            return None

        perm.append(k)
        sgn.append(
            A[1][i]
            * B[1][0]
            * SIG[ai][bi]
        )

    return tuple(perm), tuple(sgn)


def defect_rows(A, B, C, left_idxs, right_idxs):
    rows = []
    first = None
    passed = 0

    for i in left_idxs:
        for j in right_idxs:
            left_idx = A[0][i] ^ B[0][j]

            left_s = (
                A[1][i]
                * B[1][j]
                * SIG[A[0][i]][B[0][j]]
            )

            out_idx = i ^ j
            out_s = SIG[i][j]

            r = [0] * 8

            if left_idx < 8:
                r[left_idx] += left_s

            if out_idx < 8:
                r[C[0][out_idx]] -= (
                    out_s * C[1][out_idx]
                )

            if any(r):
                rows.append(tuple(r))

                if first is None:
                    first = [i, j]
            else:
                passed += 1

    return passed, rows, first


def qrank(rows):
    """Exact rational Gaussian elimination."""
    pivots = {}

    for row in rows:
        a = [
            Fraction(x)
            for x in row
        ]

        for k, b in sorted(pivots.items()):
            if a[k]:
                factor = a[k]
                a = [
                    z - factor * w
                    for z, w in zip(a, b)
                ]

        nz = next(
            (k for k, x in enumerate(a) if x),
            None
        )

        if nz is not None:
            factor = a[nz]

            pivots[nz] = [
                z / factor
                for z in a
            ]

    return len(pivots)


STATS = {
    key: {
        'tested': 0,
        'WW_pass': 0,
        'full_pass': 0,
        'parent_only_exclusions': 0,
        'WW_rank_hist': Counter(),
        'UU_rank_hist': Counter(),
        'first_failure': None
    }
    for key in ('LL', 'LR', 'RL', 'RR')
}

for q, a, b in RECORDS:
    for s in LIFTS[q]:
        S = parent_lift(q, s)

        for mode in STATS:
            A = mcompose(
                (
                    monomial_left(a)
                    if mode[0] == 'L'
                    else monomial_right(a)
                ),
                S
            )

            B = (
                monomial_left(b)
                if mode[1] == 'L'
                else monomial_right(b)
            )

            C = forced_C(A, B)

            require(
                C is not None,
                'forced output operator exists'
            )

            pw, rw, fw = defect_rows(
                A, B, C, N8, N8
            )

            pu, ru, fu = defect_rows(
                A, B, C,
                range(8, 16),
                range(8, 16)
            )

            d = STATS[mode]
            d['tested'] += 1

            rww = qrank(rw)
            ruu = qrank(ru)

            d['WW_rank_hist'][rww] += 1
            d['UU_rank_hist'][ruu] += 1

            if pw == 64:
                d['WW_pass'] += 1

            if pw == 64 and pu < 64:
                d['parent_only_exclusions'] += 1

            if pw == 64 and pu == 64:
                d['full_pass'] += 1

            if d['first_failure'] is None and (pw < 64 or pu < 64):
                d['first_failure'] = {
                    'a': a,
                    'b': b,
                    'q_basis_images': [q[1], q[2], q[4]],
                    'WW_first_failure': fw,
                    'UU_first_failure': fu,
                    'WW_rank': rww,
                    'UU_rank': ruu
                }

require(
    sum(d['tested'] for d in STATS.values()) == 2304,
    '2,304 family census'
)

require(
    all(
        d['WW_pass']
        == d['full_pass']
        == d['parent_only_exclusions']
        == 0
        for d in STATS.values()
    ),
    'SIM17.5 strict autotopism negative regression'
)

# Positive control: signed algebra automorphisms.

for q in sorted(Q):
    A = parent_lift(q, LIFTS[q][0])
    C = (
        tuple(A[0][:8]),
        tuple(A[1][:8])
    )

    require(
        defect_rows(A, A, C, N8, N8)[0] == 64,
        'WW positive automorphism control'
    )

    require(
        defect_rows(
            A, A, C,
            range(8, 16),
            range(8, 16)
        )[0] == 64,
        'UU positive automorphism control'
    )

STATS_OUT = {
    k: {
        **{
            kk: vv
            for kk, vv in d.items()
            if not isinstance(vv, Counter)
        },
        'WW_rank_hist': dict(
            sorted(d['WW_rank_hist'].items())
        ),
        'UU_rank_hist': dict(
            sorted(d['UU_rank_hist'].items())
        )
    }
    for k, d in STATS.items()
}

gate(
    'F5',
    'Matched octonionic vs 16D-parent strict projected autotopisms',
    {
        'by_operator_mode': STATS_OUT,
        'total_operator_triples': 2304,
        'strict_parent_only_exclusion_count': 0,
        'parent_specific_admissibility_demonstrated': False,
        'limitation': (
            'No WW survivors in this frozen family; '
            'complement cannot separate survivors'
        )
    },
    status='PASS',
    provenance='P0+P1'
)


# ============================================================
# S1 — REAL ALTERNATING FORM CLASSIFICATION
# ============================================================

INDEX_PAIRS = tuple(combinations(N8, 2))

INDEX = {
    x: i
    for i, x in enumerate(INDEX_PAIRS)
}


def equation_rank_for_signed_shift(signs, chi_sign):
    rows = []

    for i, j in INDEX_PAIRS:
        p, q = i ^ 4, j ^ 4
        r = [0] * 28

        order = 1 if p < q else -1

        r[INDEX[tuple(sorted((p, q)))]] += (
            signs[i] * signs[j] * order
        )

        r[INDEX[(i, j)]] -= chi_sign

        rows.append(tuple(r))

    return qrank(rows)


def natural_nonzero_form(s, d):
    """
    For uniform A^2=d*I, the pairing x with x+4
    has A^T Omega A=(-d)Omega.
    """
    Om = [
        [0] * 8
        for _ in N8
    ]

    for i in N8:
        j = i ^ 4

        if i < j:
            Om[i][j] = 1
            Om[j][i] = -1

    for i, j in product(N8, repeat=2):
        require(
            s[i] * s[j] * Om[i ^ 4][j ^ 4]
            == -d * Om[i][j],
            'constructed nondegenerate signed pairing transformation'
        )

    return True


FORM_REPORT = Counter()

for s, square in SIGNED_LIFTS:
    if square == 'mixed':
        continue

    for sign in (1, -1):
        dimension = (
            28 - equation_rank_for_signed_shift(s, sign)
        )

        FORM_REPORT[
            (square, sign, dimension)
        ] += 1

    d = 1 if square == '+I' else -1

    require(
        natural_nonzero_form(s, d),
        'nondegenerate witness exists'
    )

gate(
    'S1',
    'Exact 28-parameter alternating-form families for candidate p lifts',
    {
        'tested_signed_lifts': 32,
        'skew_parameters': 28,
        'invariance_dimension_histogram': {
            str(k): v
            for k, v in sorted(FORM_REPORT.items())
        },
        'uniform_square_lifts_have_non_degenerate_signed_pairing': True,
        'complete_joint_survivor_operator_family': 'UNAVAILABLE',
        'claim_limit': (
            'This is a single-operation conditional classification; '
            'not real Omega selection'
        )
    },
    status='PASS'
)


# ============================================================
# S2 — HELD-OUT OPS ACCEPTANCE
# ============================================================

ORIG_P = (1, 0, 3, 2, 5, 4, 7, 6)
ORIG_H = (7, 6, 5, 4, 3, 2, 1, 0)
ORIG_S = (2, 3, 0, 1, 6, 7, 4, 5)

FROZEN_EDGES = {
    (0, 1),
    (0, 2),
    (1, 3),
    (2, 4),
    (3, 5),
    (4, 6),
    (5, 7),
    (6, 7)
}

DIRECTIONS = {}

for key, g in (
    ('p', ORIG_P),
    ('h', ORIG_H),
    ('s_omega', ORIG_S)
):
    diffs = {
        CONVERT[i] ^ CONVERT[g[i]]
        for i in N8
    }

    require(
        len(diffs) == 1,
        'original OPS involutions are binary translations'
    )

    DIRECTIONS[key] = next(iter(diffs))

require(
    DIRECTIONS == {
        'p': 4,
        'h': 2,
        's_omega': 1
    },
    'held-out OPS translation fingerprint'
)

gate(
    'S2',
    'Held-out OPS acceptance and remaining gap',
    {
        'converted_frozen_directions': DIRECTIONS,
        'conditional_p_direction_matches_frozen': DIRECTIONS['p'] == 4,
        'root_antipodality_independently_identifies_frozen_h': False,
        'independent_weight_to_OPS_vertex_map': False,
        'derived_signed_real_Omega': False,
        'derived_labeled_C8': False,
        'unique_complete_OPS_selection': False,
        'SIM16_Jt_derived': False
    },
    status='OPEN',
    provenance='P2'
)


# ============================================================
# DOWNSTREAM — SIM15 / BENJAMIN
# ============================================================

gate(
    'H',
    'H4 and Benjamin X15/X40 downstream interface',
    {
        'E8_to_H4_operational_projection': 'NOT_CONSTRUCTED',
        'X15_X40_holonomy_transport': 'NOT_TESTED',
        'downstream_results_used_for_upstream_selection': False
    },
    status='NOT_TESTED',
    provenance='P3'
)


# ============================================================
# FINAL TRUTH PACKET
# ============================================================

REPORT['summary'] = {
    'root_geometry_certified': True,
    'root_factor_graph': 'K_{2,2,2,2}',
    'root_weight_cycles': 744,
    'antipodal_halfturn_cycles_conditional': 24,
    'Fano_rich_unital_factors': 3,
    'D4_plus_D4_partitions': 7,
    'candidate_unsigned_p_direction_conditional': 4,
    'p_signed_lifts_classified': 256,
    'binary_module_nonsplit': True,
    'parent_specific_selection_established': False,
    'unconditional_cycle_admissibility_rule_established': False,
    'unique_ops_reconstruction': False,
    'overall_verdict': (
        'ROOT GEOMETRY + ALGEBRA CERTIFIED; '
        'JOINT SELECTION REMAINS OPEN'
    )
}

print('\n' + '=' * 78)
print('SIM17.6 — COMPLETED EXACT FINITE RESEARCH RUN')
print('VERDICT:', REPORT['summary']['overall_verdict'])

if '--print-full-json' in sys.argv:
    print(
        'TRUTH_PACKET_JSON='
        + json.dumps(
            REPORT,
            sort_keys=True,
            separators=(',', ':')
        )
    )
else:
    print(
        'TRUTH_PACKET_SUMMARY_JSON='
        + json.dumps(REPORT['summary'], sort_keys=True)
    )

# Compatible with both a standalone Python script and inline Run cells.
if '--no-write' not in sys.argv:
    outfile = (
        Path(__file__).resolve().with_name('SIM17.6_Truth_Packet.json')
        if '__file__' in globals()
        else Path.cwd() / 'SIM17.6_Truth_Packet.json'
    )

    try:
        outfile.write_text(
            json.dumps(REPORT, sort_keys=True, indent=2) + '\n',
            encoding='utf-8'
        )
        print('WROTE:', str(outfile))
    except OSError as exc:
        print('WARNING: could not write JSON artifact:', exc)



"""

Results:


[R0] PASS: Selected parent projector and projected bilinear blocks
     parent_dimension 16
     projector_rank 8
     complementary_rank 8
     projected_output_ranks {'WW': 8, 'WU': 0, 'UW': 0, 'UU': 8}
     projector_intrinsically_unique False
     moving_parent_projector_covariance NOT_TESTED_IN_THIS_EXECUTABLE
[R1] PASS: Seven D4+D4 partitions and arithmetic/Fano provenance
     root_count 240
     root_reflection_pairs_checked 57600
     root_inner_product_histogram {-4: 1, -2: 56, 0: 126, 2: 56, 4: 1}
     root_split_each [24, 24, 64, 64, 64]
     coordinate_root_partitions 7
     unital_Fano_partitions 3
     non_unital_coordinate_partitions 4
     plain_Fano_subalgebras 4
     rich_intersection [0, 4]
[R2] PASS: Intrinsic E8 and mixed-block nearest-neighbor graphs
     full_graph_degree 56
     full_graph_edges 6720
     factor_graph K_8 minus 4 antipodal edges = K_{2,2,2,2}
     factor_vertices 8
     factor_degree 6
     factor_edges 24
     glue_graph Cartesian product of two factor graphs
     glue_vertices 64
     glue_degree 12
     glue_edges 384
     root_adjacency_doubled r dot s = 2
[R3] PASS: Hamiltonian eight-cycle census and full graph automorphism orbits
     cycle_count 744
     inclusion_exclusion_check 744
     orbit_sizes [24, 48, 96, 96, 96, 192, 192]
     graph_automorphisms 384
     antipodal_halfturn_cycles 24
     antipodal_orbit_size 24
     note 744->24 is CONDITIONAL; no proof that OPS requires half-turn antipodality
[F1] PASS: Signed octonion automorphisms and nonsplit binary symplectic module
     Q_order 24
     signed_automorphisms 192
     signed_lifts_per_Q 8
     nonsplit_linear_sections 0
     binary_phase_space_labels 64
     binary_form_invariant True
     warning binary 6D form is not the frozen real 8D Omega
[F2] PASS: Arithmetic-rich p direction and exhaustive signed-lift classification
     rich_sectors [[0, 1, 4, 5], [0, 2, 4, 6], [0, 3, 4, 7]]
     common_translation_directions [0, 4]
     unsigned_candidate_direction 4
     all_signed_lifts 256
     square_class_counts {'+I': 16, 'mixed': 224, '-I': 16}
     root_support_preserving_signed_lifts 256
     left_e4_square -I
     p_derived_from_parent_only False
[F3] PASS: 49 quaternionic-sector product ranks and exact output leakage
     sector_pairs 49
     image_rank_histogram {4: 7, 8: 42}
     output_projection_rank_pair_histogram {'(2, 2)': 42, '(4, 0)': 7, '(4, 4)': 294}
     full_sector_pair_table [{'input_sectors': [0, 0], 'image_rank': 4, 'projected_ranks': [{'output_sector': 0, 'retained_rank': 4, 'leakage_rank': 0}, {'output_sector': 1, 'retained_rank': 2, '...
     all_quaternionic_sectors_associative True
[F4] PASS: Representation bridge: stabilizer action and fixed-point obstruction
     rich_partition_Q_stabilizer_order 8
     chosen_glue_block_Q_stabilizer_order 4
     fixed_point_mismatch_count 3
     specific_Q_set_bijection_status OBSTRUCTED_FOR_THIS_ACTION
     global_transported_family_bridge NOT_TESTED
     linear_or_symplectic_intertwiner NOT_TESTED
[R5] PASS: Antipodality and glue-block stabilizer: negative control
     antipodal_cycles_per_factor 24
     factor_A_cycles_fixed_by_entire_block_stabilizer 744
     factor_B_cycles_fixed_by_entire_block_stabilizer 0
     factor_A_antipodal_cycles_fixed 24
     factor_B_antipodal_cycles_fixed 0
     full_stabilizer_invariance_as_operational_law UNJUSTIFIED / EXCLUDES ALL FACTOR B CYCLES
     root_antipode_equals_frozen_h NOT_TESTED
[R4] OPEN: Joint geometric/algebraic cycle filtering
     geometric_cycle_candidates 744
     antipodal_conditional_candidates 24
     SIM17_5_arithmetic_rich_cycle_candidates 24
     justified_label_map_from_root_weights_to_binary_cycle_carrier False
     common_cycle_intersection NOT_TESTED
     actual_joint_selection OPEN
[F5] PASS: Matched octonionic vs 16D-parent strict projected autotopisms
     by_operator_mode {'LL': {'tested': 576, 'WW_pass': 0, 'full_pass': 0, 'parent_only_exclusions': 0, 'first_failure': {'a': 4, 'b': 2, 'q_basis_images': [1, 3, 4], 'WW_first_failure': [0...
     total_operator_triples 2304
     strict_parent_only_exclusion_count 0
     parent_specific_admissibility_demonstrated False
     limitation No WW survivors in this frozen family; complement cannot separate survivors
[S1] PASS: Exact 28-parameter alternating-form families for candidate p lifts
     tested_signed_lifts 32
     skew_parameters 28
     invariance_dimension_histogram {"('+I', -1, 16)": 16, "('+I', 1, 12)": 16, "('-I', -1, 12)": 16, "('-I', 1, 16)": 16}
     uniform_square_lifts_have_non_degenerate_signed_pairing True
     complete_joint_survivor_operator_family UNAVAILABLE
     claim_limit This is a single-operation conditional classification; not real Omega selection
[S2] OPEN: Held-out OPS acceptance and remaining gap
     converted_frozen_directions {'p': 4, 'h': 2, 's_omega': 1}
     conditional_p_direction_matches_frozen True
     root_antipodality_independently_identifies_frozen_h False
     independent_weight_to_OPS_vertex_map False
     derived_signed_real_Omega False
     derived_labeled_C8 False
     unique_complete_OPS_selection False
     SIM16_Jt_derived False
[H] NOT_TESTED: H4 and Benjamin X15/X40 downstream interface
     E8_to_H4_operational_projection NOT_CONSTRUCTED
     X15_X40_holonomy_transport NOT_TESTED
     downstream_results_used_for_upstream_selection False

==============================================================================
SIM17.6 — COMPLETED EXACT FINITE RESEARCH RUN
VERDICT: ROOT GEOMETRY + ALGEBRA CERTIFIED; JOINT SELECTION REMAINS OPEN
TRUTH_PACKET_JSON={"date":"2026-11-30","gates":{"F1":{"Q_order":24,"binary_form_invariant":true,"binary_phase_space_labels":64,"nonsplit_linear_sections":0,"provenance":"P1","signed_automorphisms":192,"signed_lifts_per_Q":8,"status":"PASS","title":"Signed octonion automorphisms and nonsplit binary symplectic module","warning":"binary 6D form is not the frozen real 8D Omega"},"F2":{"all_signed_lifts":256,"common_translation_directions":[0,4],"left_e4_square":"-I","p_derived_from_parent_only":false,"provenance":"P1","rich_sectors":[[0,1,4,5],[0,2,4,6],[0,3,4,7]],"root_support_preserving_signed_lifts":256,"square_class_counts":{"+I":16,"-I":16,"mixed":224},"status":"PASS","title":"Arithmetic-rich p direction and exhaustive signed-lift classification","unsigned_candidate_direction":4},"F3":{"all_quaternionic_sectors_associative":true,"full_sector_pair_table":[{"image_rank":4,"input_sectors":[0,0],"projected_ranks":[{"leakage_rank":0,"output_sector":0,"retained_rank":4},{"leakage_rank":2,"output_sector":1,"retained_rank":2},{"leakage_rank":2,"output_sector":2,"retained_rank":2},{"leakage_rank":2,"output_sector":3,"retained_rank":2},{"leakage_rank":2,"output_sector":4,"retained_rank":2},{"leakage_rank":2,"output_sector":5,"retained_rank":2},{"leakage_rank":2,"output_sector":6,"retained_rank":2}]},{"image_rank":8,"input_sectors":[0,1],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[0,2],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[0,3],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[0,4],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[0,5],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[0,6],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[1,0],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":4,"input_sectors":[1,1],"projected_ranks":[{"leakage_rank":2,"output_sector":0,"retained_rank":2},{"leakage_rank":0,"output_sector":1,"retained_rank":4},{"leakage_rank":2,"output_sector":2,"retained_rank":2},{"leakage_rank":2,"output_sector":3,"retained_rank":2},{"leakage_rank":2,"output_sector":4,"retained_rank":2},{"leakage_rank":2,"output_sector":5,"retained_rank":2},{"leakage_rank":2,"output_sector":6,"retained_rank":2}]},{"image_rank":8,"input_sectors":[1,2],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[1,3],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[1,4],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[1,5],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[1,6],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[2,0],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[2,1],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":4,"input_sectors":[2,2],"projected_ranks":[{"leakage_rank":2,"output_sector":0,"retained_rank":2},{"leakage_rank":2,"output_sector":1,"retained_rank":2},{"leakage_rank":0,"output_sector":2,"retained_rank":4},{"leakage_rank":2,"output_sector":3,"retained_rank":2},{"leakage_rank":2,"output_sector":4,"retained_rank":2},{"leakage_rank":2,"output_sector":5,"retained_rank":2},{"leakage_rank":2,"output_sector":6,"retained_rank":2}]},{"image_rank":8,"input_sectors":[2,3],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[2,4],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[2,5],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[2,6],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[3,0],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[3,1],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[3,2],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":4,"input_sectors":[3,3],"projected_ranks":[{"leakage_rank":2,"output_sector":0,"retained_rank":2},{"leakage_rank":2,"output_sector":1,"retained_rank":2},{"leakage_rank":2,"output_sector":2,"retained_rank":2},{"leakage_rank":0,"output_sector":3,"retained_rank":4},{"leakage_rank":2,"output_sector":4,"retained_rank":2},{"leakage_rank":2,"output_sector":5,"retained_rank":2},{"leakage_rank":2,"output_sector":6,"retained_rank":2}]},{"image_rank":8,"input_sectors":[3,4],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[3,5],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[3,6],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[4,0],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[4,1],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[4,2],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[4,3],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":4,"input_sectors":[4,4],"projected_ranks":[{"leakage_rank":2,"output_sector":0,"retained_rank":2},{"leakage_rank":2,"output_sector":1,"retained_rank":2},{"leakage_rank":2,"output_sector":2,"retained_rank":2},{"leakage_rank":2,"output_sector":3,"retained_rank":2},{"leakage_rank":0,"output_sector":4,"retained_rank":4},{"leakage_rank":2,"output_sector":5,"retained_rank":2},{"leakage_rank":2,"output_sector":6,"retained_rank":2}]},{"image_rank":8,"input_sectors":[4,5],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[4,6],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[5,0],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[5,1],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[5,2],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[5,3],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[5,4],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":4,"input_sectors":[5,5],"projected_ranks":[{"leakage_rank":2,"output_sector":0,"retained_rank":2},{"leakage_rank":2,"output_sector":1,"retained_rank":2},{"leakage_rank":2,"output_sector":2,"retained_rank":2},{"leakage_rank":2,"output_sector":3,"retained_rank":2},{"leakage_rank":2,"output_sector":4,"retained_rank":2},{"leakage_rank":0,"output_sector":5,"retained_rank":4},{"leakage_rank":2,"output_sector":6,"retained_rank":2}]},{"image_rank":8,"input_sectors":[5,6],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[6,0],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[6,1],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[6,2],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[6,3],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[6,4],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":8,"input_sectors":[6,5],"projected_ranks":[{"leakage_rank":4,"output_sector":0,"retained_rank":4},{"leakage_rank":4,"output_sector":1,"retained_rank":4},{"leakage_rank":4,"output_sector":2,"retained_rank":4},{"leakage_rank":4,"output_sector":3,"retained_rank":4},{"leakage_rank":4,"output_sector":4,"retained_rank":4},{"leakage_rank":4,"output_sector":5,"retained_rank":4},{"leakage_rank":4,"output_sector":6,"retained_rank":4}]},{"image_rank":4,"input_sectors":[6,6],"projected_ranks":[{"leakage_rank":2,"output_sector":0,"retained_rank":2},{"leakage_rank":2,"output_sector":1,"retained_rank":2},{"leakage_rank":2,"output_sector":2,"retained_rank":2},{"leakage_rank":2,"output_sector":3,"retained_rank":2},{"leakage_rank":2,"output_sector":4,"retained_rank":2},{"leakage_rank":2,"output_sector":5,"retained_rank":2},{"leakage_rank":0,"output_sector":6,"retained_rank":4}]}],"image_rank_histogram":{"4":7,"8":42},"output_projection_rank_pair_histogram":{"(2, 2)":42,"(4, 0)":7,"(4, 4)":294},"provenance":"P1","sector_pairs":49,"status":"PASS","title":"49 quaternionic-sector product ranks and exact output leakage"},"F4":{"chosen_glue_block_Q_stabilizer_order":4,"first_failure":{"basis_images":[1,3,4],"fixed_binary":16,"fixed_roots":0},"fixed_point_mismatch_count":3,"global_transported_family_bridge":"NOT_TESTED","linear_or_symplectic_intertwiner":"NOT_TESTED","provenance":"P1","rich_partition_Q_stabilizer_order":8,"specific_Q_set_bijection_status":"OBSTRUCTED_FOR_THIS_ACTION","status":"PASS","title":"Representation bridge: stabilizer action and fixed-point obstruction"},"F5":{"by_operator_mode":{"LL":{"UU_rank_hist":{"8":576},"WW_pass":0,"WW_rank_hist":{"8":576},"first_failure":{"UU_first_failure":[8,9],"UU_rank":8,"WW_first_failure":[0,1],"WW_rank":8,"a":4,"b":2,"q_basis_images":[1,3,4]},"full_pass":0,"parent_only_exclusions":0,"tested":576},"LR":{"UU_rank_hist":{"8":576},"WW_pass":0,"WW_rank_hist":{"8":576},"first_failure":{"UU_first_failure":[8,8],"UU_rank":8,"WW_first_failure":[0,2],"WW_rank":8,"a":4,"b":2,"q_basis_images":[1,3,4]},"full_pass":0,"parent_only_exclusions":0,"tested":576},"RL":{"UU_rank_hist":{"8":576},"WW_pass":0,"WW_rank_hist":{"8":576},"first_failure":{"UU_first_failure":[8,8],"UU_rank":8,"WW_first_failure":[0,2],"WW_rank":8,"a":4,"b":2,"q_basis_images":[1,3,4]},"full_pass":0,"parent_only_exclusions":0,"tested":576},"RR":{"UU_rank_hist":{"8":576},"WW_pass":0,"WW_rank_hist":{"8":576},"first_failure":{"UU_first_failure":[8,10],"UU_rank":8,"WW_first_failure":[0,1],"WW_rank":8,"a":4,"b":2,"q_basis_images":[1,3,4]},"full_pass":0,"parent_only_exclusions":0,"tested":576}},"limitation":"No WW survivors in this frozen family; complement cannot separate survivors","parent_specific_admissibility_demonstrated":false,"provenance":"P0+P1","status":"PASS","strict_parent_only_exclusion_count":0,"title":"Matched octonionic vs 16D-parent strict projected autotopisms","total_operator_triples":2304},"H":{"E8_to_H4_operational_projection":"NOT_CONSTRUCTED","X15_X40_holonomy_transport":"NOT_TESTED","downstream_results_used_for_upstream_selection":false,"provenance":"P3","status":"NOT_TESTED","title":"H4 and Benjamin X15/X40 downstream interface"},"R0":{"complementary_rank":8,"moving_parent_projector_covariance":"NOT_TESTED_IN_THIS_EXECUTABLE","parent_dimension":16,"projected_output_ranks":{"UU":8,"UW":0,"WU":0,"WW":8},"projector_intrinsically_unique":false,"projector_rank":8,"provenance":"P0","status":"PASS","title":"Selected parent projector and projected bilinear blocks"},"R1":{"coordinate_root_partitions":7,"non_unital_coordinate_partitions":4,"plain_Fano_subalgebras":4,"provenance":"P1","rich_intersection":[0,4],"root_count":240,"root_inner_product_histogram":{"-4":1,"-2":56,"0":126,"2":56,"4":1},"root_reflection_pairs_checked":57600,"root_split_each":[24,24,64,64,64],"status":"PASS","title":"Seven D4+D4 partitions and arithmetic/Fano provenance","unital_Fano_partitions":3},"R2":{"factor_degree":6,"factor_edges":24,"factor_graph":"K_8 minus 4 antipodal edges = K_{2,2,2,2}","factor_vertices":8,"full_graph_degree":56,"full_graph_edges":6720,"glue_degree":12,"glue_edges":384,"glue_graph":"Cartesian product of two factor graphs","glue_vertices":64,"provenance":"P1","root_adjacency_doubled":"r dot s = 2","status":"PASS","title":"Intrinsic E8 and mixed-block nearest-neighbor graphs"},"R3":{"antipodal_halfturn_cycles":24,"antipodal_orbit_size":24,"cycle_count":744,"graph_automorphisms":384,"inclusion_exclusion_check":744,"note":"744->24 is CONDITIONAL; no proof that OPS requires half-turn antipodality","orbit_sizes":[24,48,96,96,96,192,192],"provenance":"P1","status":"PASS","title":"Hamiltonian eight-cycle census and full graph automorphism orbits"},"R4":{"SIM17_5_arithmetic_rich_cycle_candidates":24,"actual_joint_selection":"OPEN","antipodal_conditional_candidates":24,"common_cycle_intersection":"NOT_TESTED","geometric_cycle_candidates":744,"justified_label_map_from_root_weights_to_binary_cycle_carrier":false,"provenance":"P1","status":"OPEN","title":"Joint geometric/algebraic cycle filtering"},"R5":{"antipodal_cycles_per_factor":24,"factor_A_antipodal_cycles_fixed":24,"factor_A_cycles_fixed_by_entire_block_stabilizer":744,"factor_B_antipodal_cycles_fixed":0,"factor_B_cycles_fixed_by_entire_block_stabilizer":0,"full_stabilizer_invariance_as_operational_law":"UNJUSTIFIED / EXCLUDES ALL FACTOR B CYCLES","provenance":"P1","root_antipode_equals_frozen_h":"NOT_TESTED","status":"PASS","title":"Antipodality and glue-block stabilizer: negative control"},"S1":{"claim_limit":"This is a single-operation conditional classification; not real Omega selection","complete_joint_survivor_operator_family":"UNAVAILABLE","invariance_dimension_histogram":{"('+I', -1, 16)":16,"('+I', 1, 12)":16,"('-I', -1, 12)":16,"('-I', 1, 16)":16},"provenance":"P1","skew_parameters":28,"status":"PASS","tested_signed_lifts":32,"title":"Exact 28-parameter alternating-form families for candidate p lifts","uniform_square_lifts_have_non_degenerate_signed_pairing":true},"S2":{"SIM16_Jt_derived":false,"conditional_p_direction_matches_frozen":true,"converted_frozen_directions":{"h":2,"p":4,"s_omega":1},"derived_labeled_C8":false,"derived_signed_real_Omega":false,"independent_weight_to_OPS_vertex_map":false,"provenance":"P2","root_antipodality_independently_identifies_frozen_h":false,"status":"OPEN","title":"Held-out OPS acceptance and remaining gap","unique_complete_OPS_selection":false}},"provenance":{"P0":"16D signed Cayley-Dickson multiplication, selected coordinate 8+8 projector","P1":"P0 plus declared octavian support code (historically SIM14/SIM17.1-dependent)","P2":"frozen SIM14/SIM16 OPS data ONLY for labeled diagnostics, not candidate selection"},"scope":"exact finite-algebra / root-geometry experiment; no dynamics","sim":"SIM17.6","summary":{"D4_plus_D4_partitions":7,"Fano_rich_unital_factors":3,"antipodal_halfturn_cycles_conditional":24,"binary_module_nonsplit":true,"candidate_unsigned_p_direction_conditional":4,"overall_verdict":"ROOT GEOMETRY + ALGEBRA CERTIFIED; JOINT SELECTION REMAINS OPEN","p_signed_lifts_classified":256,"parent_specific_selection_established":false,"root_factor_graph":"K_{2,2,2,2}","root_geometry_certified":true,"root_weight_cycles":744,"unconditional_cycle_admissibility_rule_established":false,"unique_ops_reconstruction":false},"version":"research-run-1"}
WROTE: /mnt/data/SIM17.6_Truth_Packet.json

"""
