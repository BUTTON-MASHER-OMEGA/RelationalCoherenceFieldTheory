
#!/usr/bin/env python3
"""SIM17.7 — Parent covariance, Fano transport, dual-module and OPS audit.

RCFT / Operational_Phase_Space — research-run 1 (2026-12-05).
Standard library only; Python 3.10+. Runnable as a single browser code cell.

P0: 16D Cayley-Dickson product and chosen coordinate 8+8 projector.
P1: P0 plus DECLARED octavian support code and coordinates (SIM17.4).
P2: frozen SIM14 targets, used ONLY in the final H gate.

PASS means a finite specified calculation passed, not physical derivation.
No SIM15, B4/F4, J_t, ISP, or renormalization is modeled.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import factorial, comb, gcd
from pathlib import Path
import json

V = tuple(range(8))
Z = tuple(range(16))
I8 = V
REPORT = {
    "sim": "SIM17.7",
    "date": "2026-12-05",
    "version": "research-run-1",
    "provenance": {
        "P0": "16D Cayley-Dickson, a chosen 8+8 projector",
        "P1": "P0 + declared octavian roots/supports (historically SIM14-related)",
        "P2": "frozen SIM14 objects, held out until H"
    },
    "gates": {}
}

def check(message, condition):
    if not condition:
        raise AssertionError("CERTIFICATE FAILURE: " + message)

def gate(name, title, payload, status="PASS", lane="P1"):
    REPORT["gates"][name] = dict(
        status=status, title=title, lane=lane, **payload
    )
    print(f"[{name:>2}] {status:<10} {title}")
    for k, v in payload.items():
        if k in ("examples", "sector_pair_table", "full_candidates"):
            print(f"       {k}: [stored in JSON]")
        else:
            print(f"       {k}: {str(v)[:180]}")

def bit(t, x):
    return ((t & x).bit_count() & 1)

def chi(t):
    return tuple(1 - 2 * bit(t, x) for x in V)

def lin(cols, x):
    return (
        (cols[0] if x & 1 else 0)
        ^ (cols[1] if x & 2 else 0)
        ^ (cols[2] if x & 4 else 0)
    )

def is_linear(q):
    return q[0] == 0 and all(
        q[x ^ y] == (q[x] ^ q[y])
        for x, y in product(V, repeat=2)
    )

def xor_rank_image(m):
    return (len(set(m))).bit_length() - 1

def cd(i, j, n=16):
    if n == 1:
        return (1, 0)
    h = n // 2
    if i < h and j < h:
        return cd(i, j, h)
    if i < h and j >= h:
        s, k = cd(j-h, i, h)
        return (s, k+h)
    if i >= h and j < h:
        s, k = cd(i-h, j, h)
        return (s * (1 if j == 0 else -1), k+h)
    s, k = cd(j-h, i-h, h)
    return (-s * (1 if j-h == 0 else -1), k)

SIG = tuple(tuple(cd(i, j)[0] for j in Z) for i in Z)

check(
    "Cayley-Dickson XOR basis",
    all(cd(i, j)[1] == i ^ j for i, j in product(Z, repeat=2))
)
check(
    "unit/squares",
    all(SIG[0][i] == SIG[i][0] == 1 for i in Z)
    and all(SIG[i][i] == -1 for i in range(1, 16))
)

def mm(g, h):
    p, s = g
    q, t = h
    return (
        tuple(p[q[i]] for i in range(len(q))),
        tuple(t[i] * s[q[i]] for i in range(len(q)))
    )

def mi(g):
    p, s = g
    inv = [0] * len(p)
    for i, j in enumerate(p):
        inv[j] = i
    return tuple(inv), tuple(s[inv[i]] for i in range(len(p)))

def left(a):
    return tuple(a ^ i for i in Z), tuple(SIG[a][i] for i in Z)

def right(a):
    return tuple(a ^ i for i in Z), tuple(SIG[i][a] for i in Z)

def lift(q, s):
    return (
        tuple(q[i & 7] + (i & 8) for i in Z),
        tuple(s[i & 7] for i in Z)
    )

def T(v):
    return tuple(x ^ v for x in V), (1,) * 8

def D(t):
    return I8, chi(t)

def pp(p, q):
    return tuple(p[q[i]] for i in V)

def pinv(p):
    arr = [0] * 8
    for i, j in enumerate(p):
        arr[j] = i
    return tuple(arr)

def gf2_rank(rows):
    piv = {}
    for row in rows:
        r = row
        while r:
            k = r.bit_length() - 1
            if k not in piv:
                piv[k] = r
                break
            r ^= piv[k]
    return len(piv)

def integer_rank(rows):
    piv = {}
    for row in rows:
        r = list(row)
        for k, b in sorted(piv.items()):
            if r[k]:
                a = b[k]
                v = r[k]
                r = [a*x - v*y for x, y in zip(r, b)]
                z = 0
                for w in r:
                    z = gcd(z, abs(w))
                if z > 1:
                    r = [w//z for w in r]
        idx = next((k for k, z in enumerate(r) if z), None)
        if idx is not None:
            piv[idx] = r
    return len(piv)

# ============================================================
# R0 — 16D PARENT
# ============================================================

BLOCKS = {}
for name, X, Y in (
    ("WW", V, V),
    ("WU", V, range(8, 16)),
    ("UW", range(8, 16), V),
    ("UU", range(8, 16), range(8, 16))
):
    BLOCKS[name] = len({
        i ^ j for i, j in product(X, Y) if (i ^ j) < 8
    })

check(
    "parent blocks",
    BLOCKS == {"WW": 8, "WU": 0, "UW": 0, "UU": 8}
)
check(
    "UU multiplication",
    all(
        SIG[8+i][8+j] == (-1 if j == 0 else 1) * SIG[j][i]
        for i, j in product(V, repeat=2)
    )
)

gate(
    "R0", "Parent multiplication and chosen projection",
    {
        "product_table_entries": 256,
        "projector_rank": 8,
        "projected_block_image_ranks": BLOCKS,
        "parent_selects_projector": False
    },
    lane="P0"
)

# ============================================================
# R1 — ARITHMETIC, FANO PROJECTORS, AND ROOTS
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

SUPPORTS = {
    frozenset(CONVERT[i] for i in s)
    for s in OLD_SUPPORTS
}
check("14 supports", len(SUPPORTS) == 14)

ROOTS = set()
for i in V:
    for d in (-2, 2):
        row = [0] * 8
        row[i] = d
        ROOTS.add(tuple(row))

for supp in SUPPORTS:
    for signs in product((-1, 1), repeat=4):
        row = [0] * 8
        for i, sgn in zip(sorted(supp), signs):
            row[i] = sgn
        ROOTS.add(tuple(row))

check(
    "240 roots",
    len(ROOTS) == 240
    and all(sum(z*z for z in r) == 4 for r in ROOTS)
)

for a in ROOTS:
    for b in ROOTS:
        dp = sum(i*j for i, j in zip(a, b))
        check("E8 reflection parity", dp % 2 == 0)
        check(
            "E8 reflection closure",
            tuple(
                x - (dp//2)*y for x, y in zip(a, b)
            ) in ROOTS
        )

def assoc(i, j, k):
    return (
        SIG[i][j] * SIG[i^j][k]
        - SIG[j][k] * SIG[i][j^k]
    )

# Enumerate all 35 candidate unital four-coordinate supports.
# Require closure and vanishing associators independently.

CANDIDATE_FOUR = [
    frozenset((0,) + a)
    for a in combinations(range(1, 8), 3)
]

FANO = sorted(
    (
        s for s in CANDIDATE_FOUR
        if all(
            (x ^ y) in s
            for x, y in product(s, repeat=2)
        )
        and all(
            assoc(x, y, z) == 0
            for x, y, z in product(s, repeat=3)
        )
    ),
    key=lambda s: tuple(sorted(s))
)

check("seven quaternionic Fano sectors", len(FANO) == 7)

RICH = [s for s in FANO if s in SUPPORTS]
PLAIN = [s for s in FANO if s not in SUPPORTS]

check(
    "3+4 rich split",
    len(RICH) == 3 and len(PLAIN) == 4
)
check(
    "3 rich intersect",
    set.intersection(*(set(s) for s in RICH)) == {0, 4}
)

ROOT_UNITS = {
    str(tuple(sorted(s))): sum(
        all(r[i] == 0 for i in V if i not in s)
        for r in ROOTS
    )
    for s in FANO
}

check(
    "quaternionic root counts",
    sorted(ROOT_UNITS.values()) == [8]*4 + [24]*3
)

PARTS = []
for h in sorted(
    (s for s in SUPPORTS if 0 in s),
    key=lambda s: tuple(sorted(s))
):
    hc = set(V) - set(h)
    d1 = {
        r for r in ROOTS
        if all(r[i] == 0 for i in hc)
    }
    d2 = {
        r for r in ROOTS
        if all(r[i] == 0 for i in h)
    }
    rest = ROOTS - d1 - d2

    check(
        "D4+D4",
        (len(d1), len(d2), len(rest)) == (24, 24, 192)
    )

    def class_key(r):
        a = tuple(i for i in sorted(h) if r[i])
        check("mixed support", len(a) == 2)
        b = tuple(i for i in sorted(h) if i not in a)
        return min(a, b)

    blocks = defaultdict(list)
    for r in rest:
        blocks[class_key(r)].append(r)

    check(
        "three 64 blocks",
        sorted(len(x) for x in blocks.values()) == [64]*3
    )
    PARTS.append({
        "H": sorted(h),
        "Hc": sorted(hc),
        "unital_fano": h in FANO
    })

gate(
    "R1",
    "Fano projectors, supplied 240-root geometry and seven D4 pairs",
    {
        "roots": 240,
        "Fano_sectors": 7,
        "rich": 3,
        "plain": 4,
        "root_units": ROOT_UNITS,
        "D4_pairs": len(PARTS),
        "each_root_partition": [24, 24, 64, 64, 64],
        "arithmetic_from_parent_alone": False
    }
)

# ============================================================
# R2 / R3 — INTRINSIC EIGHT-WEIGHT GRAPH
# ============================================================

H = frozenset((0, 1, 4, 5))
HC = frozenset(V) - H

mixed = [
    r for r in ROOTS
    if sum(bool(r[i]) for i in H) == 2
    and sum(bool(r[i]) for i in HC) == 2
]

k0 = min(
    tuple(sorted(i for i in H if r[i]))
    for r in mixed
)

selected = [
    r for r in mixed
    if min(
        tuple(sorted(i for i in H if r[i])),
        tuple(sorted(i for i in H if not r[i]))
    ) == k0
]

check("selected glue block", len(selected) == 64)

WEIGHTS = sorted({
    tuple(r[i] for i in sorted(H)) for r in selected
})
WEIGHTS_B = sorted({
    tuple(r[i] for i in sorted(HC)) for r in selected
})

check(
    "8x8",
    len(WEIGHTS) == len(WEIGHTS_B) == 8
)

check(
    "complete pair block",
    len({
        (
            tuple(r[i] for i in sorted(H)),
            tuple(r[i] for i in sorted(HC))
        )
        for r in selected
    }) == 64
)

def wdot(a, b):
    return sum(x*y for x, y in zip(a, b))

WEDGES = {
    tuple(sorted((i, j)))
    for i, j in combinations(V, 2)
    if wdot(WEIGHTS[i], WEIGHTS[j]) == 0
}

ANTI = tuple(
    WEIGHTS.index(tuple(-x for x in w))
    for w in WEIGHTS
)

check(
    "K2222",
    len(WEDGES) == 24
    and all(
        sum(i in e for e in WEDGES) == 6
        for i in V
    )
)

check(
    "cart graph degree",
    all(
        sum(
            r != s and wdot(r, s) == 2
            for s in selected
        ) == 12
        for r in selected
    )
)

def edges_cycle(c):
    return frozenset(
        tuple(sorted((c[i], c[(i+1) % 8])))
        for i in V
    )

CYCLES = {
    edges_cycle((0,) + tail): (0,) + tail
    for tail in permutations(range(1, 8))
    if tail[0] < tail[-1]
    and all(
        tuple(sorted(((0,) + tail)[i:i+2])) in WEDGES
        for i in range(7)
    )
    and tuple(sorted((tail[-1], 0))) in WEDGES
}

check("744 cycles", len(CYCLES) == 744)

ANTI_CYCLES = {
    e for e, c in CYCLES.items()
    if all(
        c[(k+4) % 8] == ANTI[c[k]]
        for k in V
    )
}

check("24 antipodal cycles", len(ANTI_CYCLES) == 24)

gate(
    "R2/R3",
    "Root-weight graph and conditional antipodal cycle census",
    {
        "weight_graph": "K_{2,2,2,2}",
        "cycles": 744,
        "antipodal_halfturn_cycles": 24,
        "antipodal_selection_derived": False,
        "canonical_weight_to_OPS_labels": False
    }
)

# ============================================================
# F1 / F2 / F3 — SECTOR PRODUCTS AND TRANSPORTS
# ============================================================

FANOPROJ = tuple(
    tuple(int(i in s) for i in V)
    for s in FANO
)

check(
    "Fano projectors",
    all(
        sum(p) == 4
        and all(x*x == x for x in p)
        for p in FANOPROJ
    )
)

SECTOR_PRODUCTS = []

for i, A in enumerate(FANO):
    for j, B in enumerate(FANO):
        image = {a ^ b for a, b in product(A, B)}

        check(
            "sector image rank",
            len(image) == (4 if i == j else 8)
        )

        SECTOR_PRODUCTS.append({
            "pair": [i, j],
            "image_rank": len(image),
            "target_restriction": [
                len(image & x) for x in FANO
            ]
        })

common_translations = [
    a for a in V
    if all(
        {x ^ a for x in s} == set(s)
        for s in RICH
    )
]

check(
    "conditional p translation",
    common_translations == [0, 4]
)

square_counts = Counter()
for mask in range(256):
    s = tuple(
        -1 if mask >> i & 1 else 1
        for i in V
    )
    sq = {
        s[x] * s[x ^ 4]
        for x in V
    }
    square_counts[
        "+I" if sq == {1}
        else "-I" if sq == {-1}
        else "mixed"
    ] += 1

check(
    "p lifts",
    square_counts == {
        "+I": 16,
        "-I": 16,
        "mixed": 224
    }
)

gate(
    "F1/F2/F3",
    "Associative sectors, multiplication images and candidate p",
    {
        "associative_sectors": 7,
        "sector_product_pairs": 49,
        "image_rank_histogram": dict(
            Counter(x["image_rank"] for x in SECTOR_PRODUCTS)
        ),
        "rich_sector_common_translation": common_translations,
        "signed_candidate_p_squares": dict(square_counts),
        "sector_pair_table": SECTOR_PRODUCTS
    }
)

# ============================================================
# B1 — SIGNED ARITHMETIC AUTOMORPHISMS
# ============================================================

GL = {
    tuple(lin((a, b, c), x) for x in V)
    for a, b, c in product(range(1, 8), repeat=3)
    if b != a and c not in (a, b, a ^ b)
}

check("GL(3,2)", len(GL) == 168)

def signed_auto(q, s):
    return all(
        SIG[i][j] * s[i ^ j]
        == s[i] * s[j] * SIG[q[i]][q[j]]
        for i, j in product(V, repeat=2)
    )

ALL_LIFTS = {}

for q in sorted(GL):
    good = []
    for mask in range(128):
        s = (1,) + tuple(
            -1 if (mask >> (i-1)) & 1 else 1
            for i in range(1, 8)
        )
        if signed_auto(q, s):
            good.append(s)
    ALL_LIFTS[q] = good

check(
    "1344 automorphisms",
    sum(map(len, ALL_LIFTS.values())) == 1344
)

Q = {
    q for q in GL
    if {
        frozenset(q[i] for i in h)
        for h in SUPPORTS
    } == SUPPORTS
}

check(
    "Q arithmetic stabilizer",
    len(Q) == 24
    and Q == {q for q in GL if q[4] == 4}
)

LIFTS = {q: ALL_LIFTS[q] for q in Q}

check(
    "signed stabilizer 192",
    sum(len(x) for x in LIFTS.values()) == 192
    and all(len(x) == 8 for x in LIFTS.values())
)

rich_images = {
    tuple(sorted({
        tuple(sorted(q[x] for x in s))
        for q in Q
    }))
    for s in RICH
}

plain_images = {
    tuple(sorted({
        tuple(sorted(q[x] for x in s))
        for q in Q
    }))
    for s in PLAIN
}

check(
    "two orbit classes",
    len(rich_images) == 1
    and len(plain_images) == 1
)

gate(
    "B1",
    "Signed arithmetic stabilizer and sector transport",
    {
        "all_signed_octonion_autos": 1344,
        "arithmetic_quotient_order": 24,
        "arithmetic_signed_order": 192,
        "Fano_Q_orbit_sizes": [3, 4],
        "signed_group_uses_supplied_arithmetic": True
    }
)

# ============================================================
# B2 — COCYCLE AND NON-SPLITTING
# ============================================================

CH = {chi(t): t for t in V}

def dual(q, t):
    iq = pinv(q)
    return CH[tuple(chi(t)[iq[x]] for x in V)]

def shear(q, s):
    G = (q, s)
    Gi = mi(G)
    f = []

    for a in V:
        r = mm(mm(G, T(a)), Gi)
        check("conj perm", r[0] == T(q[a])[0])
        f.append(
            CH[tuple(r[1][0] * x for x in r[1])]
        )

    check("shear linear", is_linear(f))
    return tuple(f)

F = {
    q: shear(q, LIFTS[q][0])
    for q in Q
}

check(
    "lift independence",
    all(
        shear(q, s) == F[q]
        for q in Q
        for s in LIFTS[q]
    )
)

check(
    "cocycle",
    all(
        F[pp(q, r)][v]
        == (F[q][r[v]] ^ dual(q, F[r][v]))
        for q, r, v in product(Q, Q, V)
    )
)

def rho(q, v, t):
    return q[v], dual(q, t) ^ F[q][v]

def sym(a, b):
    return bit(a[1], b[0]) ^ bit(b[1], a[0])

def quad(a):
    return bit(a[0], a[1])

E = list(product(V, V))

check(
    "binary symplectic",
    all(
        sym(rho(q, *a), rho(q, *b)) == sym(a, b)
        for q in Q
        for a, b in product(E, repeat=2)
    )
)

check(
    "binary quadratic",
    all(
        quad(rho(q, *a)) == quad(a)
        for q in Q
        for a in E
    )
)

B_BASIS = []
for k in range(9):
    cols = [0, 0, 0]
    cols[k//3] = 1 << (k % 3)
    B_BASIS.append(
        tuple(lin(cols, v) for v in V)
    )

M = []
AUG = []

for q, v in product(sorted(Q), V):
    for j in range(3):
        mask = sum(
            (
                ((B[q[v]] ^ dual(q, B[v])) >> j) & 1
            ) << k
            for k, B in enumerate(B_BASIS)
        )

        M.append(mask)
        AUG.append(
            mask | (((F[q][v] >> j) & 1) << 9)
        )

r0 = gf2_rank(M)
r1 = gf2_rank(AUG)

check(
    "nonsplit ranks",
    (r0, r1) == (8, 9)
)

subgroup_stab = [
    q for q in Q
    if frozenset(q[x] for x in H) == H
]

check(
    "partition stab size",
    len(subgroup_stab) == 8
)

def section_rank(group):
    rows = []
    aug = []

    for q, v in product(group, V):
        for j in range(3):
            z = sum(
                (
                    ((B[q[v]] ^ dual(q, B[v])) >> j) & 1
                ) << k
                for k, B in enumerate(B_BASIS)
            )
            rows.append(z)
            aug.append(
                z | (((F[q][v] >> j) & 1) << 9)
            )

    return gf2_rank(rows), gf2_rank(aug)

local_ranks = section_rank(subgroup_stab)

gate(
    "B2",
    "Cocycle, finite symplectic module, global/local split tests",
    {
        "Q_cocycle_pairs": len(Q)**2,
        "shear_ranks": dict(
            Counter(xor_rank_image(F[q]) for q in Q)
        ),
        "global_section_coefficient_rank": r0,
        "global_augmented_rank": r1,
        "chosen_partition_stabilizer_order": len(subgroup_stab),
        "local_section_ranks": local_ranks,
        "binary_form_invariant": True
    }
)

# ============================================================
# B3 — TWO DISTINCT 64-LABEL REPRESENTATIONS
# ============================================================

# Parent labels: projective L_a D_t.
# Nonsplit labels: T_v D_t on the 8D quotient.
# Cardinality equality is not a representation isomorphism.

OP_LABELS = {}

for a, t in product(V, V):
    op = mm(left(a), lift(I8, chi(t)))
    key = (
        op[0][:8],
        tuple(op[1][:8])
    )

    check(
        "distinct L_a D_t labels",
        key not in OP_LABELS
    )
    OP_LABELS[key] = (a, t)

check(
    "64 parent labels",
    len(OP_LABELS) == 64
)

for q in sorted(Q):
    S = lift(q, LIFTS[q][0])
    Si = mi(S)

    for a in V:
        g = mm(mm(S, left(a)), Si)
        wanted = left(q[a])

        check(
            "projective parent left action",
            g == wanted
            or g == (
                wanted[0],
                tuple(-z for z in wanted[1])
            )
        )

    for t in V:
        check(
            "parent dual character",
            mm(
                mm(S, lift(I8, chi(t))),
                Si
            )
            == lift(I8, chi(dual(q, t)))
        )

def split_action(q, v, t):
    return q[v], dual(q, t)

differences = sum(
    rho(q, v, t) != split_action(q, v, t)
    for q, v, t in product(Q, V, V)
)

check(
    "nonsplit differs from split labels",
    differences > 0
)

check(
    "primal quotient equivariant",
    all(
        rho(q, v, t)[0] == q[v]
        for q, v, t in product(Q, V, V)
    )
)

check(
    "dual submodule",
    all(
        rho(q, 0, t) == (0, dual(q, t))
        for q, t in product(Q, V)
    )
)

gate(
    "B3",
    "Distinct split parent labels and nonsplit dual-module coupling",
    {
        "parent_LaDt_labels": 64,
        "nonsplit_binary_labels": 64,
        "split_vs_nonsplit_label_action_disagreements": differences,
        "primal_quotient_equivariant": True,
        "dual_submodule_equivariant": True,
        "independent_physical_projections_established": False,
        "equivariant_dual_retraction": False
    }
)

# ============================================================
# C1 / N1 — GRAPH-LIFT AUTOTOPISM AUDIT
# ============================================================

def edges_perm(p):
    return frozenset(
        tuple(sorted((i, p[i])))
        for i in V
    )

def connected8(edges):
    if len(edges) != 8:
        return False

    adj = {x: set() for x in V}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)

    if any(len(adj[x]) != 2 for x in V):
        return False

    seen = {0}
    queue = [0]

    while queue:
        for y in adj[queue.pop()]:
            if y not in seen:
                seen.add(y)
                queue.append(y)

    return len(seen) == 8

RECORDS = []

for q, a, b in product(
    sorted(Q), range(1, 8), range(1, 8)
):
    g = tuple(q[x] ^ a for x in V)
    t = tuple(x ^ b for x in V)

    if any(
        g[x] == x or g[g[x]] != x
        for x in V
    ):
        continue

    e1 = edges_perm(g)
    e2 = edges_perm(t)

    if (
        len(e1) == len(e2) == 4
        and not e1 & e2
        and connected8(e1 | e2)
    ):
        RECORDS.append((q, a, b, e1 | e2))

check(
    "72 SIM17.5 candidate graphs",
    len(RECORDS) == 72
    and len({r[3] for r in RECORDS}) == 72
)

def forced_C(A, B):
    p = []
    s = []

    for i in V:
        ai = A[0][i]
        bj = B[0][0]
        k = ai ^ bj

        if k >= 8:
            return None

        p.append(k)
        s.append(
            A[1][i] * B[1][0] * SIG[ai][bj]
        )

    if len(set(p)) != 8:
        return None

    return tuple(p), tuple(s)

def defect(A, B, C, i, j):
    lhs_idx = A[0][i] ^ B[0][j]
    lhs_s = (
        A[1][i] * B[1][j]
        * SIG[A[0][i]][B[0][j]]
    )
    orig = i ^ j

    row = [0] * 8

    if lhs_idx < 8:
        row[lhs_idx] += lhs_s

    if orig < 8:
        row[C[0][orig]] -= (
            SIG[i][j] * C[1][orig]
        )

    return tuple(row)

def matches(A, B, C, X, Y):
    return all(
        not any(defect(A, B, C, i, j))
        for i, j in product(X, Y)
    )

def count_matches(A, B, C, X, Y):
    return sum(
        not any(defect(A, B, C, i, j))
        for i, j in product(X, Y)
    )

MODES = {
    key: {
        "tested": 0,
        "WW": 0,
        "UU": 0,
        "parent_only": 0,
        "sector_WW": 0,
        "sector_UU": 0,
        "sector_parent_only": 0,
        "max_WW_sector": 0,
        "representative": None
    }
    for key in ("LL", "LR", "RL", "RR")
}

WITNESS = []

for q, a, b, edges in RECORDS:
    for s in LIFTS[q]:
        S = lift(q, s)

        for mode in MODES:
            A = mm(
                left(a) if mode[0] == "L" else right(a),
                S
            )
            B = (
                left(b)
                if mode[1] == "L"
                else right(b)
            )
            C = forced_C(A, B)

            check(
                "unit-forced C exists",
                C is not None
            )

            m = MODES[mode]
            m["tested"] += 1

            ww = matches(A, B, C, V, V)
            uu = matches(
                A, B, C,
                range(8, 16),
                range(8, 16)
            )

            if ww:
                m["WW"] += 1
            if uu:
                m["UU"] += 1
            if ww and not uu:
                m["parent_only"] += 1

            local_ww = 0
            local_uu = 0
            local_ex = 0

            for h in FANO:
                ww_local = matches(
                    A, B, C,
                    sorted(h), sorted(h)
                )
                hh = [8+x for x in sorted(h)]

                uu_local = matches(
                    A, B, C, hh, hh
                )

                local_ww += ww_local
                local_uu += uu_local
                local_ex += ww_local and not uu_local

            m["sector_WW"] += local_ww
            m["sector_UU"] += local_uu
            m["sector_parent_only"] += local_ex
            m["max_WW_sector"] = max(
                m["max_WW_sector"],
                local_ww
            )

            if m["representative"] is None and local_ex:
                m["representative"] = {
                    "q_basis": [q[1], q[2], q[4]],
                    "a": a,
                    "b": b,
                    "mode": mode,
                    "WW_sector_passes": local_ww,
                    "UU_sector_passes": local_uu
                }

            if len(WITNESS) < 2 and mode == "LL":
                WITNESS.append((A, B, C))

check(
    "2304 autotopism families",
    sum(x["tested"] for x in MODES.values()) == 2304
)

check(
    "SIM17.5 negative regression",
    all(
        x["WW"] == x["parent_only"] == 0
        for x in MODES.values()
    )
)

# Positive controls: actual signed algebra automorphisms.
for q in Q:
    A = lift(q, LIFTS[q][0])
    C = (A[0][:8], A[1][:8])

    check(
        "autotopism positive WW",
        matches(A, A, C, V, V)
    )
    check(
        "autotopism positive UU",
        matches(
            A, A, C,
            range(8, 16), range(8, 16)
        )
    )

gate(
    "C1/N1",
    "Global and associative-sector projected autotopism controls",
    {
        "by_mode": MODES,
        "total_tested": 2304,
        "global_parent_only_exclusions": sum(
            x["parent_only"] for x in MODES.values()
        ),
        "sector_parent_only_exclusions": sum(
            x["sector_parent_only"]
            for x in MODES.values()
        ),
        "sector_restriction_needs_physical_justification": True
    },
    lane="P0+P1"
)

# ============================================================
# C2 — EXACT MOVING-PROJECTOR COVARIANCE
# ============================================================

# Represent Psi = (A0 + sqrt(3)*B0)/2 exactly.
A0 = [[0]*16 for _ in Z]
B0 = [[0]*16 for _ in Z]

A0[0][0] = A0[8][8] = 2

for i in range(1, 8):
    A0[i][i] = -1
    A0[i+8][i+8] = -1
    B0[i+8][i] = -1
    B0[i][i+8] = 1

def matmul(X, Y):
    out = [[0]*16 for _ in Z]
    for i in Z:
        for k in Z:
            if X[i][k]:
                for j in Z:
                    out[i][j] += X[i][k]*Y[k][j]
    return out

def madd(X, Y, k=1):
    return [
        [X[i][j]+k*Y[i][j] for j in Z]
        for i in Z
    ]

def pmul(X, Y):
    a, b = X
    c, d = Y
    return (
        madd(matmul(a, c), matmul(b, d), 3),
        madd(matmul(a, d), matmul(b, c))
    )

def matscale(M, k):
    return [[k*z for z in row] for row in M]

def matid():
    return [[int(i == j) for j in Z] for i in Z]

I16 = matid()
ZERO16 = [[0]*16 for _ in Z]

Pmat = matid()
for i in range(8, 16):
    Pmat[i][i] = 0

p2 = pmul((A0, B0), (A0, B0))
p3 = pmul(p2, (A0, B0))

check(
    "Psi order3",
    p3 == (matscale(I16, 8), ZERO16)
)

PSI = {
    i: {
        j: (A0[j][i], B0[j][i])
        for j in Z
        if A0[j][i] or B0[j][i]
    }
    for i in Z
}

def mulfield(x, y):
    o = {}

    for i, (a, b) in x.items():
        for j, (c, d) in y.items():
            k = i ^ j
            s = SIG[i][j]
            u, v = o.get(k, (0, 0))
            o[k] = (
                u+s*(a*c+3*b*d),
                v+s*(a*d+b*c)
            )

    return {
        k: v for k, v in o.items()
        if v != (0, 0)
    }

def scale(x, k):
    return {
        j: (a*k, b*k)
        for j, (a, b) in x.items()
        if a or b
    }

for i, j in product(Z, repeat=2):
    check(
        "Psi parent automorphism",
        mulfield(PSI[i], PSI[j])
        == scale(PSI[i^j], 2*SIG[i][j])
    )

AP = matmul(A0, Pmat)
BP = matmul(B0, Pmat)
CA, CB = pmul((AP, BP), p2)

check(
    "moved projector",
    (CA, CB) != (matscale(Pmat, 8), ZERO16)
)

CA2, CB2 = pmul((CA, CB), (CA, CB))

check(
    "moved projector idempotent",
    CA2 == matscale(CA, 8)
    and CB2 == matscale(CB, 8)
)

check(
    "moved projector rank8",
    sum(CA[i][i] for i in Z) == 64
    and sum(CB[i][i] for i in Z) == 0
)

def apply_pg(x):
    out = {}

    for k, (a, b) in x.items():
        for i in Z:
            c, d = CA[i][k], CB[i][k]
            if c or d:
                u, v = out.get(i, (0, 0))
                out[i] = (
                    u+c*a+3*d*b,
                    v+c*b+d*a
                )

    return {
        k: v for k, v in out.items()
        if v != (0, 0)
    }

def psi_sparse_int(x):
    out = {}

    for k, n in x.items():
        for j, (a, b) in PSI[k].items():
            u, v = out.get(j, (0, 0))
            out[j] = (u+n*a, v+n*b)

    return {
        k: v for k, v in out.items()
        if v != (0, 0)
    }

def defect_sparse(A, B, C, i, j):
    return {
        k: v
        for k, v in enumerate(defect(A, B, C, i, j))
        if v
    }

# Two failing graph triples and one passing automorphism.
q0 = sorted(Q)[0]
P0 = lift(q0, LIFTS[q0][0])
PC = (P0[0][:8], P0[1][:8])

COV_WITNESSES = WITNESS + [(P0, P0, PC)]

for A, B, C in COV_WITNESSES:
    for i, j in product(Z, repeat=2):
        lhs = apply_pg(
            mulfield(
                scale(PSI[A[0][i]], A[1][i]),
                scale(PSI[B[0][j]], B[1][j])
            )
        )

        k = i ^ j

        rhs = (
            scale(
                PSI[C[0][k]],
                16*SIG[i][j]*C[1][k]
            )
            if k < 8 else {}
        )

        diff = {
            t: (
                lhs.get(t, (0, 0))[0]
                - rhs.get(t, (0, 0))[0],
                lhs.get(t, (0, 0))[1]
                - rhs.get(t, (0, 0))[1]
            )
            for t in set(lhs) | set(rhs)
        }

        diff = {
            t: z for t, z in diff.items()
            if z != (0, 0)
        }

        expected = scale(
            psi_sparse_int(
                defect_sparse(A, B, C, i, j)
            ),
            16
        )

        check(
            "covariant defect",
            diff == expected
        )

gate(
    "C2",
    "Exact moving-projector covariance under order-three parent automorphism",
    {
        "Psi_order": 3,
        "parent_basis_products_tested": 256,
        "moving_projector_idempotent_rank": 8,
        "transported_defects_tested": len(COV_WITNESSES)*256,
        "original_rational_octavian_order_fixed": False,
        "covariance_does_not_imply_original_projector_invariance": True
    },
    lane="P0"
)

# ============================================================
# S1 — SIMULTANEOUS REAL ALTERNATING FORMS
# ============================================================

PAIR = tuple(combinations(V, 2))
PID = {ij: k for k, ij in enumerate(PAIR)}

def invariant_form_dim(ops):
    rows = []

    for g, eps in ops:
        p, s = g

        for i, j in PAIR:
            a, b = p[i], p[j]
            row = [0]*28

            row[
                PID[(min(a, b), max(a, b))]
            ] += (
                s[i]*s[j]*(1 if a < b else -1)
            )

            row[PID[(i, j)]] -= eps
            rows.append(row)

    return 28-integer_rank(rows)

ALL_SIGNED = [
    (q, s)
    for q in sorted(Q)
    for s in LIFTS[q]
]

DIM_H17 = invariant_form_dim([
    (g, +1)
    for g in ALL_SIGNED
])

J4 = (
    tuple(i ^ 4 for i in V),
    tuple(SIG[4][i] for i in V)
)

check(
    "imaginary signed J4 square",
    mm(J4, J4) == (I8, (-1,)*8)
)

DIM_J4 = invariant_form_dim([(J4, +1)])

L4_FAMILY = [
    (mm(mm(g, J4), mi(g)), +1)
    for g in ALL_SIGNED
]

DIM_ORBIT = invariant_form_dim(L4_FAMILY)

# Explicit nondegenerate skew-form witness for J4.
JM = [[0]*8 for _ in V]

for i in V:
    JM[J4[0][i]][i] = J4[1][i]

check(
    "J4 skew witness",
    all(
        JM[i][j] == -JM[j][i]
        for i, j in product(V, V)
    )
)

check(
    "J4 complex witness",
    all(
        sum(JM[i][k]*JM[k][j] for k in V)
        == -int(i == j)
        for i, j in product(V, V)
    )
)

def preserves_JM(g):
    p, s = g
    return all(
        s[i]*s[j]*JM[p[i]][p[j]] == JM[i][j]
        for i, j in product(V, V)
    )

check(
    "J4 orbit preserves nondegenerate witness",
    all(
        preserves_JM(g)
        for g, eps in L4_FAMILY
    )
)

check(
    "H17 has no nonzero invariant skew form",
    DIM_H17 == 0
)

gate(
    "S1",
    "Real alternating-form spaces under predeclared signed families",
    {
        "all_skew_parameters": 28,
        "H17_simultaneous_invariant_dim": DIM_H17,
        "single_left_e4_invariant_dim": DIM_J4,
        "H17_conjugacy_orbit_J4_invariant_dim": DIM_ORBIT,
        "nondegenerate_J4_orbit_form_certified": True,
        "nondegenerate_H17_full_invariant_form": False,
        "frozen_Omega_used": False
    }
)

# ============================================================
# H — HELD-OUT SIM14 OPS
# ============================================================

# Frozen targets appear for the first time here.

FROZEN_EDGES = {
    (0, 1), (0, 2), (1, 3), (2, 4),
    (3, 5), (4, 6), (5, 7), (6, 7)
}

FROZEN_P = (1, 0, 3, 2, 5, 4, 7, 6)
FROZEN_H = (7, 6, 5, 4, 3, 2, 1, 0)
FROZEN_SO = (2, 3, 0, 1, 6, 7, 4, 5)

DIRECTIONS = {
    name: sorted({
        CONVERT[i] ^ CONVERT[g[i]]
        for i in V
    })
    for name, g in (
        ("p", FROZEN_P),
        ("h", FROZEN_H),
        ("s_omega", FROZEN_SO)
    )
}

check(
    "frozen translations",
    DIRECTIONS == {
        "p": [4],
        "h": [2],
        "s_omega": [1]
    }
)

FROZEN_C8 = frozenset(
    tuple(sorted((CONVERT[i], CONVERT[j])))
    for i, j in FROZEN_EDGES
)

MATCHES = [
    (q, a, b)
    for q, a, b, edges in RECORDS
    if edges == FROZEN_C8
]

check(
    "SIM17.5 target regression",
    len(MATCHES) == 1
)

gate(
    "H",
    "Held-out OPS regression and interpretive ceiling",
    {
        "converted_frozen_directions": DIRECTIONS,
        "conditional_p_direction_match":
            common_translations == [0, 4],
        "arithmetic_graph_family_frozen_matches": len(MATCHES),
        "independent_root_weight_to_OPS_label_map": False,
        "derived_C8_from_parent": False,
        "derived_h_from_root_antipodality": False,
        "derived_real_Omega": False,
        "unique_OPS_selected": False,
        "SIM15_SIM16_used_as_selection": False
    },
    status="OPEN",
    lane="P2"
)

# ============================================================
# FINAL MACHINE-READABLE TRUTH PACKET
# ============================================================

REPORT["summary"] = {
    "exact_baselines": "PASS",
    "new_parent_specific_restriction": any(
        m["sector_parent_only"]
        for m in MODES.values()
    ),
    "global_splitting": "OBSTRUCTED",
    "parent_order_covariance": "PASS",
    "dual_reduction": (
        "MATHEMATICAL ONLY / NO INDEPENDENT PHYSICAL PROJECTIONS"
    ),
    "joint_cycle_selection": "OPEN",
    "unique_OPS_reconstruction": False,
    "scope": "FINITE CONDITIONAL ALGEBRA ONLY"
}

print("\n" + "="*72)
print("SIM17.7 EXACT FINITE RESEARCH RUN COMPLETED")
print(
    "TRUTH_PACKET_SUMMARY_JSON="
    + json.dumps(REPORT["summary"], sort_keys=True)
)

try:
    filename = Path.cwd() / "SIM17.7_Truth_Packet.json"
    filename.write_text(
        json.dumps(REPORT, sort_keys=True, indent=2) + "\n",
        encoding="utf-8"
    )
    print("WROTE", str(filename))
except OSError as err:
    print(
        "NOTE: JSON file output unavailable in this Run environment:",
        err
    )




"""


[R0] PASS       Parent multiplication and chosen projection
       product_table_entries: 256
       projector_rank: 8
       projected_block_image_ranks: {'WW': 8, 'WU': 0, 'UW': 0, 'UU': 8}
       parent_selects_projector: False
[R1] PASS       Fano projectors, supplied 240-root geometry and seven D4 pairs
       roots: 240
       Fano_sectors: 7
       rich: 3
       plain: 4
       root_units: {'(0, 1, 2, 3)': 8, '(0, 1, 4, 5)': 24, '(0, 1, 6, 7)': 8, '(0, 2, 4, 6)': 24, '(0, 2, 5, 7)': 8, '(0, 3, 4, 7)': 24, '(0, 3, 5, 6)': 8}
       D4_pairs: 7
       each_root_partition: [24, 24, 64, 64, 64]
       arithmetic_from_parent_alone: False
[R2/R3] PASS       Root-weight graph and conditional antipodal cycle census
       weight_graph: K_{2,2,2,2}
       cycles: 744
       antipodal_halfturn_cycles: 24
       antipodal_selection_derived: False
       canonical_weight_to_OPS_labels: False
[F1/F2/F3] PASS       Associative sectors, multiplication images and candidate p
       associative_sectors: 7
       sector_product_pairs: 49
       image_rank_histogram: {4: 7, 8: 42}
       rich_sector_common_translation: [0, 4]
       signed_candidate_p_squares: {'+I': 16, 'mixed': 224, '-I': 16}
       sector_pair_table: [stored in JSON]
[B1] PASS       Signed arithmetic stabilizer and sector transport
       all_signed_octonion_autos: 1344
       arithmetic_quotient_order: 24
       arithmetic_signed_order: 192
       Fano_Q_orbit_sizes: [3, 4]
       signed_group_uses_supplied_arithmetic: True
[B2] PASS       Cocycle, finite symplectic module, global/local split tests
       Q_cocycle_pairs: 576
       shear_ranks: {2: 21, 0: 3}
       global_section_coefficient_rank: 8
       global_augmented_rank: 9
       chosen_partition_stabilizer_order: 8
       local_section_ranks: (7, 8)
       binary_form_invariant: True
[B3] PASS       Distinct split parent labels and nonsplit dual-module coupling
       parent_LaDt_labels: 64
       nonsplit_binary_labels: 64
       split_vs_nonsplit_label_action_disagreements: 1008
       primal_quotient_equivariant: True
       dual_submodule_equivariant: True
       independent_physical_projections_established: False
       equivariant_dual_retraction: False
[C1/N1] PASS       Global and associative-sector projected autotopism controls
       by_mode: {'LL': {'tested': 576, 'WW': 0, 'UU': 0, 'parent_only': 0, 'sector_WW': 0, 'sector_UU': 0, 'sector_parent_only': 0, 'max_WW_sector': 0, 'representative': None}, 'LR': {'tested': 57
       total_tested: 2304
       global_parent_only_exclusions: 0
       sector_parent_only_exclusions: 0
       sector_restriction_needs_physical_justification: True
[C2] PASS       Exact moving-projector covariance under order-three parent automorphism
       Psi_order: 3
       parent_basis_products_tested: 256
       moving_projector_idempotent_rank: 8
       transported_defects_tested: 768
       original_rational_octavian_order_fixed: False
       covariance_does_not_imply_original_projector_invariance: True
[S1] PASS       Real alternating-form spaces under predeclared signed families
       all_skew_parameters: 28
       H17_simultaneous_invariant_dim: 0
       single_left_e4_invariant_dim: 16
       H17_conjugacy_orbit_J4_invariant_dim: 16
       nondegenerate_J4_orbit_form_certified: True
       nondegenerate_H17_full_invariant_form: False
       frozen_Omega_used: False
[ H] OPEN       Held-out OPS regression and interpretive ceiling
       converted_frozen_directions: {'p': [4], 'h': [2], 's_omega': [1]}
       conditional_p_direction_match: True
       arithmetic_graph_family_frozen_matches: 1
       independent_root_weight_to_OPS_label_map: False
       derived_C8_from_parent: False
       derived_h_from_root_antipodality: False
       derived_real_Omega: False
       unique_OPS_selected: False
       SIM15_SIM16_used_as_selection: False

========================================================================SIM17.7 EXACT FINITE RESEARCH RUN COMPLETED
TRUTH_PACKET_SUMMARY_JSON={"dual_reduction": "MATHEMATICAL ONLY / NO INDEPENDENT PHYSICAL PROJECTIONS", "exact_baselines": "PASS", "global_splitting": "OBSTRUCTED", "joint_cycle_selection": "OPEN", "new_parent_specific_restriction": false, "parent_order_covariance": "PASS", "scope": "FINITE CONDITIONAL ALGEBRA ONLY", "unique_OPS_reconstruction": false}
WROTE /home/pyodide/SIM17.7_Truth_Packet.json


"""
