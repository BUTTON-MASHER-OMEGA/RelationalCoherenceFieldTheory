"""Exact radius-2 600-cell over Z[phi]; bounded native incidence census.

Field elements are (a,b)=a+b*phi, phi^2=phi+1. No source imports.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import json
import os
import time

HERE = Path(os.environ.get('OPS004A_OUTPUT', str(Path(__file__).resolve().parent)))
ZERO = (0, 0)

def add(x, y): return (x[0]+y[0], x[1]+y[1])
def neg(x): return (-x[0], -x[1])
def sub(x, y): return add(x, neg(y))
def mul(x, y): return (x[0]*y[0]+x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def scale(x, n): return (x[0]*n, x[1]*n)
def dot(v, w):
    z = ZERO
    for a, b in zip(v, w): z = add(z, mul(a, b))
    return z
def vsum(vs): return tuple(map(lambda t: tuple(map(sum, zip(*t))), zip(*vs)))
def minus(v): return tuple(neg(x) for x in v)
def sign(x):
    # 2(a+b*phi)=(2a+b)+b*sqrt(5); compare exactly by squared integers.
    a, b = 2*x[0]+x[1], x[1]
    if not b: return (a > 0)-(a < 0)
    if not a or (a > 0) == (b > 0): return (b > 0)-(b < 0)
    d = a*a-5*b*b
    return ((a > 0)-(a < 0)) * ((d > 0)-(d < 0))
def parity(p): return sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)) % 2
def half(v):
    assert all(a % 2 == b % 2 == 0 for a, b in v)
    return tuple((a//2, b//2) for a, b in v)
def floatv(v): return [(a+b*(1+5**.5)/2)/2 for a, b in v]

def build():
    started = time.perf_counter()
    vertices = set()
    for i in range(4):
        for s in (-1, 1):
            v = [ZERO]*4; v[i] = (2*s, 0); vertices.add(tuple(v))
    for ss in product((-1, 1), repeat=4): vertices.add(tuple((s, 0) for s in ss))
    base = (ZERO, (1, 0), (0, 1), (-1, 1))
    for p in permutations(range(4)):
        if parity(p): continue
        vals = [base[i] for i in p]
        nz = [i for i, x in enumerate(vals) if x != ZERO]
        for ss in product((-1, 1), repeat=3):
            v = vals[:]
            for i, s in zip(nz, ss): v[i] = scale(v[i], s)
            vertices.add(tuple(v))
    V = sorted(vertices); lookup = {v:i for i,v in enumerate(V)}
    assert len(V) == 120 and all(dot(v,v) == (4,0) for v in V)
    anti = [lookup[minus(v)] for v in V]
    ips = [[dot(v,w) for w in V] for v in V]
    E = [(i,j) for i in range(120) for j in range(i+1,120) if ips[i][j] == (0,2)]
    adj = [set() for _ in V]
    for i,j in E: adj[i].add(j); adj[j].add(i)
    triangles = sorted({(a,b,c) for a,b in E for c in adj[a]&adj[b] if c>b})
    tets = sorted({(a,b,c,d) for a,b,c in triangles for d in adj[a]&adj[b]&adj[c] if d>c})
    assert (len(E),len(triangles),len(tets)) == (720,1200,600)
    assert set(map(len,adj)) == {12}
    face_tets, edge_tets, vertex_tets = defaultdict(list),defaultdict(list),defaultdict(list)
    normals = []
    for ti,t in enumerate(tets):
        n = vsum([V[i] for i in t]); c = dot(n,V[t[0]])
        assert c == (4,6) and dot(n,n) == scale(c,4)
        assert [i for i,v in enumerate(V) if sign(sub(dot(n,v),c)) == 0] == list(t)
        assert all(sign(sub(dot(n,v),c)) <= 0 for v in V)
        normals.append(n)
        for f in combinations(t,3): face_tets[f].append(ti)
        for e in combinations(t,2): edge_tets[e].append(ti)
        for v in t: vertex_tets[v].append(ti)
    assert set(map(len,face_tets.values())) == {2}
    assert set(map(len,edge_tets.values())) == {5}
    assert set(map(len,vertex_tets.values())) == {20}
    dual_edges = sorted(tuple(sorted(v)) for v in face_tets.values())
    dadj = [set() for _ in tets]
    for a,b in dual_edges: dadj[a].add(b); dadj[b].add(a)
    assert set(map(len,dadj)) == {4}
    for ts in edge_tets.values():
        assert all(len(dadj[i]&set(ts)) == 2 for i in ts)
    for v,ts in vertex_tets.items():
        assert sum(len(dadj[i]&set(ts)) for i in ts)//2 == 30
        assert sum(v in e for e in E) == 12

    # Every 24-cell contains an orthogonal 16-cell; inspect all 75 such frames.
    reps = [i for i in range(120) if i < anti[i]]
    orth = {i:{j for j in reps if ips[i][j] == ZERO} for i in reps}
    frames = [(a,b,c,d) for a in reps for b in orth[a] if b>a
              for c in orth[a]&orth[b] if c>b for d in orth[a]&orth[b]&orth[c] if d>c]
    cells = set()
    for frame in frames:
        points = {i for j in frame for i in (j,anti[j])}
        for ss in product((-1,1),repeat=4):
            v = half(vsum([tuple(scale(x,s) for x in V[i]) for i,s in zip(frame,ss)]))
            assert v in lookup
            points.add(lookup[v])
        assert len(points) == 24
        cells.add(tuple(sorted(points)))
    cells = sorted(cells); assert len(frames) == 75 and len(cells) == 25
    C0 = tuple(i for i,v in enumerate(V) if all(b == 0 for a,b in v))
    c0 = cells.index(C0); assert len(C0) == 24
    for C in cells:
        deg = [sum(ips[i][j] == (2,0) for j in C) for i in C]
        assert set(deg) == {8} and all(anti[i] in C for i in C)
        assert not any(j in adj[i] for i in C for j in C)
    inter = Counter(len(set(a)&set(b)) for a,b in combinations(cells,2))
    assert inter == {0:100,6:200}
    assert set(sum(i in C for C in cells) for i in range(120)) == {5}
    # Relational cross-check: antipodes and 24-cell edges can be recovered from
    # graph distances, without treating the Euclidean metric as substrate data.
    import networkx as nx
    native=nx.Graph(); native.add_nodes_from(range(120)); native.add_edges_from(E)
    dist=dict(nx.all_pairs_shortest_path_length(native))
    assert all([j for j in range(120) if dist[i][j]==5]==[anti[i]] for i in range(120))
    reference=nx.Graph(); reference.add_nodes_from(C0)
    reference.add_edges_from((i,j) for i,j in combinations(C0,2) if ips[i][j]==(2,0))
    for C in cells:
        second=nx.Graph(); second.add_nodes_from(C)
        second.add_edges_from((i,j) for i,j in combinations(C,2) if dist[i][j]==2)
        assert nx.is_isomorphic(second,reference)
        assert all((dist[i][j]==2)==(ips[i][j]==(2,0)) for i,j in combinations(C,2))

    # Exact 24-cell automorphisms: 3 orthogonal frames * 24 orders *16 signs.
    cframes = [f for f in frames if set(f).issubset(C0)]
    aut24, stab, actions = [], [], []
    cell_lookup = {tuple(C):i for i,C in enumerate(cells)}
    for f in cframes:
        for order in permutations(f):
            for ss in product((-1,1),repeat=4):
                columns = [tuple(scale(x,s) for x in V[i]) for i,s in zip(order,ss)]
                def apply(v):
                    z = tuple(ZERO for _ in range(4))
                    for x,col in zip(v,columns): z = tuple(add(a,mul(x,b)) for a,b in zip(z,col))
                    if any(a%2 or b%2 for a,b in z): return None
                    return tuple((a//2,b//2) for a,b in z)
                cp = tuple(lookup[apply(V[i])] for i in C0)
                aut24.append(cp)
                image = [apply(v) for v in V]
                if not all(v in lookup for v in image): continue
                perm = [lookup[v] for v in image]; stab.append(perm)
                actions.append([cell_lookup[tuple(sorted(perm[i] for i in C))] for C in cells])
    assert len(set(aut24)) == 1152 and len(stab) == 576
    orbits = {tuple(sorted({a[j] for a in actions})) for j in range(25)}
    assert sorted(map(len,orbits)) == [1,8,16]
    assert all(len(set(C0)&set(cells[j])) == (24 if len(o)==1 else 0 if len(o)==8 else 6)
               for o in orbits for j in o)
    # All root reflections certify transitivity without enumerating 14400 elements.
    refperms = []
    for r in V:
        image = [half(tuple(sub(scale(x,2),mul(dot(v,r),y)) for x,y in zip(v,r))) for v in V]
        assert all(v in lookup for v in image)
        refperms.append([lookup[v] for v in image])
    orbit, pending = {c0},[c0]
    while pending:
        c = pending.pop()
        for p in refperms:
            j = cell_lookup[tuple(sorted(p[i] for i in cells[c]))]
            if j not in orbit: orbit.add(j); pending.append(j)
    assert len(orbit) == 25
    # Overlap-six objects are A2 hexagons (not native 600-cell faces).
    examples = {}
    for size in (0,6):
        j = next(j for j,C in enumerate(cells) if len(set(C0)&set(C)) == size)
        common = sorted(set(C0)&set(cells[j]))
        if size == 6: assert all(sum(ips[i][k] == (2,0) for k in common)==2 for i in common)
        examples[str(size)] = {"cell_ids":[c0,j],"intersection":common}
    data = {"coordinate_convention":"radius 2; coordinates a+b*phi; divide by 2 for S3",
        "vertices":V,"edges":E,"triangles":triangles,"tetrahedra":tets,
        "antipodes":anti,"cells24":cells,"standard_cell24_id":c0,
        "dual_edges":dual_edges,"dual_cells":[vertex_tets[i] for i in range(120)],
        "stabilizer_permutations":stab,"intersection_representatives":examples}
    summary = {"classification":"exact computationally verified", "f_vector_600":[120,720,1200,600],
        "f_vector_dual":[600,1200,720,120],"supporting_hyperplanes_verified":600,
        "orthogonal_frames":75,"inscribed24":25,"antipodal_pairs_per24":12,
        "24cell_native600_edges":0,"intersection_histogram":dict(inter),
        "aut24_order":1152,"ambient24_stabilizer_order":576,"H4_order_from_orbit_stabilizer":14400,
        "24cell_stabilizer_orbit_lengths":[1,8,16],"ordered_pair_stabilizer_orders":[72,36],
        "seconds":round(time.perf_counter()-started,3)}
    (HERE/"geometry.json").write_text(json.dumps(data,separators=(",",":"))+"\n")
    (HERE/"geometry-summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))

if __name__ == "__main__": build()
