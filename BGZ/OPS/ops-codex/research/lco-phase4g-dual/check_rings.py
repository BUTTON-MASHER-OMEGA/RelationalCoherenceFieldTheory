"""Check vertex contacts between polar heptagons, including antipodes."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np
import networkx as nx
from scipy.spatial import ConvexHull
X=np.load(Path(__file__).resolve().parent.parent/'lco-phase4b-composite/batch2081.npz')['end']
for i,x in enumerate(X):
    p=x.reshape(-1,4)
    opposite=(p@p.T).argmin(1)
    assert np.allclose(p[opposite],-p)
    h=ConvexHull(p)
    d=defaultdict(set)
    for j,t in enumerate(h.simplices):
        for e in combinations(sorted(t),2):d[e].add(j)
    a=[e for e in d if len(d[e])==7]
    if not a:
        assert len(h.simplices)==600
        continue
    assert len(a)==24 and len(set(sum(a,())))==48
    g=nx.Graph()
    g.add_nodes_from(a)
    for e,f in combinations(a,2):
        shared=d[e]&d[f]
        if shared:
            assert len(shared)==1
            g.add_edge(e,f)
    assert set(dict(g.degree).values())=={2}
    cycles=nx.cycle_basis(g)
    assert sorted(map(len,cycles))==[12,12]
    for cycle in cycles:
        labels=[tuple(v//24 for v in e) for e in cycle]
        assert labels[:6]==labels[6:] and len(set(labels))==6
        assert all(tuple(sorted(opposite[list(e)]))==cycle[(j+6)%12] for j,e in enumerate(cycle))
    print(i,'two 12-cycles, opposite at six')
