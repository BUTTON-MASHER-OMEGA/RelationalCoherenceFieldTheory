"""Small numerical Delaunay comparisons and explicit geometric shadow tests.

Every floating result is diagnostic. Exact native incidence is supplied separately.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json
import os
import time
import numpy as np
import scipy
from scipy.spatial import ConvexHull,Delaunay,QhullError
import geometry as g
from links import div

HERE=Path(os.environ.get('OPS004A_OUTPUT',str(Path(__file__).resolve().parent)))
def build():
    start=time.perf_counter(); d=json.loads((HERE/'geometry.json').read_text())
    V=[tuple(tuple(x) for x in v) for v in d['vertices']]
    E=list(map(tuple,d['edges'])); T=list(map(tuple,d['tetrahedra']))
    QV=[(v[0],v[2],v[1],v[3]) for v in V]
    facet=T[0]; n=g.vsum([V[i] for i in facet]); c=g.dot(n,V[facet[0]])
    def refl(v):
        k=div(g.scale(g.sub(g.dot(n,v),c),2),g.dot(n,n))
        return tuple(g.sub(x,g.mul(k,y)) for x,y in zip(v,n))
    RV=list(map(refl,V))
    q=(1,2,3,5); a,b,y,z=q; norm=sum(v*v for v in q)
    M=[[F(a*a+b*b-y*y-z*z,norm),F(2*(b*y-a*z),norm),F(2*(b*z+a*y),norm)],
       [F(2*(b*y+a*z),norm),F(a*a-b*b+y*y-z*z,norm),F(2*(y*z-a*b),norm)],
       [F(2*(b*z-a*y),norm),F(2*(y*z+a*b),norm),F(a*a-b*b-y*y+z*z,norm)]]
    PV=[(v[0],)+tuple(tuple(sum(M[i][j]*v[j+1][k] for j in range(3)) for k in range(2))
                     for i in range(3)) for v in V]
    def union(second):
        vs=V[:]; lookup={v:i for i,v in enumerate(vs)}; mapping=[]
        for v in second:
            if v not in lookup: lookup[v]=len(vs);vs.append(v)
            mapping.append(lookup[v])
        nativeE={tuple(e) for e in E}|{tuple(sorted(mapping[i] for i in e)) for e in E}
        nativeT={tuple(t) for t in T}|{tuple(sorted(mapping[i] for i in t)) for t in T}
        return vs,nativeE,nativeT
    samples={'native':(V,set(E),set(T)),'shared24':union(QV),'shared_pair':union(PV),'shared_facet':union(RV)}
    comparisons={}; shadow={}; alltri={}
    for name,(vs,ne,nt) in samples.items():
        X=np.array([g.floatv(v) for v in vs]); hull=ConvexHull(X)
        hf={tuple(sorted(map(int,t))) for t in hull.simplices}
        item={'points':len(vs),'hull_facets':len(hf),'native_tetrahedra':len(nt),
              'native_tetrahedra_on_joint_hull':len(nt&hf),'classification':'numerically supported'}
        try:
            tri=Delaunay(X,qhull_options='Qbb Qc Qz Q12')
            ds={tuple(sorted(map(int,t))) for t in tri.simplices}; alltri[name]=ds
            de={e for t in ds for e in combinations(t,2)}
            dfaces={f for t in ds for f in combinations(t,4)}
            item.update(delaunay_4simplices=len(ds),delaunay_edges=len(de),
                edges_beyond_native_union=len(de-ne),native_edges_missing=len(ne-de),
                native_tetrahedra_as_Delaunay_3faces=len(nt&dfaces),omitted_coplanar=len(tri.coplanar))
            # ConvexHull comparison must reproduce native exact spherical boundary.
            if name=='native': assert hf==nt
        except QhullError as err: item['qhull_failure']=str(err).splitlines()[0]
        comparisons[name]=item
        # Explicit coordinate-forgetting shadow, not OPS or RCMT projection.
        image={v[1:] for v in vs}
        shadow[name]={'vertices_before':len(vs),'distinct_R3_images':len(image),
            'injective_on_vertices':len(vs)==len(image),
            'collapsed_native_edges':sum(vs[a][1:]==vs[b][1:] for a,b in ne)}
    # Exact supporting-face gate: Qhull may triangulate larger flat facets.
    support={}
    for name,second in (('shared24',QV),('shared_facet',RV)):
        counts=Counter()
        for t in T:
            normal=g.vsum([V[i] for i in t]); threshold=g.dot(normal,V[t[0]])
            vals=[g.sign(g.sub(g.dot(normal,v),threshold)) for v in second]
            if any(x>0 for x in vals): counts['violated_by_other_enclosure']+=1
            else:
                boundary_points={V[i] for i in t}|{v for v,s in zip(second,vals) if s==0}
                counts['strict_tetrahedral_face' if len(boundary_points)==4 else 'part_of_larger_flat_face']+=1
        support[name]=dict(counts)
    perturb=[]
    for seed in (4,17):
        X=np.array([g.floatv(v) for v in V]); rng=np.random.default_rng(seed)
        Xp=X+1e-7*rng.normal(size=X.shape)
        h={tuple(sorted(map(int,t))) for t in ConvexHull(Xp).simplices}
        tri=Delaunay(Xp,qhull_options='Qbb Qc Qz Q12')
        ts={tuple(sorted(map(int,t))) for t in tri.simplices}
        perturb.append({'seed':seed,'sigma':1e-7,'hull_equals_native':h==set(T),
            'Delaunay_4simplices':len(ts),'simplices_changed_from_unperturbed':len(ts^alltri['native'])})
    # Exact polar dual coordinate p=n/c satisfies p.v=1 on its tetrahedron.
    polar=[]
    for t in T:
        n0=g.vsum([V[i] for i in t]); cc=g.dot(n0,V[t[0]])
        p=tuple(div(x,cc) for x in n0)
        assert all(g.dot(p,V[i])==(1,0) for i in t)
        polar.append(p)
    assert len(set(polar))==600
    shadow['native_polar_dual']={'vertices_before':600,'distinct_R3_images':len({v[1:] for v in polar}),
        'collapsed_dual_edges':sum(polar[a][1:]==polar[b][1:] for a,b in d['dual_edges'])}
    result={'classification':'numerical Delaunay diagnostics; exact coordinate shadow counts',
        'scipy':scipy.__version__,'qhull_options':'Qbb Qc Qz Q12; no QJ',
        'comparisons':comparisons,'perturbations':perturb,'coordinate_forgetting_shadow':shadow,
        'exact_support_gate_for_600_A_tetrahedra':support,
        'exact_lift_degeneracy':'all centered radius-1 points satisfy squared norm=1; lifted affine rank=4, not 5',
        'spherical_alternative':'exact supporting tetrahedra on native S3, certified in geometry.py',
        'seconds':round(time.perf_counter()-start,3)}
    (HERE/'comparison-results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':build()
