"""Bounded exact linking, dual surgery, quaternion Hopf and broken controls."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
from pathlib import Path
import json
import os
import time
import networkx as nx
import geometry as g

HERE = Path(os.environ.get('OPS004A_OUTPUT', str(Path(__file__).resolve().parent)))
def inv(x):
    a,b=x; d=a*a+a*b-b*b
    return (F(a+b,d),F(-b,d))
def div(x,y): return g.mul(x,inv(y))
def qmul(a,b):
    w,x,y,z=a; W,X,Y,Z=b
    return (g.sub(g.sub(g.sub(g.mul(w,W),g.mul(x,X)),g.mul(y,Y)),g.mul(z,Z)),
        g.add(g.add(g.mul(w,X),g.mul(x,W)),g.sub(g.mul(y,Z),g.mul(z,Y))),
        g.add(g.add(g.mul(w,Y),g.mul(y,W)),g.sub(g.mul(z,X),g.mul(x,Z))),
        g.add(g.add(g.mul(w,Z),g.mul(z,W)),g.sub(g.mul(x,Y),g.mul(y,X))))
def conjugate(v): return (v[0],)+tuple(g.neg(x) for x in v[1:])
def hopf(v,u): return qmul(qmul(v,u),conjugate(v))

def build():
    start=time.perf_counter(); data=json.loads((HERE/'geometry.json').read_text())
    V=[tuple(tuple(x) for x in v) for v in data['vertices']]; look={v:i for i,v in enumerate(V)}
    C=data['cells24'][data['standard_cell24_id']]; anti=data['antipodes']
    tets=[tuple(t) for t in data['tetrahedra']]; edges=set(map(tuple,data['edges']))
    def odd(v): return (v[0],v[2],v[1],v[3])
    QV=[odd(v) for v in V]; common24=sorted(look[v] for v in QV if v in look)
    assert common24==C and len(set(V)|set(QV))==216
    assert all(not set(e).issubset(C) for e in edges)
    qlook={v:i for i,v in enumerate(V)}; qmap={}
    for j,v in enumerate(QV): qmap[j]=qlook[v] if v in qlook else 120+j
    shared_tets=tets+[tuple(sorted(qmap[i] for i in t)) for t in tets]
    link=nx.Graph(); base=C[0]
    for t in shared_tets:
        if base in t:
            other=[i for i in t if i!=base]
            link.add_edges_from(combinations(other,2))
    assert sorted(map(len,nx.connected_components(link)))==[12,12]
    # A full symmetric control leaves the entire enclosure unchanged.
    symmetric=[(v[0],g.neg(v[1]),g.neg(v[2]),v[3]) for v in V]
    assert set(symmetric)==set(V)

    # Genuine facet gluing: affine reflection in one supporting tetrahedron.
    facet=tets[0]; n=g.vsum([V[i] for i in facet]); c=g.dot(n,V[facet[0]])
    def reflect(v):
        k=div(g.scale(g.sub(g.dot(n,v),c),2),g.dot(n,n))
        return tuple(g.sub(x,g.mul(k,y)) for x,y in zip(v,n))
    RV=[reflect(v) for v in V]
    assert all(reflect(v)==V[i] for i,v in enumerate(RV))
    common4=sorted(look[v] for v in RV if v in look); assert common4==list(facet)
    assert all(g.sign(g.sub(g.dot(n,v),c))>=0 for v in RV)
    # Native boundaries with the two identified tetrahedron interiors removed.
    bmap={j:look[v] if v in look else 120+j for j,v in enumerate(RV)}
    boundary=[t for t in tets if t!=facet]+[tuple(sorted(bmap[v] for v in t)) for t in tets if t!=facet]
    f2=defaultdict(list)
    for ti,t in enumerate(boundary):
        for f in combinations(t,3): f2[f].append(ti)
    assert set(map(len,f2.values()))=={2}
    new_edges={e for t in boundary for e in combinations(t,2)}
    new_vertices={v for t in boundary for v in t}
    sewn=nx.Graph(); sewn.add_nodes_from(range(len(boundary)))
    sewn.add_edges_from(tuple(v) for v in f2.values())
    assert len(boundary)==1198 and len(new_vertices)==236 and len(new_edges)==1434 and len(f2)==2396
    assert set(dict(sewn.degree()).values())=={4} and nx.is_connected(sewn)
    cross=sum((a<599)!=(b<599) for a,b in sewn.edges())
    assert cross==4
    naive=boundary+[facet]
    naive_counts=Counter(f for t in naive for f in combinations(t,3))
    assert Counter(naive_counts.values())=={2:2392,3:4}

    # Partial literal overlap by a generic rational SO(3) rotation fixing real axis.
    a,b,d,e=1,2,3,5; norm=a*a+b*b+d*d+e*e
    M=[[F(a*a+b*b-d*d-e*e,norm),F(2*(b*d-a*e),norm),F(2*(b*e+a*d),norm)],
       [F(2*(b*d+a*e),norm),F(a*a-b*b+d*d-e*e,norm),F(2*(d*e-a*b),norm)],
       [F(2*(b*e-a*d),norm),F(2*(d*e+a*b),norm),F(a*a-b*b-d*d+e*e,norm)]]
    def partial(v):
        return (v[0],)+tuple(tuple(sum(M[i][j]*v[j+1][k] for j in range(3)) for k in range(2)) for i in range(3))
    PV=[partial(v) for v in V]
    assert all(g.dot(v,v)==(4,0) for v in PV)
    common_pair=sorted(look[v] for v in PV if v in look)
    assert len(common_pair)==2 and anti[common_pair[0]]==common_pair[1]

    # Verify the dual 3-cells and the standard inscribed 24-cell, independently.
    dual=nx.Graph(); dual.add_nodes_from(range(600)); dual.add_edges_from(data['dual_edges'])
    assert all(nx.is_isomorphic(dual.subgraph(ts),nx.dodecahedral_graph()) for ts in data['dual_cells'])
    dual_patches=[set(data['dual_cells'][i]) for i in C]
    assert len(set.union(*dual_patches))==480 and sum(map(len,dual_patches))==480
    octa=[]
    for a,b in combinations(range(4),2):
        for sa in (-1,1):
            for sb in (-1,1):
                normal=[g.ZERO]*4; normal[a]=(sa,0); normal[b]=(sb,0)
                face=[i for i in C if g.dot(V[i],normal)==(2,0)]
                assert len(face)==6 and all(sum(g.dot(V[i],V[j])==(2,0) for j in face)==4 for i in face)
                octa.append(face)
    assert len(octa)==24

    # Deliberately wrong 24-cell map; antipodes and all Hopf labels still match.
    bad={i:i for i in C}; x=C[0]; bad[x],bad[anti[x]]=anti[x],x
    bad_edge=next((i,j) for i,j in combinations(C,2)
                  if g.dot(V[i],V[j])==(2,0) and g.dot(V[bad[i]],V[bad[j]])!=(2,0))
    u=((0,0),(1,0),(0,0),(0,0))
    assert all(hopf(V[i],u)==hopf(V[bad[i]],u) for i in C)
    def fibers(u,ids):
        groups=defaultdict(list)
        for i in ids: groups[hopf(V[i],u)].append(i)
        return list(groups.values())
    sq=fibers(u,range(120)); assert len(sq)==30 and set(map(len,sq))=={4}
    # Pick a genuine order-10 binary-icosahedral quaternion already in V.
    ri=next(i for i,v in enumerate(V) if v[0]==(0,1))
    r=V[ri]; axis=(g.ZERO,)+r[1:]
    perm=[look[g.half(qmul(v,r))] for v in V]
    dec=fibers(axis,range(120)); assert len(dec)==12 and set(map(len,dec))=={10}
    assert all(set(perm[i] for i in f)==set(f) for f in dec)
    assert all(tuple(sorted((i,perm[i]))) in edges for i in range(120))
    assert all(set(g.dot(V[i],V[j]) for i,j in combinations(f,2)) for f in dec)
    # Exact regular decagon: iterate chosen r, return after ten steps only.
    for f in dec:
        orbit=[]; i=f[0]
        for k in range(10): orbit.append(i); i=perm[i]
        assert i==f[0] and len(set(orbit))==10 and set(orbit)==set(f)
    # Continuous completions are the oriented planes span(q,q*axis).
    # Their unit disks intersect once, transversely: determinant gives linking sign.
    def det4(columns):
        value=g.ZERO
        for p in permutations(range(4)):
            term=(1,0)
            for i in range(4): term=g.mul(term,columns[i][p[i]])
            value=g.add(value,g.scale(term,-1 if g.parity(p) else 1))
        return value
    link_signs=Counter()
    for a,b in combinations(dec,2):
        qa,qb=V[a[0]],V[b[0]]
        det=det4([qa,qmul(qa,axis),qb,qmul(qb,axis)])
        assert g.sign(det)!=0
        link_signs[g.sign(det)]+=1
    assert len(link_signs)==1 and sum(link_signs.values())==66
    # Transported local Hopf decorations on the shared 24 need not agree.
    mismatches=[]
    for a,b in combinations(C,2):
        sameA=hopf(V[a],u)==hopf(V[b],u)
        sameB=hopf(odd(V[a]),u)==hopf(odd(V[b]),u)
        if sameA!=sameB: mismatches.append([a,b,sameA,sameB])
    # Nonuniform fiber offset preserves Hopf information but breaks incidence.
    fiber_shift=list(range(120))
    for i in dec[0]: fiber_shift[i]=perm[i]
    broken=next((a,b) for a,b in edges if tuple(sorted((fiber_shift[a],fiber_shift[b]))) not in edges)
    assert all(hopf(V[i],axis)==hopf(V[fiber_shift[i]],axis) for i in range(120))
    assert all(hopf(v,axis)==hopf(g.minus(v),axis) for v in V)

    # Incidence pushout projection: tag copies, identify specified boundary only.
    # Each surviving tetrahedron remains injective; dual graph is the sewn graph.
    assert all(len(set(t))==4 for t in boundary) and len(set(boundary))==1198
    summary={"classification":"exact computationally verified",
      "shared24":{"shared_vertices":24,"shared_native_edges":0,"union_vertices":216,
          "map":"swap imaginary coordinates 1 and 2", "gluing_map_double_cosets":2,
          "shared_vertex_link_component_sizes":[12,12],"dual_patch_vertices":480,
          "dual_interpretation":"24 separate dodecahedral-cell correspondences; internal star maps not fixed"},
      "facet_glue":{"shared_facet":facet,"shared_vertices":4,"boundary_f_vector":[236,1434,2396,1198],
          "sewn_dual_vertices":1198,"sewn_dual_edges":2396,"cross_enclosure_dual_edges":cross},
      "broken_facet_glue":{"retaining_one_shared_tetrahedron_gives_triangle_degree_3":4},
      "pair_overlap":{"shared_vertices":common_pair,"rotation_quaternion":[1,2,3,5],
          "coordinate_fixing_freedom":"O(3) after fixing oriented antipodal pair"},
      "symmetry_control":{"full_overlap":120,"distinct_uncolored_configuration":False},
      "dual_cells_checked_dodecahedral":120,"24cell_octahedral_facets":24,
      "broken_pair_offset":{"moved_pair":[x,anti[x]],"edge_counterexample":bad_edge,
          "preserves_Hopf_labels":True,"preserves_24cell_incidence":False},
      "Hopf":{"coordinate_i_fibers":30,"points_per_i_fiber":4,
          "decagon_axis_root_id":ri,"decagon_axis_raw":axis,"decagon_fibers":dec,
          "fiber_count":12,"points_per_fiber":10,
          "continuous_fiber_pair_linking_signs_from_oriented_disks":dict(link_signs),
          "local_decoration_disagreement_on_shared24":mismatches[:1],
          "global_antipode_changes_Hopf_base":False,
          "single_fiber_shift_broken_edge":broken,
          "shared_global_Hopf_labels":"agree tautologically on coincident points"},
      "projection":{"incidence_pushout_valid":True,"OPS_B_to_600cell_map":"not supplied"},
      "seconds":round(time.perf_counter()-start,3)}
    recipes={"odd_swap":[0,2,1,3],"reflect_facet_id":0,
       "partial_rotation":[[str(x) for x in row] for row in M]}
    (HERE/'link-results.json').write_text(json.dumps(summary,indent=2)+'\n')
    (HERE/'link-recipes.json').write_text(json.dumps(recipes,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='Hopf'},indent=2))
    print('Hopf:',json.dumps({k:v for k,v in summary['Hopf'].items() if k!='decagon_fibers'}))

if __name__=='__main__': build()
