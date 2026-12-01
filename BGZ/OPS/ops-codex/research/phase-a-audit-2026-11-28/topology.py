from core import *
def complex_on(vs,S):return {tuple(s) for sk in S for s in sk if set(s)<=set(vs)}
def collapse(C):
 C=set(C);sup={f:{t for t in C if len(t)>len(f) and set(f)<set(t)} for f in C};certificate=[]
 while True:
  possible=[(f,next(iter(ts))) for f,ts in sup.items() if f in C and len(ts)==1 and len(next(iter(ts)))==len(f)+1]
  if not possible:break
  f,t=min(possible,key=lambda z:(-len(z[1]),z));C.remove(f);C.remove(t);certificate.append([f,t])
  for z in (f,t):
   for k in range(1,len(z)):
    for sub in combinations(z,k):sup[sub].discard(z)
 return certificate,sorted(C,key=lambda x:(len(x),x))
def surface(C):
 vv={s[0] for s in C if len(s)==1};ee=[s for s in C if len(s)==2];ff=[s for s in C if len(s)==3]
 g=nx.Graph();g.add_nodes_from(vv);g.add_edges_from(ee);ec=Counter(e for f in ff for e in combinations(f,2));bd=[e for e in ee if ec[e]==1]
 manifold=all(ec[e] in (1,2) for e in ee)
 for v in vv:
  lg=nx.Graph();lg.add_nodes_from(w for e in ee if v in e for w in e if w!=v);lg.add_edges_from(tuple(w for w in f if w!=v) for f in ff if v in f)
  degrees=list(dict(lg.degree()).values());manifold &= bool(len(lg)>0 and nx.is_connected(lg) and (all(d==2 for d in degrees) or (degrees.count(1)==2 and all(d in (1,2) for d in degrees))))
 bg=nx.Graph();bg.add_edges_from(bd)
 return {'V':len(vv),'E':len(ee),'F':len(ff),'connected':len(g)>0 and nx.is_connected(g),'chi':len(vv)-len(ee)+len(ff),
 'surface_manifold':bool(manifold),'boundary_components':nx.number_connected_components(bg) if bd else 0,'boundary_edges':len(bd)}
def examine(vs,S):
 C=complex_on(vs,S);counts=[sum(len(s)==k for s in C) for k in range(1,5)];tets=[t for t in C if len(t)==4]
 incidence=Counter(f for t in tets for f in combinations(t,3));boundary=[f for f,n in incidence.items() if n==1]
 BC={f for t in boundary for k in (1,2,3) for f in combinations(t,k)};bs=surface(BC)
 links=[]
 for v in sorted(vs):
  lc={tuple(w for w in s if w!=v) for s in C if v in s and len(s)>1};r=surface(lc)
  r['vertex']=v;r['sphere_or_disk']=r['surface_manifold'] and r['connected'] and ((r['boundary_edges']==0 and r['chi']==2) or (r['boundary_components']==1 and r['chi']==1));links.append(r)
 cert,remainder=collapse(C)
 # All cohomology dimensions are exact, no manifold inference from them.
 levels=[sorted(s for s in C if len(s)==k) for k in range(1,5)];rr=[]
 for k in range(3):
  idx={s:i for i,s in enumerate(levels[k])};rr.append(rank(mask(idx[f] for f in combinations(t,k+1)) for t in levels[k+1]))
 betti=[counts[0]-rr[0],counts[1]-sum(rr[:2]),counts[2]-sum(rr[1:]),counts[3]-rr[2]]
 graph_spine=max(map(len,remainder),default=0)<=2
 return {'counts':counts,'betti':betti,'all_vertex_links_sphere_or_disk':all(r['sphere_or_disk'] for r in links),'vertex_links':links,'boundary':bs,
 'collapse_certificate':cert,'collapse_remainder':remainder,'graph_spine':graph_spine,'graph_spine_rank':betti[1] if graph_spine else None}
def main():
 d=json.loads((P/'ensemble.json').read_text());S=[[tuple(t) for t in sk] for sk in d['simplices']];X=d['carriers'];m=np.load(P/'matrices.npz');g=nx.from_numpy_array(m['adj']);center=d['pointed'][0][0]
 B=nx.single_source_shortest_path_length(g,center,cutoff=2).keys();sym=json.loads((P/'symmetry-results.json').read_text());over=max(sym['intersection_catalog'],key=lambda r:r['counts'][0])
 out={'ball_B2':examine(B,S),'X40':examine(X[0],S),'maximum_overlap':examine(over['intersection_vertices'],S)}
 vs=set(over['intersection_vertices']);tets=[q for q in S[3] if set(q)<=vs]
 pureS=[sorted({f for q in tets for f in combinations(q,k)}) for k in range(1,5)]
 out['maximum_overlap_tetrahedral_part']=examine(vs,pureS)
 # Every X40 cohomology checked independently, rather than extrapolated from representative.
 cohom=[]
 for x in X:
  C=complex_on(x,S);lev=[sorted(s for s in C if len(s)==k) for k in range(1,5)];rr=[]
  for k in range(3):
   ix={s:i for i,s in enumerate(lev[k])};rr.append(rank(mask(ix[f] for f in combinations(t,k+1)) for t in lev[k+1]))
  cohom.append([len(lev[0])-rr[0],len(lev[1])-rr[0]-rr[1],len(lev[2])-rr[1]-rr[2],len(lev[3])-rr[2]])
 out['ensemble_betti_histogram']=dict(Counter(map(str,cohom)));dump('topology-results.json',out)
 print(json.dumps({k:{q:v for q,v in x.items() if q not in ('collapse_certificate','vertex_links','collapse_remainder')} for k,x in out.items() if k!='ensemble_betti_histogram'},indent=2));print(out['ensemble_betti_histogram'])
if __name__=='__main__':main()
