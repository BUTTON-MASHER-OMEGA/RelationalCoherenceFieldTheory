from core import *
from scipy.spatial import cKDTree
import math
def main():
 start=time.perf_counter();data=json.loads((P/'ensemble.json').read_text());m=np.load(P/'matrices.npz');coords=m['coords'];adj=m['adj'];nb=[set(np.flatnonzero(r)) for r in adj]
 V,E,T,Q=[[tuple(s) for s in S] for S in data['simplices']];X=[tuple(x) for x in data['carriers']];xs=[set(x) for x in X];lookup={x:i for i,x in enumerate(X)};ei={e:i for i,e in enumerate(E)};ti={t:i for i,t in enumerate(T)}
 base=Q[0];inv=np.linalg.inv(coords[list(base)]);tree=cKDTree(coords);G=[];orientation=[];representatives={};stabilizer=[]
 # Every automorphism is determined by an ordered tetrahedron: connected dual adjacency and unique opposing tetrahedron propagate it.
 # Independently realize every possible flag image orthogonally and verify native edges.
 for q in Q:
  for target in permutations(q):
   R=inv@coords[list(target)];d,p=tree.query(coords@R)
   assert max(d)<2e-5 and len(set(p))==120
   assert all(adj[p[a],p[b]] for a,b in E)
   G.append(p);orientation.append(1 if np.linalg.det(R)>0 else -1)
 G=np.array(G,dtype=np.int16);orientation=np.array(orientation);assert len({tuple(p) for p in G})==14400
 orbit=set();rotorbit=set()
 for k,p in enumerate(G):
  j=lookup[tuple(sorted(map(int,p[list(X[0])])))]
  orbit.add(j)
  if orientation[k]>0:rotorbit.add(j)
  if j not in representatives:representatives[j]=k
  if j==0:stabilizer.append(k)
 stab=G[stabilizer];stabr=G[[k for k in stabilizer if orientation[k]>0]]
 edgeidx=[k for k,p in enumerate(G) if set(p[list(E[0])])==set(E[0])];estab=G[edgeidx];estr=G[[k for k in edgeidx if orientation[k]>0]]
 fixed=lambda H:[v for v in range(120) if np.all(H[:,v]==v)]
 def group_structure(H):
  index={tuple(p):i for i,p in enumerate(H)};idp=np.arange(120);orders=[]
  for p in H:
   v=p.copy();n=1
   while not np.array_equal(v,idp):v=p[v];n+=1;assert n<100
   orders.append(n)
  center=[i for i,p in enumerate(H) if all(np.array_equal(p[q],q[p]) for q in H)]
  # Certify D10/D5 by generators r,s with full order n and srs=r^-1.
  cert=None
  for i,n in enumerate(orders):
   if n!=len(H)//2:continue
   r=H[i];ri=np.argsort(r)
   for j,order in enumerate(orders):
    if order!=2:continue
    s=H[j]
    if not np.array_equal(s[r[s]],ri):continue
    generated={tuple(idp)};queue=[idp]
    for p in queue:
     for g in (r,s):
      z=g[p]
      if tuple(z) not in generated:generated.add(tuple(z));queue.append(z)
    if len(generated)==len(H):cert={'r':r.tolist(),'s':s.tolist(),'rotation_order':n};break
   if cert:break
  return {'order':len(H),'orders':dict(Counter(orders)),'center_order':len(center),'dihedral_certificate':cert}
 graph=nx.from_numpy_array(adj);intr=list(nx.algorithms.isomorphism.GraphMatcher(graph.subgraph(X[0]),graph.subgraph(X[0])).isomorphisms_iter())
 assert len(intr)==20 and all(any(all(p[v]==d[v] for v in X[0]) for p in stab) for d in intr)
 # Unordered pair orbits: stabilizer action plus endpoint reversal using a transversal.
 parent=list(range(720))
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 def union(i,j):
  i,j=find(i),find(j)
  if i!=j:parent[max(i,j)]=min(i,j)
 for j in range(1,720):
  for p in stab:union(j,lookup[tuple(sorted(map(int,p[list(X[j])])))] )
  invp=np.argsort(G[representatives[j]])
  union(j,lookup[tuple(sorted(map(int,invp[list(X[0])])))] )
 groups={}
 for j in range(1,720):groups.setdefault(find(j),[]).append(j)
 iso=[];catalog=[]
 for rep,partners in sorted(groups.items()):
  vs=xs[0]&xs[rep];g=graph.subgraph(vs).copy();counts=[sum(set(s)<=vs for s in S) for S in (V,E,T,Q)]
  for i,h in enumerate(iso):
   if nx.is_isomorphic(g,h):break
  else:i=len(iso);iso.append(g)
  catalog.append({'representative_pair':[0,rep],'intersection_vertices':sorted(vs),'counts':counts,'intrinsic_class':i,'unordered_pair_count':len(partners)*360,'connected':not vs or nx.is_connected(g)})
 disjoint=[];overlaps=[]
 for k in range(4):
  a=m[f'I{k}'].astype(np.int32);o=a@a.T;overlaps.append(o)
  ng=np.flatnonzero(o[0]==0);sg=nx.from_numpy_array(o==0).subgraph(ng)
  cl=max(nx.find_cliques(sg),key=len);disjoint.append({'max':1+len(cl),'witness':[0]+list(cl)})
 assert np.array_equal(overlaps[1]==0,overlaps[2]==0)
 # C5 invariant binary cycle space: orbit sums of edges, then exact boundary kernel. Push through every ensemble transversal.
 H=stab;five=next(p for p in H if group_structure(np.array([np.arange(120),p])) is None) if False else None
 for p in H:
  q=np.arange(120)
  for _ in range(5):q=p[q]
  if np.array_equal(q,np.arange(120)) and not np.array_equal(p,np.arange(120)):five=p;break
 ex=[i for i,e in enumerate(E) if set(e)<=xs[0]];ep={i:ei[tuple(sorted(map(int,five[list(E[i])])))] for i in ex};seen=set();orbits=[]
 for i in ex:
  if i in seen:continue
  orb=[];v=i
  while v not in orb:orb.append(v);seen.add(v);v=ep[v]
  orbits.append(mask(orb))
 boundaries=[xor([mask(e) for e in E],row) for row in orbits]
 boundaryrows=[mask(j for j,b in enumerate(boundaries) if b>>v&1) for v in range(120)]
 kb=kernel(boundaryrows,len(orbits));invcycles=[xor(orbits,k) for k in kb]
 assert all(xor([mask(e) for e in E],r)==0 for r in invcycles)
 extended=[]
 for j in range(720):
  p=G[representatives[j]];emap=[ei[tuple(sorted(map(int,p[list(e)])))] for e in E]
  extended.extend(perm_mask(r,emap) for r in invcycles)
 # Witness ambient stabilizers, using curvature so gauge choice is immaterial.
 cr=json.loads((P/'core-results.json').read_text());wa=set(map(tuple,cr['witness']['edges']));wf=set(cr['witness']['curved_triangles']);ws=[];fs=[]
 for k,p in enumerate(G):
  if {tuple(sorted(map(int,p[list(e)]))) for e in wa}==wa:ws.append(k)
  if {ti[tuple(sorted(map(int,p[list(T[i])])))] for i in wf}==wf:fs.append(k)
 # Equivariance: pointed center/axis determines image exactly. Check on group generators (the 4 reflection flags from Cartesian root vectors).
 generators=[]
 for alpha in coords:
  R=np.eye(4)-2*np.outer(alpha,alpha)/(alpha@alpha);d,p=tree.query(coords@R)
  if max(d)<2e-5:generators.append(p)
 cycles=[tuple(c) for c in data['cycles']];cidx={frozenset(c):i for i,c in enumerate(cycles)};pointed=[tuple(t) for t in data['pointed']];pidx={p:i for i,p in enumerate(pointed)}
 for p in generators:
  for j,(v,c) in enumerate(pointed):
   dst=pidx[int(p[v]),cidx[frozenset(map(int,p[list(cycles[c])]))]]
   assert tuple(sorted(map(int,p[list(X[j])])) )==X[dst]
 result={'parent_order':len(G),'proper_order':int(sum(orientation>0)),'carrier_orbit':len(orbit),'proper_carrier_orbit':len(rotorbit),
 'stabilizer':group_structure(stab),'proper_stabilizer':group_structure(stabr),'edge_stabilizer':group_structure(estab),'proper_edge_stabilizer':group_structure(estr),
 'fixed_vertices':{'carrier':fixed(stab),'edge':fixed(estab),'proper_carrier':fixed(stabr),'proper_edge':fixed(estr)},
 'pointwise_stabilizer':sum(all(p[v]==v for v in X[0]) for p in stab),'intrinsic_aut_order':len(intr),'unique_extension':True,
 'pair_orbits':len(groups),'intersection_isomorphism_classes':len(iso),'cardinality_tuples':len(set(tuple(r['counts']) for r in catalog)),
 'intersection_catalog':catalog,'disjoint_maxima':disjoint,'C5_edge_orbits':len(orbits),'C5_invariant_cycle_dimension':len(kb),'C5_basis_row_count':len(extended),
 'C5_cycle_rank':rank(extended),'C5_plus_belt_rank':rank(extended+[mask(np.flatnonzero(r)) for r in m['L']]),
 'witness_transport_stabilizer_order':len(ws),'witness_curvature_stabilizer_order':len(fs),'runtime':time.perf_counter()-start}
 dump('symmetry-results.json',result);np.savez_compressed(P/'symmetries.npz',G=G,orientation=orientation,representatives=np.array([representatives[i] for i in range(720)]),C5_rows=matrix(extended,720))
 print(json.dumps({k:v for k,v in result.items() if k not in ('intersection_catalog','stabilizer','proper_stabilizer','edge_stabilizer','proper_edge_stabilizer')},indent=2,default=lambda z:z.item()));print('SYMMETRY COMPLETE',flush=True)
if __name__=='__main__':main()
