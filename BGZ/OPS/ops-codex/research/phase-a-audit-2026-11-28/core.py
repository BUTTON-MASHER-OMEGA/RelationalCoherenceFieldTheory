from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import sys,json,time,hashlib
import numpy as np
import networkx as nx
P=Path(__file__).resolve().parent;ROOT=P.parents[3]
sys.path.insert(0,str(ROOT/'rcf/src/python'))
from rcf_core.geometry.polytopes.regular_4d import SixHundredCell
def dump(name,x):
 (P/name).write_text(json.dumps(x,indent=2,default=lambda z:z.tolist() if isinstance(z,np.ndarray) else z.item() if isinstance(z,np.generic) else list(z))+'\n',encoding='utf-8')
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
def mask(seq):return sum(1<<int(i) for i in seq)
def rank(rows):
 b={}
 for x in rows:
  x=int(x)
  while x:
   k=x.bit_length()-1
   if k in b:x^=b[k]
   else:b[k]=x;break
 return len(b)
def kernel(rows,n):
 b={}
 for x in rows:
  x=int(x)
  while x:
   k=x.bit_length()-1
   if k in b:x^=b[k]
   else:b[k]=x;break
 out=[]
 for f in range(n):
  if f in b:continue
  v=1<<f
  for k,x in sorted(b.items()):
   if (v&x).bit_count()%2:v^=1<<k
  out.append(v)
 return out
def apply(rows,x):return mask(i for i,r in enumerate(rows) if (r&x).bit_count()%2)
def xor(rows,x):
 out=0
 for i in bits(x):out^=int(rows[i])
 return out
def perm_mask(x,perm):return mask(perm[i] for i in bits(x))
def matrix(rows,n):return np.array([[r>>i&1 for i in range(n)] for r in rows],dtype=np.uint8)
def main():
 started=time.perf_counter();poly=SixHundredCell();coords=poly.vertex_coordinates.astype(float)
 simplices=[[(i,) for i in range(120)]]+[sorted(tuple(s.vertices) for s in poly.simplices(dim=k)) for k in (1,2,3)]
 V,E,T,Q=simplices;ei={e:i for i,e in enumerate(E)};ti={t:i for i,t in enumerate(T)}
 adj=poly.adjacency_matrix().astype(bool);nb=[set(map(int,np.flatnonzero(row))) for row in adj]
 d0=[mask(e) for e in E];d1=[mask(ei[e] for e in combinations(t,2)) for t in T];d2=[mask(ti[t] for t in combinations(q,3)) for q in Q]
 assert not any(xor(d0,r) for r in d1) and not any(xor(d1,r) for r in d2)
 dist=np.array(nx.floyd_warshall_numpy(nx.from_numpy_array(adj)),dtype=int)
 cont={}
 for v in range(120):
  g=nx.from_numpy_array(adj).subgraph(nb[v])
  for u in nb[v]:
   far=[w for w,d in nx.single_source_shortest_path_length(g,u).items() if d==3];assert len(far)==1;cont[u,v]=far[0]
 def canonical(c):return min(tuple(c[i:]+c[:i]) for c in (list(c),list(c)[::-1]) for i in range(len(c)))
 cycles=set()
 for u,v in cont:
  c=[u,v]
  while cont[c[-2],c[-1]]!=u:
   w=cont[c[-2],c[-1]];assert w not in c;c.append(w)
  assert cont[c[-1],u]==v;cycles.add(canonical(c))
 cycles=sorted(cycles);pointed=[];carriers=[];beltrows=[];beltcones=[];cylinders=[]
 for ci,D in enumerate(cycles):
  for i,u in enumerate(D):
   belt=nb[u]-set(D);x=(belt|set.union(*(nb[v] for v in belt)))-set(D)
   assert x==set(np.flatnonzero(dist[u]<=2))-set(D)
   carriers.append(tuple(sorted(x)));pointed.append((u,ci))
 order=sorted(range(len(carriers)),key=lambda i:carriers[i]);carriers=[carriers[i] for i in order];pointed=[pointed[i] for i in order]
 assert len(set(carriers))==720
 inc=[];overlaps=[]
 for S in simplices:
  a=np.array([[set(s)<=set(x) for s in S] for x in carriers],dtype=np.int16)
  inc.append(a);overlaps.append(a@a.T)
 for x,(u,ci) in zip(carriers,pointed):
  D=cycles[ci];ax=nb[u]&set(D);assert len(ax)==2
  belt=nb[u]-set(D);g=nx.from_numpy_array(adj).subgraph(belt)
  rim=nx.Graph();rim.add_nodes_from(belt)
  for a,b in g.edges:
   if len(nb[a]&nb[b]&belt)==1:rim.add_edge(a,b)
  loops=sorted([sorted(c) for c in nx.connected_components(rim)])
  assert list(map(len,loops))==[5,5]
  for lv in loops:
   le=[ei[tuple(sorted(e))] for e in rim.subgraph(lv).edges];beltrows.append(mask(le));beltcones.append(mask(ti[tuple(sorted((u,*E[e])))] for e in le))
  strip=[i for i,t in enumerate(T) if set(t)<=belt];assert len(strip)==10
  cylinders.append(mask(strip));assert xor(d1,cylinders[-1])==beltrows[-1]^beltrows[-2]
 L=[]
 for a,b in E:
  lk=nb[a]&nb[b];L.append(mask(ei[e] for e in combinations(sorted(lk),2) if adj[e]))
 assert set(L)==set(beltrows) and set(Counter(beltrows).values())=={2}
 assert all(xor(d0,r)==0 for r in L)
 assert all(xor(d1,w)==l for w,l in zip(beltcones,beltrows))
 ranks=[rank(d0),rank(d1),rank(d2)];lr=rank(L)
 powers=[L]
 for _ in range(4):powers.append([xor(L,r) for r in powers[-1]])
 gauge=[mask(i for i,e in enumerate(E) if v in e) for v in range(120)]
 qrank=[rank(rows+gauge)-119 for rows in powers]
 # A different spanning tree fixes an independent kernel basis.
 tree=[ei[tuple(sorted(e))] for e in nx.bfs_edges(nx.from_numpy_array(adj),119)]
 basis=kernel(L+[1<<i for i in tree],720);curv=[apply(d1,b) for b in basis];assert len(basis)==rank(curv)==93
 anti=np.linalg.norm(coords[:,None,:]+coords[None,:,:],axis=2).argmin(1)
 at=[ti[tuple(sorted(map(int,anti[list(t)])))] for t in T]
 diff=[perm_mask(c,at)^c for c in curv];ar=rank(diff)
 assert all((perm_mask(d,at)^d)==0 for d in diff)
 witness_edges=[(3,5),(4,6),(11,12),(19,33),(27,41),(28,42),(37,54),(38,55),(43,74),(58,93),(66,101),(67,102)]
 wa=mask(ei[e] for e in witness_edges);wf=apply(d1,wa);assert apply(L,wa)==0 and wf!=0
 dual_edges=[tuple(j for j,q in enumerate(Q) if set(t)<=set(q)) for t in T];assert all(len(e)==2 for e in dual_edges)
 dg=nx.Graph();dg.add_edges_from(dual_edges)
 dual_faces=[]
 for e in E:
  faces=[i for i,t in enumerate(T) if set(e)<=set(t)];sg=nx.Graph();sg.add_edges_from(dual_edges[i] for i in faces)
  assert sg.number_of_nodes()==5 and set(dict(sg.degree()).values())=={2} and nx.is_connected(sg);dual_faces.append(faces)
 for v in range(120):
  qv=[i for i,q in enumerate(Q) if v in q];sg=dg.subgraph(qv)
  assert len(qv)==20 and sg.number_of_edges()==30 and set(dict(sg.degree()).values())=={3} and nx.is_isomorphic(sg,nx.dodecahedral_graph())
  # Opposite faces in this cell: link-antipodal primal neighbors have disjoint five-vertex faces at face-graph distance3.
  fg=nx.Graph();fg.add_nodes_from(nb[v])
  for a,b in combinations(nb[v],2):
   if adj[a,b]:fg.add_edge(a,b)
  for a in nb[v]:assert nx.shortest_path_length(fg,a,cont[a,v])==3
 wg=nx.Graph();wg.add_edges_from(dual_edges[i] for i in bits(wf));components=[]
 for vs in nx.connected_components(wg):
  sg=wg.subgraph(vs);components.append({'vertices':sorted(vs),'edges':sg.number_of_edges(),'degree_hist':dict(Counter(dict(sg.degree()).values())),'cycle_basis':nx.cycle_basis(sg)})
 calibration=[]
 lb=matrix(beltrows,720)
 for k,e in enumerate(E):
  affected=[i for i,t in enumerate(T) if set(e)<=set(t)];counts=inc[2][:,affected].sum(1)
  assert np.array_equal(counts>0,inc[1][:,k]>0)
  readings=np.flatnonzero(lb[:,k]);bycarrier=Counter(int(i)//2 for i in readings)
  calibration.append({'edge':e,'curved_triangle_ids':affected,'responding_carriers':list(bycarrier),'triangle_count_hist':dict(Counter(map(int,counts[counts>0]))),'belt_readings':list(map(int,readings))})
  assert len(affected)==5 and len(readings)==len(bycarrier)==10 and all(v==1 for v in bycarrier.values())
 # Extended coaxial rows reconstructed from intrinsic vertex degrees.
 extended=[]
 for x,(center,ci) in zip(carriers,pointed):
  xs=set(x);degrees={v:len(nb[v]&xs) for v in x};b10={v for v in x if degrees[v]==10};d7={v for v in x if degrees[v]==7}
  inner=[ei[e] for e in E if set(e)<=b10];beltsupport=set(bits(beltrows[2*carriers.index(x)]))|set(bits(beltrows[2*carriers.index(x)+1]))
  zig=mask(e for e in inner if e not in beltsupport);outer=mask(i for i,e in enumerate(E) if set(e)<=d7)
  # Shell degree8 loops need not be assumed: add connected 5-cycles from degree8 induced graph only when closed.
  extended.extend([zig,outer])
 for D in cycles:extended.append(mask(ei[tuple(sorted((D[i],D[(i+1)%10])))] for i in range(10)))
 assert all(xor(d0,r)==0 for r in extended)
 report={'counts':list(map(len,simplices)),'directed_seeds':len(cont),'axial_cycles':len(cycles),'axial_isometry':all(dist[a,b]==min(abs(i-j),10-abs(i-j)) for D in cycles for i,a in enumerate(D) for j,b in enumerate(D)),
 'axial_edge_multiplicity':dict(Counter(Counter(tuple(sorted((D[i],D[(i+1)%10]))) for D in cycles for i in range(10)).values())),
 'participations':[sorted(set(a.sum(0).tolist())) for a in inc],'overlap_histograms':[dict(Counter(o[np.triu_indices(720,1)].tolist())) for o in overlaps],
 'coboundary_ranks':ranks,'belt_rank':lr,'extended_coaxial_rank':rank(L+extended),'power_ranks':[rank(r) for r in powers],'quotient_power_ranks':qrank,
 'invisible_dimension':len(basis),'antipodal_diff_rank':ar,'antipodal_fixed_dimension':93-ar,'antipodal_J2':ar,'antipodal_J1':93-2*ar,
 'witness':{'edges':witness_edges,'curved_triangles':list(bits(wf)),'components':components,'degree_hist':dict(Counter(dict(wg.degree()).values())),'antipodally_fixed_curvature':perm_mask(wf,at)==wf,
 'independent_basis_weights':dict(Counter(b.bit_count() for b in basis)),'smallest_independent_basis_witness':list(bits(min(basis,key=int.bit_count)))},
 'single_edge_profiles':dict(Counter(str(sorted(r['triangle_count_hist'].items())) for r in calibration)),'runtime':time.perf_counter()-started}
 dump('core-results.json',report);dump('ensemble.json',{'cycles':cycles,'carriers':carriers,'pointed':pointed,'simplices':simplices,'dual_edges':dual_edges,'dual_faces':dual_faces})
 dump('kernel.json',{'gauge_fixed_edge_basis':[[E[i] for i in bits(b)] for b in basis],'curvature_basis_triangle_ids':[list(bits(c)) for c in curv]})
 dump('single-edge.json',calibration)
 np.savez_compressed(P/'matrices.npz',adj=adj,coords=coords,D0=matrix(d0,120),D1=matrix(d1,720),D2=matrix(d2,1200),L=matrix(L,720),belts=lb,W=matrix(beltcones,1200),**{f'I{k}':a for k,a in enumerate(inc)})
 print(json.dumps({k:v for k,v in report.items() if k not in ('overlap_histograms','witness')},indent=2));print('CORE COMPLETE',flush=True)
if __name__=='__main__':main()
