from core import *
import re
def main():
 start=time.perf_counter();d=json.loads((P/'ensemble.json').read_text());m=np.load(P/'matrices.npz');sy=np.load(P/'symmetries.npz');G=sy['G'];adj=m['adj'];coords=m['coords']
 V,E,T,Q=[[tuple(s) for s in sk] for sk in d['simplices']];ei={e:i for i,e in enumerate(E)};ti={t:i for i,t in enumerate(T)};L=[mask(np.flatnonzero(r)) for r in m['L']];d1=[mask(np.flatnonzero(r)) for r in m['D1']];d0=[mask(e) for e in E]
 # Complete full-parent order-five-invariant cycle-space test, not just the collar-supported family.
 ident=np.arange(120);subgroups={};orders5=[]
 for p in G:
  q=ident.copy();powers=[]
  for _ in range(5):q=p[q];powers.append(tuple(map(int,q)))
  if np.array_equal(q,ident) and not np.array_equal(p,ident):
   key=min(powers[:-1]);subgroups[key]=np.array(key);orders5.append(p)
 fullinvariant=[];owners=[];stats=[]
 for p in subgroups.values():
  ep=[ei[tuple(sorted(map(int,p[list(e)])))] for e in E];seen=set();orbits=[]
  for i in range(720):
   if i in seen:continue
   orb=[];j=i
   while j not in orb:orb.append(j);seen.add(j);j=ep[j]
   orbits.append(mask(orb))
  b=[xor(d0,r) for r in orbits];rows=[mask(i for i,v in enumerate(b) if v>>j&1) for j in range(120)]
  ker=kernel(rows,len(orbits));cycles=[xor(orbits,r) for r in ker]
  assert all(xor(d0,r)==0 for r in cycles);fullinvariant.extend(cycles);owners.extend([p]*len(cycles));stats.append({'fixed_vertices':int(np.sum(p==ident)),'edge_orbits':len(orbits),'invariant_cycle_dimension':len(ker)})
 fullrank=rank(fullinvariant)
 X=d['carriers'];x0=set(X[0]);five=next(p for p in subgroups.values() if set(map(int,p[X[0]]))==x0)
 seen=set();native_coaxial=[];coaxial_orbit_records=[]
 for v in X[0]:
  if v in seen:continue
  orb=[];u=v
  while u not in orb:orb.append(int(u));seen.add(int(u));u=five[u]
  row=mask(i for i,e in enumerate(E) if set(e)<=set(orb))
  assert len(orb)==5;coaxial_orbit_records.append({'vertices':orb,'native_edge_count':row.bit_count()})
  if row.bit_count()==5 and xor(d0,row)==0:native_coaxial.append(row)
 coaxial_all=[]
 for k in sy['representatives']:
  p=G[k];em=[ei[tuple(sorted(map(int,p[list(e)])))] for e in E]
  coaxial_all.extend(perm_mask(r,em) for r in native_coaxial)
 coaxialrank=rank(L+coaxial_all)
 pivots={};certificates=[]
 for i,row in enumerate(fullinvariant):
  x=row
  while x:
   k=x.bit_length()-1
   if k in pivots:x^=pivots[k]
   else:
    pivots[k]=x;certificates.append({'order5_generator':owners[i].tolist(),'cycle_edge_ids':list(bits(row))});break
 dump('full-parent-C5-resolution.json',certificates)
 # Exhaustive transport lower bound through weight four, with no gauge assumption.
 cols=[mask(np.flatnonzero(m['L'][:,i])) for i in range(720)];pairseen={};collision=None
 assert len(set(cols))==720 and 0 not in cols
 index={v:i for i,v in enumerate(cols)};three=None
 for i,j in combinations(range(720),2):
  z=cols[i]^cols[j]
  if z in index:three=[i,j,index[z]]
  if z in pairseen and len(set((*pairseen[z],i,j)))==4:collision=[*pairseen[z],i,j]
  else:pairseen[z]=(i,j)
 assert three is None and collision is None
 kb=json.loads((P/'kernel.json').read_text());basis=[mask(ei[tuple(e)] for e in b) for b in kb['gauge_fixed_edge_basis']]
 combos=basis+[a^b for a,b in combinations(basis,2)];small=min(combos,key=int.bit_count);curved=[apply(d1,a) for a in combos];smallf=min(curved,key=int.bit_count)
 # Reference dual graph isomorphism via pentagonal-angle propagation; no saved Carbon mapping consumed.
 DE=list(map(tuple,d['dual_edges']));dual=nx.Graph();dual.add_edges_from(DE)
 ref=nx.Graph();ref.add_nodes_from(range(600))
 for line in (ROOT/'rcf/src/existing_python/120cell_adjacency.txt').read_text().splitlines():
  nums=list(map(int,re.findall(r'\d+',line)))
  if nums:ref.add_edges_from((nums[0]-1,x-1) for x in nums[1:])
 def angles(g):
  out={};cycles=set()
  for v in g:
   for a in g[v]:
    for b in g[a]:
     if b==v:continue
     for c in g[b]:
      if c in (v,a):continue
      for z in g[c]:
       if z in (v,a,b) or not g.has_edge(z,v):continue
       key=(a,v,z);value=(b,c)
       assert key not in out or out[key]==value;out[key]=value;cycles.add(frozenset((v,a,b,c,z)))
  return out,cycles
 da,dc=angles(dual);ra,rc=angles(ref);assert len(dc)==720
 mapping=None
 for images in permutations(sorted(ref[0])):
  mp={0:0,**dict(zip(sorted(dual[0]),images))};ok=True
  while ok:
   change=False
   for (a,v,b),(x,y) in da.items():
    if all(z in mp for z in (a,v,b)):
     dest=ra.get((mp[a],mp[v],mp[b]))
     if dest is None:ok=False;break
     for u,w in zip((x,y),dest):
      if u in mp:
       if mp[u]!=w:ok=False;break
      elif w in mp.values():ok=False;break
      else:mp[u]=w;change=True
     if not ok:break
   if not change:break
  if ok and len(mp)==600 and all(ref.has_edge(mp[u],mp[v]) for u,v in dual.edges):mapping=mp;break
 assert mapping is not None
 # Shared-triangle cancellation and degree-four junction witness.
 controls=[]
 for edits in [[(0,1),(1,2)],[(0,1),(2,3)]]:
  a=mask(ei[e] for e in edits);f=apply(d1,a);g=nx.Graph();g.add_edges_from(DE[i] for i in bits(f))
  controls.append({'edits':edits,'curvature':list(bits(f)),'degree_hist':dict(Counter(dict(g.degree()).values())),'components':nx.number_connected_components(g),'cycle_rank':g.number_of_edges()-g.number_of_nodes()+nx.number_connected_components(g),'simple_cycle_basis':nx.cycle_basis(g),'Euler_circuit_edges':list(nx.eulerian_circuit(g))})
 # Full equivariance on all edges/triangles for 120 root reflections; linearity extends from elementary edits.
 from scipy.spatial import cKDTree
 tree=cKDTree(coords)
 for alpha in coords:
  R=np.eye(4)-2*np.outer(alpha,alpha)/(alpha@alpha);_,p=tree.query(coords@R)
  em=[ei[tuple(sorted(map(int,p[list(e)])))] for e in E];tm=[ti[tuple(sorted(map(int,p[list(t)])))] for t in T]
  assert all(perm_mask(r,em)==d1[tm[i]] for i,r in enumerate(d1))
  assert all(perm_mask(r,em)==L[em[i]] for i,r in enumerate(L))
 # Concrete singular link for the maximum-overlap class.
 syj=json.loads((P/'symmetry-results.json').read_text());over=max(syj['intersection_catalog'],key=lambda r:r['counts'][0]);vs=set(over['intersection_vertices']);top=json.loads((P/'topology-results.json').read_text());bad=next(r['vertex'] for r in top['maximum_overlap']['vertex_links'] if not r['sphere_or_disk'])
 link=[tuple(w for w in s if w!=bad) for sk in (E,T,Q) for s in sk if bad in s and set(s)<=vs]
 # Witness symmetry and structurally distinct independent examples.
 wa=mask(ei[e] for e in [(3,5),(4,6),(11,12),(19,33),(27,41),(28,42),(37,54),(38,55),(43,74),(58,93),(66,101),(67,102)])
 wf=apply(d1,wa);selected=[min(basis,key=int.bit_count),max(basis,key=int.bit_count),small,combos[curved.index(smallf)]]
 examples=[]
 for a in selected:
  f=apply(d1,a);g=nx.Graph();g.add_edges_from(DE[i] for i in bits(f));examples.append({'edges':[E[i] for i in bits(a)],'curvature_ids':list(bits(f)),'degree_hist':dict(Counter(dict(g.degree()).values())),'components':sorted((len(v) for v in nx.connected_components(g)))})
 # A vertex-sign flip gives the same curvature with a visibly different edge support.
 gauge=mask(i for i,e in enumerate(E) if 0 in e);assert apply(d1,wa^gauge)==wf and apply(L,wa^gauge)==0
 result={'full_parent_order5_element_count':len(orders5),'order5_cyclic_subgroups':len(subgroups),'full_parent_C5_invariant_span_rank':fullrank,'C5_subgroup_stats':dict(Counter(str(r) for r in stats)), 'native_coaxial_pentagons_rank':coaxialrank,'coaxial_vertex_orbits':coaxial_orbit_records,
 'transport_minimum_bounds':[5,small.bit_count()],'curvature_minimum_bounds':[6,smallf.bit_count()],'basis_pair_search_size':len(combos),'smallest_found_edges':[E[i] for i in bits(small)],
 'dual_reference_isomorphism':{str(k):v for k,v in mapping.items()},'dual_all_5cycles_are_faces':True,'superposition_controls':controls,'reported_junction_edge_2_11_exists':(2,11) in ei,
 'singular_intersection':{'pair':over['representative_pair'],'vertex':bad,'link_simplices':link,'maximal_non_tetrahedral_simplices':[list(s) for sk in (E,T) for s in sk if set(s)<=vs and not any(set(s)<=set(q) for q in Q if set(q)<=vs)]},
 'distinct_witnesses':examples,'runtime':time.perf_counter()-start}
 dump('extra-results.json',result);print(json.dumps({k:v for k,v in result.items() if k not in ('dual_reference_isomorphism','distinct_witnesses','C5_subgroup_stats','singular_intersection')},indent=2));print('EXTRA COMPLETE',flush=True)
if __name__=='__main__':main()
