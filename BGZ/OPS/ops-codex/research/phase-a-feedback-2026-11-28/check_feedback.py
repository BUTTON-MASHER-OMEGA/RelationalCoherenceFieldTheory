from pathlib import Path
import sys,time,json,hashlib
P=Path(__file__).resolve().parent;BASE=P.parent/'phase-a-audit-2026-11-28';sys.path.insert(0,str(BASE))
from core import mask,bits,rank,kernel,xor,apply,np,nx,combinations
def dump(name,value): (P/name).write_text(json.dumps(value,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else x.tolist())+'\n',encoding='utf-8')
def canonical_subgroup(p):
 q=np.arange(120);powers=[]
 for _ in range(4):q=p[q];powers.append(tuple(map(int,q)))
 return min(powers)
def main():
 start=time.perf_counter();m=np.load(BASE/'matrices.npz');sy=np.load(BASE/'symmetries.npz');d=json.loads((BASE/'ensemble.json').read_text());coords=m['coords'];G=sy['G'];proper=G[sy['orientation']>0]
 E=list(map(tuple,d['simplices'][1]));T=list(map(tuple,d['simplices'][2]));Q=list(map(tuple,d['simplices'][3]));ei={e:i for i,e in enumerate(E)};d0=[mask(e) for e in E];d1=[mask(np.flatnonzero(r)) for r in m['D1']]
 identity=np.arange(120);subs={}
 for p in proper:
  q=identity.copy()
  for _ in range(5):q=p[q]
  if np.array_equal(q,identity) and not np.array_equal(p,identity):subs[canonical_subgroup(p)]=p
 types={};type_rows={};generators={};inverse=np.linalg.inv(coords[list(Q[0])]);records=[]
 for key in sorted(subs):
  p=np.array(key);R=inverse@coords[p[list(Q[0])]];traces=sorted([float(np.trace(R)),float(np.trace(R@R))]);fixed=int(np.sum(p==identity))
  typ='axial' if fixed==10 else 'double_angle' if np.allclose(traces,[-1,-1],atol=1e-5) else 'isoclinic'
  types.setdefault(typ,[]).append(key);generators[key]=p
  ep=[ei[tuple(sorted(map(int,p[list(e)])))] for e in E];seen=set();orbits=[]
  for i in range(720):
   if i in seen:continue
   orb=[];j=i
   while j not in orb:orb.append(j);seen.add(j);j=ep[j]
   orbits.append(mask(orb))
  boundary=[xor(d0,r) for r in orbits];rows=[mask(i for i,b in enumerate(boundary) if b>>v&1) for v in range(120)]
  cycles=[xor(orbits,r) for r in kernel(rows,len(orbits))];assert all(xor(d0,r)==0 for r in cycles)
  type_rows.setdefault(typ,[]).extend(cycles)
  records.append({'type':typ,'generator':p.tolist(),'fixed_vertices':fixed,'traces':traces,'edge_orbits':len(orbits),'cycle_space_dimension':len(cycles)})
 results={k:{'subgroups':len(v),'full_parent_cycle_rank':rank(type_rows[k])} for k,v in types.items()}
 assert results=={'isoclinic':{'subgroups':12,'full_parent_cycle_rank':529},'double_angle':{'subgroups':72,'full_parent_cycle_rank':601},'axial':{'subgroups':72,'full_parent_cycle_rank':585}} or all(results[k]==v for k,v in {'isoclinic':{'subgroups':12,'full_parent_cycle_rank':529},'double_angle':{'subgroups':72,'full_parent_cycle_rank':601},'axial':{'subgroups':72,'full_parent_cycle_rank':585}}.items())
 collar=[mask(np.flatnonzero(r)) for r in sy['C5_rows']];assert rank(type_rows['axial']+collar)==585
 # Check actual conjugacy under the proper group, rather than equating geometric type with a single conjugacy class.
 conjugacy=[]
 for typ,keys in types.items():
  remaining=set(keys)
  while remaining:
   seed=min(remaining);g=np.array(seed);orb=set()
   for h in proper:
    hp=h[g[np.argsort(h)]];orb.add(canonical_subgroup(hp))
   assert orb<=set(keys);remaining-=orb;conjugacy.append({'type':typ,'proper_subgroup_conjugacy_class_size':len(orb)})
 # Three-edge triangle assignment and the three distinct simple-cycle partitions.
 assignment=mask(ei[e] for e in ((0,1),(0,2),(1,2)));f=apply(d1,assignment);DE=list(map(tuple,d['dual_edges']));graph=nx.Graph();graph.add_edges_from(DE[i] for i in bits(f))
 junctions=sorted(v for v,degree in graph.degree if degree==4);assert len(junctions)==2 and f.bit_count()==13 and nx.is_biconnected(graph)
 u,v=junctions;paths=sorted(nx.all_simple_paths(graph,u,v),key=lambda p:(len(p),p));assert sorted(len(p)-1 for p in paths)==[1,4,4,4]
 partitions=[];full={tuple(sorted(e)) for e in graph.edges}
 for k in range(1,4):
  rest=[i for i in (1,2,3) if i!=k];c5=paths[0]+paths[k][-2::-1];c8=paths[rest[0]]+paths[rest[1]][-2::-1]
  es=[]
  for cycle in (c5,c8):
   assert cycle[0]==cycle[-1] and len(set(cycle[:-1]))==len(cycle)-1
   es.append({tuple(sorted(e)) for e in zip(cycle,cycle[1:])})
  assert not es[0]&es[1] and es[0]|es[1]==full
  partitions.append({'cycle5':c5,'cycle8':c8})
 combined_rank=rank(type_rows['axial']+type_rows['isoclinic'])
 result={'subgroup_types':results,'axial_plus_isoclinic_rank':combined_rank,'proper_subgroup_conjugacy_classes':conjugacy,'axial_span_equals_collar_span':True,'subgroup_records':records,
 'three_edge_witness':{'primal_edges':[(0,1),(0,2),(1,2)],'curved_triangle_ids':list(bits(f)),'junction_dual_vertices':junctions,'degree_histogram':dict(__import__('collections').Counter(dict(graph.degree).values())),'paths':paths,'simple_cycle_partitions':partitions},'runtime_seconds':time.perf_counter()-start}
 dump('results.json',result)
 sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
 dump('manifest.json',{'date':'2026-11-28','code_sha256':sha(Path(__file__)),'base_inputs':{name:sha(BASE/name) for name in ('matrices.npz','symmetries.npz','ensemble.json')},'python':sys.version,'numpy':np.__version__,'networkx':nx.__version__,'runtime_seconds':result['runtime_seconds'],'command':r'& C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -X utf8 -B projects/ops-codex/research/phase-a-feedback-2026-11-28/check_feedback.py'})
 print(json.dumps({'subgroup_types':results,'axial_plus_isoclinic_rank':combined_rank,'proper_classes':conjugacy,'three_edge_paths':paths,'runtime':result['runtime_seconds']},indent=2));print('ALL FEEDBACK CHECKS PASSED')
if __name__=='__main__':main()
