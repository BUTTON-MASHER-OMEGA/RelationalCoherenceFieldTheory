"""Independent fixed-carrier central-sign audit; exact binary certificates."""
from pathlib import Path
from itertools import combinations
from types import SimpleNamespace
import ast,contextlib,hashlib,importlib.util,io,json,subprocess,sys,time
import numpy as np

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'rcf/src/python'))
from rcf_core.geometry.polytopes.regular_4d import SixHundredCell
ARGON=ROOT/'projects/ops-antigravity/research/rcmt_finite_relational_twist_audit.py'
PACKAGE=ARGON.with_name('RCMT_Finite_Relational_Twist_Codex_Audit_Package.md')
SIM=ROOT/'projects/Operational_Phase_Space/SIM15.0.py'
def module(name,path):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec)
 sys.modules[name]=m;spec.loader.exec_module(m);return m
def rank(rows):
 basis={}
 for x in rows:
  while x:
   c=x.bit_length()-1
   if c in basis:x^=basis[c]
   else:basis[c]=x;break
 return len(basis)
def solve(rows,rhs):
 """Independent streaming elimination, bit-packed rows and row provenance.
 Return one witness or a verified inconsistent-row linear combination.
 No affine-space enumeration or minimum-weight claim.
 """
 basis={}
 for i,(x,b) in enumerate(zip(rows,rhs)):
  tag=1<<i
  while x:
   c=x.bit_length()-1
   if c in basis:
    y,d,t=basis[c];x^=y;b^=d;tag^=t
   else:basis[c]=(x,b,tag);break
  if not x and b:return None,tag
 ans=0
 for c,(x,b,_) in sorted(basis.items()):
  if (x&ans).bit_count()%2!=b:ans|=1<<c
 assert all((x&ans).bit_count()%2==b for x,b in zip(rows,rhs))
 return ans,None
def xor_rows(rows,mask):
 ans=0
 while mask:
  bit=mask&-mask;ans^=rows[bit.bit_length()-1];mask^=bit
 return ans
def bits(mask):
 return [i for i in range(mask.bit_length()) if mask>>i&1]

def main():
 started=time.perf_counter();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
 sources=[ARGON,PACKAGE,SIM,ROOT/'projects/Operational_Phase_Space/SIM15.1.py',ROOT/'projects/Operational_Phase_Space/SIM15.2.py',ROOT/'rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py']
 before={str(p.relative_to(ROOT)):sha(p) for p in sources}
 poly=SixHundredCell();coords=poly.vertex_coordinates.astype(float)/np.sqrt(2)
 adj=poly.adjacency_matrix().astype(bool)
 edges=sorted(tuple(s.vertices) for s in poly.simplices(dim=1))
 triangles=sorted(tuple(s.vertices) for s in poly.simplices(dim=2))
 tetrahedra=sorted(tuple(s.vertices) for s in poly.simplices(dim=3))
 neighbors={v:set(map(int,np.flatnonzero(adj[v]))) for v in range(120)}
 assert len(edges)==720 and len(triangles)==1200 and len(tetrahedra)==600
 # Graph-only link antipode, unique at distance three.
 def continuation(a,b):
  link=neighbors[b];dist={a:0};queue=[a]
  for v in queue:
   for w in sorted(neighbors[v]&link):
    if w not in dist:dist[w]=dist[v]+1;queue.append(w)
  candidates=[v for v in link if dist[v]==3]
  assert len(candidates)==1;return candidates[0]
 ring=[118,119];continuations=[]
 while True:
  v=continuation(ring[-2],ring[-1]);continuations.append([ring[-2],ring[-1],v])
  if v==ring[0]:break
  assert v not in ring;ring.append(v)
 assert ring==[118,119,107,75,33,1,0,12,44,86]
 assert continuation(ring[-1],ring[0])==ring[1]
 ring_set=set(ring)
 assert [e for e in edges if set(e)<=ring_set]==sorted(tuple(sorted((ring[i],ring[(i+1)%10]))) for i in range(10))
 belt=neighbors[119]-ring_set
 vx=sorted((belt|set.union(*(neighbors[v] for v in belt)))-ring_set);vs=set(vx)
 ex=[e for e in edges if set(e)<=vs];tx=[t for t in triangles if set(t)<=vs];tetx=[t for t in tetrahedra if set(t)<=vs]
 assert [len(vx),len(ex),len(tx),len(tetx)]==[40,160,200,80]
 ei={e:i for i,e in enumerate(ex)};vi={v:i for i,v in enumerate(vx)}
 rows=[sum(1<<ei[e] for e in combinations(t,2)) for t in tx]
 d0=[(1<<vi[x])|(1<<vi[y]) for x,y in ex]
 upper=[108,109,111,112,110];lower=[113,115,117,116,114]
 def loop(cycle):return sum(1<<ei[tuple(sorted((cycle[i],cycle[(i+1)%5])))] for i in range(5))
 gamma=loop(upper);lower_gamma=loop(lower);rhs=[0]*len(rows)+[1]
 topology={'V':len(vx),'E':len(ex),'T':len(tx),'tetrahedra':len(tetx),'rank_d0':rank(d0),'rank_d1':rank(rows),
 'dim_H1_F2':len(ex)-rank(rows)-rank(d0),'affine_global_twist_dimension':len(ex)-rank(rows+[gamma])}
 assert topology['dim_H1_F2']==1
 global_witness,_=solve(rows+[gamma],rhs);assert global_witness is not None
 reported_cut=[(76,87),(76,91),(81,94),(81,100),(87,88),(87,108),(91,94),(91,108),(94,113),(100,103),(100,113),(108,109),(108,113),(113,114)]
 reported_mask=sum(1<<ei[e] for e in reported_cut)
 assert not any((r&reported_mask).bit_count()%2 for r in rows)
 assert (gamma&reported_mask).bit_count()%2==(lower_gamma&reported_mask).bit_count()%2==1
 # Independent solver supplies certificates/witnesses on every patch.
 nhd={v:({v}|neighbors[v])&vs for v in vx}
 def patch_from_vertices(vertices):return sum(1<<i for i,e in enumerate(ex) if set(e)<=vertices)
 star_masks={v:patch_from_vertices(nhd[v]) for v in vx}
 def analyze_patch(label,mask):
  restricted=[r&mask for r in rows]+[gamma&mask]
  witness,tag=solve(restricted,rhs)
  entry={'centers':label,'patch_edges':[ex[i] for i in bits(mask)],'patch_size':mask.bit_count()}
  if witness is not None:
   assert witness&~mask==0 and not any((r&witness).bit_count()%2 for r in rows)
   assert (gamma&witness).bit_count()%2==1
   entry.update(solvable=True,witness_edges=[ex[i] for i in bits(witness)],witness_weight=witness.bit_count(),
    lower_loop_flipped=bool((lower_gamma&witness).bit_count()%2))
  else:
   assert tag>>len(rows)&1
   chain=tag&((1<<len(rows))-1)
   assert xor_rows(rows,chain)&mask==gamma&mask
   entry.update(solvable=False,certificate_triangles=[tx[i] for i in bits(chain)])
  return entry
 single=[analyze_patch([v],star_masks[v]) for v in vx]
 assert not any(r['solvable'] for r in single)
 # Primary package definition includes cross-edges between the two neighborhoods.
 pairs=[analyze_patch([x,y],patch_from_vertices(nhd[x]|nhd[y])) for x,y in ex]
 # Literal union of the two edge sets is a smaller, separately reported policy.
 edge_unions=[analyze_patch([x,y],star_masks[x]|star_masks[y]) for x,y in ex]
 assert reported_mask&~(star_masks[108]|star_masks[113])==0
 assert reported_mask&~patch_from_vertices(nhd[108]|nhd[113])==0
 assert sum(p['solvable'] for p in pairs)==10 and sum(p['solvable'] for p in edge_unions)==10
 # Independently check the package's own 40 certificates, not just ours.
 subject=module('argon_x40_subject',ARGON);dom=subject.build_carrier_domain()
 assert np.array_equal(adj,np.array([[j in dom.adj_all[i] for j in range(120)] for i in range(120)]))
 tree=ast.parse(ARGON.read_text(encoding='utf-8'))
 names={'solve_f2_patch_system','min_weight_f2_solutions','run_binary_patch_audit'}
 defs=[node for node in ast.walk(tree) if isinstance(node,ast.FunctionDef) and node.name in names]
 assert len(defs)==3
 ns={'np':np,'combinations':combinations,'dom':dom}
 exec(compile(ast.fix_missing_locations(ast.Module(body=defs,type_ignores=[])),str(ARGON),'exec'),ns)
 stdout=io.StringIO()
 with contextlib.redirect_stdout(stdout):wit,cert=ns['run_binary_patch_audit']('X40 supplied solver replay',tuple(vx),tuple(upper))
 assert not wit and len(cert)==40
 provided=[]
 for v,size,chain in cert:
  chainmask=sum(1<<tx.index(tuple(t)) for t in chain);mask=star_masks[v]
  assert size==mask.bit_count() and xor_rows(rows,chainmask)&mask==gamma&mask
  provided.append({'center':v,'patch_size':size,'certificate_triangles':chain,'verified':True})
 explicit108=[(76,87,91),(76,87,108),(76,88,92),(76,88,108),(76,91,94),(76,92,94),(77,87,91),(77,87,109),(78,88,92),(78,88,110),(81,91,94),(82,92,94),(87,108,109),(88,108,110)]
 explicitmask=sum(1<<tx.index(t) for t in explicit108)
 assert xor_rows(rows,explicitmask)&star_masks[108]==gamma&star_masks[108]
 # SIM15.0 uses an exact abstract simple-root realization, not Cartesian labels.
 # Fix an explicit embedding by lexicographic Cartesian simple-root selection.
 sim=module('sim15_zero_bounded',SIM);phi=(1+np.sqrt(5))/2
 gram=np.array([[2,-phi,0,0],[-phi,2,-1,0],[0,-1,2,-1],[0,0,-1,2]])
 chosen=[0]
 for j in range(1,4):
  choices=[v for v in range(120) if all(abs(coords[v]@coords[chosen[i]]-gram[j,i])<1e-6 for i in range(j))]
  assert choices;chosen.append(min(choices))
 B=coords[chosen].T
 roots=sim.generate_h4_roots()
 cart=np.array([B@np.array([a+b*phi for a,b in r]) for r in roots])
 dist=np.linalg.norm(cart[:,None,:]-coords[None,:,:],axis=2);to_repo=dist.argmin(1)
 assert dist.min(1).max()<2e-6 and len(set(to_repo))==120
 lookup={r:i for i,r in enumerate(roots)};refl=[]
 for j in range(4):
  p=np.empty(120,dtype=int)
  for i,r in enumerate(roots):p[to_repo[i]]=to_repo[lookup[sim.reflect_root(r,j)]]
  assert np.array_equal(adj,adj[np.ix_(p,p)]);refl.append(p)
 g5=refl[0][refl[1]]
 z=np.linalg.norm(coords[:,None,:]+coords[None,:,:],axis=2).argmin(1)
 def power(p,k):
  out=np.arange(len(p))
  for _ in range(k):out=p[out]
  return out
 identity=np.arange(120)
 assert np.array_equal(power(g5,5),identity) and not np.array_equal(g5,identity)
 assert np.array_equal(z[z],identity) and np.array_equal(g5[z],z[g5])
 generated={tuple(z[power(g5,k)]) for k in range(5)}|{tuple(power(g5,k)) for k in range(5)}
 orbit=sorted({p[119] for p in generated});assert set(orbit)==ring_set and len(generated)==10
 step_candidates=[k for k in range(5) if z[power(g5,k)][119]==107]
 assert len(step_candidates)==1;k=step_candidates[0];h=z[power(g5,k)]
 assert [int(power(h,i)[119]) for i in range(10)]==ring[1:]+ring[:1]
 sim_details={'selection_status':'No named g5 or explicit permutation is provided in the package/subject. Tested explicit SIM15.0 Coxeter word s0 o s1 under the declared embedding; not a claim of historical identity.',
 'cartesian_simple_root_indices':chosen,'abstract_to_repository_index_map':to_repo.tolist(),'g5_word':'s0 o s1 (right factor first)',
 'g5_repository_permutation':g5.tolist(),'z_repository_permutation':z.tolist(),'generated_group_order':len(generated),'orbit_119':orbit,
 'nearest_neighbor_generator':f'z o g5^{k}','nearest_neighbor_orbit_119':[int(power(h,i)[119]) for i in range(10)],
 'g5_orbit_119':[int(power(g5,i)[119]) for i in range(5)],'antipodal_pairs':sorted(tuple(sorted((v,int(z[v])))) for v in ring_set if v<int(z[v]))}
 # The complete available SIM15 files contain no variable named g5/g_5.
 sim_details['SIM15_2_representative_definition']='SIM15.2.py:2513 selects f=order5[0] from iteration over W; no mapping from that f to the package ring is specified.'
 sim_details['g5_preserves_X40']=set(map(int,g5[vx]))==vs
 sim_details['z_preserves_X40']=set(map(int,z[vx]))==vs
 loop_intersecting_centers=[v for v in vx if gamma&star_masks[v]]
 assert len(loop_intersecting_centers)==20
 result={'scope':'central sign edits; fixed X40; flat endpoints; upper-loop parity flip',
 'D10':ring,'adjacency_continuation_triples':continuations,'carrier_vertices':vx,'carrier_edges':ex,'filled_triangles':tx,'tetrahedra':tetx,'topology':topology,
 'global_twist':{'reported_weight14_witness_verified':True,'reported_edges':reported_cut,'independent_witness_edges':[ex[i] for i in bits(global_witness)],'minimum_weight_verified':False},
 'explicit_two_star_counterexample':{'centers':[108,113],'patch_size':(star_masks[108]|star_masks[113]).bit_count(),'sign_flip_edges':reported_cut,
 'weight':len(reported_cut),'fits_literal_edge_union':True,'fits_induced_neighborhood_union':True,'all_200_triangle_parities_even':True,'upper_and_lower_loop_parities_odd':True},
 'single_stars':single,'supplied_single_star_certificates':provided,'single_star_loop_intersecting_centers':loop_intersecting_centers,'explicit_P108_14_triangle_certificate_verified':True,
 'adjacent_pairs_induced_neighborhood_union':pairs,'adjacent_pairs_literal_edge_union':edge_unions,'SIM15':sim_details}
 summary={'D10':ring,'topology':topology,'single_star_witnesses':sum(r['solvable'] for r in single),'single_star_certificates':len(single),
 'adjacent_pairs':len(pairs),'induced_union_witnesses':sum(r['solvable'] for r in pairs),'literal_edge_union_witnesses':sum(r['solvable'] for r in edge_unions),
 'single_star_loop_intersecting_centers':loop_intersecting_centers,
 'SIM15':{k:v for k,v in sim_details.items() if 'permutation' not in k and 'index_map' not in k},
 'first_induced_union_witness':next((r for r in pairs if r['solvable']),None)}
 (HERE/'results.json').write_text(json.dumps(result,indent=2,default=lambda x:x.item())+'\n',encoding='utf-8')
 (HERE/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:x.item())+'\n',encoding='utf-8')
 (HERE/'subject-certificates.stdout.txt').write_text(stdout.getvalue(),encoding='utf-8')
 assert before=={str(p.relative_to(ROOT)):sha(p) for p in sources}
 commits={repo:subprocess.check_output(['git','-C',str(ROOT/repo),'rev-parse','HEAD'],text=True).strip() for repo in ('rcf','rcmt')}
 manifest={'date':'2026-11-22','source_sha256':before,'commits':commits,'audit_sha256':sha(Path(__file__)),'python':sys.version,'numpy':np.__version__,'seconds':time.perf_counter()-started,'sources_unchanged':True}
 (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(summary,indent=2,default=lambda x:x.item()));print('PASS: independent carrier, binary witnesses/certificates, supplied 40 certificates, explicit SIM15 word and graph continuation.')

if __name__=='__main__':main()
