from core import *
import subprocess,platform,scipy,re
TARGET=ROOT/'projects/ops-antigravity/research/phase_a_600cell_ensemble'
def main():
 start=time.perf_counter();m=np.load(P/'matrices.npz');d=json.loads((P/'ensemble.json').read_text());cr=json.loads((P/'core-results.json').read_text());sr=json.loads((P/'symmetry-results.json').read_text());ex=json.loads((P/'extra-results.json').read_text())
 cmp={}
 c=np.load(TARGET/'data/parent_simplex_incidence.npz')
 for field,own in [('adjacency_matrix',m['adj']),('edges',d['simplices'][1]),('triangles',d['simplices'][2]),('tetrahedra',d['simplices'][3])]:cmp[field]=bool(np.array_equal(c[field],own))
 c=np.load(TARGET/'data/coboundary_and_loop_matrices.npz')
 for key,own in [('D0',m['D0']),('D1',m['D1']),('D2',m['D2']),('L_belt',m['belts']),('L_unique_edge_links',m['L']),('W_belt_cone_factorization',m['W'])]:cmp[key]=bool(np.array_equal(c[key],own))
 c=np.load(TARGET/'data/ensemble_incidence_and_overlap.npz')
 for k,label in enumerate(('vertex','edge','triangle','tetrahedron')):
  cmp[f'I{k}']=bool(np.array_equal(c[f'I{k}_x40_{label}'],m[f'I{k}']))
  cmp[f'O{k}']=bool(np.array_equal(c[f'O{k}_pairwise_{label}'],m[f'I{k}'].astype(np.int32)@m[f'I{k}'].astype(np.int32).T))
 E=list(map(tuple,d['simplices'][1]));T=list(map(tuple,d['simplices'][2]));ei={e:i for i,e in enumerate(E)};ti={t:i for i,t in enumerate(T)}
 D1=[mask(np.flatnonzero(r)) for r in m['D1']]
 ours=[mask(t) for t in json.loads((P/'kernel.json').read_text())['curvature_basis_triangle_ids']]
 cc=np.load(TARGET/'data/coboundary_and_loop_matrices.npz');basis=cc['unresolved_93d_gauge_fixed_basis'];carboncurv=[apply(D1,mask(np.flatnonzero(r))) for r in basis]
 cmp['independent_kernel_curvature_span_equals_saved']=rank(ours+carboncurv)==rank(carboncurv)==93
 cmp['saved_basis_minimum_weight_12']=int(basis.sum(1).min())==12
 assert all(cmp.values()),cmp
 # Verify certificate collapse sequence independent of its generator.
 top=json.loads((P/'topology-results.json').read_text())
 for name,r in top.items():
  if name=='ensemble_betti_histogram':continue
  remainder=set(map(tuple,r['collapse_remainder']));C=remainder|{tuple(t) for pair in r['collapse_certificate'] for t in pair}
  for f,t in r['collapse_certificate']:
   f,t=tuple(f),tuple(t);assert f in C and t in C and set(f)<set(t)
   assert [z for z in C if len(z)>len(f) and set(f)<=set(z)]==[t]
   C.remove(f);C.remove(t)
  assert C==remainder
 # Every explicit full-parent fivefold resolution row is a closed invariant cycle; rank601.
 cert=json.loads((P/'full-parent-C5-resolution.json').read_text());rows=[]
 for r in cert:
  p=r['order5_generator'];a=mask(r['cycle_edge_ids']);assert xor([mask(e) for e in E],a)==0
  em=[ei[tuple(sorted((p[u],p[v])))] for u,v in E];assert perm_mask(a,em)==a;rows.append(a)
 assert len(rows)==rank(rows)==601
 L=[mask(np.flatnonzero(r)) for r in m['L']];basis2=[mask(ei[tuple(e)] for e in es) for es in json.loads((P/'kernel.json').read_text())['gauge_fixed_edge_basis']]
 anti=np.linalg.norm(m['coords'][:,None,:]+m['coords'][None,:,:],axis=2).argmin(1);emap=[ei[tuple(sorted(map(int,anti[list(e)])))] for e in E];tmap=[ti[tuple(sorted(map(int,anti[list(t)])))] for t in T]
 assert rank(ours+[perm_mask(x,tmap) for x in ours])==93
 a=basis2[0]^perm_mask(basis2[0],emap)
 assert apply(L,a)==0 and a!=0
 antipodal_example={'edges':[E[i] for i in bits(a)],'curvature_triangle_ids':list(bits(apply(D1,a))),'fixed_curvature':True}
 # Native witness's ambient organization.
 sy=np.load(P/'symmetries.npz');wa=set(map(tuple,cr['witness']['edges']));support=mask(ei[e] for e in wa);wf=apply(D1,support);stab=[]
 for p in sy['G']:
  if {tuple(sorted(map(int,p[list(e)]))) for e in wa}==wa:stab.append(p)
 edgeorb={tuple(sorted(map(int,p[list(next(iter(wa)))]))) for p in stab}
 vertexfix=[i for i in range(120) if all(p[i]==i for p in stab)]
 def jordan_counts(dimension,power_ranks):
  rr=[dimension]+power_ranks
  return {f'J{k}':rr[k-1]-2*rr[k]+rr[k+1] for k in range(1,len(rr)-1) if rr[k-1]-2*rr[k]+rr[k+1]}
 full_blocks=jordan_counts(720,cr['power_ranks'])
 gauge_dimension=rank(mask(np.flatnonzero(row)) for row in m['D0'])
 quotient_dimension=720-gauge_dimension
 quotient_blocks=jordan_counts(quotient_dimension,cr['quotient_power_ranks'])
 nilpotent={'full_generalized_zero_dimension':720-cr['power_ranks'][-1],
 'invertible_stabilized_image_dimension':cr['power_ranks'][-1],
 'gauge_quotient_rank':cr['quotient_power_ranks'][0],
 'gauge_quotient_kernel_dimension':quotient_dimension-cr['quotient_power_ranks'][0],
 **{f'full_{k}':v for k,v in full_blocks.items()},**{f'quotient_{k}':v for k,v in quotient_blocks.items()}}
 tests={'comparisons_with_Carbon':cmp,'all_collapse_certificates_verified':True,'full_parent_C5_resolution_rank':601,
 'antipodal_invariant_example':antipodal_example,'witness_ambient_structure':{'stabilizer_common_fixed_vertices':vertexfix,'edge_orbit_size':len(edgeorb),'antipodal_curvature_overlap':(wf&perm_mask(wf,tmap)).bit_count()},
 'nilpotent_operator':nilpotent,'runtime':time.perf_counter()-start}
 dump('verification-results.json',tests)
 sha=lambda q:hashlib.sha256(q.read_bytes()).hexdigest()
 commits={r:subprocess.check_output(['git','-C',str(ROOT/r),'rev-parse','HEAD'],text=True).strip() for r in ('rcf','rcmt')}
 inputs=[q for q in TARGET.rglob('*') if q.is_file()]+[ROOT/'rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py',ROOT/'rcf/src/existing_python/120cell_adjacency.txt']
 manifest={'date':'2026-11-28','revisions':commits,'environment':{'python':sys.version,'numpy':np.__version__,'networkx':nx.__version__,'scipy':scipy.__version__,'platform':platform.platform()},'source_hashes':{str(q.relative_to(ROOT)):sha(q) for q in inputs},
 'audit_code_hashes':{q.name:sha(q) for q in P.glob('*.py')},'commands':['core.py','symmetry.py','topology.py','extra.py','verify.py'],'all_inputs_read_only':True}
 dump('manifest.json',manifest);print('VERIFIED independent reconstructions, saved matrices, kernel span, collapse certificates, full-parent C5 certificates and antipodal action.')
if __name__=='__main__':main()
