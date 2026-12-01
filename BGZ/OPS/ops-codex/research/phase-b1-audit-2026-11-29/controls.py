from frozen import *
def main():
 rng=np.random.default_rng(2026112907);results=[]
 for rid in RUNS:
  m,h,a=load(rid);adaptive='adaptive' in rid
  for name,kind,vertices,edits in elementary_arrays()+[('PAIR_E1','transport',pair_vertices,pair_edges),('PAIR_E3','joint',pair_vertices,pair_edges)]:
   original=evaluate(m,h,a,adaptive,kind,vertices,edits);hash0=statehash(m,h,a)
   assert hash0==statehash(m,h,a)
   for transformation in ('sign','O4'):
    signs=rng.choice([-1.,1.],120);Q,_=np.linalg.qr(rng.normal(size=(4,4)))
    if transformation=='sign':mm=m*signs[:,None];hh=h*signs[:,None];aa=a^(signs[edges[:,0]]!=signs[edges[:,1]]).astype(np.uint8)
    else:mm=m@Q;hh=h@Q;aa=a.copy()
    transformed=evaluate(mm,hh,aa,adaptive,kind,vertices,edits)
    expected=original['modes']*signs[vertices,None] if transformation=='sign' else original['modes']@Q
    expectedh=original['anchors']*signs[vertices,None] if transformation=='sign' else original['anchors']@Q
    score_error=max(float(np.max(np.abs(original[k]-transformed[k]))) for k in ('before','after','post','keep'))
    decisions=int(np.sum(original['accepted']!=transformed['accepted']));mode_error=float(np.max(np.abs(expected-transformed['modes'])));anchor_error=float(np.max(np.abs(expectedh-transformed['anchors'])))
    assert score_error<1e-11 and decisions==0 and mode_error<1e-10 and anchor_error<1e-10
    results.append({'run':rid,'family':name,'transformation':transformation,'sites':len(vertices),'score_error':score_error,'decision_disagreements':decisions,'candidate_mode_error':mode_error,'commit_anchor_error':anchor_error})
  saved=json.loads((P/f'{rid}-endpoint-verification.json').read_text());ours=saved['diagnostics'];theirs=saved['saved_final_diagnostics']
  assert ours['curvature']==theirs['curvature']['curved_triangle_ids'];assert len(ours['belt_readings'])==theirs['native_belt_diagnostics']['nontrivial_belt_readings']
  for k,prefix in [('L_isoclinic_529x720','isoclinic_529'),('L_axial_585x720','axial_585'),('L_double_angle_601x720','double_angle_601')]:assert len(ours['fivefold_readings'][k])==theirs['extended_fivefold_diagnostics'][prefix+'_nonzero_count']
  assert ours['components']==theirs['dual_organization']['connected_components_count'] and ours['simple_cycles']==1 and ours['degree4']==0
 # Pair geometry is retrospective and never passed to operations.
 geometry=Counter()
 for es in pair_edges:
  e0,e1=edges[es];triangle=len(set(e0)|set(e1))==3 and all(adj[x,y] for x,y in combinations(set(e0)|set(e1),2));df=COL[es[0]]^COL[es[1]];g=nx.Graph();g.add_edges_from(DE[list(bits(df))]);key=(triangle,df.bit_count(),tuple(sorted(Counter(dict(g.degree()).values()).items())),nx.number_connected_components(g));geometry[str(key)]+=1
 # Distinguish competing documentary mean equations on a supplied endpoint vertex.
 m,h,a=load(RUNS[0]);v=0;rel=1-np.einsum('ni,i->n',m[nb[v]],m[v])*(1-2*a[ne[v]].astype(float));memory_unweighted=1-h[v]@m[v]
 correct=(rel.sum()+.25*memory_unweighted)/13;weighted=(rel.mean()+.25*memory_unweighted)/1.25
 dump('controls.json',{'covariance':results,'endpoint_diagnostic_comparisons':True,'pair_geometry_counts':dict(geometry),'score_document_witness':{'run':RUNS[0],'vertex':v,'executable_mean':float(correct),'report_weighted_mean':float(weighted)},'diagnostic_blindness':'operations.py receives only adjacency, vertex/edge fields, family, gamma/eta constants; no diagnostic arrays. Diagnostics are invoked only after scoring. Stop predicates use numeric candidate counts, never curvature.'})
 print('PASS: all elementary and pair opportunity generation, scores, decisions and commits covariant under local signs and global O4; original endpoint diagnostics verified.')
if __name__=='__main__':main()
