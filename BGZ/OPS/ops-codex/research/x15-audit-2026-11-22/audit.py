"""Bounded independent X15 audit. No broad sweep; sources are read-only."""
from pathlib import Path
from itertools import combinations
from dataclasses import asdict
import hashlib, importlib.util, json, sys, subprocess
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
SUBJECT=ROOT/'projects/ops-antigravity/research/rcmt_finite_relational_twist_audit.py'
PACKAGE=SUBJECT.with_name('RCMT_Finite_Relational_Twist_Codex_Audit_Package.md')
sys.path.insert(0,str(ROOT/'rcf/src/python'))
from rcf_core.geometry.polytopes.regular_4d import SixHundredCell
spec=importlib.util.spec_from_file_location('argon_subject',SUBJECT)
argon=importlib.util.module_from_spec(spec);sys.modules[spec.name]=argon;spec.loader.exec_module(argon)

def rank2(rows):
 basis={}
 for r in rows:
  r=int(r)
  while r:
   k=r.bit_length()-1
   if k in basis:r^=basis[k]
   else:basis[k]=r;break
 return len(basis)

def cohom(vertices,edges,triangles):
 vi={v:i for i,v in enumerate(vertices)};ei={e:i for i,e in enumerate(edges)}
 d0=[(1<<vi[u])|(1<<vi[v]) for u,v in edges]
 d1=[sum(1<<ei[e] for e in combinations(t,2)) for t in triangles]
 r0,r1=rank2(d0),rank2(d1)
 return {'V':len(vertices),'E':len(edges),'T':len(triangles),'rank_d0':r0,'rank_d1':r1,
         'dim_ker_d1':len(edges)-r1,'betti_1_F2':len(edges)-r1-r0},d1

def scalar_state(s):
 return {'flat':s.all_triangles_flat()[0],'curved_triangles':s.all_triangles_flat()[1],
         'upper':s.loop_trace_invariant(list(s.domain.upper_cycle)+[s.domain.upper_cycle[0]]),
         'lower':s.loop_trace_invariant(list(s.domain.lower_cycle)+[s.domain.lower_cycle[0]])}

def initial_modes(d):
 modes={}
 for cycle,sgn in ((d.upper_cycle,1),(d.lower_cycle,-1)):
  for i,v in enumerate(cycle):
   x=np.array([1.,.35+.25*(i-2),sgn*.12*(i%2),0.]);modes[v]=x/np.linalg.norm(x)
 for i,v in enumerate(d.port_nodes):
  x=np.array([1.,.1*(i-2),.05,0.]);modes[v]=x/np.linalg.norm(x)
 for v in d.ext_receiver_nodes:modes[v]=np.array([1.,0.,0.,0.])
 return modes

def matched(d,twisted,clamped):
 """Independent transcription of the package's nested 15-sweep policy.
 Only the control flag is changed; no tuning or added receiver update.
 """
 s=argon.RelationalTwistState(d,twisted,initial_modes(d));c=np.array([1.,0.,0.,0.]) if clamped else None
 trace=[];records=[];updates=[];edge=d.edges_ext[0]
 for step in range(16):
  metrics=argon.measure_internal_and_interface_mismatch(s,c)
  metrics['internal_lco_mean']=float(np.mean([argon.vertex_lco_score(s,v,gamma=.15)['score'] for v in d.interior_nodes]))
  metrics.update(scalar_state(s));metrics['step']=step
  grads=argon.emit_gradient_records(s,step,c)
  record=next(g for g in grads if g.layer=='BEYOND_INTERFACE' and g.edge==edge)
  records.append(asdict(record));metrics['beyond_grad_mean']=float(np.mean([g.edge_residual for g in grads if g.layer=='BEYOND_INTERFACE']))
  # Counterfactual clamp probe is measured even when no clamp is active.
  metrics['reference_clamp_mismatch']=float(np.mean([1-np.dot(s.m[p],[1,0,0,0]) for p in d.port_nodes]))
  trace.append(metrics)
  if step==15:break
  score=lambda v,m=None:argon.vertex_lco_score(s,v,candidate_m_v=m,gamma=.15,external_clamp_vec=c,external_clamp_weight=1)['score']
  for v in d.carrier_nodes:
   star=[v]+d.adj_X[v];before=sum(score(w) for w in star)
   assert argon.move_seam_shift_transport_edit(s,v,-np.eye(4))
   after=sum(score(w) for w in star)
   if after>=before-1e-9:assert argon.move_seam_shift_transport_edit(s,v,-np.eye(4))
   else:updates.append({'step':step,'kind':'seam','vertex':v,'before':before,'after':after})
  for v in d.carrier_nodes:
   old=score(v);acc=sum((s.U[(v,u)]@s.m[u] for u in d.adj_X[v]),np.zeros(4))
   if v in d.port_nodes and c is not None:acc+=c
   if np.linalg.norm(acc)>1e-9:
    cand=acc/np.linalg.norm(acc);cand=.5*s.m[v]+.5*cand;cand/=np.linalg.norm(cand)
    new=score(v,cand)
    if new<old-1e-9:
     argon.move_mode_realignment(s,v,cand)
     updates.append({'step':step,'kind':'mode','vertex':v,'before':old,'candidate_score':new,'after_reanchoring':score(v)})
 return s,{'twisted':twisted,'clamped':clamped,'trace':trace,'receiver_edge':edge,'receiver_records':records,'updates':updates}

def main():
 sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
 sources=[SUBJECT,PACKAGE,ROOT/'rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py',
 ROOT/'rcf/modules/lco/lco-operator.md',ROOT/'rcf/modules/lco/lco-memory.md',
 ROOT/'rcmt/local/constraints/projection.md',ROOT/'rcmt/modules/geometry_behavior/mismatch_gradients.md']
 before={str(p.relative_to(ROOT)):sha(p) for p in sources}
 p=SixHundredCell();coords=np.asarray(p.vertex_coordinates,dtype=float)/2
 a=p.adjacency_matrix().astype(bool)
 edges=[tuple(s.vertices) for s in p.simplices(dim=1)]
 tris=[tuple(s.vertices) for s in p.simplices(dim=2)]
 tets=[tuple(s.vertices) for s in p.simplices(dim=3)]
 assert len(edges)==720 and len(tris)==1200 and len(tets)==600
 d=argon.build_carrier_domain()
 assert np.allclose(coords,d.coords_all,atol=3e-8)
 assert np.array_equal(a,np.array([[j in d.adj_all[i] for j in range(120)] for i in range(120)]))
 # Derive poles and cycles from the source graph, not the supplied builder.
 v0=int(np.argmin(np.linalg.norm(coords-[1,0,0,0],axis=1)));link=set(np.flatnonzero(a[v0]));top=min(link)
 distance={top:0};q=[top]
 for v in q:
  for w in sorted(link.intersection(np.flatnonzero(a[v]))):
   if w not in distance:distance[w]=distance[v]+1;q.append(w)
 bot=max(distance,key=distance.get);upper=set(np.flatnonzero(a[top]))&link
 lower=link-upper-{top,bot}
 def cycle(nodes):
  out=[min(nodes)];out.append(min(set(np.flatnonzero(a[out[0]]))&nodes))
  while len(out)<len(nodes):out.append(min((set(np.flatnonzero(a[out[-1]]))&nodes)-set(out)))
  assert a[out[-1],out[0]];return tuple(out)
 u=cycle(upper)
 # Lower labels fixed by the upper-triangle incidence, then check its cycle.
 l=tuple(next(w for w in lower if a[u[i],w] and a[u[(i+1)%5],w]) for i in range(5))
 def apex(triangle):
  common=set.intersection(*(set(np.flatnonzero(a[v])) for v in triangle))-{v0}
  assert len(common)==1;return common.pop()
 ports=tuple(apex((u[(i+1)%5],l[i],l[(i+1)%5])) for i in range(5))
 receivers=tuple(apex((u[i],u[(i+1)%5],l[i])) for i in range(5))
 assert (v0,top,bot)==d.excluded_core and u==d.upper_cycle and l==d.lower_cycle
 assert ports==d.port_nodes and receivers==d.ext_receiver_nodes
 vx=sorted(upper|lower|set(ports));vs=set(vx)
 ex=sorted(e for e in edges if set(e)<=vs);tx=sorted(t for t in tris if set(t)<=vs);tetx=sorted(t for t in tets if set(t)<=vs)
 assert ex==d.edges_X and tx==d.triangles_X and tetx==d.tetrahedra_X
 topology,rows=cohom(vx,ex,tx);full,_=cohom(list(range(120)),edges,tris)
 deleted=set(range(120))-set(d.excluded_core)
 complement,_=cohom(sorted(deleted),[e for e in edges if set(e)<=deleted],[t for t in tris if set(t)<=deleted])
 filled=set(vx)|{v0};filled_stats,_=cohom(sorted(filled),[e for e in edges if set(e)<=filled],[t for t in tris if set(t)<=filled])
 # Elementary simplicial collapse certificate, stronger than H1 for pi1.
 complex_=set((v,) for v in vx)|set(ex)|set(tx)|set(tetx);collapses=[]
 while True:
  found=False
  for t in sorted(complex_,key=lambda x:(-len(x),x)):
   if len(t)<2:continue
   for face in combinations(t,len(t)-1):
    supers=[z for z in complex_ if len(z)>len(face) and set(face)<=set(z)]
    if supers==[t]:
     complex_.remove(face);complex_.remove(t);collapses.append([face,t]);found=True;break
   if found:break
  if not found:break
 remaining=sorted(complex_,key=lambda x:(len(x),x))
 assert max(map(len,remaining))==2 and sum(len(t)==1 for t in remaining)==sum(len(t)==2 for t in remaining)
 ei={e:i for i,e in enumerate(ex)};loop_edges=lambda cy:{tuple(sorted((cy[i],cy[(i+1)%5]))) for i in range(5)}
 uppermask=sum(1<<ei[e] for e in loop_edges(u));lowermask=sum(1<<ei[e] for e in loop_edges(l))
 seam=sum(1<<ei[e] for e in d.meridian_cut)
 assert not any((seam&r).bit_count()%2 for r in rows)
 # Complete bounded Z2 search through support four, not a parameter sweep.
 minima=[];search=[];generic_lower=[]
 for k in range(1,5):
  ntested=0;solutions=[];possible=[]
  for idx in combinations(range(len(ex)),k):
   mask=sum(1<<i for i in idx);ntested+=1
   if mask&uppermask and not any((mask&r).bit_count()==1 for r in rows):possible.append(idx)
   if (mask&uppermask).bit_count()%2 and not any((mask&r).bit_count()%2 for r in rows):solutions.append(idx)
  search.append({'support':k,'tested':ntested,'class_changing_flat_Z2_edits':len(solutions)})
  generic_lower.append({'support':k,'touches_upper_and_no_triangle_has_single_changed_edge':len(possible)})
  if solutions:minima=solutions;break
 supports=[[ex[i] for i in s] for s in minima]
 star_centers=[v for v in vx if all(set(e)<={v,*d.adj_X[v]} for e in d.meridian_cut)]
 # Full closed-star simplices test, not only vertex containment.
 simplices=set((v,) for v in vx)|set(ex)|set(tx)|set(tetx)
 star_simplices={v:{f for f in simplices if any(v in t and set(f)<=set(t) for t in simplices)} for v in vx}
 seam_in_closed_stars=[v for v in vx if d.meridian_cut<=star_simplices[v]]
 s=argon.RelationalTwistState(d,True);atomic=s.copy()
 for x,y in d.meridian_cut:atomic.set_edge_transport(x,y,np.eye(4))
 assert atomic.all_triangles_flat()[0] and scalar_state(atomic)['upper']==1
 patch=[114]+d.adj_X[114]
 fresh=argon.RelationalTwistState(d,True)
 atomic_descent={'patch_center':114,'patch_vertices':patch,
 'before_star_score':sum(argon.vertex_lco_score(fresh,v)['score'] for v in patch),
 'after_star_score':sum(argon.vertex_lco_score(atomic,v)['score'] for v in patch)}
 assert atomic_descent['after_star_score']<atomic_descent['before_star_score']
 reset=[scalar_state(s)]
 for x,y in ((110,108),(108,114),(114,113),(114,94)):
  assert argon.move_single_edge_transport_edit(s,x,y,np.eye(4),False);reset.append(scalar_state(s))
 locked=[]
 for x,y in ex:
  s=argon.RelationalTwistState(d,True);old=s.U[(y,x)].copy()
  ok=argon.move_single_edge_transport_edit(s,x,y,-old,True);locked.append(ok)
 assert not any(locked)
 shifted=argon.RelationalTwistState(d,True)
 for v in (108,113,94):assert argon.move_seam_shift_transport_edit(shifted,v,-np.eye(4))
 chord=argon.RelationalTwistState(d,True);x,y=d.edges_ext[0]
 chord_before=argon.edge_transport_residual(chord,x,y)
 assert argon.move_single_edge_transport_edit(chord,x,y,-np.eye(4))
 chord_control={'edge':[x,y],'residual_before':chord_before,'residual_after':argon.edge_transport_residual(chord,x,y),
 'clamp_mismatch_unchanged':0.0,'flat':chord.all_triangles_flat()[0]}
 mode=argon.RelationalTwistState(d,True);argon.move_mode_realignment(mode,u[0],np.array([0.,1.,0.,0.]))
 moves={'reset':reset,'single_core_flip_accepted':sum(locked),'seam_shift':scalar_state(shifted),
        'chord_flip':scalar_state(chord),'mode_move':scalar_state(mode),'atomic_reset':scalar_state(atomic)}
 runs=[];states={}
 for twist in (False,True):
  for clamp in (True,False):
   st,run=matched(d,twist,clamp);runs.append(run);states[twist,clamp]=st
 # Frame test both initial states and final matched states.
 frame=[]
 for label,st in [('initial_trivial',argon.RelationalTwistState(d,False)),('initial_twisted',argon.RelationalTwistState(d,True))]+[(f'final_{t}_{c}',st) for (t,c),st in states.items()]:
  transformed=st.copy();S=argon.quat_left_matrix(d.coords_all[107]);argon.move_change_of_frame(transformed,108,S)
  argon.move_change_of_frame(transformed,97,S)
  adm0=argon.is_120cell_dual_admissible(st);adm1=argon.is_120cell_dual_admissible(transformed)
  proj0=argon.projectability_audit(st);proj1=argon.projectability_audit(transformed)
  assert adm0['admissible']==adm1['admissible'] and np.allclose(adm0['tetrahedral_norms'],adm1['tetrahedral_norms'])
  assert proj0['globally_projectable_without_seam']==proj1['globally_projectable_without_seam']
  assert np.isclose(proj0['max_spanning_tree_seam_defect_fro'],proj1['max_spanning_tree_seam_defect_fro'])
  frame.append({'state':label,'before_admissibility':adm0,'after_admissibility':adm1,'before_projection':proj0,'after_projection':proj1})
 # Trace whether emitted receiver records are retained state or snapshots.
 st=states[True,True];edge=d.edges_ext[0];port=next(v for v in edge if v in ports);receiver=next(v for v in edge if v in receivers)
 rec=lambda state,step:asdict(next(g for g in argon.emit_gradient_records(state,step,np.array([1.,0,0,0])) if g.layer=='BEYOND_INTERFACE' and g.edge==edge))
 r0=rec(st,15);same=rec(st,16)
 perturbed=st.copy();perturbed.m[receiver]=-perturbed.m[receiver];r1=rec(perturbed,16)
 oldclamp=1-float(np.dot(st.m[port],[1,0,0,0]));newclamp=1-float(np.dot(perturbed.m[port],[1,0,0,0]))
 assert np.isclose(oldclamp,newclamp)
 assert np.isclose(r1['edge_residual'],2-r0['edge_residual'])
 flattened=argon.RelationalTwistState(d,False);clear=rec(flattened,100)
 assert clear['edge_residual']==0 and not clear['persistent']
 # A clamp is frame-dependent input and must transform at its receiving port.
 fc=argon.RelationalTwistState(d,False);c0=np.array([1.,0,0,0]);Q=argon.quat_left_matrix(d.coords_all[107])
 clamp0=argon.vertex_lco_score(fc,97,external_clamp_vec=c0)['score']
 argon.move_change_of_frame(fc,97,Q)
 clamp_wrong=argon.vertex_lco_score(fc,97,external_clamp_vec=c0)['score']
 clamp_right=argon.vertex_lco_score(fc,97,external_clamp_vec=Q@c0)['score']
 assert np.isclose(clamp0,clamp_right) and clamp_wrong>clamp_right
 # Quaternion powers and the actual carrier action, separately for L and Ad.
 q=d.coords_all[107];L=argon.quat_left_matrix(q);R=argon.quat_conjugation_so3(q);C=np.eye(4);C[1:,1:]=R
 rotations={}
 for name,T in (('left_quaternion',L),('quaternion_conjugation',C)):
  images=(T@coords.T).T;dist=np.linalg.norm(images[:,None,:]-coords[None,:,:],axis=2);perm=dist.argmin(1)
  assert dist.min(1).max()<1e-6 and len(set(perm))==120
  partitions={key:bool(set(perm[list(nodes)])==set(nodes)) for key,nodes in [('carrier',vx),('ports',ports),('receivers',receivers),('interior',d.interior_nodes)]}
  moved_seam=sorted(tuple(sorted((int(perm[x]),int(perm[y])))) for x,y in d.meridian_cut)
  rotations[name]={'global_600cell_automorphism':bool(np.array_equal(a,a[np.ix_(perm,perm)])),
   'partition_preserved':partitions,'carrier_vertex_images':{str(v):int(perm[v]) for v in vx},
   'cut_preserved':moved_seam==sorted(d.meridian_cut),'image_cut':moved_seam,
   'uniform_candidate_modes_fixed':bool(np.allclose(T@np.array([1.,0,0,0]),[1,0,0,0]))}
  rotations[name]['carrier_preserved_at_steps']={}
  for k in (1,5,10):
   points=(np.linalg.matrix_power(T,k)@coords.T).T
   pk=np.linalg.norm(points[:,None,:]-coords[None,:,:],axis=2).argmin(1)
   rotations[name]['carrier_preserved_at_steps'][str(k)]=bool(set(pk[vx])==vs)
  if all(partitions.values()):
   original=argon.RelationalTwistState(d,True);rotated=original.copy()
   rotated.m={int(perm[v]):T@m for v,m in original.m.items()}
   rotated.U={(int(perm[v]),int(perm[w])):T@mat@T.T for (v,w),mat in original.U.items()}
   assert rotated.m.keys()==original.m.keys() and rotated.U.keys()==original.U.keys()
   rotations[name]['rotated_candidate']={'diagnostic':scalar_state(rotated),
    'admissibility':argon.is_120cell_dual_admissible(rotated),
    'projection':argon.projectability_audit(rotated),
    'identical_coupled_state':bool(all(np.allclose(rotated.U[e],original.U[e]) for e in original.U)
       and all(np.allclose(rotated.m[v],original.m[v]) for v in original.m))}
   assert rotated.all_triangles_flat()[0] and np.isclose(scalar_state(rotated)['upper'],-1)
 power={'left_5_error_minus_I':float(np.linalg.norm(np.linalg.matrix_power(L,5)+np.eye(4))),
 'left_10_error_I':float(np.linalg.norm(np.linalg.matrix_power(L,10)-np.eye(4))),
 'conjugation_5_error_I':float(np.linalg.norm(np.linalg.matrix_power(R,5)-np.eye(3))),
 'conjugation_10_error_I':float(np.linalg.norm(np.linalg.matrix_power(R,10)-np.eye(3)))}
 assert max(power.values())<1e-10
 # Explicitly test the natural combined lift: Ad(q) permutes geometry,
 # L(q) acts on mode fibers. This adapter is NOT a supplied RCMT projection.
 cpoints=(C@coords.T).T
 sigma=np.linalg.norm(cpoints[:,None,:]-coords[None,:,:],axis=2).argmin(1)
 original=argon.RelationalTwistState(d,True);lifted=[]
 for k in (1,5,10):
  pk=np.arange(120)
  for _ in range(k):pk=sigma[pk]
  Tk=np.linalg.matrix_power(L,k);rot=original.copy()
  rot.m={int(pk[v]):Tk@m for v,m in original.m.items()}
  rot.U={(int(pk[v]),int(pk[w])):Tk@mat@Tk.T for (v,w),mat in original.U.items()}
  assert rot.m.keys()==original.m.keys() and rot.U.keys()==original.U.keys()
  diag=scalar_state(rot);assert diag['flat'] and np.isclose(diag['upper'],-1)
  lifted.append({'steps':k,'diagnostic':diag,'base_permutation_identity':bool(np.array_equal(pk,np.arange(120))),
   'mode_108':rot.m[108].tolist(),'admissibility':argon.is_120cell_dual_admissible(rot),
   'projection':argon.projectability_audit(rot),
   'maximum_relabelled_edge_residual_error':float(max(abs(argon.edge_transport_residual(original,x,y)-argon.edge_transport_residual(rot,int(pk[x]),int(pk[y]))) for x,y in ex))})
 data={'topology':topology,'full_600cell':full,'induced_complement_of_three_axis_vertices':complement,
 'carrier_with_119_filled':filled_stats,'geometry':{'upper':u,'lower':l,'ports':ports,'receivers':receivers,'edges':ex,'triangles':tx,'tetrahedra':tetx},
 'collapse_certificate':collapses,'collapse_remainder':remaining,
 'seam_triangle_intersection_counts':[len(set(combinations(t,2))&d.meridian_cut) for t in tx],
 'bounded_support_search':search,'generic_support_lower_bound':generic_lower,'minimal_supports':supports,
 'seam_closed_neighborhood_centers':star_centers,'seam_closed_simplicial_star_centers':seam_in_closed_stars,
 'moves':moves,'external_chord_independence_control':chord_control,'atomic_star_descent':atomic_descent,'matched_runs':runs,'frame_checks':frame,
 'receiver_control':{'port':port,'receiver':receiver,'old':r0,'unchanged_state_next_step':same,
 'manually_changed_receiver':r1,'new_flat_snapshot':clear,'clamp_before':oldclamp,'clamp_after':newclamp},
 'clamp_frame_control':{'before':clamp0,'after_untransformed_clamp':clamp_wrong,'after_transformed_clamp':clamp_right},
 'q_step_107':q.tolist(),'rotation_powers':power,'rotation_actions':rotations,'audit_constructed_combined_rotation_lift':lifted}
 (HERE/'results.json').write_text(json.dumps(data,indent=2,default=lambda x:x.item())+'\n',encoding='utf-8')
 assert before=={str(p.relative_to(ROOT)):sha(p) for p in sources}
 commits={repo:subprocess.check_output(['git','-C',str(ROOT/repo),'rev-parse','HEAD'],text=True).strip() for repo in ('rcf','rcmt')}
 manifest={'date':'2026-11-22','source_sha256':before,'commits':commits,'audit_sha256':sha(Path(__file__)),
 'python':sys.version,'numpy':np.__version__,'sources_unchanged':True,'scope':'one matched 15-sweep run per twist/clamp setting; support search <=4; no broad sweep'}
 (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
 print(json.dumps({'topology':topology,'minimum_support':search[-1]['support'],'number_minimal_supports':len(supports),
 'local_closed_star_centers':seam_in_closed_stars,'moves':moves,'rotation_actions':rotations},indent=2,default=lambda x:x.item()))
 for r in runs:print('MATCHED',r['twisted'],r['clamped'],r['trace'][0],r['trace'][-1])
 print('PASS: independent geometry, F2 ranks, collapse certificate, bounded edits, controls, frame covariance, quaternion powers.')

if __name__=='__main__':main()
