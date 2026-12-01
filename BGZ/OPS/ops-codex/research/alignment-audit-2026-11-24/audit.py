from pathlib import Path
from itertools import combinations
from dataclasses import asdict
import importlib.util,sys,copy,json,hashlib,ast,inspect,time
import numpy as np
P=Path(__file__).resolve().parent;ROOT=P.parents[3]
SRC=ROOT/'projects/ops-antigravity/research/rcmt_twist_alignment_vs_annihilation.py'
spec=importlib.util.spec_from_file_location('subject',SRC);s=importlib.util.module_from_spec(spec);sys.modules['subject']=s;spec.loader.exec_module(s)
s.TwoCarrierSystem.copy=lambda x:copy.deepcopy(x)
def dump(name,x): (P/name).write_text(json.dumps(x,indent=2,default=lambda z:z.item() if isinstance(z,np.generic) else list(z))+'\n',encoding='utf-8')
def rank(rows):
 b={}
 for x in rows:
  while x:
   k=x.bit_length()-1
   if k in b:x^=b[k]
   else:b[k]=x;break
 return len(b)
def path(adj,a,b):
 par={a:None};q=[a]
 for v in q:
  for w in sorted(adj[v]):
   if w not in par:par[w]=v;q.append(w)
 out=[b]
 while out[-1]!=a:out.append(par[out[-1]])
 return out[::-1]
def edgemask(cycle,ei):
 mask=0
 for u,v in zip(cycle,cycle[1:]):mask^=1<<ei[tuple(sorted((u,v)))]
 return mask
def hol(st,cycle):
 h=np.eye(4)
 for u,v in zip(cycle,cycle[1:]):h=st.U[v,u]@h
 return float(np.trace(h)/4)
def alternatives(car,wit):
 nodes=set(wit['patch_vertices']);edges=[e for e in car.edges if set(e)<=nodes];idx={e:i for i,e in enumerate(edges)}
 D=np.zeros((len(car.triangles),len(edges)),dtype=int)
 for i,t in enumerate(car.triangles):
  for e in combinations(t,2):
   if e in idx:D[i,idx[e]]=1
 ok,base,null,_=s.solve_f2_linear_system(D,np.zeros(len(D),dtype=int));assert ok
 bank=[]
 for bits in range(1<<len(null)):
  a=base.copy()
  for j,n in enumerate(null):
   if bits>>j&1:a^=n
  assert not np.any(D@a%2)
  bank.append([edges[i] for i in np.flatnonzero(a)])
 return bank,len(null)
def batch(st,car,wit,bank,sliding):
 V=list(st.V_all);vi={v:i for i,v in enumerate(V)};K=len(bank)
 m=np.broadcast_to(np.array([st.m[v] for v in V]),(K,len(V),4)).copy();H=np.broadcast_to(np.array([st.H[v] for v in V]),m.shape).copy()
 neigh={v:np.array([vi[u] for u in st.adj_comb[v]]) for v in V}
 signs={v:np.broadcast_to(np.array([st.U[v,u][0,0] for u in st.adj_comb[v]]),(K,len(neigh[v]))).copy() for v in V}
 for k,edit in enumerate(bank):
  for a,b in edit:
   signs[a][k,st.adj_comb[a].index(b)]*=-1;signs[b][k,st.adj_comb[b].index(a)]*=-1
 nodes=list(wit['patch_vertices']);scope=sorted(set(nodes)|{u for v in nodes for u in st.adj_comb[v]})
 def score(v,cand=None,anchors=None):
  x=m[:,vi[v]] if cand is None else cand;h=H[:,vi[v]] if anchors is None else anchors[:,vi[v]]
  ell=1-np.einsum('ki,kni->kn',x,m[:,neigh[v]])*signs[v]
  mem=.25*(1-np.einsum('ki,ki->k',x,h));terms=np.column_stack([ell,mem])
  return terms.mean(1)+terms.var(1)
 initialH=H.copy();before=st.total_lco_score(nodes);before_scope=st.total_lco_score(scope)
 immediate=sum((score(v) for v in nodes),np.zeros(K));trace=[immediate.tolist()];accepted=np.zeros(K,dtype=int);maxstep=np.zeros(K)
 for sweep in range(15):
  for v in nodes:
   acc=np.einsum('kn,kni->ki',signs[v],m[:,neigh[v]])+.25*H[:,vi[v]]
   norms=np.linalg.norm(acc,axis=1);cand=acc/np.maximum(norms[:,None],1e-30)
   old=score(v);new=score(v,cand);take=(norms>1e-9)&(new<old-1e-9)
   maxstep=np.maximum(maxstep,np.where(take,new-old,0));accepted+=take
   m[take,vi[v]]=cand[take]
   if sliding:
    h=.75*H[:,vi[v]]+.25*m[:,vi[v]];h/=np.linalg.norm(h,axis=1)[:,None];H[take,vi[v]]=h[take]
  trace.append(sum((score(v) for v in nodes),np.zeros(K)).tolist())
 final=sum((score(v) for v in nodes),np.zeros(K));frozen=sum((score(v,anchors=initialH) for v in nodes),np.zeros(K))
 affected=sum((score(v) for v in scope),np.zeros(K))
 loopedges={tuple(sorted((car.upper_belt[i],car.upper_belt[(i+1)%5]))) for i in range(5)}
 parity=[len(set(edit)&loopedges)%2 for edit in bank];zero=next(i for i,a in enumerate(bank) if not a)
 out=[]
 for k,edit in enumerate(bank):
  out.append({'edit':edit,'parity':parity[k],'endpoint_minus_snapshot':float(final[k]-before),'endpoint_minus_mode_only':float(final[k]-final[zero]),
  'endpoint_frozen_anchor_minus_snapshot':float(frozen[k]-before),'affected_score_minus_snapshot':float(affected[k]-before_scope),
  'transport_only_delta':float(immediate[k]-before),'accepted_mode_updates':int(accepted[k]),'sweep_scores': [x[k] for x in trace],
  'max_recorded_sweep_excursion':float(max(x[k] for x in trace)-before),'sum_sampled_positive_sweep_increments':float(sum(max(0,trace[j+1][k]-trace[j][k]) for j in range(15)))})
 preserve=[i for i in range(K) if parity[i]==0 and i!=zero];change=[i for i in range(K) if parity[i]]
 bestp=min(preserve,key=lambda i:final[i]) if preserve else zero;bestc=min(change,key=lambda i:final[i]);winner=int(np.argmin(final))
 # Proposal bank was generated only from incident triangle parity; belts used after generation for diagnostics.
 transport_accept=winner!=zero and final[winner]<final[zero]-1e-9
 return {'memory':'sliding' if sliding else 'fixed','carrier': 'A' if car is st.A else 'B','centers':wit['edge'],'candidate_count':K,
 'write_vertices':nodes,'read_vertices':scope,'read_edges':[e for e in st.all_edges if any(v in nodes for v in e)],
 'mode_only_index':zero,'best_preserving_index':bestp,'best_changing_index':bestc,'candidates':out,
 'chosen_index':winner,'proposed_transport_candidates':K-1,'accepted_transport_event':bool(transport_accept),
 'accepted_event_parity':int(parity[winner]) if transport_accept else 0}

def main():
 start=time.perf_counter();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
 report=SRC.with_name('RCMT_Twist_Alignment_vs_Annihilation_Report.md');hashes={str(q.relative_to(ROOT)):sha(q) for q in (SRC,report)}
 c,adj,_=s.build_600cell_icosians();A=s.build_x40_carrier(c,adj);B=s.build_x40_carrier(c,adj,True)
 # Compare the harness geometry to source adjacency, not only its self-contained constructor.
 sys.path.insert(0,str(ROOT/'rcf/src/python'));from rcf_core.geometry.polytopes.regular_4d import SixHundredCell
 poly=SixHundredCell();assert np.array_equal(poly.adjacency_matrix().astype(bool),np.array([[j in adj[i] for j in range(120)] for i in range(120)]))
 Q=s.quat_left_matrix(c[107]);scenarios=[('Ctrl1A',False,False,np.eye(4),0),('Ctrl1B',False,False,-np.eye(4),0),('Ctrl2',True,False,np.eye(4),0),('Ctrl3',True,True,np.eye(4),0),('Exp4A',True,True,-np.eye(4),0),('Exp4B',True,True,s.quat_left_matrix(c[52]),0),('Exp4C',True,True,Q,2),('Exp4D',True,True,Q@Q,0)]
 states={name:s.TwoCarrierSystem(c,adj,A,B,a,b,q,off) for name,a,b,q,off in scenarios}
 # Topology: two internal loops plus nine bridge cycles, modulo all triangle boundaries.
 st=states['Exp4B'];E=st.all_edges;ei={e:i for i,e in enumerate(E)};vi={v:i for i,v in enumerate(st.V_all)}
 d0=[(1<<vi[a])|(1<<vi[b]) for a,b in E];d1=[sum(1<<ei[e] for e in combinations(t,2)) for t in st.all_triangles]
 cycles=[list(A.upper_belt)+[A.upper_belt[0]],list(B.upper_belt)+[B.upper_belt[0]]]
 bridges=[(a,b) if a in A.vertices else (b,a) for a,b in st.edges_AB];a0,b0=bridges[0]
 for a,b in bridges[1:]:cycles.append(path(A.adj,a0,a)+[b]+path(B.adj,b,b0)[1:]+[a0])
 cm=[edgemask(cy,ei) for cy in cycles];assert rank(d1+cm)-rank(d1)==11
 topology={'V':80,'E':len(E),'T':len(d1),'rank_d0':rank(d0),'rank_d1':rank(d1),'betti1':len(E)-rank(d0)-rank(d1),
 'cycle_basis':[{'path':cy,'initial_holonomies':{name:hol(snap,cy) for name,snap in states.items()}} for cy in cycles]};assert topology['betti1']==11
 dump('topology.json',topology)
 matched=[];coverage=[]
 for name,st in states.items():
  for car in (A,B):
   for wit in car.ten_unwinding_two_stars:
    bank,dim=alternatives(car,wit);assert len(bank)==32
    coverage.append({'scenario':name,'carrier':'A' if car is A else 'B','centers':wit['edge'],'nullity_flat':dim,'flat_edits':len(bank)})
    for sliding in (False,True):
     row=batch(st,car,wit,bank,sliding);row['scenario']=name;matched.append(row)
  print('matched',name,flush=True)
 dump('matched.json',matched);dump('coverage.json',coverage)
 # Trace original B1 sequential choices without max(0,delta) clipping.
 b1=[]
 for name,snap in states.items():
  st=copy.deepcopy(snap)
  for car,idx in ((A,0),(B,st.active_wit_B_idx)):
   before=st.loop_holonomy_trace(car.upper_belt)
   if before>0:b1.append({'scenario':name,'carrier':'A' if car is A else 'B','skipped_trivial':True,'before_sign':before});continue
   wit=car.ten_unwinding_two_stars[idx];bank=[[],wit['witness_14_edges']]
   row=batch(st,car,wit,bank,False);delta=row['candidates'][1]['endpoint_minus_mode_only'];accept=delta< -1e-9
   # Use original function isolated to this carrier to replay accepted full modes exactly.
   clone=copy.deepcopy(st)
   for a,b in bank[1]:clone.set_edge_transport(a,b,-clone.U[b,a])
   for _ in range(15):
    for v in wit['patch_vertices']:
     acc=sum((clone.U[v,u]@clone.m[u] for u in clone.adj_comb[v]),np.zeros(4))+.25*clone.H[v];cand=acc/np.linalg.norm(acc)
     if clone.vertex_lco_score(v,cand)['score']<clone.vertex_lco_score(v)['score']:clone.m[v]=cand
   if accept:st=clone
   b1.append({'scenario':name,'carrier':'A' if car is A else 'B','signed_joint_delta':delta,'accepted':accept,'before_sign':before,'after_sign':st.loop_holonomy_trace(car.upper_belt)})
 dump('B1-signed.json',b1)
 # Trace actual A2 trial footprints by temporary instrumentation of its function definition.
 fn=inspect.getsource(s.run_resolution_A2_nongauge_helical_mode_alignment)
 fn=fn.replace('before_local = sys.total_lco_score(local_nodes)','sys.audit_reads = set(); sys.audit_edges = set(); sys.audit_writes = set(); sys.audit_on = True\n                before_local = sys.total_lco_score(local_nodes)')
 fn=fn.replace('after_local = sys.total_lco_score(local_nodes)','after_local = sys.total_lco_score(local_nodes)\n                sys.audit_on = False\n                footprints.append(dict(centers=wit_cand["edge"], written_edges=sorted(sys.audit_writes), read_edges=sorted(sys.audit_edges), read_vertices=sorted(sys.audit_reads), declared_vertices=wit_cand["patch_vertices"], delta=after_local-before_local))')
 origscore=s.TwoCarrierSystem.vertex_lco_score;origset=s.TwoCarrierSystem.set_edge_transport
 footprints=[]
 def scorelog(self,v,*a,**kw):
  if getattr(self,'audit_on',False):self.audit_reads.update([v]+self.adj_comb[v]);self.audit_edges.update(tuple(sorted((v,u))) for u in self.adj_comb[v])
  return origscore(self,v,*a,**kw)
 def setlog(self,u,v,mat):
  if getattr(self,'audit_on',False):self.audit_writes.add(tuple(sorted((u,v))))
  return origset(self,u,v,mat)
 s.TwoCarrierSystem.vertex_lco_score=scorelog;s.TwoCarrierSystem.set_edge_transport=setlog
 ns=dict(s.__dict__,footprints=footprints);exec(fn,ns);ns['run_resolution_A2_nongauge_helical_mode_alignment'](states['Exp4B'],'Exp4B')
 s.TwoCarrierSystem.vertex_lco_score=origscore;s.TwoCarrierSystem.set_edge_transport=origset
 for r in footprints:
  nodes=set(r['declared_vertices']);r['writes_contained']=all(set(e)<=nodes for e in r['written_edges']);r['reads_contained']=set(r['read_vertices'])<=nodes
  carrier=A if r['centers'][0] in A.vertices else B
  r['preselection_read_core_edges']=carrier.edges;r['all_read_edges']=sorted(set(carrier.edges)|set(map(tuple,r['read_edges'])))
  r['written_vertices']=[]
 dump('A2-footprints.json',footprints)
 # Use section8's actual mode-only sliding update state, not a substituted projection.
 st=copy.deepcopy(states['Exp4B'])
 for _ in range(35):
  for v in st.V_all:
   acc=sum((st.U[v,u]@st.m[u] for u in st.adj_comb[v]),np.zeros(4))+.25*st.H[v];cand=.5*st.m[v]+.5*acc/np.linalg.norm(acc);cand/=np.linalg.norm(cand)
   if st.vertex_lco_score(v,cand)['score']<st.vertex_lco_score(v)['score']-1e-9:
    st.m[v]=cand;h=.75*st.H[v]+.25*cand;st.H[v]=h/np.linalg.norm(h)
 transformed=copy.deepcopy(st);rng=np.random.default_rng(20261124);frames={}
 for v in st.V_all:
  G=s.quat_left_matrix(c[int(rng.integers(120))]);frames[v]=G;transformed.m[v]=G@transformed.m[v];transformed.H[v]=G@transformed.H[v]
  for u in st.adj_comb[v]:transformed.set_edge_transport(u,v,G@transformed.U[v,u])
 records={name:[asdict(s.build_120cell_dual_routing_record(x,w)) for w in ('A','B')] for name,x in [('original',st),('local_frames',transformed)]}
 def common_biv(x,car):
  base=car.upper_belt[0];F={base:np.eye(4)};queue=[base]
  for v in queue:
   for u in sorted(car.adj[v]):
    if u not in F:F[u]=x.U[u,v]@F[v];queue.append(u)
  biv=np.zeros((4,4))
  for i,u in enumerate(car.upper_belt):
   v=car.upper_belt[(i+1)%5];a=x.U[v,u]@x.m[u];b=x.m[v];local=np.outer(a,b)-np.outer(b,a);biv+=F[v].T@local@F[v]
  return biv/5
 biv=common_biv(st,A);H=np.eye(4)
 for u,v in zip(list(A.upper_belt),list(A.upper_belt[1:])+[A.upper_belt[0]]):H=st.U[v,u]@H
 sigma=np.linalg.norm((c*np.array([-1,1,1,1]))[:,None,:]-c[None,:,:],axis=2).argmin(1);z=np.linalg.norm(c[:,None,:]+c[None,:,:],axis=2).argmin(1)
 maps={}
 for name,perm in [('reflection',sigma),('antipodal',z)]:
  maps[name]={'maps_vertex_set_to_B':set(map(int,perm[list(A.vertices)]))==set(B.vertices),
  'maps_tetrahedron_set_to_B':{tuple(sorted(map(int,perm[list(t)]))) for t in A.tetrahedra}==set(B.tetrahedra),
  'vertex_permutation':perm.tolist()}
 maps['pointwise_vertex_agreements']=sum(sigma[v]==z[v] for v in A.vertices)
 maps['pointwise_tetrahedron_agreements']=sum(set(sigma[list(t)])==set(z[list(t)]) for t in A.tetrahedra)
 covariance_error=float(np.linalg.norm(common_biv(transformed,A)-frames[A.upper_belt[0]]@biv@frames[A.upper_belt[0]].T));assert covariance_error<1e-8
 dump('projection.json',{'records':records,'common_frame_bivector':biv.tolist(),'common_frame_covariance_error':covariance_error,'transport_path_rule':'sorted-neighbor BFS in each collar, from upper_belt[0]; transport each wedge from its receiving vertex back along tree', 'loop_path_bivector_error':float(np.linalg.norm(H.T@biv@H-biv)),
 'loop_path_vector_error':float(np.linalg.norm(H@st.m[A.upper_belt[0]]-st.m[A.upper_belt[0]])),'maps':maps})
 summary=[]
 for name in states:
  for mem in ('fixed','sliding'):
   rr=[r for r in matched if r['scenario']==name and r['memory']==mem]
   summary.append({'scenario':name,'memory':mem,'accepted_align_transport':sum(r['accepted_transport_event'] and r['accepted_event_parity']==0 for r in rr),
   'accepted_unwind_transport':sum(r['accepted_transport_event'] and r['accepted_event_parity']==1 for r in rr),
   'changing_minus_mode_min':min(r['candidates'][r['best_changing_index']]['endpoint_minus_mode_only'] for r in rr),
   'changing_minus_mode_max':max(r['candidates'][r['best_changing_index']]['endpoint_minus_mode_only'] for r in rr)})
 dump('summary.json',summary)
 assert hashes=={str(q.relative_to(ROOT)):sha(q) for q in (SRC,report)}
 dump('manifest.json',{'date':'2026-11-24','sources':hashes,'audit_sha256':sha(Path(__file__)),'runtime_seconds':time.perf_counter()-start,'python':sys.version,'numpy':np.__version__})
 print(json.dumps(summary,indent=2));print('COMPLETE',time.perf_counter()-start,flush=True)
if __name__=='__main__':main()
