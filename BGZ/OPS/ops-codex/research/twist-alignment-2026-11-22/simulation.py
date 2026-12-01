"""Relational U(1) transport experiment; no distance, projection or global chooser."""
import numpy as np
from lco_adapter import DocumentedLCO,LocalState,select

class Simulation:
 def __init__(self,geometry,seed=11,twisted=False,boundary_kind='uniform',gamma=.5,ports=0,mode_count=24):
  self.a,self.edges,self.triangles,self.interface,self.neighbors,self.colors=geometry
  self.n=len(self.a);self.M=mode_count;self.gamma=gamma;self.ports=ports;self.seed=seed;self.boundary_kind=boundary_kind
  rng=np.random.default_rng(seed)
  self.banks=np.tile(np.exp(2j*np.pi*np.arange(mode_count)/mode_count),(self.n,1))
  self.current=np.mod(np.round((np.pi/3+rng.normal(scale=1.,size=self.n))*mode_count/(2*np.pi)).astype(int),mode_count)
  self.initial=self.current.copy();self.anchor=self.modes().copy();self.allowed=np.ones((self.n,mode_count),bool)
  self.U=np.ones((self.n,self.n),complex)
  self.loop=self.triangles[0].copy();i,j=self.loop[:2]
  if twisted:self.U[i,j]=self.U[j,i]=-1
  self.edge_anchor=self.U[i,j]
  self.edge_candidates=self.banks[0].copy()
  self.boundary=np.ones(self.n,complex)
  if boundary_kind=='opposed':self.boundary[:]=1j
  elif boundary_kind=='competing':
   signs=np.ones(len(self.interface));signs[len(signs)//2:]=-1
   np.random.default_rng(903).shuffle(signs)
   self.boundary[self.interface]=signs
  self.multiplicity=np.zeros(self.n,dtype=int);self.multiplicity[self.interface]=ports
  self.lco=DocumentedLCO();self.events=[];self.edge_events=[];self.history=[];self.attempts=0
  self.rejected_ties=0;self.pruning=[];self._initial_holonomy=self.holonomy()
 def modes(self):return self.banks[np.arange(self.n),self.current]
 def holonomy(self):
  i,j,k=self.loop;return self.U[i,j]*self.U[j,k]*self.U[k,i]
 def residual_transports(self):
  m=self.modes();return np.conj(m)[:,None]*self.U*m[None,:]
 def batch(self,vertices,dispersion=True):
  m=self.modes();rel=self.U[vertices[:,None],self.neighbors[vertices]]*m[self.neighbors[vertices]]
  return self.lco.batch_scores(rel,self.anchor[vertices],self.banks[vertices],self.gamma,
     self.boundary[vertices],self.multiplicity[vertices],dispersion)
 def visit(self,vertices,sweep,dispersion=True):
  vertices=np.array(vertices,dtype=int);scores,_,_=self.batch(vertices,dispersion)
  before=self.current[vertices].copy();oldmode=self.modes()[vertices].copy()
  after,change=select(scores,before,self.allowed[vertices]);self.attempts+=len(vertices)
  for index in np.flatnonzero(change):
   v=int(vertices[index]);self.events.append({'attempt':self.attempts-len(vertices)+int(index)+1,'sweep':sweep,'vertex':v,
       'old_mode':int(before[index]),'new_mode':int(after[index]),'anchor_before':[float(self.anchor[v].real),float(self.anchor[v].imag)],
       'old_score':float(scores[index,before[index]]),'new_score':float(scores[index,after[index]])})
  self.current[vertices]=after
  self.anchor[vertices[change]]=oldmode[change] # previous accepted active mode; full trace retained
  return int(change.sum())
 def edge_repair(self,sweep):
  # Explicit adversary, restricted to the diagnosed seam edge, not a new law.
  # Neighbor two-edge paths and endpoint directions are the only score inputs.
  i,j=self.loop[:2];common=np.flatnonzero(self.a[i]&self.a[j]);m=self.modes()
  relations=np.r_[self.U[i,common]*self.U[common,j],m[i]*np.conj(m[j])]
  candidates=self.edge_candidates;old=self.U[i,j]
  state=LocalState(relations,self.edge_anchor,old,self.gamma,candidates)
  new=self.lco.apply_update_policy(state).mode
  if abs(new-old)>1e-10:
   self.U[i,j]=new;self.U[j,i]=np.conj(new)
   self.edge_anchor=old
   self.edge_events.append({'sweep':sweep,'edge':[int(i),int(j)],'old':[float(old.real),float(old.imag)],'new':[float(new.real),float(new.imag)]})
   return 1
  return 0
 def observe(self,sweep):
  m=self.modes();i,j=self.edges.T;internal=1-np.real(np.conj(m[i])*self.U[i,j]*m[j])
  interface=1-np.real(np.conj(m[self.interface])*self.boundary[self.interface])
  scores,means,variances=self.batch(np.arange(self.n))
  # Internal-only canonical LCO, including the same memory record, measured
  # separately from the independently evaluated interface links.
  relations=self.U[np.arange(self.n)[:,None],self.neighbors]*m[self.neighbors]
  iscore,imean,ivar=self.lco.batch_scores(relations,self.anchor,self.banks,self.gamma)
  sel=(np.arange(self.n),self.current);h=self.holonomy()
  residual=self.residual_transports();x,y,z=self.loop
  rh=residual[x,y]*residual[y,z]*residual[z,x]
  assert abs(rh-h)<1e-9 and np.allclose(abs(m),1) and np.allclose(abs(self.anchor),1)
  ti,tj,tk=self.triangles.T;flux=self.U[ti,tj]*self.U[tj,tk]*self.U[tk,ti]
  gain=scores[sel]-np.min(np.where(self.allowed,scores,np.inf),axis=1)
  return {'sweep':sweep,'internal_mismatch':float(internal.mean()),'internal_lco':float(iscore[sel].mean()),
    'internal_dispersion':float(ivar[sel].mean()),'interface_mismatch':float(interface.mean()),
    'interface_max':float(interface.max()),'coherence_score_mean':float(scores[sel].mean()),
    'holonomy_real':float(h.real),'holonomy_imag':float(h.imag),'holonomy_angle':float(np.angle(h)),
    'nontrivial_closure':bool(abs(h-1)>1e-8),'closure_residual':float(abs(h-self._initial_holonomy)),
    'nontrivial_triangle_holonomies':int(np.sum(abs(flux-1)>1e-8)),
    'admissible_modes':int(self.allowed.sum()),'occupied_vertices':self.n,
    'remaining_alternatives':int(np.maximum(self.allowed.sum(1)-1,0).sum()),
    'vertices_with_lower_scored_candidate':int(np.sum(gain>1e-10)),
    'largest_available_local_score_gain':float(max(0,gain.max())),
    'distinct_active_modes':len(set(self.current.tolist())),'active_labels_changed':int(np.sum(self.current!=self.initial)),
    'directional_centroid_magnitude':float(abs(m.mean())),
    'memory_centroid_magnitude':float(abs(self.anchor.mean())),
    'memory_active_mismatch':float(np.mean(1-np.real(np.conj(m)*self.anchor))),
    'updates':len(self.events),'update_attempts':self.attempts,'edge_updates':len(self.edge_events)}
 def run(self,schedule='colored',max_sweeps=60,edge_adversary=False,dispersion=True):
  initial=self.observe(0);trace=[initial];rng=np.random.default_rng(self.seed+6001)
  status='max_sweeps';quiet=0
  for sweep in range(1,max_sweeps+1):
   changed=0
   if schedule=='simultaneous':changed=self.visit(np.arange(self.n),sweep,dispersion)
   elif schedule=='colored':
    for c in range(self.colors.max()+1):changed+=self.visit(np.flatnonzero(self.colors==c),sweep,dispersion)
   else:
    order=np.arange(self.n) if schedule=='sequential' else rng.permutation(self.n)
    for v in order:changed+=self.visit([v],sweep,dispersion)
   if edge_adversary:changed+=self.edge_repair(sweep)
   trace.append(self.observe(sweep));quiet=quiet+1 if changed==0 else 0
   if quiet>=2:status='stable_under_declared_policy';break
  self.history.extend(trace)
  return {'initial':initial,'final':trace[-1],'trace':trace,'status':status,
     'parameters':{'seed':self.seed,'ports':self.ports,'gamma':self.gamma,'schedule':schedule,
                   'boundary_kind':self.boundary_kind,'edge_adversary':edge_adversary,'dispersion':dispersion,'max_sweeps':max_sweeps},
     'mode_count':self.M,
     'initial_mode_indices':self.initial.tolist(),'final_mode_indices':self.current.tolist(),
     'final_anchors':np.c_[self.anchor.real,self.anchor.imag].tolist(),
     'events':self.events.copy(),'edge_events':self.edge_events.copy()}
 def prune(self,max_mismatch,sweep=0):
  before=self.allowed.copy()
  self.allowed &= (1-np.real(np.conj(self.banks)*self.boundary[:,None]))<=max_mismatch+1e-12
  assert np.all(self.allowed<=before)
  self.pruning.append({'sweep':sweep,'threshold':max_mismatch,'remaining':int(self.allowed.sum())})
  # If current mode was eliminated, selecting from survivors is explicit local
  # admissibility resolution, not a hidden restoration of the old mode.
  for v in range(self.n):
   if not self.allowed[v,self.current[v]]:
    scores,_,_=self.batch(np.array([v]));available=np.flatnonzero(self.allowed[v])
    if not len(available):return False
    vals=scores[0,available];best=available[np.flatnonzero(abs(vals-vals.min())<1e-12)]
    if len(best)!=1:
     self.pruning[-1]['unresolved_tie_vertex']=int(v)
     return False
    old=self.modes()[v];self.current[v]=best[0];self.anchor[v]=old
  return True
