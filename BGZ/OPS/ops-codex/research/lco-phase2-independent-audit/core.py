"""Independent fixed-graph LCO reference, proposals and counterfactual runner.
No Carbon scoring, acceptance, scheduling or mutator imports.
"""
from __future__ import annotations
from dataclasses import dataclass
from collections import deque
from pathlib import Path
import copy,gzip,json,math
import numpy as np

HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[3]
SUBJECT=ROOT/'projects/ops-antigravity/research/lco_phase2_causal_propagation'
OUT=HERE/'results';OUT.mkdir(exist_ok=True)
TOL=1e-10
PROFILES=('P1_initiating_B1','P2_complete_B1','P3_total_relational','P4_P1_and_B_positive','P5_initiating_mean','P6_initiating_pure')
def encode(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,set):return sorted(x,key=str)
    if isinstance(x,Path):return str(x)
    raise TypeError(type(x).__name__)
def dump(name,x): (OUT/name).write_text(json.dumps(x,indent=2,default=encode),encoding='utf-8')
def unit(x):
    n=np.linalg.norm(x)
    if n<=1e-12:raise ValueError('zero mode')
    return np.asarray(x,float)/n
def angle(t,d=2):
    a=np.zeros(d);a[:2]=[math.cos(t),math.sin(t)];return a

@dataclass
class State:
    names:list
    cids:list
    ends:np.ndarray
    m:np.ndarray
    U:np.ndarray
    H:np.ndarray
    gamma:np.ndarray
    def __post_init__(self):
        self.vi={v:i for i,v in enumerate(self.names)};self.ei={v:i for i,v in enumerate(self.cids)}
        self.inc=np.zeros((len(self.names),len(self.cids)))
        for e,(u,v) in enumerate(self.ends):self.inc[u,e]=self.inc[v,e]=1
        self.degree=self.inc.sum(axis=1)
    def clone(self):
        z=copy.copy(self);z.m=self.m.copy();z.U=self.U.copy();z.H=self.H.copy();z.gamma=self.gamma.copy();return z
    @classmethod
    def from_source(cls,s):
        names=list(s.vertices);vi={v:i for i,v in enumerate(names)};cids=list(s.constraint_ids);d=s.mode_dim
        ends=np.array([(vi[s.constraint(e).u],vi[s.constraint(e).v]) for e in cids],int).reshape(-1,2)
        return cls(names,cids,ends,np.stack([s.mode(v) for v in names]),np.array([s.constraint(e).u_to_v for e in cids]).reshape(-1,d,d),
                   np.array([s.memory_record(v).anchor if s.has_memory(v) else np.eye(d)[0] for v in names]),
                   np.array([s.memory_record(v).gamma if s.has_memory(v) else 0. for v in names]))
    def key(self,phase=0):return (self.m.tobytes(),self.U.tobytes(),self.H.tobytes(),self.gamma.tobytes(),phase)
    def snapshot(self):return {'names':self.names,'cids':self.cids,'ends':self.ends,'modes':self.m,'transports':self.U,'anchors':self.H,'gamma':self.gamma}
    def ell(self):
        u,v=self.ends.T
        return np.clip(1-np.einsum('ei,eij,ej->e',self.m[v],self.U,self.m[u]),0,2)
    def transport(self,e,v):
        u,w=self.ends[e]
        return self.U[e]@self.m[u] if v==w else self.U[e].T@self.m[w]
    def fields(self,ignore=False):
        ell=self.ell();mem=(np.zeros(len(self.names)) if ignore else self.gamma*(1-np.einsum('ij,ij->i',self.H,self.m)))
        sums=self.inc@ell;sq=self.inc@(ell*ell);n=self.degree+1;mean=(sums+mem)/n;C=mean+(sq+mem*mem)/n-mean*mean
        puremean=np.divide(sums,self.degree,out=np.zeros_like(sums),where=self.degree>0)
        pure=puremean+np.divide(sq,self.degree,out=np.zeros_like(sums),where=self.degree>0)-puremean*puremean
        return ell,mem,sums,C,mean,pure

def event_from_source(s,p):
    mu={s.vi[v]:unit(x) for v,x in p.mode_updates.items()};tu={}
    for e,x in p.transport_updates.items():
        if hasattr(x,'u_to_v'):x=x.u_to_v
        tu[s.ei[e]]=((-1)**int(x)*np.eye(s.m.shape[1]) if isinstance(x,(int,np.integer)) else np.asarray(x))
    hu={}
    for v,rec in p.memory_updates.items():hu[s.vi[v]]=None if rec is None else (rec.anchor,rec.gamma)
    iv=set(s.vi[v] for v in p.initiating_vertices)
    for e in p.initiating_constraints:iv.update(s.ends[s.ei[e]])
    return {'mu':mu,'tu':tu,'hu':hu,'init':sorted(iv) if p.initiating_vertices or p.initiating_constraints else None,'label':p.label}

def evaluate(s,p,ignore=False):
    z=s.clone();mu=p.get('mu',{});tu=p.get('tu',{});hu=p.get('hu',{})
    for v,x in mu.items():z.m[v]=unit(x)
    for e,U in tu.items():z.U[e]=U
    for v,r in hu.items():
        if r is None:z.gamma[v]=0
        else:z.H[v]=r[0];z.gamma[v]=r[1]
    affected=set(tu)
    for v in mu:affected.update(np.flatnonzero(s.inc[v]))
    av=set(mu)|set(hu)
    for e in affected:av.update(s.ends[e])
    iv=p.get('init')
    if iv is None:
        iv=set(mu)|set(hu)
        for e in tu:iv.update(s.ends[e])
    iv=sorted(iv);av=sorted(av);ae=sorted(affected)
    bef=s.fields(ignore);aft=z.fields(ignore);de=aft[0]-bef[0];dm=aft[1]-bef[1]
    B=float(np.maximum(-de[ae],0).sum());R=float(np.maximum(de[ae],0).sum())
    dC=aft[3]-bef[3];dM=aft[4]-bef[4];dP=aft[5]-bef[5]
    scores=np.array([dC[iv].sum(),dC[av].sum(),R-B,dC[iv].sum(),dM[iv].sum(),dP[iv].sum()]);accept=scores<-TOL;accept[3]&=B>TOL
    readedges=set(np.flatnonzero(s.inc[sorted(set(iv)|set(av))].sum(axis=0))) if av or iv else set()
    readvertices=set(av)|set(iv)
    for e in readedges:readvertices.update(s.ends[e])
    return {'post':z,'B':B,'R':R,'delta_L':R-B,'memory_delta':float(dm[av].sum()),'scores':scores,'accept':accept,
            'de':de,'before':bef,'after':aft,'init':iv,'written_vertices':sorted(mu),'written_edges':sorted(tu),'affected_edges':ae,'affected_vertices':av,
            'score_read_edges':sorted(readedges),'score_read_vertices':sorted(readvertices)}

def compact(r):return {k:v for k,v in r.items() if k not in ('post','before','after')}

def proposal(s,op):
    kind=op['kind'];v=op.get('v');e=op.get('e');a=op.get('alpha',1.)
    if kind=='concrete':return {'mu':{v:np.array(op['vector'])},'label':op['id']}
    if kind=='flip':return {'tu':{e:-s.U[e]},'init':list(s.ends[e]),'label':op['id']}
    if kind in ('neighbor','joint'):
        raw=(1-a)*s.m[v]+a*s.transport(e,v)
    elif kind=='resultant':
        rr=sum((s.transport(i,v) for i in np.flatnonzero(s.inc[v])),np.zeros(s.m.shape[1]))+s.gamma[v]*s.H[v]
        if np.linalg.norm(rr)<=1e-12:return None
        raw=(1-a)*s.m[v]+a*unit(rr)
    elif kind=='anchor':raw=(1-a)*s.m[v]+a*s.H[v]
    else:raise ValueError(kind)
    if np.linalg.norm(raw)<=1e-12:return None
    p={'mu':{v:unit(raw)},'label':op['id']}
    if kind=='joint':p['tu']={e:-s.U[e]};p['init']=list(s.ends[e])
    return p

def op_from_source(s,o):
    return {'id':o.op_id,'kind':{'NEIGHBOR_MIX':'neighbor','RESULTANT_MIX':'resultant','TRANSPORT_FLIP':'flip','CONCRETE_MODE':'concrete'}[o.kind],
            'v':None if o.target_vertex is None else s.vi[o.target_vertex],'e':None if o.target_constraint is None else s.ei[o.target_constraint],
            'alpha':o.alpha,'vector':o.concrete_vector}

def commit(r,eta=0.):
    z=r['post']
    if eta:
        # Score against old memory, then update after acceptance, exactly as declared.
        for v in r['written_vertices']:
            if z.gamma[v]:
                h=(1-eta)*z.H[v]+eta*z.m[v];z.H[v]=unit(h) if np.linalg.norm(h)>1e-12 else z.m[v]
    return z

def shells(s,seededges,seedvertices):
    dist={v:0 for v in seedvertices}
    for e in seededges:
        for v in s.ends[e]:dist[int(v)]=0
    q=deque(dist)
    while q:
        v=q.popleft()
        for e in np.flatnonzero(s.inc[v]):
            for w in s.ends[e]:
                if int(w) not in dist:dist[int(w)]=dist[v]+1;q.append(int(w))
    ed=np.array([0 if e in seededges else 1+min(dist.get(int(u),-1),dist.get(int(v),-1)) if int(u) in dist else -1 for e,(u,v) in enumerate(s.ends)])
    return dist,ed

def run_pair(s,seed,ops,profile=0,periods=1,eta=0.,fixed_vectors=False,force_seed_skip=False,block_ids=(),trace=None,tag='',reference_vectors=None):
    sr=evaluate(s,seed);seedacc=bool(sr['accept'][profile]);c=commit(sr,eta) if seedacc and not force_seed_skip else s.clone();b=s.clone()
    seededges=set(sr['affected_edges']);dist,ed=shells(s,seededges,sr['written_vertices']);B=sr['B'] if seedacc and not force_seed_skip else 0.;R=sr['R'] if seedacc and not force_seed_skip else 0.
    seen=set(seeded for seeded in seededges);generated=set();enabled=[];records=[];fired=set();maxenabled=0;prefix=0;accs=0
    baseline=s.ell();excess=np.maximum(c.ell()-baseline,0);resolved_prior_excess=0.
    seenkeys={};classification='budget_end';last_period=0
    for period in range(periods):
        key=(c.key(0),b.key(0))
        if key in seenkeys:classification='stationary_repeat' if not last_period else 'exact_state_repeat';break
        seenkeys[key]=period;last_period=0
        for j,op in enumerate(ops):
            if fixed_vectors and reference_vectors is not None and op['id'] in reference_vectors:
                pc={'mu':{op['v']:np.array(reference_vectors[op['id']])},'label':op['id']};ps=pc
            else:pc=proposal(c,op);ps=proposal(b,op)
            rc=evaluate(c,pc) if pc is not None else None;rs=evaluate(b,ps) if ps is not None else None
            ac=rc is not None and bool(rc['accept'][profile]);ab=rs is not None and bool(rs['accept'][profile]);concreteS=evaluate(b,pc) if pc is not None else None
            did=ac and op['id'] not in block_ids
            dc=rc['de'] if rc else np.zeros(len(s.cids));outside=[int(i) for i in np.flatnonzero(dc>TOL) if i not in seededges]
            new=[i for i in outside if i not in seen]
            newly_affected=[i for i in rc['affected_edges'] if i not in seen] if rc is not None else []
            isenabled=did and not ab and bool(outside)
            resolved_this=0.
            if did:
                resolved_this=float(np.minimum(excess,np.maximum(-rc['de'],0)).sum());resolved_prior_excess+=resolved_this
                c=commit(rc,eta);B+=rc['B'];R+=rc['R'];accs+=1;last_period+=1;seen.update(rc['affected_edges']);generated.update(outside);fired.add(op['id'])
                excess=np.maximum(c.ell()-baseline,0)
                if isenabled:
                    enabled.append(op['id']);maxenabled=max(maxenabled,max((int(ed[i]) for i in outside),default=0))
            if ab:b=commit(rs,eta)
            rec={'tag':tag,'period':period,'slot':j,'op':op,'accepted_C':ac,'committed_C':did,'accepted_S':ab,'enabled_outside_generation':isenabled,
                 'concrete_writes_C':pc,'concrete_writes_S':ps,
                 'C':compact(rc) if rc else None,'S':compact(rs) if rs else None,'concrete_C_on_S_scores':concreteS['scores'] if concreteS else None,
                 'concrete_C_on_S_accepted':bool(concreteS['accept'][profile]) if concreteS else False,
                 'outside_increased_edges':outside if did else [],'newly_increased_unaffected_edges':new if did else [],
                 'newly_affected_edges':newly_affected if did else [],
                 'resolved_prior_excess_above_initial':resolved_this,'cumulative_resolved_prior_excess':resolved_prior_excess,
                 'standing_excess_above_initial':float(excess.sum()),
                 'L_C':float(c.ell().sum()),'L_S':float(b.ell().sum()),'memory_C':float(c.fields()[1].sum()),'cumulative_B_C':B,'cumulative_R_C':R,
                 'shell_L_C':{str(k):float(c.ell()[ed==k].sum()) for k in set(ed)},'topology_unchanged':True}
            if trace is not None:trace.write(json.dumps(rec,default=encode)+'\n')
            records.append(rec)
    amplifying_stages={x['op']['id'] for x in records if x['enabled_outside_generation'] and x['C']['delta_L']>TOL and x['newly_increased_unaffected_edges'] and not x['concrete_C_on_S_accepted']}
    for k in range(1,5):
        if f'stage_{k}' in fired:prefix=k
        else:break
    amp_prefix=0
    for k in range(1,5):
        if f'stage_{k}' in amplifying_stages:amp_prefix=k
        else:break
    return {'seed_accepted':seedacc,'seed_scores':sr['scores'],'seed_B':sr['B'],'seed_R':sr['R'],'initial_L':float(s.ell().sum()),
            'final_L_C':float(c.ell().sum()),'final_L_S':float(b.ell().sum()),'B':B,'R':R,'net_delta':float(c.ell().sum()-s.ell().sum()),
            'enabled_event_count':len(enabled),'enabled_ops':enabled,'maximum_enabled_edge_shell':maxenabled,'domino_prefix':prefix,
            'amplifying_domino_prefix':amp_prefix,'amplifying_original_stage_count':sum(f'stage_{k}' in amplifying_stages for k in range(1,5)),
            'net_amplifying_enabled_events':sum(x['enabled_outside_generation'] and x['C']['delta_L']>TOL for x in records),
            'concrete_write_enabled_events':sum(x['enabled_outside_generation'] and not x['concrete_C_on_S_accepted'] for x in records),
            'new_outside_edges':len(generated),'newly_affected_edge_count':len(seen-seededges),'seed_affected_edges':sorted(seededges),
            'resolved_prior_excess_above_initial':resolved_prior_excess,'standing_excess_above_initial':float(excess.sum()),
            'accepted_post_seed':accs,'termination':classification,'final_C':c,'final_S':b,'records':records}

def strip_run(r):return {k:v for k,v in r.items() if k not in ('final_C','final_S','records')}
