"""Run from this directory with python -B audit.py. No writes to the source package."""
import sys, math, csv, json, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import numpy as np

ROOT = Path(__file__).resolve().parent
SRC = ROOT.parents[2] / 'ops-antigravity/research/lco_phase4a_transport_groups'
sys.path.insert(0, str(SRC))
from lco_p4a_core.holonomy_diagnostics import build_carrier_state
from lco_p4a_core import lco_operators as op
from lco_p4a_core.quat_algebra import q_mul

groups = dict(C5='G1_cyclic_C5',T='G3_binary_tetrahedral_2T',O='G4_binary_octahedral_2O',
              I='G5_binary_icosahedral_2I',generic='G6_generic_quaternionic')
trio = ('I','C10','skew')

def unit(a):
    return a/np.linalg.norm(a)

def rotor(axis,angle):
    return np.r_[math.cos(angle),math.sin(angle)*unit(axis)]

def setup(g,seed):
    s,meta=build_carrier_state('Butterfly_5V',groups.get(g,groups['I']),seed)
    if g in ('C10','skew'):
        e=s.edge('e_DE')
        w,x,y,z=e.u_to_v
        b=np.array([w,0,y,-z] if g=='C10' else [w,z,y,0])
        s.commit_update_atomic(transport_updates={e.cid:e.with_directed_transport(e.v,b,None)})
    target=[]
    modes={}
    for a,b in ('AB','DE'):
        h=s.edge('e_'+a+b).u_to_v
        t=math.acos(h[0])/3
        target.extend([math.degrees(t)]*3)
        for v,r in [(a,-t),(b,t)]:
            modes[v]=q_mul(rotor(h[1:],r),s.mode('C'))
    return s,meta,modes,np.array(target)

def mode(s,v):
    for p in op.generate_mode_proposals_for_vertex(s,v,mode_bank='M_fine'):
        if op.evaluate_lco_proposal(s,p).r2_accepted:
            op.commit_proposal_with_ema(s,p,memory_eta=0.)
            return 1
    return 0

def angles(s):
    return np.degrees(np.arccos(np.clip([1-s.edge_mismatch(c) for c in s.internal_edge_ids],-1,1)))

def run(job):
    kind,g,seed,sched,peak,kick,pre=job
    s,meta,modes,target=setup(g,seed)
    vs=s.internal_vertices
    es=s.internal_edge_ids
    if not kind.startswith('random'):
        s.commit_update_atomic(mode_updates=modes)
        assert max(abs(angles(s)-target))<1e-9
    rng=np.random.default_rng(51000+sched)
    npremode=sum(mode(s,vs[i]) for _ in range(pre) for i in rng.permutation(5))
    s=s.attach_external_contacts(meta['contact_specs'])
    base={v:s.mode(v).copy() for v in s.external_vertices}
    if kick:
        rng=np.random.default_rng(97000+sched)
        s.commit_update_atomic(mode_updates={v:q_mul(rotor(rng.normal(size=3),math.radians(kick)),s.mode(v)) for v in vs})
    start=angles(s)
    vulnerable=sum(op.evaluate_lco_proposal(s,p).r2_accepted for c in es
                   for p in op.generate_transport_proposals_for_edge(s,c) if p.family=='WEDGE_SYNC')
    rng=np.random.default_rng(61000+sched)
    log=[]
    accepted=offered=0
    for sw,theta in enumerate(op.REVERSIBLE_DRIVE_SCHEDULE_DEG):
        s.commit_update_atomic(mode_updates=op.compute_covariant_boundary_drive_modes(s,base,theta*peak/80))
        for j,i in enumerate(rng.permutation(11).tolist()):
            if i<5:
                accepted+=mode(s,vs[i])
                continue
            c=es[i-5]
            bank=op.generate_transport_proposals_for_edge(s,c,include_noops_for_census=True)
            for k in np.random.default_rng(800000+sched*1000+sw*31+i).permutation(len(bank)):
                p=bank[k]
                ev=op.evaluate_lco_proposal(s,p)
                if ev.is_noop: continue
                offered+=int(p.family=='WEDGE_SYNC')
                if ev.r2_accepted:
                    log.append([sw+1,sw*11+j+1,p.label,ev.endpoint_score_deltas])
                    op.commit_proposal_with_ema(s,p,memory_eta=0.)
                    break
    end=angles(s)
    return dict(kind=kind,g=g,seed=seed,sched=sched,peak=peak,kick=kick,pre=pre,
        premodes=npremode,vulnerable=vulnerable,modes=accepted,wedges_offered=offered,
        edits=len(log),signs=sum('sign_flip' in e[2] for e in log),
        start_error=max(abs(start-target)),end_error=max(abs(end-target)),
        start=json.dumps(start.tolist()),end=json.dumps(end.tolist()),events=json.dumps(log))

def jobs():
    for n in range(101,113):
        for g in (*groups,'C10','skew'):
            for a in (range(0,81,10) if g in trio else (0,40,80)):
                yield ('drive',g,101,n,a,0,0)
        for g in trio:
            for k in (.1,1,3,6,12,18):
                yield ('kick',g,101,n,0,k,0)
        for m in range(101,105):
            for pre in (0,24):
                yield ('random','I',n,m,0,0,pre)
    for a in (0,80):
        yield ('replay','I',101,101,a,0,24)
        yield ('random_replay','I',101,101,a,0,24)

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=8) as pool:
        rows=list(pool.map(run,jobs(),chunksize=3))
    with (ROOT/'runs.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows))

