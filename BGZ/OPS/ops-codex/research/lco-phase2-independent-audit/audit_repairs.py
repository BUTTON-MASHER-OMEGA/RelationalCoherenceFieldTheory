"""Adversarial mathematical/validation audit of the repaired certifier and state API."""
import itertools,math,sys
import numpy as np
from core import SUBJECT,OUT,dump
sys.dont_write_bytecode=True;sys.path.insert(0,str(SUBJECT))
from lco_p2_core import state as module
from lco_p2_core.state import RelationalState,RelationalConstraint,MemoryRecord
from lco_p2_core.evaluator import ProposedEvent,ProposedEventEvaluator
from lco_p2_core.profiles import AcceptanceProfile,AtomicEventCommitter

def orth(rng,d):return np.linalg.qr(rng.normal(size=(d,d)))[0]
def capture(a,b):
    frames={};target=module.check_representational_equivalence.__code__
    def trace(frame,event,arg):
        if frame.f_code is target and event=='return':frames.update(frame.f_locals.get('witness_frames',{}))
    sys.setprofile(trace)
    try:r=module.check_representational_equivalence(a,b)
    finally:sys.setprofile(None)
    err=None
    if r['equivalent']:
        vals=[]
        for v in a.vertices:
            q=frames[v];vals.extend([np.max(np.abs(q.T@q-np.eye(a.mode_dim))),np.max(np.abs(q@a.mode(v)-b.mode(v)))])
            if a.has_memory(v):vals.append(np.max(np.abs(q@a.memory_record(v).anchor-b.memory_record(v).anchor)))
        for e in a.constraint_ids:
            c=a.constraint(e);vals.append(np.max(np.abs(frames[c.v]@c.u_to_v@frames[c.u].T-b.constraint(e).u_to_v)))
        err=float(max(vals))
    return {'verdict':r,'independent_reconstruction_error':err,'captured_frames':frames if r['equivalent'] else {},
            'API_returns_frames':'witness_frames' in r,'witness_capture':'read-only Python return-event instrumentation; no source edits'}

def main():
    rng=np.random.default_rng(20261201);cases=[]
    for d in (2,3,4,6,8):
        for topology in ('tree','two_loops','disconnected'):
            names=list(range(5));e0=np.eye(d)[0]
            edges=[(0,1),(1,2),(2,3),(3,4)] if topology!='disconnected' else [(0,1),(2,3)]
            if topology=='two_loops':edges +=[(0,2),(1,3)]
            cs=[]
            for i,(u,v) in enumerate(edges):
                U=np.eye(d)
                if i>=4:U[1:,1:]=orth(rng,d-1)
                cs.append(RelationalConstraint(i,u,v,d,u_to_v=U))
            a=RelationalState(d,{v:e0 for v in names},cs,memory={v:MemoryRecord(e0,.3) for v in names})
            Q={v:orth(rng,d) for v in names};b=a.apply_local_frame_transformation(Q)
            r=capture(a,b);cases.append({'dimension':d,'topology':topology,'known_equivalent':True,**r})
    # Genuine joint triple-word obstruction: every length-one and length-two trace matches.
    even=[x for x in itertools.product((-1.,1.),repeat=3) if np.prod(x)>0]
    odd=[x for x in itertools.product((-1.,1.),repeat=3) if np.prod(x)<0]
    families=[];states=[]
    for patterns in (even,odd):
        hs=[np.diag([1.]+[p[j] for p in patterns]) for j in range(3)];families.append(hs)
        states.append(RelationalState(5,{'u':np.eye(5)[0],'v':np.eye(5)[0]},[RelationalConstraint(i,'u','v',5,u_to_v=U) for i,U in enumerate([np.eye(5)]+hs)]))
    controls={'length_one_differences':[float(np.trace(a)-np.trace(b)) for a,b in zip(*families)],
              'length_two_max_difference':max(abs(float(np.trace(families[0][i]@families[0][j])-np.trace(families[1][i]@families[1][j]))) for i in range(3) for j in range(3)),
              'triple_traces':[float(np.trace(h[0]@h[1]@h[2])) for h in families], 'verdict':module.check_representational_equivalence(*states)}
    # Numerical conditioning, with an exact known frame witness.
    numerical=[]
    for eps in (1.01e-8,2e-8,1e-7,1e-6,1e-4):
        for k in range(8):
            a=RelationalState(2,{0:np.array([1.,0.]),1:np.array([math.cos(eps),math.sin(eps)])},[RelationalConstraint('e',0,1,2)])
            Q={v:orth(rng,2) for v in a.vertices};b=a.apply_local_frame_transformation(Q)
            r=capture(a,b);numerical.append({'eps':eps,'trial':k,'known_frames':Q,**r})
    # Polar factor of an invertible simultaneous intertwiner, independently constructed.
    t=.7;A=np.array([[math.cos(t),-math.sin(t),0],[math.sin(t),math.cos(t),0],[0,0,1.]])
    Q=orth(rng,3);S=np.diag([2.,2.,.4]);X=Q@S;B=Q@A@Q.T;u,sv,vt=np.linalg.svd(X);polar=u@vt
    polarcheck={'intertwiner_error':float(np.max(np.abs(X@A-B@X))),'polar_intertwiner_error':float(np.max(np.abs(polar@A-B@polar))),
                'orthogonality_error':float(np.max(np.abs(polar.T@polar-np.eye(3))))}
    # Explicit unknown propagation control via injected undecided complement result.
    a=RelationalState(3,{0:np.eye(3)[0],1:np.eye(3)[0]},[RelationalConstraint(i,0,1,3) for i in range(2)])
    original=module._find_orthogonal_intertwiner_on_complement
    module._find_orthogonal_intertwiner_on_complement=lambda *args,**kwargs:('unsupported_ambiguous_complement',None,0.)
    try:unknown=module.check_representational_equivalence(a,a)
    finally:module._find_orthogonal_intertwiner_on_complement=original
    probes=[];ev=ProposedEventEvaluator()
    base=RelationalState(2,{'a':np.array([1.,0.]),'b':np.array([0.,1.])},[RelationalConstraint('e','a','b',2)])
    proposals=[('bad_gamma',ProposedEvent('MEMORY',memory_updates={'a':MemoryRecord(np.array([1.,0.]),2,strict_upstream_bounds=False)})),
               ('bad_dimension',ProposedEvent('MEMORY',memory_updates={'a':MemoryRecord(np.array([1.,0.,0.]),.5)})),
               ('unknown_initiator',ProposedEvent('SINGLE_MODE',initiating_vertices=('absent',),mode_updates={'a':np.array([0.,1.])})),
               ('partial_invalid',ProposedEvent('MODES',mode_updates={'a':np.array([0.,1.]),'b':np.zeros(2)})),
               ('constraint_ID_mismatch',ProposedEvent('TRANSPORT',transport_updates={'e':RelationalConstraint('wrong_ID','a','b',2,sign_bit=1)}))]
    for name,p in proposals:
        st=base.clone();h=st.canonical_sha256();record={'name':name}
        try:
            r=ev.evaluate(st,p);record['admissible']=r.admissible;record['evaluation_nonmutating']=h==st.canonical_sha256()
        except Exception as ex:record['evaluator_exception']=repr(ex)
        try:
            st.commit_proposal_atomic(p);record['commit']='completed';record['constraint_ids_after']=st.constraint_ids
            try:record['incident_constraints_accessible']=all(st.constraint(e) is not None for v in st.vertices for e in st.incident_constraint_ids(v))
            except Exception as ex:record['post_commit_access_exception']=repr(ex)
        except Exception as ex:record['commit_exception']=repr(ex)
        record['unchanged_after_commit_attempt']=h==st.canonical_sha256();probes.append(record)
    reject=base.clone();reject=reject.with_updates(memory_updates={v:MemoryRecord(reject.mode(v),.5) for v in reject.vertices});h=reject.canonical_sha256()
    p=ProposedEvent('MODE',mode_updates={'a':np.array([-1.,0.])})
    r,d,did=AtomicEventCommitter(ev,AcceptanceProfile('P1_initiating_B1'),adaptive_anchor_eta=.25).evaluate_and_maybe_commit(reject,p)
    dump('repair_audit.json',{'known_equivalence_controls':cases,'triple_word_control':controls,'near_rank_deficient_controls':numerical,'polar_check':polarcheck,
        'injected_uncertified_control':unknown,'validation_probes':probes,'rejection_control':{'accepted':d.accepted,'committed':did,'unchanged':h==reject.canonical_sha256()}})
    print('Known equivalent controls:',len(cases),'near-rank false certified inequivalences:',sum(not x['verdict']['equivalent'] and x['verdict']['certified'] for x in numerical),flush=True)

if __name__=='__main__':main()
