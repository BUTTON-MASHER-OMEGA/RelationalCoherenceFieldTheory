"""Counterfactual witness. Add only the halfway move. No group feedback."""
import math,json,itertools
import numpy as np
from audit import setup,op,unit,replace,angles,ROOT,q_mul
from lco_p4a_core.quat_algebra import q_inv

def holonomy(s,loop):
    a,b,c=[s.edge(e).u_to_v for e in loop]
    return q_mul(c,q_mul(b,a))

def evaluate(s,c,f):
    p,= [p for p in op.generate_transport_proposals_for_edge(s,c) if p.family=='WEDGE_SYNC']
    if f!=1:
        e=s.edge(c)
        target=p.transport_updates[c].u_to_v
        assert np.dot(e.u_to_v,target)>0
        q=unit(e.u_to_v+target)
        p=replace(p,label='half_'+p.label,family='HALF_SYNC',raw_candidate_quat=q,
                  transport_updates={c:e.with_directed_transport(e.v,q,None)})
    return p,op.evaluate_lco_proposal(s,p)

def path(order):
    s,meta,modes,_=setup('I',101)
    s.commit_update_atomic(mode_updates=modes)
    s=s.attach_external_contacts(meta['contact_specs'])
    loops=[s.internal_edge_ids[:3],s.internal_edge_ids[3:]]
    log=[]
    for loop,perm in zip(loops,order):
        for idx,f in zip(perm,(.5,.5,1)):
            c=loop[idx]
            p,ev=evaluate(s,c,f)
            assert ev.r2_accepted and max(ev.endpoint_score_deltas.values())< -1e-10
            op.commit_proposal_with_ema(s,p,memory_eta=0.)
            h=holonomy(s,loop)
            log.append(dict(edge=c,f=f,delta=ev.endpoint_score_deltas,
                strain_deg=angles(s).tolist(),loop_deg=math.degrees(math.atan2(np.linalg.norm(h[1:]),h[0]))))
    for loop in loops:
        assert np.linalg.norm(holonomy(s,loop)-[1,0,0,0])<1e-12
    return log

if __name__=='__main__':
    perms=list(itertools.permutations(range(3)))
    logs=[path(pair) for pair in itertools.product(perms,repeat=2)]
    print(len(logs),'valid orders')
    (ROOT/'escape.json').write_text(json.dumps(logs[0],indent=2))
    for x in logs[0]:
        print(x['edge'],x['f'],round(x['loop_deg'],5),np.round(x['strain_deg'],3),x['delta'])
