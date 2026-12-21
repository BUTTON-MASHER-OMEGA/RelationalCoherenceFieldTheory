"""Autonomous stress control, adding one half step to each nontrivial wedge."""
from audit import setup,op,angles,ROOT,unit,replace
from escape import holonomy
import math,json
import numpy as np

def simulate(n):
    s,meta,modes,_=setup('I',101)
    s.commit_update_atomic(mode_updates=modes)
    s=s.attach_external_contacts(meta['contact_specs'])
    rng=np.random.default_rng(61000+n)
    vs,es=s.internal_vertices,s.internal_edge_ids
    hist=[]
    for sw in range(12):
        for i in rng.permutation(11).tolist():
            if i<5:
                bank=op.generate_mode_proposals_for_vertex(s,vs[i],mode_bank='M_fine')
            else:
                c=es[i-5]
                bank=list(op.generate_transport_proposals_for_edge(s,c,include_noops_for_census=True))
                p=bank[-1]
                assert p.family=='WEDGE_SYNC'
                e=s.edge(c)
                target=p.transport_updates[c].u_to_v
                assert np.dot(e.u_to_v,target)>0
                q=unit(e.u_to_v+target)
                bank.append(replace(p,label='half_'+p.label,family='HALF_SYNC',raw_candidate_quat=q,
                    transport_updates={c:e.with_directed_transport(e.v,q,None)}))
                perm=np.random.default_rng(800000+n*1000+sw*31+i).permutation(3)
                bank=[bank[j] for j in perm]
            for p in bank:
                if op.evaluate_lco_proposal(s,p).r2_accepted:
                    op.commit_proposal_with_ema(s,p,memory_eta=0.)
                    hist.append([sw+1,p.label])
                    break
    def angle(loop):
        h=holonomy(s,loop)
        return math.degrees(math.atan2(np.linalg.norm(h[1:]),h[0]))
    return dict(schedule=n,final_loop_deg=[angle(es[:3]),angle(es[3:])],events=hist)

if __name__=='__main__':
    data=[simulate(n) for n in range(101,113)]
    (ROOT/'half_bank.json').write_text(json.dumps(data,indent=1))
    for r in data: print(r['schedule'],r['final_loop_deg'],r['events'][0])
