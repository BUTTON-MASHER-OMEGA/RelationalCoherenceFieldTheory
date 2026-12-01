"""Small independently scored witnesses, gauge counterexample, and cycle replay."""
from __future__ import annotations
import gzip,json,math
from pathlib import Path
import numpy as np
from audit_subject import SUBJECT,OUT,write,independent
from lco_foundations.state import RelationalState,RelationalConstraint,MemoryRecord,check_representational_equivalence
from lco_foundations.proposal_evaluator import ProposedEvent,ProposedEventEvaluator
from refinement_experiments import GRAPHS,PROFILES,BANK,TOL

def evaluate(st,p):
    values,_,_,d=independent(st,p)
    source=ProposedEventEvaluator().evaluate(st,p)
    assert max(abs(getattr(source,k)-v) for k,v in values.items())<1e-10
    delta=[values['initiating_phase_b1_score_delta'],values['affected_phase_b1_score_delta'],values['net_resolved_mismatch_delta_L'],
           values['initiating_phase_b1_score_delta'],sum(source.neighborhoods_after[v].combined_mean_mismatch-source.neighborhoods_before[v].combined_mean_mismatch for v in source.initiating_vertices),
           values['initiating_pure_rel_score_delta']]
    accepts=[x<-TOL for x in delta];accepts[3]=accepts[3] and values['resolved_benefit_B']>TOL
    return {**values,'constraint_deltas':d,'scores':dict(zip(PROFILES,delta)),'accepted':dict(zip(PROFILES,accepts))}

def make(modes,edges,memory=None):
    dim=len(next(iter(modes.values())))
    return RelationalState(dim,modes,[RelationalConstraint(str(i),u,v,dim,sign_bit=b) for i,(u,v,b) in enumerate(edges)],memory=memory)

def memory_path():
    e=np.array([1.,0.]);H=np.array([0.,1.]);target=np.array([math.sqrt(3)/2,.5])
    st=make({'a':e,'b':e},[('a','b',0)],{v:MemoryRecord(H,.5) for v in ('a','b')})
    rows=[]
    for memory,eta in [('fixed',0.),('EMA025',.25)]:
        for profile in PROFILES:
            s=st.clone();cumB=0.;cumR=0.;history=[]
            for v in ('a','b'):
                p=ProposedEvent('SINGLE_MODE',mode_updates={v:target});r=evaluate(s,p);acc=r['accepted'][profile]
                history.append({'vertex':v,'evaluation':r,'accepted':acc})
                if acc:
                    s=s.with_updates(mode_updates=p.mode_updates);cumB+=r['resolved_benefit_B'];cumR+=r['resolved_resistance_R']
                    if eta:
                        old=s.memory_record(v);h=(1-eta)*old.anchor+eta*s.mode(v)
                        s=s.with_updates(memory_updates={v:MemoryRecord(h,.5,provenance='adaptive_ema')})
            relational=1-float(s.mode('a')@s.mode('b'));mem=sum(.5*(1-float(s.memory_record(v).anchor@s.mode(v))) for v in s.vertices)
            rows.append({'profile':profile,'memory':memory,'history':history,'endpoint_relational_total':relational,'endpoint_memory_total':mem,'cumulative_B':cumB,'cumulative_R':cumR,
                         'initial_relational_total':0.,'initial_memory_total':1.})
    write('memory_useful_path.json',rows)

def w3_continuation():
    e0=np.array([1.,0.,0.,0.]);e2=np.array([0.,0.,1.,0.]);mu=e0;mv=np.array([.1,math.sqrt(.99),0.,0.])
    badu=-.85*mu+math.sqrt(1-.85**2)*e2;badv=-.85*mv+math.sqrt(1-.85**2)*e2
    modes={'u':mu,'v':mv};edges=[('u','v',0)]
    for i in range(11):
        modes['nu'+str(i)]=badu;modes['nv'+str(i)]=badv
        edges += [('u','nu'+str(i),0),('v','nv'+str(i),0)]
    st=make(modes,edges);p=ProposedEvent('SINGLE_TRANSPORT',transport_updates={'0':1})
    flipped=st.with_updates(transport_updates=p.transport_updates)
    # A deterministic local copy proposal: endpoint copies one transported incident neighbor.
    q=ProposedEvent('SINGLE_MODE',mode_updates={'u':badu})
    summary={'first_flip':evaluate(st,p),'copy_before_flip':evaluate(st,q),'copy_after_flip':evaluate(flipped,q),'matched':[]}
    for profile in PROFILES:
        s=st.clone();steps=[]
        for prop in (p,q):
            r=evaluate(s,prop);acc=r['accepted'][profile];steps.append({'label':'flip' if prop is p else 'copy_neighbor','accepted':acc,'evaluation':r})
            if acc:s=s.with_updates(mode_updates=prop.mode_updates,transport_updates=prop.transport_updates)
        L=sum(1-s.mode(c.v)@c.u_to_v@s.mode(c.u) for c in (s.constraint(e) for e in s.constraint_ids))
        summary['matched'].append({'profile':profile,'steps':steps,'endpoint_total':float(L)})
    # Search a bounded, declared tangent bank for proposals newly accepted after the flip.
    candidates=[]
    for v in ('u','v'):
        for neighbor in st.neighbors(v):
            rv=st.mode(neighbor)
            for a in (.01,.1,.25,.5,.75,1.):
                vec=(1-a)*st.mode(v)+a*rv
                if np.linalg.norm(vec)<=1e-12:continue
                proposal=ProposedEvent('SINGLE_MODE',mode_updates={v:vec})
                before=evaluate(st,proposal);after=evaluate(flipped,proposal)
                candidates.append({'vertex':v,'neighbor':neighbor,'alpha':a,'before_B':before['resolved_benefit_B'],'after_B':after['resolved_benefit_B'],
                                   'before_R':before['resolved_resistance_R'],'after_R':after['resolved_resistance_R'],
                                   'before_score':before['scores']['P1_initiating_B1'],'after_score':after['scores']['P1_initiating_B1'],
                                   'newly_accepted':not before['accepted']['P1_initiating_B1'] and after['accepted']['P1_initiating_B1']})
    summary['local_bank_scan']=candidates
    summary['newly_accepted_count']=sum(x['newly_accepted'] for x in candidates)
    tangent=[]
    for v,other in [('u','v'),('v','u')]:
        m=st.mode(v);a=st.mode(other)-float(st.mode(other)@m)*m;a/=np.linalg.norm(a)
        # The second tangent is extracted from a locally incident bad neighbor.
        bad=badu if v=='u' else badv;bb=bad-float(bad@m)*m;bb-=float(bb@a)*a;bb/=np.linalg.norm(bb)
        for theta in (.01,.05,.1,.25,.5,1.):
            for j in range(24):
                phi=2*math.pi*j/24;vec=math.cos(theta)*m+math.sin(theta)*(math.cos(phi)*a+math.sin(phi)*bb)
                proposal=ProposedEvent('SINGLE_MODE',mode_updates={v:vec});before=evaluate(st,proposal);after=evaluate(flipped,proposal)
                tangent.append({'vertex':v,'theta':theta,'phi_index':j,'before_B':before['resolved_benefit_B'],'before_R':before['resolved_resistance_R'],
                                'after_B':after['resolved_benefit_B'],'after_R':after['resolved_resistance_R'],
                                'before_P1_delta':before['scores']['P1_initiating_B1'],'after_P1_delta':after['scores']['P1_initiating_B1'],
                                'newly_accepted':not before['accepted']['P1_initiating_B1'] and after['accepted']['P1_initiating_B1']})
    summary['tangent_bank_scan']=tangent
    summary['tangent_newly_accepted_count']=sum(x['newly_accepted'] for x in tangent)
    summary['tangent_newly_accepted_net_resolution']=[x for x in tangent if x['newly_accepted'] and x['after_B']>x['after_R']+TOL]
    write('W3_matched_continuation.json',summary)

def gauge_counterexample():
    def R(t):return np.array([[1.,0.,0.],[0.,math.cos(t),-math.sin(t)],[0.,math.sin(t),math.cos(t)]])
    modes={v:np.array([1.,0.,0.]) for v in range(2)}
    base=[(0,1),(0,1),(0,1)]
    states=[]
    for sign in (1,-1):
        cs=[]
        for i,(u,v) in enumerate(base):
            U=R(math.pi/2) if i==1 else R(sign*math.pi/3) if i==2 else np.eye(3)
            cs.append(RelationalConstraint(i,u,v,3,u_to_v=U))
        states.append(RelationalState(3,modes,cs))
    alleged=check_representational_equivalence(*states)
    traces=[float(np.trace(R(math.pi/2)@R(s*math.pi/3))) for s in (1,-1)]
    assert alleged['equivalent'] and abs(traces[0]-traces[1])>1
    write('gauge_equivalence_false_positive.json',{'subject_verdict':alleged,'modes':[1,0,0],'edges':base,'state_A_chord_angles':[math.pi/2,math.pi/3],
        'state_B_chord_angles':[math.pi/2,-math.pi/3],'joint_holonomy_product_traces':traces,
        'proof':'Any frame equivalence simultaneously conjugates both loop holonomies at vertex 0. The trace of their ordered product must agree. It does not. Individual spectra and Gram matrices do not suffice.'})

def replay_cycle():
    allrows=json.loads((OUT/'finite_transition_summary.json').read_text())
    entry=next(x for x in allrows if x['example_cycle']);g=GRAPHS[0];cycle=entry['example_cycle'];H=np.zeros((g.n,2))
    codes,bits=map(tuple,cycle[0]['source']);initial=(codes,bits,H.tobytes(),0);steps=[]
    # Fixed four-operation schedule constructed once from the certificate. No runtime choosing.
    schedule=[tuple(x['action']) for x in cycle]
    for step in range(12):
        action=schedule[step%4];nc,nb,bef,aft,B,R,ds,dec=g.evaluate(codes,bits,H,0.,action)
        assert dec[5];steps.append({'step':step,'action':action,'before':codes,'after':nc,'bits':bits,'B':B,'R':R,'scores':dict(zip(PROFILES,ds)),
                                  'edge_mismatch_before':bef[0].tolist(),'edge_mismatch_after':aft[0].tolist(),'regions':{r:g.metrics(aft[0],vs) for r,vs in g.regions.items()}})
        codes,bits=nc,nb
    assert initial==(codes,bits,H.tobytes(),0)
    write('exact_cycle_replay.json',{'profile':'P6_initiating_pure','schedule':schedule,'period':4,'repetitions_executed':3,'steps':steps,
                                  'unchanged_variables':'transport bits, absent memory, graph, proposal schedule','recurrent_variables':'mode codes and scheduler phase','gamma':0.})

def finite_engine_crosscheck():
    rng=np.random.default_rng(20261130);errors=[]
    for g in GRAPHS:
        for _ in range(25):
            c=tuple(rng.integers(0,4,size=g.n));b=tuple(rng.integers(0,2,size=len(g.edges)));H=BANK[rng.integers(0,4,size=g.n)]
            action=g.actions[int(rng.integers(len(g.actions)))];gamma=.5
            st=make({v:BANK[c[v]] for v in range(g.n)},[(u,v,b[i]) for i,(u,v) in enumerate(g.edges)],{v:MemoryRecord(H[v],gamma) for v in range(g.n)})
            prop=ProposedEvent('SINGLE_MODE',mode_updates={action[1]:BANK[action[2]]}) if action[0]=='mode' else ProposedEvent('SINGLE_TRANSPORT',transport_updates={str(action[1]):1-b[action[1]]})
            r=evaluate(st,prop);nc,nb,bef,aft,B,R,ds,dec=g.evaluate(c,b,H,gamma,action)
            err=max([abs(r['resolved_benefit_B']-B),abs(r['resolved_resistance_R']-R)]+[abs(r['scores'][k]-x) for k,x in zip(PROFILES,ds)])
            errors.append(err);assert err<1e-10
    write('finite_engine_crosscheck.json',{'sampled_events':len(errors),'max_error':max(errors),'seed':20261130,'memory_gamma':.5})

def moment_acceptance():
    rows=[]
    from lco_foundations.policies import ZeroCollateralResistancePolicy
    for name,offset in [('compass',0.),('rotated',math.pi/4)]:
        vecs={str(i):np.array([math.cos(offset+i*math.pi/2),math.sin(offset+i*math.pi/2)]) for i in range(4)}
        # One identical retained neighbor gives strict net descent in both cases.
        vecs.update(v=np.array([1.,0.]),retained=np.array([0.,1.]))
        st=make(vecs,[('v',str(i),0) for i in range(4)]+[('v','retained',0)])
        prop=ProposedEvent('SINGLE_MODE',mode_updates={'v':np.array([0.,1.])})
        ev=ProposedEventEvaluator().evaluate(st,prop)
        rows.append({'name':name,'B':ev.resolved_benefit_B,'R':ev.resolved_resistance_R,'delta_L':ev.net_resolved_mismatch_delta_L,
                     'bounded_R_1_5_policy':ZeroCollateralResistancePolicy(max_resistance_R=1.5).decide(ev).to_dict()})
    write('same_moments_different_acceptance.json',rows)

if __name__=='__main__':
    memory_path();w3_continuation();gauge_counterexample();replay_cycle();finite_engine_crosscheck();moment_acceptance()
    print('Independent counterexamples and cycle replay complete.')
