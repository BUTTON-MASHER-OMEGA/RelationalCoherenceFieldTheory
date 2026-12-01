"""Longer matched runs using only transported neighbor interpolation proposals.
Independent of Carbon's optimizer, geometry and ambient direction banks.
"""
import gzip,json,math
import numpy as np
from refinement_experiments import GRAPHS,PROFILES,TOL,OUT,dump,category

def score(g,m,b,H,gamma):
    ell=np.array([1-(-1)**b[i]*float(m[u]@m[v]) for i,(u,v) in enumerate(g.edges)])
    mem=gamma*(1-np.einsum('ij,ij->i',m,H));C=[];M=[];P=[]
    for v in range(g.n):
        a=ell[list(g.inc[v])];z=np.append(a,mem[v]);C.append(z.mean()+z.var());M.append(z.mean());P.append(a.mean()+a.var())
    return ell,np.array(C),np.array(M),np.array(P),mem

def main():
    led=gzip.open(OUT/'continuous_proposals.jsonl.gz','wt',encoding='utf-8');hist=gzip.open(OUT/'continuous_regions.jsonl.gz','wt',encoding='utf-8');summary=[]
    for g in (GRAPHS[0],GRAPHS[4]):
        angles=np.array([0.,math.pi/4,-math.pi/3,math.pi]) if g.name=='star4' else np.array([0.,math.pi/4,2*math.pi/3,0.])
        initial=np.column_stack((np.cos(angles),np.sin(angles)))
        actions=[]
        for v in g.active:
            for e in g.inc[v]:
                u=next(x for x in g.edges[e] if x!=v)
                for alpha in (.5,1.):actions.append(('neighbor_mix',v,u,e,alpha))
        actions += [('flip',e) for e,(u,v) in enumerate(g.edges) if u in g.active and v in g.active]
        for memory,gamma,eta in [('none',0.,0.),('fixed',.5,0.),('EMA025',.5,.25)]:
            for order in ('forward','reverse'):
                schedule=actions if order=='forward' else list(reversed(actions))
                for pi,profile in enumerate(PROFILES):
                    run='/'.join((g.name,memory,order,profile));m=initial.copy();b=list(g.initial_bits);H=initial.copy();cumB=cumR=0.;accepts=0;last=-1;seen={};accepted_trace=[];cats={};regioncounts={r:0 for r in g.regions};regioncum={r:[0.,0.] for r in g.regions}
                    initL=float(score(g,m,b,H,gamma)[0].sum());reasoncounts={};classification='budget_limited';rec=None
                    for step in range(1024):
                        phase=step%len(schedule);key=(m.tobytes(),tuple(b),H.tobytes(),phase)
                        if key in seen:
                            at=seen[key];nacc=sum(accepted_trace[at:]);classification='exact_recurrent_activity' if nacc else 'proposal_stationary';rec={'first_step':at,'period':step-at,'accepted_in_period':nacc};break
                        seen[key]=step
                        if step-last>len(schedule):classification='proposal_stationary_at_tolerance';break
                        action=schedule[phase];candidate=m.copy();bits=b.copy();bef=score(g,m,b,H,gamma);valid=True
                        if action[0]=='neighbor_mix':
                            _,v,u,e,a=action;raw=(1-a)*m[v]+a*((-1)**b[e])*m[u];norm=np.linalg.norm(raw)
                            if norm<=1e-12:valid=False
                            else:candidate[v]=raw/norm
                            init=[v];changed=list(g.inc[v])
                        else:
                            e=action[1];bits[e]=1-b[e];init=list(g.edges[e]);changed=[e]
                        aff=set(init)
                        for e in changed:aff.update(g.edges[e])
                        aft=score(g,candidate,bits,H,gamma);d=aft[0]-bef[0];B=float(np.maximum(-d,0).sum());R=float(np.maximum(d,0).sum());delta1=float((aft[1]-bef[1])[init].sum())
                        ds=[delta1,float((aft[1]-bef[1])[list(aff)].sum()),R-B,delta1,float((aft[2]-bef[2])[init].sum()),float((aft[3]-bef[3])[init].sum())]
                        accept=valid and ds[pi]<-TOL and (pi!=3 or B>TOL)
                        reason='accepted' if accept else 'undefined_zero_resultant' if not valid else 'B_zero' if pi==3 and ds[pi]<-TOL and B<=TOL else 'no_strict_descent'
                        reasoncounts[reason]=reasoncounts.get(reason,0)+1
                        if accept:
                            m=candidate;b=bits;cumB+=B;cumR+=R;accepts+=1;last=step;cat=category(B,R);cats[cat]=cats.get(cat,0)+1
                            if eta and action[0]=='neighbor_mix':
                                v=action[1];h=(1-eta)*H[v]+eta*m[v];H[v]=h/np.linalg.norm(h) if np.linalg.norm(h)>1e-12 else m[v]
                        accepted_trace.append(accept);actual=score(g,m,b,H,gamma);diff=actual[0]-bef[0];regions={}
                        for region,vs in g.regions.items():
                            vids=set(vs);ids=[i for i,(u,v) in enumerate(g.edges) if u in vids or v in vids]
                            regioncum[region][0]+=float(np.maximum(-diff[ids],0).sum());regioncum[region][1]+=float(np.maximum(diff[ids],0).sum())
                            if accept and set(ids)&set(changed):regioncounts[region]+=1
                            regions[region]={**g.metrics(actual[0],vs),'cumulative_B':regioncum[region][0],'cumulative_R':regioncum[region][1],'accepted_count':regioncounts[region]}
                        led.write(json.dumps({'run':run,'step':step,'phase':phase,'action':action,'accepted':accept,'reason':reason,'B':B,'R':R,'delta_L':R-B,
                                              'category':category(B,R),'scores':dict(zip(PROFILES,ds)),'constraint_deltas':d.tolist(),'committed_total':float(actual[0].sum()),'modes':m.tolist(),'bits':b,'anchors':H.tolist()})+'\n')
                        hist.write(json.dumps({'run':run,'step':step,'regions':regions})+'\n')
                    final=score(g,m,b,H,gamma)
                    summary.append({'run':run,'graph':g.name,'memory':memory,'profile':profile,'order':order,'initial_total':initL,'final_total':float(final[0].sum()),'final_modes':m.tolist(),
                                    'final_bits':b,'final_anchors':H.tolist(),'cumulative_B':cumB,'cumulative_R':cumR,'accepted_count':accepts,'accepted_categories':cats,
                                    'classification':classification,'recurrence':rec,'opportunities_recorded':len(accepted_trace),'reason_counts':reasoncounts,'last_accepted_step':last,
                                    'schedule_period':len(schedule),'budget':1024})
    led.close();hist.close();dump('continuous_summary.json',summary)
    dump('continuous_configuration.json',{'graphs':[g.name for g in (GRAPHS[0],GRAPHS[4])],'initial_angles_radians':{'star4':[0,math.pi/4,-math.pi/3,math.pi],'clamped_pair':[0,math.pi/4,2*math.pi/3,0]},
        'generator':'At scheduled endpoint v, form normalize((1-alpha)m_v+alpha U_(v<-u)m_u); alpha=.5 and 1. Supplied neighbor and alpha are exogenous. Undefined zero vectors are rejected. Active-active edge flips also offered.',
        'budget':1024,'tolerance':TOL,'scheduling':'one fixed list, and its reverse, repeated','memory':'none, fixed gamma .5, EMA eta .25 after accepted mode changes',
        'recurrence':'float64 mode bytes, transport bits, anchor bytes, scheduler phase; budget termination never interpreted as persistence'})
    print('Continuous local-generator matched runs:',len(summary),flush=True)

if __name__=='__main__':main()
