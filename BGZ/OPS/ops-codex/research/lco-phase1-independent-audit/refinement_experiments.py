"""Independent finite-bank local refinements. No subject implementation imports.
All graph statistics and observation regions are diagnostics, never candidate inputs.
"""
from __future__ import annotations
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import gzip,json,math
import numpy as np
import networkx as nx

HERE=Path(__file__).resolve().parent; OUT=HERE/'results';OUT.mkdir(exist_ok=True)
TOL=1e-10
BANK=np.array([[1.,0.],[0.,1.],[-1.,0.],[0.,-1.]])
PROFILES=('P1_initiating_B1','P2_complete_B1','P3_total_relational','P4_P1_and_B_positive','P5_initiating_mean','P6_initiating_pure')

def dump(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else x.item()),encoding='utf-8')

def category(B,R):
    if B<=TOL and R<=TOL:return 'neutral'
    if R<=TOL:return 'pure_resolution'
    if B<=TOL:return 'generation_without_benefit'
    if abs(B-R)<=TOL:return 'balanced_redistribution'
    return 'net_resolution' if B>R else 'generation_with_benefit'

@dataclass
class Graph:
    name:str
    n:int
    edges:tuple
    active:tuple
    initial:tuple
    initial_bits:tuple
    def __post_init__(self):
        self.inc=[tuple(i for i,(u,v) in enumerate(self.edges) if a in (u,v)) for a in range(self.n)]
        self.actions=tuple([('mode',v,k) for v in self.active for k in range(4)]+[('flip',i,0) for i in range(len(self.edges)) if all(v in self.active for v in self.edges[i])])
        self.regions={'whole':tuple(range(self.n)),'left':tuple(range(min(2,self.n))),
                      'right':tuple(range(2,self.n)),'focal':(0,)}
    def ell(self,codes,bits):
        return np.array([1-(-1)**bits[i]*float(BANK[codes[v]]@BANK[codes[u]]) for i,(u,v) in enumerate(self.edges)])
    def scores(self,codes,bits,H,gamma):
        ell=self.ell(codes,bits);mem=gamma*(1-np.einsum('ij,ij->i',BANK[list(codes)],H))
        C=[];M=[];pure=[]
        for v in range(self.n):
            a=ell[list(self.inc[v])];b=np.append(a,mem[v]); C.append(b.mean()+b.var());M.append(b.mean());pure.append(a.mean()+a.var() if a.size else 0.)
        return ell,np.array(C),np.array(M),np.array(pure),mem
    def evaluate(self,codes,bits,H,gamma,action):
        typ,t,k=action; nc=list(codes);nb=list(bits)
        if typ=='mode':nc[t]=k;init=[t];affv={t}
        else:nb[t]=1-nb[t];init=list(self.edges[t]);affv=set(init)
        changed=self.inc[t] if typ=='mode' else [t]
        for e in changed:affv.update(self.edges[e])
        before=self.scores(codes,bits,H,gamma);after=self.scores(nc,nb,H,gamma)
        dl=after[0]-before[0];B=float(np.maximum(-dl,0).sum());R=float(np.maximum(dl,0).sum())
        ds=[float((after[1]-before[1])[init].sum()),float((after[1]-before[1])[list(affv)].sum()),float(dl.sum()),
            float((after[1]-before[1])[init].sum()),float((after[2]-before[2])[init].sum()),float((after[3]-before[3])[init].sum())]
        accepted=[x < -TOL for x in ds];accepted[3]=accepted[3] and B>TOL
        return tuple(nc),tuple(nb),before,after,B,R,ds,accepted
    def metrics(self,ell,region):
        vs=set(region);inside=[i for i,(u,v) in enumerate(self.edges) if u in vs and v in vs]
        boundary=[i for i,(u,v) in enumerate(self.edges) if (u in vs)!=(v in vs)]
        allids=inside+boundary;a=ell[allids]
        return {'constraint_count':len(a),'total':float(a.sum()),'mean':float(a.mean()) if a.size else None,
                'coherence':float(1-a.mean()) if a.size else None,'variance':float(a.var()) if a.size else None,
                'maximum':float(a.max()) if a.size else None,'internal':float(ell[inside].sum()),'boundary':float(ell[boundary].sum())}

GRAPHS=[Graph('star4',4,((0,1),(0,2),(0,3)),(0,1,2,3),(0,0,0,2),(0,0,0)),
        Graph('chain4',4,((0,1),(1,2),(2,3)),(0,1,2,3),(0,1,2,0),(0,0,0)),
        Graph('frustrated_triangle',3,((0,1),(1,2),(2,0)),(0,1,2),(0,0,0),(0,0,1)),
        Graph('coupled_regions',4,((0,1),(1,2),(2,3)),(0,1,2,3),(0,0,2,2),(0,0,0)),
        Graph('clamped_pair',4,((0,1),(1,2),(2,3)),(1,2),(0,1,2,0),(0,0,0))]

def trajectories():
    led=gzip.open(OUT/'proposal_event_ledger.jsonl.gz','wt',encoding='utf-8')
    hist=gzip.open(OUT/'regional_histories.jsonl.gz','wt',encoding='utf-8')
    summaries=[];frozen=[]
    for g in GRAPHS:
        for initname,initial in [('coherent',tuple(0 for _ in range(g.n))),('partial',g.initial),('alternating',tuple(2*(i%2) for i in range(g.n)))]:
            # The sign-frustrated graph cannot be perfectly coherent; 'coherent' denotes equal modes.
            for memory,gamma,eta in [('none',0.,0.),('fixed',.5,0.),('EMA025',.5,.25)]:
                H0=BANK[list(initial)].copy()
                for order in ('forward','reverse'):
                    actions=g.actions if order=='forward' else tuple(reversed(g.actions))
                    for pidx,profile in enumerate(PROFILES):
                        run=f'{g.name}/{initname}/{memory}/{order}/{profile}'
                        codes=initial;bits=g.initial_bits;H=H0.copy();seen={};records=[];cumB=0.;cumR=0.;acceptedcount=0;cats={};reasoncounts={}
                        region_cum={r:[0.,0.] for r in g.regions};region_counts={r:0 for r in g.regions}; initialell=g.ell(codes,bits)
                        rec=None; initialtotal=float(initialell.sum()); minL=initialtotal;maxL=initialtotal
                        last_accept=-1
                        hist.write(json.dumps({'run':run,'step':-1,'codes':codes,'bits':bits,'H':H.tolist(),'phase':0,'regions':{r:{**g.metrics(initialell,vs),'cumulative_B':0.,'cumulative_R':0.,'accepted_count':0} for r,vs in g.regions.items()}})+'\n')
                        for step in range(1024):
                            phase=step%len(actions);key=(codes,bits,H.tobytes(),phase)
                            if key in seen:
                                at=seen[key]; cycle=records[at:]
                                rec={'first_step':at,'period':step-at,'accepted_in_period':sum(x['accepted'] for x in cycle),
                                     'class':'exact_recurrent_activity' if any(x['accepted'] for x in cycle) else 'proposal_stationary',
                                     'variables':'mode codes, all central transport bits, all anchor float64 bytes, fixed gamma/provenance/update rule, scheduler phase'}
                                break
                            seen[key]=step
                            action=actions[phase];nc,nb,bef,aft,B,R,ds,dec=g.evaluate(codes,bits,H,gamma,action)
                            if step==0 and order=='forward' and pidx==0:
                                frozen.append({'graph':g.name,'initial':initname,'memory':memory,'codes':codes,'bits':bits,'action':action,'B':B,'R':R,'score_differences':dict(zip(PROFILES,ds)),'accepted':dict(zip(PROFILES,dec))})
                            accept=dec[pidx];cat=category(B,R); reason='accepted_strict_declared_score' if accept else ('rejected_B_zero' if pidx==3 and ds[pidx]<-TOL and B<=TOL else 'rejected_no_strict_descent')
                            reasoncounts[reason]=reasoncounts.get(reason,0)+1
                            oldell=bef[0];oldcodes=codes;oldbits=bits
                            if accept:
                                codes,bits=nc,nb;cumB+=B;cumR+=R;acceptedcount+=1;cats[cat]=cats.get(cat,0)+1;last_accept=step
                                if action[0]=='mode' and eta:
                                    v=action[1];h=(1-eta)*H[v]+eta*BANK[codes[v]];norm=np.linalg.norm(h);H[v]=h/norm if norm>TOL else BANK[codes[v]]
                            actualell=g.ell(codes,bits);diff=actualell-oldell
                            regions={}
                            for region,vs in g.regions.items():
                                vids=set(vs);ids=[i for i,(u,v) in enumerate(g.edges) if u in vids or v in vids]
                                region_cum[region][0]+=float(np.maximum(-diff[ids],0).sum());region_cum[region][1]+=float(np.maximum(diff[ids],0).sum())
                                affected_edges=g.inc[action[1]] if action[0]=='mode' else [action[1]]
                                if accept and (set(ids)&set(affected_edges) or action[0]=='mode' and action[1] in vids):region_counts[region]+=1
                                regions[region]={**g.metrics(actualell,vs),'cumulative_B':region_cum[region][0],'cumulative_R':region_cum[region][1],'accepted_count':region_counts[region]}
                            item={'run':run,'step':step,'phase':phase,'action':action,'before_codes':oldcodes,'before_bits':oldbits,'proposed_codes':nc,'proposed_bits':nb,
                                  'score_differences':dict(zip(PROFILES,ds)),'B':B,'R':R,'delta_L':R-B,'category':cat,'accepted':accept,'reason':reason,
                                  'constraint_deltas':(aft[0]-bef[0]).tolist(),'before_total':float(oldell.sum()),'after_total':float(actualell.sum()),'post_commit_memory':H.tolist()}
                            led.write(json.dumps(item)+'\n');records.append({'accepted':accept,'total':float(actualell.sum())})
                            hist.write(json.dumps({'run':run,'step':step,'codes':codes,'bits':bits,'phase':(phase+1)%len(actions),'H':H.tolist(),'regions':regions})+'\n')
                            minL=min(minL,float(actualell.sum()));maxL=max(maxL,float(actualell.sum()))
                        if rec is None:rec={'class':'budget_limited','note':'No full-state recurrence established; this is not evidence of persistence.'}
                        summaries.append({'run':run,'graph':g.name,'initial':initname,'memory':memory,'order':order,'profile':profile,'initial_total':initialtotal,
                                          'final_total':float(g.ell(codes,bits).sum()),'minimum_total':minL,'maximum_total':maxL,'cumulative_B':cumB,'cumulative_R':cumR,'accepted_count':acceptedcount,
                                          'accepted_categories':cats,'reason_counts':reasoncounts,'steps_recorded':len(records),'final_codes':codes,'final_bits':bits,'final_H':H.tolist(),'last_accept':last_accept,'recurrence':rec})
    led.close();hist.close();dump('continuation_summary.json',summaries);dump('same_snapshot_first_proposals.json',frozen)
    return summaries

def finite_transition_graphs():
    """Exhaust all modes and binary transports on two small carriers, with no memory.
    Complete transition graphs are analysis-only; no runtime policy reads this graph.
    """
    result=[];witnesses=[];ledger=gzip.open(OUT/'finite_transitions.jsonl.gz','wt',encoding='utf-8')
    for g in (GRAPHS[0],GRAPHS[2]):
        states=[(c,b) for c in product(range(4),repeat=g.n) for b in product(range(2),repeat=len(g.edges))]
        ids={s:i for i,s in enumerate(states)};H=np.zeros((g.n,2));graphs=[nx.DiGraph() for _ in PROFILES]
        for net in graphs:net.add_nodes_from(range(len(states)))
        L=np.array([g.ell(*s).sum() for s in states]);cats=[{} for _ in PROFILES]
        for sid,(c,b) in enumerate(states):
            for action in g.actions:
                nc,nb,bef,aft,B,R,ds,dec=g.evaluate(c,b,H,0,action)
                target=ids[(nc,nb)]
                if target==sid:continue
                if any(dec):ledger.write(json.dumps({'graph':g.name,'source':sid,'target':target,'source_state':[c,b],'target_state':[nc,nb],'action':action,'B':B,'R':R,'delta_L':R-B,'scores':ds,'accepted':dec})+'\n')
                for k,accept in enumerate(dec):
                    if accept:
                        graphs[k].add_edge(sid,target,action=action,B=B,R=R)
                        cat=category(B,R);cats[k][cat]=cats[k].get(cat,0)+1
        for k,net in enumerate(graphs):
            components=[sorted(x) for x in nx.strongly_connected_components(net) if len(x)>1]
            cycle=None
            if components:
                sg=net.subgraph(components[0]); found=nx.find_cycle(sg)
                cycle=[{'source':states[u],'target':states[v],'action':net[u][v]['action'],'B':net[u][v]['B'],'R':net[u][v]['R']} for u,v in found]
            result.append({'graph':g.name,'profile':PROFILES[k],'states':len(states),'actions_per_state':len(g.actions),'accepted_transitions':net.number_of_edges(),
                           'stationary_states':sum(net.out_degree(v)==0 for v in net),'nontrivial_SCC_count':len(components),'largest_nontrivial_SCC':max(map(len,components),default=0),
                           'accepted_categories':cats[k],'example_cycle':cycle})
        # Exhaustive reachability counterexample to forbidding total increases, and to B>0 gate.
        # If no witness exists within the finite space, explicitly report that outcome.
        for challenger in (2,3,4):
            cond=nx.condensation(graphs[challenger]); membership=cond.graph['mapping']
            best={i:min(L[x] for x in data['members']) for i,data in cond.nodes(data=True)}
            for node in reversed(list(nx.topological_sort(cond))):
                best[node]=min([best[node]]+[best[v] for v in cond.successors(node)])
            witness=None
            for u in graphs[0]:
                for v in graphs[0].successors(u):
                    edge=graphs[0][u][v]
                    if graphs[challenger].has_edge(u,v):continue
                    # A bounded two-event beneficial continuation; compare full reachable minima too.
                    for w in graphs[0].successors(v):
                        if L[w]<L[u]-TOL:
                            if L[w]<best[membership[u]]-TOL:
                                reachable=nx.descendants(graphs[challenger],u)|{u}
                                witness={'source':states[u],'intermediate':states[v],'target':states[w],'totals':[L[u],L[v],L[w]],'first_action':edge['action'],
                                         'first_B':edge['B'],'first_R':edge['R'],'second_action':graphs[0][v][w]['action'],'second_B':graphs[0][v][w]['B'],'second_R':graphs[0][v][w]['R'],
                                         'challenger_reachable_count':len(reachable),'challenger_minimum':min(L[x] for x in reachable)};break
                    if witness:break
                if witness:break
            witnesses.append({'graph':g.name,'comparison':'P1 vs '+PROFILES[challenger],'two_event_useful_path_witness':witness})
        print('finite enumeration',g.name,len(states),'states complete',flush=True)
    ledger.close();dump('finite_transition_summary.json',result);dump('bounded_useful_path_search.json',witnesses)

def moments_and_scaling():
    rows=[]
    for k in [1,2,4,6,12,24,48]:
        for deg in [0,30,60,90,120,180]:
            a=1-math.cos(math.radians(deg))
            rows.append({'degree':k,'angle_deg':deg,'a':a,'delta_L':k*a,'initiating_B1':k*a/(k+1)+k*a*a/(k+1)**2,
                         'affected_equal_degrees_B1':k/(k+1)*(2*a+a*a),'affected_leaf_star_B1':k*a/(k+1)+k*a*a/(k+1)**2+k*(a/2+a*a/4),
                         'limit_equal_degrees':2*a+a*a})
    dump('corrected_scaling.json',rows)
    moments=[];m=np.array([1.,0.]);mp=np.array([0.,1.])
    for name,angle in [('compass',0),('rotated_compass',math.pi/4)]:
        e=np.array([[math.cos(angle+i*math.pi/2),math.sin(angle+i*math.pi/2)] for i in range(4)])
        old=1-e@m;new=1-e@mp;d=new-old
        moments.append({'name':name,'vectors':e,'k':4,'r':e.sum(axis=0),'Q':e.T@e,'old':old,'new':new,'B':float(np.maximum(-d,0).sum()),'R':float(np.maximum(d,0).sum()),'delta_L':float(d.sum()),
                        'old_sum_squared':float(old@old),'new_sum_squared':float(new@new), 'old_variance':float(old.var()),'new_variance':float(new.var()),
                        'bounded_collateral_R_le_1_5_accepts_with_neutral_net_gate':bool(np.maximum(d,0).sum()<=1.5)})
    dump('moment_counterexamples.json',moments)
    # Analytic hidden-substructure accounting, not an optimizer or reachable path claim.
    dump('hidden_cluster_independent.json',{'visible_chain':2.,'frozen_twelve_neighbors':14.,'relaxed_floating_hidden':2.,
        'relaxed_bridged_hidden':2+12*(2-math.sqrt(2)),'hidden_internal_cost_at_uniform_mode':0.,
        'hidden_mode_bridged':[1/math.sqrt(2),1/math.sqrt(2)],'event_scope':'collective endpoint evaluation; not proof of a locally accepted initiation path'})

def main():
    dump('experiment_configuration.json',{'tolerance':TOL,'bank':BANK,'profiles':PROFILES,'graphs':[g.__dict__ for g in GRAPHS],
         'memory':'none, fixed gamma=.5 anchors=initial modes, sliding EMA eta=.25 on accepted mode writes only',
         'scheduler':'exogenous repeating vertex/bank index opportunities then transport flips, forward and exact reverse; includes no-op candidates',
         'event_index':'opportunity index, not physical time','regional_statistics':'single-counted constraints incident to region, separately internal and cut edges; diagnostic only'})
    moments_and_scaling();summaries=trajectories();print('matched continuations',len(summaries),'complete',flush=True);finite_transition_graphs()

if __name__=='__main__':main()
