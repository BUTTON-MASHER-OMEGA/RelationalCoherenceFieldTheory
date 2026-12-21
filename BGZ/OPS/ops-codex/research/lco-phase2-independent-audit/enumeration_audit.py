"""Exact integer cardinal-bank enumeration and two-edge theorem footprint probe."""
import itertools,math,sys
import numpy as np
from core import *
from fixtures import make

BANK=np.array([[1,0],[0,1],[-1,0],[0,-1]],int)
DOT=BANK@BANK.T
def main():
    topologies={'path3':(3,[(0,1),(1,2)]),'triangle_K3':(3,[(0,1),(0,2),(1,2)]),'path4':(4,[(0,1),(1,2),(2,3)]),
                'star4':(4,[(0,1),(0,2),(0,3)]),'paw4':(4,[(0,1),(1,2),(2,0),(0,3)]),'star4_plus_tail':(5,[(0,1),(0,2),(0,3),(1,4)])}
    summaries=[]
    for name,(nv,edges) in topologies.items():
        inc=[[i for i,e in enumerate(edges) if v in e] for v in range(nv)];ne=len(edges)
        def ell(c,b):return [1-(1-2*b[i])*int(DOT[c[u],c[v]]) for i,(u,v) in enumerate(edges)]
        def cost(z,v):
            vals=[z[i] for i in inc[v]];n=len(vals)+1;s=sum(vals);ss=sum(x*x for x in vals)
            return (n*s+n*ss-s*s)*(144//(n*n))
        def apply(c,b,action):
            cc=list(c);bb=list(b);kind,i,x=action
            if kind=='M':cc[i]=x
            else:bb[i]=x
            return tuple(cc),tuple(bb)
        def actions(c,b):return [('M',v,k) for v in range(nv) for k in range(4)]+[('T',i,1-b[i]) for i in range(ne)]
        count=seeds=witnesses=0;second_actions=0;mode_seeds=transport_seeds=0
        for ctail in itertools.product(range(4),repeat=nv-1):
            c=(0,)+ctail
            for b in itertools.product(range(2),repeat=ne):
                count+=1;z=ell(c,b)
                for action in actions(c,b):
                    kind,i,val=action;aff=set(inc[i]) if kind=='M' else {i}
                    if len(aff)==ne:continue
                    iv=[i] if kind=='M' else list(edges[i]);cc,bb=apply(c,b,action);zc=ell(cc,bb)
                    if sum(zc)<=sum(z) or sum(cost(zc,v)-cost(z,v) for v in iv)>=0:continue
                    seeds+=1;mode_seeds+=kind=='M';transport_seeds+=kind=='T'
                    for a2 in actions(cc,bb):
                        second_actions+=1;kind2,j,x=a2;iv2=[j] if kind2=='M' else list(edges[j])
                        c2,b2=apply(cc,bb,a2);zzc=ell(c2,b2)
                        if sum(cost(zzc,v)-cost(zc,v) for v in iv2)>=0:continue
                        # Same CONCRETE replacement on both branches, including a concrete transport value.
                        cs,bs=apply(c,b,a2);zzs=ell(cs,bs)
                        if sum(cost(zzs,v)-cost(z,v) for v in iv2)<0:continue
                        if any(zzc[e]>zc[e] for e in range(ne) if e not in aff):witnesses+=1
        summaries.append({'topology':name,'vertices':nv,'edges':ne,'reduced_states':count,'full_states':4*count,'accepted_generating_seeds':seeds,
                          'mode_seeds':mode_seeds,'transport_seeds':transport_seeds,'second_proposals_evaluated':second_actions,'secondary_pairs':witnesses})
    # Counterexample only to dropping the initiating-footprint assumption, not to the natural-footprint theorem.
    s=make({0:np.array([1.,0.]),1:np.array([1.,0.]),2:np.array([-1.,0.])},[('01',0,1,0),('12',1,2,0)])
    theta=math.acos(.9);U=np.array([[math.cos(theta),-math.sin(theta)],[math.sin(theta),math.cos(theta)]])
    p={'tu':{0:U},'init':[1]};bad=evaluate(s,p);natural=evaluate(s,{**p,'init':[0,1]})
    dump('minimum_theorem_footprint_counterexample.json',{'state':s.snapshot(),'event':p,'restricted_initiator':compact(bad),'natural_endpoints':compact(natural),
           'interpretation':'P1 accepts positive mismatch when only the midpoint score participates. This is outside the theorem with both transport endpoints required. No secondary propagation to the disconnected case is asserted.'})
    dump('exact_cardinal_enumeration.json',{'integer_score_denominator':144,'states':summaries,'total_full_states':sum(x['full_states'] for x in summaries),
          'symmetry':'Global C4 rotation only, first mode fixed east; each orbit has exactly four states. No topology enumeration or local sign-gauge reduction.',
          'proposal_coverage':'Every one-vertex replacement by a cardinal direction, including antipodes and no-ops; every central sign flip. Seeds require positive delta_L, strict P1 acceptance and a nonempty outside edge set; second concrete replacements must be accepted in C, rejected in S, and increase an outside edge.'})
    print('Exact cardinal full states:',sum(x['full_states'] for x in summaries),'secondary pairs:',sum(x['secondary_pairs'] for x in summaries),flush=True)

if __name__=='__main__':main()
