"""Independent explicit BW0/BW1/BW3/MW fixtures, with immutable adjacency per run."""
import math
import numpy as np
from core import State,angle

def make(modes,edges):
    names=list(modes);vi={v:i for i,v in enumerate(names)};d=len(next(iter(modes.values())));cids=[e[0] for e in edges]
    return State(names,cids,np.array([(vi[e[1]],vi[e[2]]) for e in edges],int).reshape(-1,2),np.array(list(modes.values()),float),
                 np.array([((-1)**e[3])*np.eye(d) if len(e)<5 else e[4] for e in edges]),np.array([np.eye(d)[0] for v in names]),np.zeros(len(names)))

def domino(n=4):
    modes={f's_{i}':angle(0) for i in range(n+1)};edges=[(f'e_spine_{i}_{i+1}',f's_{i}',f's_{i+1}',0) for i in range(n)]
    for i in range(3):modes[f's0_pos_{i}']=angle(0);edges.append((f'e_s0_pos_{i}','s_0',f's0_pos_{i}',0))
    for i in range(2):modes[f's0_neg_{i}']=np.array([-1.,0.]);edges.append((f'e_s0_neg_{i}','s_0',f's0_neg_{i}',0))
    modes['s0_guide']=angle(math.pi/2);edges.append(('e_s0_guide','s_0','s0_guide',0))
    for k in range(1,n+1):
        for i in range(3 if k<n else 4):modes[f's{k}_pos_{i}']=angle(0);edges.append((f'e_s{k}_pos_{i}',f's_{k}',f's{k}_pos_{i}',0))
        modes[f's{k}_neg']=np.array([-1.,0.]);edges.append((f'e_s{k}_neg',f's_{k}',f's{k}_neg',0))
        modes[f's{k}_guide']=angle(math.pi/2);edges.append((f'e_s{k}_guide',f's_{k}',f's{k}_guide',0))
    s=make(modes,edges);seed={'mu':{s.vi['s_0']:np.array([0.,1.])},'label':'independent_domino_seed'}
    ops=[{'id':f'stage_{k}','kind':'neighbor','v':s.vi[f's_{k}'],'e':s.ei[f'e_s{k}_guide'],'alpha':1.} for k in range(1,n+1)]
    return s,seed,ops

def minimal(name):
    if name=='BW0_K3':
        s=make({'v0':angle(0),'v1':angle(0),'v2':np.array([-.96,-.28])},[('e_01','v0','v1',0),('e_02','v0','v2',0),('e_12','v1','v2',1)])
        v='v0';target='v1';cid='e_01';alpha=.6
    elif name=='BW0_P4':
        s=make({'v0':angle(0),'v1':angle(0),'v2':np.array([-.8,-.6]),'v3':angle(0)},[('e_01','v0','v1',0),('e_02','v0','v2',0),('e_13','v1','v3',0)])
        v='v0';target='v1';cid='e_01';alpha=.5
    elif name in ('BW1','C1'):
        m={'hub':angle(0),'u1':angle(0),'u2':angle(0),'u3':np.array([-1.,0.]),'out1':angle(0)}
        edges=[('e_h_u1','hub','u1',0),('e_h_u2','hub','u2',0),('e_h_u3','hub','u3',0),('e_u1_out1','u1','out1',0)]
        if name=='C1':
            for i in range(2,5):m[f'out{i}']=angle(0);edges.append((f'e_out{i-1}_out{i}',f'out{i-1}',f'out{i}',0))
        s=make(m,edges);v='hub';target='u1';cid='e_h_u1';alpha=.5
    elif name=='MW':
        s=make({v:angle(0) for v in ('v0','v1','v2')},[('e_01','v0','v1',0),('e_12','v1','v2',0)])
        s.H[s.vi['v0']]=np.array([0.,1.]);s.gamma[s.vi['v0']]=.8
        return s,{'mu':{s.vi['v0']:angle(math.pi/3)},'label':'MW_seed'},[{'id':'MW_next','kind':'neighbor','v':s.vi['v1'],'e':s.ei['e_01'],'alpha':.5}]
    else:raise ValueError(name)
    ops=[{'id':name+'_next','kind':'neighbor','v':s.vi[target],'e':s.ei[cid],'alpha':alpha}]
    if name=='C1':
        for i in range(1,4):ops.append({'id':f'C1_hop_{i+1}','kind':'neighbor','v':s.vi[f'out{i}'],'e':s.ei['e_u1_out1' if i==1 else f'e_out{i-1}_out{i}'],'alpha':.5})
        ops.append({'id':'C1_tail_accommodates','kind':'neighbor','v':s.vi['out4'],'e':s.ei['e_out3_out4'],'alpha':1.})
    return s,{'mu':{s.vi[v]:np.array([0.,1.])},'label':name+'_seed'},ops

def threshold(p,q,g,upstream=math.pi/2,guide=math.pi/2,frustrated=math.pi,downstream=0.):
    # Focal east; one upstream node, p downstream, q frustrated, g guide relations.
    m={'f':angle(0),'up':angle(upstream)};ed=[('up','f','up',0)]
    for prefix,count,theta in [('d',p,downstream),('q',q,frustrated),('g',g,guide)]:
        for i in range(count):m[f'{prefix}{i}']=angle(theta);ed.append((f'{prefix}{i}','f',f'{prefix}{i}',0))
    s=make(m,ed);return s,{'mu':{s.vi['f']:angle(guide)},'label':'threshold_guide_copy'}
