"""Separate post hoc replay of all 80 historical cross-origin quintets, midpoint h=2."""
from tables import *
def archive():
    a=pd.read_csv(I/'regroup.csv')
    allq=[]
    for r in a.itertuples():
        with np.load(I/f'{r.seed}_{r.graph}_{r.arm}.npz') as z:
            slots=list(map(int,r.modules.split('-')))
            allq.append(m.H@z['frames'][128,slots])
    return a,np.array(allq)
def follow(p,steps=2048):
    links=[clique(5)]*len(p)
    K=Kernel(links,p)
    p=p.copy()
    for t in range(steps):
        g=K.field(p)
        if t%32==0 and np.linalg.norm(g-g.mean(1,keepdims=True),axis=2).max()<1e-9:break
        p=rotate(p,-2*K.field(rotate(p,-g)))
    print('steps',t,flush=True)
    return p
if __name__=='__main__':
    a,p=archive()
    end=np.concatenate([follow(b) for b in np.array_split(p,5)])
    np.savez('regroup_all.npz',p=end)
    a['midpoint']=[label(x) for x in end]
    a['new_full']=[group(x) for x in end]
    a['raw'],a['relative']=diag(end,[clique(5)]*len(end))
    a.to_csv('regroup_all.csv',index=False)
    print(pd.crosstab(a.full,a.midpoint))
    print(pd.crosstab(a.after,a.midpoint))
    print(a.relative.max())
