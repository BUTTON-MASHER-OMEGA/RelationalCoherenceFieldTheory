import sys
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'lco-phase4j-dominance'))
from experiment import m,np
SEEDS=range(1600,1624)
PORTS=[0,4,8,12]
OTHER=[1,2,3,5,6,7]
def build(seed):
    g=np.random.default_rng(seed)
    q=m.unit(g.normal(size=(16,1,4)))
    r=m.unit(g.normal(size=(2,1,4)))
    x=m.mul(m.mul(q,m.H),np.repeat(r,8,axis=0))
    perm=[g.permutation(8),g.permutation(8)+8]
    orders=np.stack([g.permutation(16) for _ in range(76)])
    axis=m.unit(g.normal(size=(2,3)))
    return x,perm,orders,axis
def graph(perm,degrees):
    nb=[[] for _ in range(16)]
    for row,k in zip(perm,degrees):
        for j,i in enumerate(row):
            nb[i]=sorted(int(row[(j+d)%8]) for d in range(-k//2,k//2+1) if d)
    return nb
def connect(nb):
    out=[list(v) for v in nb]
    for i in [0,4]:
        out[i].append(i+8)
        out[i+8].append(i)
    return [sorted(v) for v in out]
def roll(x,nb,orders):
    p=x.copy()
    a=np.full(16,.1)
    steps=np.zeros((len(orders),16))
    frames=[p[:,:4].copy()]
    for t,row in enumerate(orders):
        for i in row:
            steps[t,i]=m.update_single_module(p,a,i,nb[i],None,6)[1]
        frames.append(p[:,:4].copy())
    assert abs(m.H@frames[-1]-p).max()<1e-10
    return p,steps,np.array(frames)
def score(x,nb):
    return m.score(x,x[np.array(nb)].reshape(8,-1,4)).sum()
def curvature(x,nb):
    s=score(x,nb)
    values=[]
    for axis in np.eye(6)[3:]*.04:
        assert abs(score(m.rotate(x,np.tile(axis,(8,1))),nb)-s)<1e-12
        for i in [0,4]:
            y=x.copy()
            y[i]=m.rotate(x[i:i+1],axis)[0]
            plus=score(y,nb)
            y[i]=m.rotate(x[i:i+1],-axis)[0]
            values.append((plus+score(y,nb)-2*s)/.04**2)
    return np.mean(values)
def predictors(p,nb,orders,axis):
    K=[]
    for off in [0,8]:
        K.append(curvature(p[off:off+8],np.array(nb[off:off+8])-off))
    y=p.copy()
    y[PORTS]=m.rotate(p[PORTS],np.tile(np.column_stack((np.zeros((2,3)),axis*.08)),(2,1)))
    _,cost,_=roll(y,nb,orders)
    _,base,_=roll(p,nb,orders)
    C=[(cost-base)[:,np.array(OTHER)+off].sum() for off in [0,8]]
    return K,C,cost,base
def go(seed):
    x,perm,orders,axis=build(seed)
    for arm in ['prepared','fresh','degree']:
        degrees=([2,6] if seed%2 else [6,2]) if arm=='degree' else [4,4]
        nb=graph(perm,degrees)
        p=x.copy() if arm=='fresh' else roll(x,nb,orders[:32])[0]
        K,C,cost,base=predictors(p,nb,orders[32:44],axis)
        data=dict(degrees=degrees,K=K,C=C,cost=cost,base=base,perm=perm)
        for key,links in [('live',connect(nb)),('isolated',nb)]:
            mid,a,f=roll(p,links,orders[44:52])
            end,b,h=roll(mid,nb,orders[52:76])
            data[key]=np.concatenate([f,h[1:]])
            data[key+'_steps']=np.concatenate([a,b])
        np.savez(D/f'{seed}_{arm}.npz',**data)
if __name__=='__main__':
    for seed in SEEDS:
        go(seed)
        print(seed,flush=True)
