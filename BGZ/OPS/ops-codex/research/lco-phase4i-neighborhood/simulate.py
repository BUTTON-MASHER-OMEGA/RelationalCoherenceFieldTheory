import sys
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[2]/'ops-antigravity/research/lco_phase4e_information'))
import model_dynamics as m
np=m.np
import networkx as nx
from itertools import combinations
X=np.load(D.parent/'lco-phase4b-composite/batch2081.npz')['end']
def kind(x):
    return 'R' if m.shell_error_600(x)<1e-4 else 'T' if m.count_3plus2_signature(x) else '-'
ids={k:[i for i,x in enumerate(X) if kind(x)==k] for k in 'RT'}
def initialize(seed):
    g=np.random.default_rng(seed)
    blocks=np.arange(25).reshape(5,5)
    internal=[e for row in blocks for e in combinations(row,2)]
    bridges=[e for i,j in combinations(range(5),2) for e in zip(blocks[i],g.permutation(blocks[j]))]
    graphs={'linked':internal+bridges,'free':sorted(tuple(sorted(e)) for e in nx.random_regular_graph(8,25,seed=seed).edges)}
    mix=g.permutation(list('RRTTT'))
    arms=['RRRRR','TTTTT',''.join(mix),''.join('R' if k=='T' else 'T' for k in mix)]
    order=np.stack([g.permutation(25) for _ in range(224)])
    starts=[]
    for i in range(5):
        u,v=m.unit(g.normal(size=(2,4)))
        perm=g.permutation(5)
        sign=g.choice([-1,1])
        obj={}
        for k in 'RT':
            x=X[g.choice(ids[k])][perm]
            if sign*m.subset_chirality(x)[2]<0:x=m.qconj(x)
            obj[k]=m.unit(m.mul(m.mul(u,x),v))
            assert kind(obj[k])==k
        starts.append(obj)
    return internal,graphs,order,{a:np.concatenate([starts[i][k] for i,k in enumerate(a)]) for a in arms}
def adj(edges):
    g=nx.Graph(edges)
    return [sorted(g[i]) for i in range(25)]
def run(p,order,edges,internal):
    p=p.copy()
    nb=adj(edges)
    assert all(len(row)==8 for row in nb)
    ii,jj=np.array(edges).T
    index={e:k for k,e in enumerate(edges)}
    ei=np.array([[index[tuple(sorted((i,j)))] for j in row] for i,row in enumerate(nb)])
    def load():
        return np.exp(8*(p[ii]@p[jj].transpose(0,2,1)-1)).mean((1,2))
    def local():
        return np.exp(8*(p[i]@p[nb[i]].transpose(0,2,1)-1))
    # The first four points are an orthonormal frame, so rotations can be saved losslessly up to roundoff.
    assert np.allclose(p[:,:4]@p[:,:4].transpose(0,2,1),np.eye(4))
    frames=[p[:,:4].copy()]
    loads=[load()]
    flux=np.zeros((128,100,2))
    steps=np.full(25,.1)
    motion=np.zeros((224,25))
    for t,row in enumerate(order):
        if t==128:
            nb=adj(internal)
            steps.fill(.1)
        for i in row:
            if t<128:old=local()
            ok,motion[t,i]=m.update_single_module(p,steps,i,nb[i],None,6)
            if ok and t<128:
                change=local()-old
                flux[t,ei[i],0]+=np.maximum(change,0).mean((1,2))
                flux[t,ei[i],1]+=np.maximum(-change,0).mean((1,2))
        if t<128:loads.append(load())
        frames.append(p[:,:4].copy())
    assert np.max(abs(np.diff(loads,axis=0)-flux[:,:,0]+flux[:,:,1]))<1e-12
    return dict(frames=frames,loads=loads,flux=flux,motion=motion,edges=edges)
if __name__=='__main__':
    for seed in range(1200,1208):
        internal,graphs,order,arms=initialize(seed)
        for graph,edges in graphs.items():
            for arm,p in arms.items():
                result=run(p,order,edges,internal)
                np.savez(D/f'{seed}_{graph}_{arm}.npz',**result)
            print(seed,graph,flush=True)
