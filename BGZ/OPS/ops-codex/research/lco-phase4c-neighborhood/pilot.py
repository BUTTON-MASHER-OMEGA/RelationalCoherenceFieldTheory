"""24 rigid modules. Set thread limits before loading numpy."""
import os,sys,time
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'lco-phase4b-composite'))
from free import rotate,score
from dynamics import mul,unit,H
import numpy as np
N=24
def graph(name,seed):
    if name=='random8':
        import networkx as nx
        g=nx.random_regular_graph(8,N,seed=seed)
        assert nx.is_connected(g)
        return np.array([sorted(g[i]) for i in range(N)])
    width={'ring2':2,'ring4':4,'complete':12}[name]
    return np.array([[j for j in range(N) if 0<min(abs(i-j),N-abs(i-j))<=width] for i in range(N)])
def run(name,seed,limit,save=True):
    t=time.perf_counter()
    rng=np.random.default_rng(seed)
    q=unit(rng.normal(size=(N,2,4)))
    p=mul(mul(q[:,0,None],H),q[:,1,None])
    nb=graph(name,seed)
    steps=np.full(N,.1)
    snapshots={0:p.copy()}
    log=[]
    for sw in range(1,limit+1):
        count=0
        biggest=0
        for i in rng.permutation(N):
            x=p[i:i+1]
            others=p[nb[i]].reshape(1,-1,4)
            s,g=score(x,others,8,1,True)
            norm=np.linalg.norm(g)
            if norm<1e-13:continue
            direction=g/norm
            a=steps[i]
            for _ in range(24):
                y=rotate(x,-direction*a)
                gain=(s-score(y,others,8,1))[0]
                if gain>max(2e-15,.05*a*norm):
                    p[i]=unit(y[0])
                    steps[i]=min(.4,max(1e-6,a*1.6))
                    count+=1
                    biggest=max(biggest,a)
                    break
                a*=.5
        log.append((count,biggest))
        if sw in (20,60,120,240,480,limit):snapshots[sw]=p.copy()
        if count==0:
            snapshots[sw]=p.copy()
            break
    if save:np.savez_compressed(ROOT/f'{name}_{seed}_{limit}.npz',nb=nb,log=log,**{f'p{k}':v for k,v in snapshots.items()})
    print(name,seed,sw,round(time.perf_counter()-t,2),log[-1],flush=True)
if __name__=='__main__':
    for seed in range(610,614):
        for name in ['ring4','random8','complete','ring2']:run(name,seed,120)
