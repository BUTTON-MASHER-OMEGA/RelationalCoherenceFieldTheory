"""Run paired compression interventions. No target geometry in the dynamics."""
import sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'lco-phase4c-neighborhood'))
from pilot import rotate,score,unit,mul,H,np,N
from threadpoolctl import threadpool_info
import networkx as nx
RAMP=np.repeat(np.arange(1,19),2).tolist()
LEVELS={'ramp':RAMP+[19]*40+RAMP[::-1],'pulse':[0]*18+[19]*76+[0]*18,'flat':[0]*112}
ARMS=['flat']+[a+'_'+b for a in ('ramp','pulse') for b in ('contacts','narrow','both')]
def counts(arm):
    name,_,component=arm.partition('_')
    for level in LEVELS[name]+[0]*80:
        d=6-round(5*level/19) if component in ('both','narrow') else 6
        yield (4+level if component in ('both','contacts') else 4),d
def setup(seed):
    rng=np.random.default_rng(seed)
    q=unit(rng.normal(size=(N,2,4)))
    p=mul(mul(q[:,0,None],H),q[:,1,None])
    order=[rng.permutation(N) for _ in range(232)]
    r=np.random.default_rng(seed+28400)
    basis=np.linalg.qr(r.normal(size=(N,6,6)))[0]
    nb=np.zeros((N,23),int)
    ring=list(r.permutation(N))
    for k in range(23):
        for i,j in zip(ring[:12],ring[:11:-1]):
            nb[i,k]=j;nb[j,k]=i
        ring=[ring[0],ring[-1]]+ring[1:-1]
    assert all(set(nb[i])==set(range(N))-{i} for i in range(N))
    assert nx.is_connected(nx.Graph([(i,int(j)) for i in range(N) for j in nb[i,:4]]))
    return p,nb,basis,order
def sweep(p,steps,perm,nb,basis,d,disp=1):
    count=0;turn=0.
    for i in perm:
        x=p[i:i+1]
        others=p[nb[i]].reshape(1,-1,4)
        s,g=score(x,others,8,disp,True)
        if d<6:
            b=basis[i,:,:d]
            g=g@b@b.T
        norm=np.linalg.norm(g)
        if norm<1e-13:continue
        direction=g/norm
        a=steps[i]
        for _ in range(24):
            y=rotate(x,-direction*a)
            gain=(s-score(y,others,8,disp))[0]
            if gain>max(2e-15,.05*a*norm):
                p[i]=unit(y[0])
                steps[i]=min(.4,max(1e-6,a*1.6))
                count+=1;turn+=a
                break
            a*=.5
    return count,turn
def run(seed):
    t=time.perf_counter()
    p,nb,basis,order=setup(seed)
    steps=np.full(N,.1)
    for perm in order[:40]:sweep(p,steps,perm,nb[:,:4],basis,6)
    for arm in ARMS:
        x=p.copy();a=steps.copy()
        log=[];records=[x.copy()];times=[0]
        for sw,((deg,d),perm) in enumerate(zip(counts(arm),order[40:]),1):
            # Reset step-size history at identical times in all arms for responsive turns.
            if sw in (1,19,37,77,95,113):a[:]=.1
            c,turn=sweep(x,a,perm,nb[:,:deg],basis,d)
            log.append((deg,d,c,turn))
            if sw%8==0 or sw in (18,19,36,37,76,77,94,95,113):
                times.append(sw);records.append(x.copy())
        np.savez_compressed(ROOT/f'{seed}_{arm}.npz',p=records,time=times,log=log,nb=nb)
    print(seed,round(time.perf_counter()-t,2),flush=True)
if __name__=='__main__':
    print([(r['internal_api'],r['num_threads']) for r in threadpool_info()],flush=True)
    for seed in range(610,614):run(seed)

