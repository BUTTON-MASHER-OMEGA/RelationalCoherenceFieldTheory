import sys
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[2]/'ops-antigravity/research/lco_phase4e_information'))
import model_dynamics as m
np=m.np
SEEDS=range(1400,1408)
# name: B size, degree, initial disorder, side with memory
conditions={'equal':(6,4,0,''),'size':(12,4,0,''),'thin':(12,2,0,''),'noise':(12,4,1,''),'both':(12,2,1,''),'memA':(12,4,0,'A'),'memB':(12,4,0,'B')}
def memory_update(p,steps,i,nb,H,gamma):
    x=p[i:i+1]
    a=steps[i]
    other=p[nb].reshape(1,-1,4)
    s,g=m.score(x,other,grad=True)
    g-=gamma/24*((x.transpose(0,2,1)@H).reshape(1,16)@m.GEN6.reshape(6,16).T)
    norm=np.linalg.norm(g)
    if norm<1e-13:return 0.
    for _ in range(24):
        y=m.rotate(x,-a*(g/norm))
        gain=(s-m.score(y,other))[0]+gamma*((y-x)*H).sum()/24
        if gain>max(2e-15,.05*a*norm):
            p[i]=m.unit(y[0])
            steps[i]=min(.4,max(1e-6,a*1.6))
            return a
        a*=.5
    return 0.
def graph(n,k,permA,permB,b):
    edges=set()
    for offset,length,degree in [(0,6,4),(6,n,k)]:
        for i in range(length):
            for j in range(1,degree//2+1):
                edges.add(tuple(sorted((offset+i,offset+(i+j)%length))))
    cross=[(int(permA[(i+i//6)%6]),6+int(permB[i%n])) for i in range(b)]
    assert len(set(cross))==b
    edges.update(cross)
    nb=[[] for i in range(n+6)]
    for i,j in sorted(edges):
        nb[i].append(j);nb[j].append(i)
    return nb,cross
def evolve(p,nb,orders,mem=''):
    p=p.copy()
    H=p.copy()
    steps=np.full(len(p),.1)
    frames=[p[:,:4].copy()]
    path=np.zeros((len(orders),len(p)))
    for t,row in enumerate(orders):
        for i in row:
            if mem and mem==('A' if i<6 else 'B'):
                path[t,i]=memory_update(p,steps,i,nb[i],H[i:i+1],.05)
            else:
                path[t,i]=m.update_single_module(p,steps,i,nb[i],None,6)[1]
        frames.append(p[:,:4].copy())
    assert np.max(abs(m.H@frames[-1]-p))<1e-10
    return np.array(frames),path
def seedrun(seed):
    rng=np.random.default_rng(seed)
    q=m.unit(rng.normal(size=(18,1,4)))
    r=m.unit(rng.normal(size=(2,1,4)))
    x=m.mul(m.mul(q,m.H),np.repeat(r,[6,12],axis=0))
    noise=.18*m.unit(rng.normal(size=(12,6)))
    order=np.stack([rng.permutation(18) for _ in range(128)])
    pa=rng.permutation(6);pb=rng.permutation(12)
    starts={}
    for name,(n,k,noisy,mem) in conditions.items():
        perm=pb[pb<n]
        orders=order[order<n+6].reshape(128,n+6)
        if (n,k) not in starts:
            nb,_=graph(n,k,pa,perm,0)
            f,_=evolve(x[:n+6],nb,orders[:32])
            starts[n,k]=m.H@f[-1]
        p=starts[n,k].copy()
        refs=m.stabilizers(p[[0,6]])[1]
        if noisy:p[6:]=m.rotate(p[6:],noise)
        for b in ([12] if mem else [0,3,12]):
            nb,cross=graph(n,k,pa,perm,b)
            f,path=evolve(p,nb,orders[32:],mem)
            np.savez(D/f'{seed}_{name}_{b}.npz',frames=f,path=path,refs=refs,edges=np.array(cross,dtype=int).reshape(-1,2))
        print(seed,name,flush=True)
if __name__=='__main__':
    for seed in SEEDS:seedrun(seed)
