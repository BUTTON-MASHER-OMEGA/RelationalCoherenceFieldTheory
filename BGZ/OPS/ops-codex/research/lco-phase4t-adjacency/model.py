from pathlib import Path
import sys
S=Path(__file__).resolve().parent.parent/'lco-phase4s-rank'
sys.path.insert(0,str(S))
from wire import graphs
from experiment import *
def initial24():
    return np.tile(initial(24)[:8],(3,1,1)),graphs().astype(bool)
def score(g,m):
    w=np.exp(8*(g-1))*m
    d=m.sum(-1)+1
    u=w.sum(-1)/d
    return u+(w*w).sum(-1)/d-u*u
def step(g,m,h):
    z=gramstep(g,m,h)
    return (z+z.transpose(0,2,1))*.5
def events(g,m,count,dead,policy,draws,cap=10):
    loss=np.exp(8*(g-1)) if policy=='weight' else 1-g
    birth=drop=0
    if policy in ['literal','weight']:
        count[:]=np.where(m&(loss>.75),count+1,0)
        cut=m&(count>=2)
        dead[cut]=True;m[cut]=False
        drop=int(cut.sum()//2)
    adj=[set(np.flatnonzero(a).tolist()) for a in m]
    if policy=='exchange':
        w=np.exp(8*(g-1))
    for r in draws:
        a=int(r[0]*len(m));p=[a]
        for s in r[1:4 if policy=='exchange' else 3]:
            v=adj[p[-1]]
            if len(p)>1:v=v-{p[-2]}
            if not v:break
            p.append(sorted(v)[int(s*len(v))])
        if len(p)<3 or p[2] in adj[a]:continue
        a,b,c=p[:3]
        if policy=='exchange':
            if len(p)!=4:continue
            d=p[3]
            if d==a or d in adj[b]:continue
            if not all(better(w,i,j,k,adj) for i,j,k in [(a,b,c),(b,a,d),(c,d,a),(d,c,b)]):continue
            for u,v in [(a,b),(c,d)]:
                adj[u].remove(v);adj[v].remove(u);m[u,v]=m[v,u]=False
            drop+=2
            adj[b].add(d);adj[d].add(b);m[b,d]=m[d,b]=True
            birth+=1
        elif dead[a,c] or max(len(adj[a]),len(adj[c]))>=cap or loss[a,c]>=.25:continue
        adj[a].add(c);adj[c].add(a);m[a,c]=m[c,a]=True
        birth+=1
    return birth,drop
def better(w,i,j,k,adj):
    n=len(adj[i])+1
    a=w[i,j];b=w[i,k]
    u=sum(w[i,v] for v in adj[i])/n
    delta=(b-a)/n
    return delta*(1+b+a-2*u-delta)<-1e-14
def evolve(policy,h=1,idx=None,period=256,cap=10,tag='',T=24000):
    g,m=initial24()
    if idx is None:idx=np.arange(len(m))
    g=g[idx];m=m[idx];m0=m.copy()
    rng=[np.random.default_rng(45000+i) for i in idx]
    count=np.zeros_like(m,dtype=int);dead=np.zeros_like(m)
    history=[];snap={};lo=1;dev=0
    for tick in range(round(T/h)+1):
        t=tick*h
        if t in (0,256,512,2048,8192,T):
            snap['g'+str(int(t))]=g.copy()
        if t==T:break
        if t%period==0:
            edits=np.zeros((len(m),2),int)
            if policy!='fixed':
                for i in range(len(m)):
                    edits[i]=events(g[i],m[i],count[i],dead[i],policy,rng[i].random((16,4)),cap)
            assert not m.diagonal(axis1=1,axis2=2).any() and np.array_equal(m,m.transpose(0,2,1)) and not (dead&m).any()
            assert m.sum(2).max()<=cap
            lo=min(lo,np.linalg.eigvalsh(g).min())
            dev=max(dev,np.abs(g.diagonal(axis1=1,axis2=2)-1).max())
            history.append(np.column_stack([edits,m.sum((1,2))/2,576/(g*g).sum((1,2)),score(g,m).mean(1),score(g,m0).mean(1)]))
        if m.any():g=step(g,m,h)
    np.savez(policy+tag+'.npz',g=g,m=m,m0=m0,idx=idx,hist=np.array(history),lo=lo,dev=dev,**snap)
    print(policy,tag,lo,dev,np.round(np.array(history)[:,:,:2].sum(0).mean(0),2),np.round(np.median(576/(g*g).sum((1,2))),4),flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:evolve(name)
