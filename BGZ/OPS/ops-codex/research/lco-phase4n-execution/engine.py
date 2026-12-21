from pathlib import Path
import sys
D=Path(__file__).resolve().parent
J=D.parent/'lco-phase4j-dominance'
I=D.parent/'lco-phase4i-neighborhood'
B=D.parent/'lco-phase4b-composite'
sys.path.insert(0,str(J))
from experiment import m,np
import csv,time
# Neighborhoods are padded with an all-zero dummy entry only in the index array.
class Kernel:
    def __init__(self,nb,p,w=None):
        self.b,self.n=p.shape[:2]
        self.anchor=p.copy()
        self.w=np.zeros((self.b,self.n)) if w is None else np.broadcast_to(w,(self.b,self.n)).copy()
        self.k=max(len(row) for g in nb for row in g)
        self.nodes=np.array([[row+[-1]*(self.k-len(row)) for row in g] for g in nb])
        self.degree=(self.nodes>=0).sum(2)
        self.uniform=self.degree.min()==self.k
    def field(self,p):
        v=p[np.arange(self.b)[:,None,None],self.nodes].reshape(-1,self.k*24,4)
        # Antipodal pairs of the moving cell have identical summed contribution.
        x=p.reshape(-1,24,4)[:,idx]
        z=np.exp(8*(x@v.transpose(0,2,1)-1))
        if not self.uniform:z.reshape(-1,12,self.k,24)[:]*=(self.nodes.reshape(-1,1,self.k,1)>=0)
        den=12*(24*self.degree.ravel()+1)
        avg=z.sum((1,2))/den
        grad=((8/den[:,None,None])*z*(1+2*(z-avg[:,None,None])))@v
        grad-=self.w.reshape(-1,1,1)*self.anchor.reshape(-1,24,4)[:,idx]/12
        return ((x.transpose(0,2,1)@grad).reshape(-1,16)@G).reshape(self.b,self.n,6)
idx=[0,1,2,3,*range(8,16)]
G=m.GEN6.reshape(6,16).T
def rotate(x,t):
    return m.unit(m.rotate(x.reshape(-1,24,4),t.reshape(-1,6))).reshape(x.shape)
def seq(p,K,order,h):
    rows=np.arange(K.b)
    rejects=0
    for j in order.T:
        nodes=K.nodes[rows,j]
        x=p[rows,j]
        v=p[rows[:,None],nodes].reshape(K.b,-1,4)
        z=np.exp(8*(x[:,idx]@v.transpose(0,2,1)-1))
        if not K.uniform:z.reshape(-1,12,K.k,24)[:]*=(nodes[:,None,:,None]>=0)
        den=12*(24*K.degree[rows,j]+1)
        avg=z.sum((1,2))/den
        H=K.anchor[rows,j]
        w=K.w[rows,j]
        grad=((8/den[:,None,None])*z*(1+2*(z-avg[:,None,None])))@v-w[:,None,None]*H[:,idx]/12
        g=(x[:,idx].transpose(0,2,1)@grad).reshape(-1,16)@G
        s=avg+(z*z).sum((1,2))/den-avg**2
        norm2=(g*g).sum(1)
        a=np.full(K.b,float(h))
        active=rows
        for _ in range(20):
            y=rotate(x[active],-g[active]*a[active,None])
            z2=np.exp(8*(y[:,idx]@v[active].transpose(0,2,1)-1))
            if not K.uniform:z2.reshape(-1,12,K.k,24)[:]*=(nodes[active,None,:,None]>=0)
            mu=z2.sum((1,2))/den[active]
            gain=s[active]-(mu+(z2*z2).sum((1,2))/den[active]-mu**2)+w[active]*((y-x[active])*H[active]).sum((1,2))/24
            ok=gain+1e-15>=.05*a[active]*norm2[active]
            win=active[ok]
            p[win,j[win]]=y[ok]
            active=active[~ok]
            if not len(active):break
            rejects+=len(active)
            a[active]*=.5
        assert not len(active)
    return rejects
def solve(p,graphs,method,h,limit,tag,w=None,orders=None,tol=1e-7):
    p=p.copy()
    K=Kernel(graphs,p,w)
    start=time.perf_counter()
    rng=np.random.default_rng(4070)
    bt=0
    log=[]
    for t in range(limit+1):
        if t%32==0 or t==limit:
            res=np.linalg.norm(K.field(p),axis=2).max(1)
            assert np.isfinite(res).all()
            log.append(np.r_[t,res])
            if res.max()<tol or t==limit:break
        if method=='seq':
            o=orders[t] if orders is not None and t<len(orders) else np.argsort(rng.random((K.b,K.n)),axis=1)
            bt+=seq(p,K,o,h)
        else:
            g=K.field(p)
            if method=='mid':g=K.field(rotate(p,-h/2*g))
            p=rotate(p,-h*g)
    np.savez(D/f'{tag}.npz',p=p,log=log,h=h,backtracks=bt)
    print(tag,t,round(time.perf_counter()-start,2),bt,'converged',sum(res<tol),'/ ',len(p),'max',res.max(),flush=True)
    return p
def clique(n):return [[j for j in range(n) if i!=j] for i in range(n)]
def kind(x):
    return 'R' if m.shell_error_600(x)<1e-4 else 'T' if m.count_3plus2_signature(x) else '?'
def group(x):return max(m.discrete_shared_counts(x))
def inputs():
    import pandas as pd
    a=pd.read_csv(I/'regroup.csv')
    a=a[(a.graph=='free')&(a.category=='mixed')&(a.arm.str.count('R')==2)].sort_values('seed')
    starts=[];ends=[];graphs=[];slots=[]
    for r in a.itertuples():
        with np.load(I/f'{r.seed}_free_{r.arm}.npz') as z:
            starts.append(m.H@z['frames'][0]);ends.append(m.H@z['frames'][128])
            graphs.append([sorted(int(j) for e in z['edges'] if i in e for j in e if j!=i) for i in range(25)])
        slots.append(list(map(int,r.modules.split('-'))))
    assert len(a)==8
    return np.array(starts),np.array(ends),graphs,np.array(slots),a
