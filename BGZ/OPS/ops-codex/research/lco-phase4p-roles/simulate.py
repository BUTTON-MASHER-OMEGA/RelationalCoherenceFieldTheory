from pathlib import Path
import sys
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'lco-phase4o-prediction'))
from roles import *
def starts(name):
    if name.startswith('free'):
        out=[]
        for s in range(42000+128*int(name[-1]),42128+128*int(name[-1])):
            a,b=m.unit(np.random.default_rng(s).normal(size=(2,5,1,4)))
            out.append(m.mul(m.mul(a,m.H),b))
        return np.array(out),np.full(128,-1)
    base=np.load(O/'test512.npz')['y'][2]
    n=128 if name=='small' else 64
    rng=np.random.default_rng(42500+n)
    order=np.array([rng.permutation(5) for _ in range(n)])
    a=m.unit(rng.normal(size=(n,5,6)))
    return rotate(base[order],a*(.16 if n==128 else .24)),np.argmax(order==roles(base,'X')[0],axis=1)
def compute(name):
    x,c=starts(name)
    q=x.copy()
    saved={}
    for t in range(129):
        if t in (0,8,32,128):saved['p'+str(t)]=q.copy()
        if t==128:break
        if t==0:k=Kernel([clique(5)]*len(q),q)
        q=rotate(q,-2*k.field(rotate(q,-k.field(q))))
    np.savez(name+'_early.npz',**saved,c=c)
    active=np.arange(len(q))
    for t in range(128,4097):
        if t%32==0:
            g=Kernel([clique(5)]*len(active),q[active]).field(q[active])
            active=active[np.linalg.norm(g-g.mean(1,keepdims=True),axis=2).max(1)>=1e-9]
            if not len(active) or t==4096:break
            k=Kernel([clique(5)]*len(active),q[active])
        u=q[active]
        q[active]=rotate(u,-2*k.field(rotate(u,-k.field(u))))
    raw,rel=diag(q,[clique(5)]*len(q))
    ll=[label(v) if r<1e-9 else 'U' for v,r in zip(q,rel)]
    np.savez(name+'.npz',y=q,raw=raw,rel=rel,ll=ll)
    print(name,t,''.join(ll),flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:compute(name)
