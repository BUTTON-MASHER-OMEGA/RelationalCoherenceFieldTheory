import os
os.environ['OPENBLAS_NUM_THREADS']=os.environ['MKL_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,time
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'lco-phase4v-transport'))
from sim import *
prior=np.load(D.parent/'lco-phase4n-execution'/'shapes_mid.npz')['p']
source=np.load(D.parent/'lco-phase4v-transport'/'replay0.npz')
assert source['ix'][-1]==23
host=source['x'][-1];sign=source['s'][-1]
kinds='RTXUH'
times=[0,128,1024,4096,13104,26208]
def ortho(r,n):
    q,t=np.linalg.qr(r.normal(size=(n,n)))
    return q*np.sign(t.diagonal())
def make(i):
    r=np.random.default_rng(48100+i)
    common=ortho(r,24)[:4]
    ports=np.array([r.choice(24,5,False)+j*24 for j in range(5)]).flatten()
    targets=np.r_[r.permutation(24),r.integers(24)]
    p=prior[5]
    u=np.stack([v@ortho(r,4) for v in p])
    def left(a):
        w,x,y,z=a
        return np.array([[w,-x,-y,-z],[x,w,-z,y],[y,z,w,-x],[z,-y,x,w]])
    h=np.stack([p[0]@left(unit(r.normal(size=4))).T for j in range(5)])
    a=np.stack([prior[5],prior[0],prior[1],u,h]).reshape(5,120,4)
    # shuffle whole module identities and vertices within each module for known roles
    perm=np.concatenate([24*j+r.permutation(24) for j in r.permutation(5)])
    return a[:,perm],common,ports,targets
def phase(i):
    x=host[None]
    for _ in range(i*819):x=step(x,sign[None],2)
    return x[0]
def law(s):
    d=abs(s).sum(1,keepdims=True)+1
    m=abs(s)
    def field1(x):
        z=np.exp(8*(s*(x@x.T)-1))*m
        y=(8/d*z*s*(1+2*z-2*z.sum(1,keepdims=True)/d))@x
        return y-(x*y).sum(1,keepdims=True)*x
    def update(x,h):
        return unit(x-h*field1(unit(x-.5*h*field1(x))))
    return update
def solve(x,s,h,ports=None,targets=None):
    op=law(s)
    states=[];w=[];rates=[]
    for t in range(0,26208+h,h):
        if t in times:states.append(x)
        if ports is not None and t%16==0:
            w.append(np.exp(8*((x[ports]*x[120+targets]).sum(1)-1)))
        if t%64==0:rates.append(x[-24:]@x[-24:].T)
        if t<26208:x=op(x,h)
    return np.array(states),np.array(w),np.array(rates)
def run(i,h):
    st=time.time()
    a,c,p,q=make(i);y=phase(i)
    s=np.zeros((144,144));s[:120,:120]=1-np.eye(120);s[120:,120:]=sign
    s[p,120+q]=s[120+q,p]=1
    x0,b,z=solve(y,sign,h)
    prefix=str(i)+'_'+str(h)
    np.savez(prefix+'host.npz',x=x0,hist=z,p=p,q=q,c=c)
    for name,m in zip(kinds,a):
        x,w,z=solve(np.vstack([m@c,y]),s,h,p,q)
        u=solve(m,s[:120,:120],h)[0]
        np.savez(prefix+name+'.npz',x=x,w=w,hist=z,u=u)
        print(prefix,name,round(time.time()-st,2),flush=True)
if __name__=='__main__':
    for i in sys.argv[2:]:run(int(i),int(sys.argv[1]))
