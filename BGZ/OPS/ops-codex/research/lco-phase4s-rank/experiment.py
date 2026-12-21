import os
os.environ['OPENBLAS_NUM_THREADS']=os.environ['MKL_NUM_THREADS']='1'
import numpy as np
import networkx as nx
import sys,csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lco-phase4r-contact'))
from verify import gramstep,coeff,ref,unit,gram
def initial(n):
    r=np.random.default_rng(44000+n)
    a=r.normal(size=(12,n,n));a=a+a.transpose(0,2,1)
    a*=1-np.eye(n)
    a=np.eye(n)+.8*a/np.max(abs(np.linalg.eigvalsh(a)),1)[:,None,None]
    b=gram(unit(r.normal(size=(12,n,n))))
    return np.concatenate([a,b,np.eye(n)[None]])
def mask(n,k,sparse=False):
    if not sparse:return np.broadcast_to(1-np.eye(n),(k,n,n))
    return np.array([nx.to_numpy_array(nx.random_regular_graph(8,n,seed=44100+i),nodelist=list(range(n))) for i in range(k)])
def speed(g,m):
    d=coeff(g,m)@g
    return np.abs(d+d.transpose(0,2,1)).max((1,2))
def run(g,m,h,name,T=24000):
    g=g.copy()
    z=dict(start=g.copy(),mask=m)
    ids=np.arange(len(g));stop=np.full(len(g),T)
    lo=1.;dev=0.
    for t in range(0,T+1,h):
        if t in (0,32,128,512,2048,8192,16000,T):z['t'+str(t)]=g.copy()
        if t%128==0 or t==T:
            lo=min(lo,np.linalg.eigvalsh(g).min())
            dev=max(dev,abs(g.diagonal(axis1=1,axis2=2)-1).max())
            done=speed(g[ids],m[ids])<1e-11
            stop[ids[done]]=t
            ids=ids[~done]
            if not len(ids) or t==T:break
        y=gramstep(g[ids],m[ids],h)
        g[ids]=.5*(y+y.transpose(0,2,1))
    z.update(end=g,stop=stop,lo=lo,dev=dev,speed=speed(g,m))
    np.savez(name+'_'+str(h)+'.npz',**z)
    w=np.linalg.eigvalsh(g)
    print(name,h,'min',lo,'dev',dev,'maxspeed',max(z['speed']),'PR',np.round((g.shape[1]**2/(w*w).sum(1))[[0,-2,-1]],5),'ranks',np.unique((w>w[:,-1:]*1e-6).sum(1),return_counts=True),flush=True)
    return g
if __name__=='__main__':
    for h in [4,2]:
        for n in [5,8,13,24]:
            g=initial(n)
            run(g,mask(n,len(g)),h,'n'+str(n))
        run(g,mask(24,len(g),True),h,'sparse')
