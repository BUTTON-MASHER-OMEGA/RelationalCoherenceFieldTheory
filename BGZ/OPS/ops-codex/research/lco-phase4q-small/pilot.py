"""Pilot using the 4E contact law on individual unit modes. No rigid modules."""
import os
os.environ['OPENBLAS_NUM_THREADS']=os.environ['MKL_NUM_THREADS']='1'
import numpy as np
from itertools import product,combinations
import csv
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def ref(n):
    if n==5:return np.linalg.eigh(np.eye(5)-.2)[1][:,1:]*(5/4)**.5
    a=np.vstack((np.eye(4),-np.eye(4)))
    return a if n==8 else np.vstack((a,np.array(list(product([-1.,1.],repeat=4)))/2))
def start(n):
    r=np.random.default_rng(42600+n)
    x=np.tile(ref(n),(16,1,1))
    z=[x]
    for h in [.16,.4]:
        u=r.normal(size=x.shape)
        z.append(x*np.cos(h)+unit(u-(u*x).sum(-1,keepdims=True)*x)*np.sin(h))
    z.append(unit(r.normal(size=(32,n,4))))
    if n==24:
        frames=np.linalg.qr(r.normal(size=(32,3,4,4)))[0]
        z.append((ref(8)@frames).reshape(32,24,4))
    return np.concatenate(z[1:])
def gram(x):return x@x.transpose(0,2,1)
def field(x):
    n=x.shape[1]
    w=np.exp(8*(gram(x)-1))*(1-np.eye(n))
    d=((8/n)*w*(1+2*(w-w.mean(2,keepdims=True))))@x
    return d-(d*x).sum(2,keepdims=True)*x
def check(g,n):
    if n==5:return np.abs(g-(np.eye(5)*1.25-.25)).max()
    # test one orthonormal frame, signed axes and all remaining hypercube vertices
    for a in combinations(np.where(abs(g[0])<1e-4)[0],3):
        ix=[0,*a]
        if np.max(abs(g[np.ix_(ix,ix)]-np.eye(4)))>1e-4:continue
        dist=np.abs(g[:,ix][:,None,:]-ref(n)[None]).max(2)
        ids=dist.argmin(1)
        if len(set(ids))==n:return np.max(abs(g-ref(n)[ids]@ref(n)[ids].T))
    return 1.
def run(n,h,arms=None):
    x=start(n)
    active=np.arange(len(x))
    for s in range(int(16000/h)+1):
        q=x[active];d=field(q)
        if s%64==0:
            mask=np.linalg.norm(d,axis=2).max(1)>1e-9
            active=active[mask];q=q[mask];d=d[mask]
            if not len(active):break
        if s==int(16000/h):break
        x[active]=unit(q-h*field(unit(q-h*d/2)))
    res=np.linalg.norm(field(x),axis=2).max(1)
    err=np.array([check(g,n) for g in gram(x)])
    np.savez(f'{n}_{h}.npz',x=x,res=res,err=err)
    for arm,a,b in arms or [('light',0,16),('heavy',16,32),('random',32,64),('frames',64,len(x))]:
        if a>=b:continue
        ok=res[a:b]<=1e-9
        print(n,h,arm,sum((err[a:b]<1e-4)&ok),b-a,'unresolved',sum(~ok),'max',res[a:b].max(),flush=True)
if __name__=='__main__':
    for h in [1.,.5]:
        for n in [5,8,24]:run(n,h)
