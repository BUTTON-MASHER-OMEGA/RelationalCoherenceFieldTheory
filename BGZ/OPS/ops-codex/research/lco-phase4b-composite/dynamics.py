"""Conditional module orientation dynamics. No target geometry in this module."""
import numpy as np
from itertools import product
H=np.vstack((np.eye(4),-np.eye(4),np.array(list(product([.5,-.5],repeat=4)))))
def mul(a,b):
    w,x,y,z=np.moveaxis(a,-1,0)
    s,i,j,k=np.moveaxis(b,-1,0)
    return np.stack((w*s-x*i-y*j-z*k,w*i+x*s+y*k-z*j,w*j-x*k+y*s+z*i,w*k+x*j-y*i+z*s),-1)
R=mul(np.eye(4)[:,None,:],H[None,:,:]).reshape(4,96)
def unit(q):
    return q/np.maximum(1e-30,np.linalg.norm(q,axis=-1,keepdims=True))
def points(q):
    return (q@R).reshape(*q.shape[:-2],-1,4)
def cost(q,p,k,grad=False):
    dots=(p@q[...,None])[...,0]
    if k==0:
        d=dots.reshape(len(q),-1,24)
        ix=d.argmax(2)+24*np.arange(d.shape[1])
        ell=1-np.take_along_axis(dots,ix,axis=1)
    else:
        ell=np.exp(k*(dots-1))
    n=ell.shape[1]+1
    m=ell.sum(1)/n
    score=m+(ell*ell).sum(1)/n-m*m
    if not grad:return score
    coeff=(1+2*(ell-m[:,None]))/n
    if k==0:
        v=-coeff
        p=p[np.arange(len(q))[:,None],ix]
    else:v=coeff*ell*k
    g=(v[:,None,:]@p)[:,0,:]
    return score,g-(g*q).sum(1,keepdims=True)*q

def relax(initial,k,order,sweeps=160):
    q=initial.copy()
    b,n,_=q.shape
    commits=np.zeros(b,int)
    steps=np.full((b,n),.25)
    last=np.zeros(b,int)
    for sw,perm in enumerate(order[:sweeps]):
        before=commits.copy()
        for i in perm:
            p=points(np.delete(q,i,axis=1))
            x=q[:,i].copy()
            s,g=cost(x,p,k,True)
            norm=np.linalg.norm(g,axis=1)
            direction=unit(g)
            step=steps[:,i].copy()
            active=(norm>1e-13)&(step>1e-10)
            for _ in range(24):
                idx=np.flatnonzero(active)
                if not len(idx):break
                a=step[idx,None]
                y=x[idx]*np.cos(a)-direction[idx]*np.sin(a)
                gain=s[idx]-cost(y,p[idx],k)
                ok=gain>np.maximum(2e-15,.05*step[idx]*norm[idx])
                win=idx[ok]
                q[win,i]=unit(y[ok])
                commits[win]+=1
                last[win]=sw+1
                steps[win,i]=np.minimum(.4,1.6*step[win])
                active[win]=False
                step[idx[~ok]]*=.5
            steps[active,i]=.02
            steps[:,i]=np.maximum(steps[:,i],1e-6)
        if np.all(commits==before):break
    return q,commits,last
