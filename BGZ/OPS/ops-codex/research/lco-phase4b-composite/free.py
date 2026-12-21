"""Exploratory unrestricted rigid SO(4) rotations via skew generators."""
import numpy as np
from dynamics import mul,unit,H
from search import ROOT,target
import csv
basis=np.eye(4)
gen=np.stack([mul(a,basis) for a in basis[1:]]+[mul(basis,a) for a in basis[1:]])
def rotate(p,t):
    x=t.reshape(-1,2,3)
    r=np.linalg.norm(x,axis=2,keepdims=True)
    q=np.concatenate([np.cos(r),np.sinc(r/np.pi)*x],axis=2)
    return mul(mul(q[:,0,None],p),q[:,1,None])
def score(p,others,k,disp,grad=False):
    z=np.exp(k*(p@others.transpose(0,2,1)-1))
    N=p.shape[1]*(others.shape[1]+1)
    mean=z.sum((1,2))/N
    s=mean+disp*((z*z).sum((1,2))/N-mean*mean)
    if not grad:return s
    g=(k/N*z*(1+2*disp*(z-mean[:,None,None])))@others
    return s,((p.transpose(0,2,1)@g).reshape(-1,16)@gen.reshape(6,16).T)
def optimize(start,order,k,disp):
    p=start.copy()
    b=len(p)
    last=np.zeros(b,int)
    steps=np.full((b,5),.1)
    for sw,perm in enumerate(order):
        moved=False
        for i in perm:
            x=p[:,i].copy()
            oth=np.delete(p,i,axis=1).reshape(b,96,4)
            s,g=score(x,oth,k,disp,True)
            direction=unit(g)
            norm=np.linalg.norm(g,axis=1)
            idx=np.flatnonzero(norm>1e-13)
            a=steps[:,i].copy()
            for _ in range(24):
                if not len(idx):break
                y=rotate(x[idx],-direction[idx]*a[idx,None])
                delta=s[idx]-score(y,oth[idx],k,disp)
                ok=delta>np.maximum(2e-15,.05*a[idx]*norm[idx])
                win=idx[ok]
                if len(win):
                    moved=True
                    p[win,i]=unit(y[ok])
                    last[win]=sw+1
                    steps[win,i]=np.clip(1.6*a[win],1e-6,.4)
                idx=idx[~ok]
                a[idx]*=.5
        if not moved:break
    return p,last
def main():
    rng=np.random.default_rng(2081)
    q=unit(rng.normal(size=(16,5,2,4)))
    start=mul(mul(q[:,:,0,None],H),q[:,:,1,None])
    order=[rng.permutation(5) for _ in range(160)]
    data={'start':start}
    rows=[]
    for k,disp in [(8,1),(8,0),(16,1)]:
        p,last=optimize(start,order,k,disp)
        data[f'end{k}_{disp}']=p
        v=p.reshape(-1,120,4)
        d=v@v.transpose(0,2,1)
        err=np.max(abs(np.sort(d,axis=2)-target),axis=(1,2))
        sep=np.rad2deg(np.arccos((d-2*np.eye(120)).max((1,2))))
        print(k,disp,sum(err<1e-4),np.round(sep,4),last,flush=True)
        for i in range(len(p)):
            rows.append(dict(k=k,disp=disp,index=i,sep=sep[i],shell_error=err[i],last=last[i]))
    np.savez_compressed(ROOT/'free.npz',**data)
    with (ROOT/'free.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
