from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lco-phase4q-small'))
from pilot import *
def orient(r,n):
    q,t=np.linalg.qr(r.normal(size=(32,4,4)))
    return ref(n)@(q*np.sign(np.diagonal(t,axis1=1,axis2=2))[:,None,:])
def jac(x,mask):
    if mask is None:return field(x)
    w=np.exp(8*(gram(x)-1))*mask
    den=mask.sum(2,keepdims=True)+1
    d=((8/den)*w*(1+2*(w-w.sum(2,keepdims=True)/den)))@x
    return d-(d*x).sum(2,keepdims=True)*x
def step(x,h,m=None):
    return unit(x-h*jac(unit(x-h*.5*jac(x,m)),m))
def relax(x,h):
    x=x.copy()
    ids=np.arange(len(x))
    for i in range(int(16000/h)):
        if i%64==0:
            ids=ids[np.linalg.norm(field(x[ids]),axis=2).max(1)>1e-9]
            if not len(ids):break
        x[ids]=step(x[ids],h)
    return x,np.linalg.norm(field(x),axis=2).max(1)
def init():
    r=np.random.default_rng(43000)
    p=np.concatenate([orient(r,5),orient(r,8)],1)
    b=np.zeros((32,13,13))
    b[:,:5,:5]=1;b[:,5:,5:]=1;b-=np.eye(13)
    s=b.copy()
    for j in range(32):
        u=np.arange(5);v=5+r.permutation(8)[:5]
        s[j,u,v]=s[j,v,u]=1
    return np.concatenate([p,p,p,unit(r.normal(size=p.shape))]),np.concatenate([b,s,np.tile(1-np.eye(13),(64,1,1))])
names=['isolated','five','full','random']
if __name__=='__main__':
    for h in [1.,.5]:
        x,m=init()
        z={'start':x,'mask':m}
        for i in range(1,int(512/h)+1):
            x=step(x,h,m)
            if i*h in [8,32,128,512]:z['t'+str(int(i*h))]=x
        for name,q in [('a',x[:,:5]),('b',x[:,5:])]:
            z[name],z[name+'res']=relax(q,h)
        np.savez('contact'+str(h)+'.npz',**z)
        print(h,z['ares'].max(),z['bres'].max(),flush=True)
