from pathlib import Path
import sys
O=Path(__file__).resolve().parent
sys.path.insert(0,str(O.parent/'lco-phase4n-execution'))
from archive import *
def batches():
    rng=np.random.default_rng(41501)
    left,right=[m.unit(rng.normal(size=(48,5,1,4))) for _ in range(2)]
    axis=m.unit(rng.normal(size=(48,5,3)))
    p=m.mul(m.mul(left,m.H),right[:,:1])
    yield 'free',m.mul(m.mul(left,m.H),right)
    for h in (.16,.32):
        yield str(h),rotate(p,np.concatenate([axis*0,axis*h],axis=2))
def probes():
    x=np.load(D/'match909.npz')['source'].reshape(5,24,4)
    a=m.unit(np.random.default_rng(41502).normal(size=(12,5,6)))
    for h in (.08,.16,.32,.64):
        yield 'X'+str(h),rotate(np.repeat(x[None],12,0),a*h)
def run(name,x):
    y=np.concatenate([follow(b,4096) for b in np.array_split(x,len(x)//12)])
    a,b=diag(y,[clique(5)]*len(y))
    labels=np.array([label(v) if r<1e-9 else 'U' for v,r in zip(y,b)])
    np.savez(name+'.npz',x=x,y=y,raw=a,relative=b,labels=labels)
    print(name,''.join(labels),b.max(),flush=True)
if __name__=='__main__':
    for name,x in list(probes())+list(batches()):run(name,x)
