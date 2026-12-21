from engine import *
import runpy
from itertools import permutations
from scipy.spatial.distance import cdist
def match(x,y):
    # Any orthogonal congruence preserving the partition must send x[0,:4] onto one
    # ordered orthonormal frame in one of the five y modules. Screen every such image.
    assert np.allclose(x[0,:4]@x[0,:4].T,np.eye(4))
    axes=m.H
    pairs=np.abs(axes@axes.T)<1e-8
    frames=np.array([ids for ids in permutations(range(24),4) if all(pairs[ids[a],ids[b]] for a in range(4) for b in range(a))])
    assert len(frames)==1152
    R=x[0,:4].T@y[:,frames].reshape(-1,4,4)
    for i in range(1,5):
        R=R[(x[i,0]@R@y.reshape(120,4).T).max(1)>1-1e-8]
        if not len(R):return None
    best=1.
    for r in R:
        dist=cdist(x.reshape(120,4)@r,y.reshape(120,4))
        ix=dist.argmin(1)
        if len(set(ix))!=120:continue
        if any(len(set(row))!=1 for row in (ix//24).reshape(5,24)):continue
        err=dist.min(1).max()
        if err<best:
            best=err
            cert=dict(R=r,permutation=ix)
    if best<1e-4:return best,cert
def seed909():
    root=D.parent/'lco-phase4g-boundary'
    sys.path.insert(0,str(root))
    return runpy.run_path(str(root/'followup.py'))['p'][:5]
def same(y,x):
    result=match(y,x)
    print('best O4 map',None if result is None else result[0])
    return result
if __name__=='__main__':
    x=seed909()
    v=np.load('shapes_euler.npz')['p'][1]
    result=same(v,x)
    if result:
        np.savez('match909.npz',source=v,target=x,**result[1])
    else:np.savez('match909.npz',source=v,target=x)
    print('distinct control',match(v,np.load(B/'batch2081.npz')['end'][0]))
    g=np.random.default_rng(4909)
    starts=np.repeat(np.stack([x,v]),6,axis=0)
    pert=rotate(starts,.04*m.unit(g.normal(size=(12,5,6))))
    for method,h in [('euler',2.),('mid',2.),('seq',4.)]:
        y=solve(pert,[clique(5)]*12,method,h,1024,'recheck909_'+method)
        print(method,[None if c is None else round(c[0],9) for c in [match(z,x) for z in y]],flush=True)
