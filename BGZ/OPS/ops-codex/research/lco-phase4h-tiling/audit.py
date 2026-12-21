from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull
from itertools import combinations
D=Path(__file__).resolve().parent
X=np.load(D.parent/'lco-phase4b-composite/batch2081.npz')['end']
def angles(x):
    p=x.reshape(-1,4)
    h=ConvexHull(p)
    q=h.equations[:,:4]/-h.equations[:,4:]
    assert np.all((abs(q@p.T-1)<1e-9).sum(1)==4)
    i,j=np.array(sorted(set(e for t in h.simplices for e in combinations(sorted(t),2)))).T
    a=np.degrees(np.arccos(-(p[i]*p[j]).sum(1)))
    t=np.array(sorted(set(e for t in h.simplices for e in combinations(sorted(t),3))))
    i,j,k=np.vstack([np.roll(t,r,axis=1) for r in range(3)]).T
    u,v=[p[l]-(p[l]*p[i]).sum(1)[:,None]*p[i] for l in [j,k]]
    b=np.degrees(np.arccos(-(u*v).sum(1)/np.linalg.norm(u,axis=1)/np.linalg.norm(v,axis=1)))
    return a,[b[i==l] for l in range(120)]
def gaps(cells):
    vals=np.sort(np.concatenate(cells))
    groups=np.split(vals,1+np.flatnonzero(np.diff(vals)>.002))
    low,high=np.array([(g[0],g[-1]) for g in groups]).T
    # Include straight angles for a facet interior through an edge.
    low,high=np.r_[low,180],np.r_[high,180]
    choices=[x[x>max(110,360-4*low.min()+0.1)] for x in cells]
    assert all(len(x) for x in choices)
    targets=360-np.concatenate(choices)
    assert 4*low.min()>targets.max()
    d=targets.copy()
    l=r=np.array([0.])
    for n in range(1,4):
        l=(l[:,None]+low).ravel()
        r=(r[:,None]+high).ravel()
        keep=l<=targets.max()+10
        l,r=l[keep],r[keep]
        if not len(l):break
        order=np.argsort(l)
        left=l[order]
        right=np.maximum.accumulate(r[order])
        idx=np.searchsorted(left,targets,side="right")
        before=targets-np.r_[-np.inf,right][idx]
        after=np.r_[left,np.inf][idx]-targets
        d=np.minimum(d,np.minimum(before,after))
        # Sums beyond the pruning cutoff are at least 10 degrees away.
        d=np.minimum(d,10.)
    return np.maximum.reduceat(d,np.cumsum([0]+list(map(len,choices[:-1]))))
def projection(x):
    p=x.reshape(-1,4)
    h=ConvexHull(p)
    q=h.equations[:,:4]/-h.equations[:,4:]
    # Eye beyond facet zero, strictly beneath every other supporting plane.
    eye=1.04*p[0]
    assert p[0]@eye>1 and max(p[1:]@eye)<1
    ray=q-eye
    z=eye+ray*((1-eye@p[0])/(ray@p[0]))[:,None]
    assert abs(z@p[0]-1).max()<1e-10 and (z@p.T).max()<1+1e-10
    y=z@np.linalg.svd(p[:1])[2][1:].T
    volumes=np.array([ConvexHull(y[(h.simplices==i).any(1)]).volume for i in range(120)])
    assert volumes.min()>0
    return abs(volumes[1:].sum()/volumes[0]-1)

if __name__=='__main__':
    from collections import Counter
    pool=[]
    print('sample,ridges,min4,max4,wide4,min3,blocked3,margin3,relative_volume_error')
    for s,x in enumerate(X):
        a,b=angles(x)
        d=gaps(b)
        error=projection(x)
        assert error<1e-9 and min(d)>0
        if len(a)==768:
            pool.extend(b)
            assert a.min()>119.99999 and sum(a>120.01)==744
            p=x.reshape(-1,4)
            c=Counter(e for t in ConvexHull(p).simplices for e in combinations(sorted(t),2))
            assert all(c[e]==4 for e,v in zip(sorted(c),a) if v<120.01)
            hept=[v for e,v in zip(sorted(c),a) if c[e]==7]
            assert len(hept)==24 and min(hept)>144.16 and max(hept)<144.18
        print(s,len(a),a.min(),a.max(),sum(a>120.01),min(map(min,b)),sum(d>0),min(d),error,sep=',')
    d=gaps(pool)
    assert len(pool)==1680 and min(d)>.0035
    np.savetxt(D/'pooled_margins.csv',d,header='obstruction_lower_bound_degrees',comments='')
