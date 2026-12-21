"""Run the planned search, controls and offline geometry checks."""
import numpy as np, csv
from pathlib import Path
from dynamics import H,mul,points,unit,relax
ROOT=Path(__file__).resolve().parent
phi=(1+5**.5)/2
A=np.array([phi,0,1/phi,1])/2
ref=[H[0]]
for _ in range(4):ref.append(mul(A,ref[-1]))
ref=np.array(ref)
target=np.sort(np.repeat([-1,-phi/2,-.5,-.5/phi,0,.5/phi,.5,phi/2,1],[1,12,20,12,30,12,20,12,1]))
def certify(p):
    p=mul(p[0]*[1,-1,-1,-1],p)
    d=p@p.T
    adj=abs(d-phi/2)<1e-4
    assert np.all(adj.sum(1)==12)
    assert np.all(np.sort(adj.reshape(120,5,24).sum(2),axis=1)==[0,3,3,3,3])
    # Check products and build a nearest-product lookup. Check associativity
    # by comparing the lookup against the exact-template indices below.
    prod=mul(p[:,None,:],p[None,:,:])
    ix=(prod@p.T).argmax(2)
    err=np.linalg.norm(prod-p[ix],axis=-1).max()
    assert err<1e-4
    # Construct an explicit isometry using a base point and a neighbor triangle.
    base=points(ref)
    b=base@base.T
    def frames(d):
        nn=np.flatnonzero(abs(d[0]-phi/2)<1e-4)
        for i in nn:
            for j in nn[abs(d[i,nn]-phi/2)<1e-4]:
                for k in nn[(abs(d[i,nn]-phi/2)<1e-4)&(abs(d[j,nn]-phi/2)<1e-4)]:
                    yield [0,i,j,k]
    src=next(frames(d))
    for frame in frames(b):
        rot=np.linalg.solve(p[src],base[frame])
        per=(p@rot@base.T).argmax(1)
        if len(set(per))<120:continue
        u,_,v=np.linalg.svd(p.T@base[per])
        # choose an orientation-preserving isometry to preserve quaternion products
        if np.linalg.det(u@v)<0:continue
        iso=np.linalg.norm(p@u@v-base[per],axis=1).max()
        if iso<1e-4:break
    else:raise AssertionError('No match')
    assert np.all(adj==(abs(b-phi/2)<1e-4)[per][:,per])
    assert np.all(per[ix]==TABLE[per][:,per])
    # Orbits under left multiplication by a nearest element.
    perm=ix[np.flatnonzero(adj[0])[0]]
    seen=set()
    for i in range(120):
        if i in seen:continue
        orbit=[i]
        for _ in range(9):orbit.append(int(perm[orbit[-1]]))
        assert len(set(orbit))==10 and perm[orbit[-1]]==i
        assert np.all(np.bincount(np.array(orbit)//24,minlength=5)==2)
        assert np.max(np.linalg.norm(p[orbit[:5]]+p[orbit[5:]],axis=1))<1e-4
        seen.update(orbit)
    assert len(seen)==120
    return err,iso
B=points(ref)
TABLE=(mul(B[:,None,:],B[None,:,:])@B.T).argmax(2)
def run():
    rows=[];save={}
    for n in range(2,8):
        rng=np.random.default_rng(4400+n)
        init=unit(rng.normal(size=(32,n,4)))
        if n==5:
            noise=unit(rng.normal(size=(8,n,3)))
            r=np.deg2rad(5)
            kicks=np.concatenate((np.full((8,n,1),np.cos(r)),noise*np.sin(r)),axis=-1)
            init=np.concatenate((init,ref[None],mul(kicks,ref)))
        save[f'start{n}']=init
        order=[rng.permutation(n) for _ in range(160)]
        for k in [0,4,8,16]:
            q,c,l=relax(init,k,order)
            save[f'end{n}_{k}']=q
            for i,p in enumerate(points(q)):
                d=p@p.T
                peak=np.max(d-2*np.eye(len(p)))
                sep=np.degrees(np.arccos(np.clip(peak,-1,1)))
                err=np.max(abs(np.sort(d,axis=1)-target)) if n==5 else None
                match=err is not None and err<1e-4
                prod,iso=certify(p) if match else (None,None)
                rows.append(dict(n=n,k=k,index=i,kind='random' if i<32 else ('exact' if i==32 else 'perturbed'),
                  separation=sep,near_pairs=int(np.sum(np.triu(abs(d-peak)<1e-4,1))),commits=c[i],last=l[i],
                  shell_error=err,match=match,product_error=prod,isometry_error=iso))
            print(n,k,sum(x['match'] for x in rows[-32:]),l.max(),flush=True)
    np.savez_compressed(ROOT/'states.npz',**save)
    with (ROOT/'results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':run()
