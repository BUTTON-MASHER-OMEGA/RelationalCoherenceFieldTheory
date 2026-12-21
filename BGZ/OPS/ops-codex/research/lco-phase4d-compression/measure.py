"""Offline diagnostics for Phase 4D."""
from cycle import *
import csv,itertools
from analyze import shared
from search import target,certify,ref,points
sets=np.array(list(itertools.combinations(range(24),5)))
i,j=np.triu_indices(5,1)
rows,cols=sets[:,i],sets[:,j]
def signature(p):
    v=p.reshape(-1,4)
    m=(v@v.T).reshape(len(p),24,len(p),24).max((1,3))
    return np.degrees(np.arccos(m.clip(-1,1)))
def shell(p):
    v=p.reshape(120,4)
    return np.max(abs(np.sort(v@v.T,axis=1)-target))
def alt(d):
    mask=abs(d-23.924)<.05
    pairs=np.argwhere(np.triu(abs(d-25.45)<.05,1))
    count=0
    for l,r in pairs:
        for a,b,c in itertools.combinations(np.flatnonzero(mask[l]&mask[r]),3):
            count+=int(max(abs(d[a,b]-32.5),abs(d[a,c]-32.5),abs(d[b,c]-32.5))<.05)
    return count
def overlap(p,nb):
    oth=p[nb].reshape(N,-1,4)
    z=np.exp(8*(p@oth.transpose(0,2,1)-1))
    return float(z.mean()),float(z.var(axis=(1,2)).mean())
def analyze(seed,arm):
    f=np.load(ROOT/f'{seed}_{arm}.npz')
    nb=f['nb'];out=[]
    for t,p in zip(f['time'],f['p']):
        assert np.max(abs(p@p.transpose(0,2,1)-H@H.T))<1e-10
        deg,dim,c,turn=f['log'][t-1] if t else (4,6,0,0)
        g=nb[:,:int(deg)]
        m,var=overlap(p,g);base,bvar=overlap(p,nb[:,:4])
        d=signature(p)
        err=abs(d[rows,cols]-36).max(1)
        best=sets[err.argmin()]
        hits=0
        for five in sets[err<.05]:
            if shell(p[five])<1e-4:
                certify(p[five].reshape(120,4));hits+=1
        L,R=shared(p)
        out.append(dict(seed=seed,arm=arm,t=t,degree=deg,axes=dim,moves=c,turn=turn,
            mean=m,variance=var,total=m*24*deg,base=base,basevar=bvar,
            min_contact=d[np.arange(N)[:,None],g].min(),best_max_deg=err.min(),
            best=' '.join(map(str,best)),matches=hits,alt=alt(d),left=L,right=R,
            repeats=int(np.sum(np.triu(d<.05,1)))))
    return out
def save(rows,name):
    with (ROOT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    out=[]
    for seed in range(610,614):
        for arm in ARMS:out+=analyze(seed,arm)
    save(out,'results.csv')
    print(len(out),sum(x['matches'] for x in out),sum(x['alt'] for x in out))
    for a in ARMS:
        print(a,'min',round(min(x['best_max_deg'] for x in out if x['arm']==a),2))
        for t in (56,192):
            data=[x for x in out if x['arm']==a and x['t']==t]
            print(t,np.round([np.mean([x[k] for x in data]) for k in ['mean','base','best_max_deg','total']],6),[(x['left'],x['right']) for x in data])
