"""Recompute the observables from the frozen checkpoints, then enumerate joint swaps."""
from run import *
import csv
def chi_check(p):
    # Independent row order, different anchor and double contraction.
    inv=p[:,7:8]*[1,-1,-1,-1]
    def align(g):
        v=g.reshape(-1,4)
        sims=(v@v.T).reshape(len(g),24,len(g),24).max(axis=-1).mean(axis=1)
        return (sims.sum()-sims.trace())/(len(g)*(len(g)-1))
    return align(m.mul(inv,p))-align(m.mul(p,inv))
def stats(seed):
    with np.load(ROOT/f'seed{seed}.npz') as f:data={k:f[k] for k in f.files}
    assert len(data)==40
    rows=[]
    gram=m.H@m.H.T
    for h in (0,1):
        def x(b,k):return data[f'h{h}b{b}_'+k]
        assert np.array_equal(x(0,'initial')[5:],x(1,'initial')[5:])
        a,b=[x(i,'initial')[:5].reshape(120,4) for i in (0,1)]
        assert np.min(np.max(a@b.T,axis=1))>1-1e-12
        for t in (56,112,192):
            assert np.array_equal(x(0,'disconnected'+str(t))[5:],x(1,'disconnected'+str(t))[5:])
        for bit in (0,1):
            assert np.array_equal(x(bit,'late56')[:5],x(bit,'continuous56')[:5])
            assert np.array_equal(x(bit,'late56')[5:],x(bit,'disconnected56')[5:])
            assert m.subset_chirality(x(bit,'initial')[:5])[2]*(-1)**bit>0
            for arm in ARMS:
                for t in (56,112,192):
                    p=x(bit,arm+str(t))
                    assert np.max(abs(p@p.transpose(0,2,1)-gram))<1e-9
                    core=m.measure_core(p[:5])
                    e=m.subset_chirality(p[5:])[2]
                    assert abs(chi_check(p[5:])-e)<1e-12 and abs(chi_check(p[:5])-core['chi'])<1e-12
                    rows.append(dict(seed=seed,mirror=h,bit=bit,arm=arm,t=t,core=core['chi'],ext=e,
                        shell=core['shell_err'],is600=core['is_600'],is32=core['is_3plus2']))
    return rows
def write(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def evaluate(rows):
    out=[]
    signs=2*((np.arange(65536)[:,None]>>np.arange(16))&1)-1
    for arm in ARMS:
        for t in (56,112,192):
            data=[x for x in rows if x['arm']==arm and x['t']==t]
            assert len(data)==64
            for obs in ('core','ext'):
                a=np.array([x[obs] for x in data]).reshape(16,2,2)
                c=np.sign(a)*[1,-1]
                g=c.sum((1,2)).astype(int)
                p=np.mean(abs(signs@g)>=abs(g.sum()))
                delta=abs(a[:,:,0]-a[:,:,1])
                out.append(dict(arm=arm,t=t,read=obs,correct=32+g.sum()/2,raw=16+c[:,0].sum()/2,
                    mirror=16+c[:,1].sum()/2,p=p,positive_clusters=int((g>0).sum()),
                    negative_clusters=int((g<0).sum()),ties=int((g==0).sum()),
                    max_mirror_residual=np.max(abs(a[:,0]+a[:,1,::-1])),
                    mirror_reversals_failed=int((c[:,0]!=c[:,1,::-1]).sum()),
                    median_abs_difference=np.median(delta),pairs_different=int((delta>1e-6).sum()),
                    core600=sum(x['is600'] for x in data),core32=sum(x['is32'] for x in data)))
    return out
if __name__=='__main__':
    hashes=json.loads((ROOT/'run.json').read_text())['hashes']
    for p in [ROOT/'PLAN.md',ROOT/'run.py',SRC/'model_dynamics.py']:
        assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[p.name]
    rows=sum([stats(s) for s in SEEDS],[])
    write('observations.csv',rows)
    out=evaluate(rows)
    write('summary.csv',out)
    for r in out:
        print(r['arm'],r['t'],r['read'],r['correct'],r['p'],r['mirror_reversals_failed'],r['core600'],r['core32'])
