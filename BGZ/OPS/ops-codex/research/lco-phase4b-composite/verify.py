from search import *
from free import score,rotate
from dynamics import cost
import json
def classify(p):
    d=p@p.T
    err=np.max(abs(np.sort(d,axis=1)-target))
    if err>=1e-4:return err,None,None
    prod,iso=certify(p)
    return err,prod,iso
def gradcheck():
    rng=np.random.default_rng(718)
    x=unit(rng.normal(size=(4,4)))
    p=points(unit(rng.normal(size=(4,4,4))))
    v=rng.normal(size=x.shape);v=unit(v-(v*x).sum(1,keepdims=True)*x)
    eps=1e-6
    for k in [0,4,8,16]:
        _,g=cost(x,p,k,True)
        fd=(cost(unit(x+eps*v),p,k)-cost(unit(x-eps*v),p,k))/(2*eps)
        assert np.allclose((g*v).sum(1),fd,atol=1e-8)
    y=points(x[:,None])
    v=unit(rng.normal(size=(4,6)))
    for k,disp in [(8,1),(8,0),(16,1)]:
        _,g=score(y,p,k,disp,True)
        fd=(score(rotate(y,eps*v),p,k,disp)-score(rotate(y,-eps*v),p,k,disp))/(2*eps)
        assert np.allclose((g*v).sum(1),fd,atol=1e-8)
        assert np.allclose(score(y,p,k,disp),cost(x,p,k),atol=1e-12) if disp else True
def verify():
    gradcheck()
    a=json.loads((ROOT/'carrier.json').read_text())
    assert len(a)==24 and all(r['base_edits']==0 and max(r['final_loop_deg'])<1e-8 for r in a)
    s=np.load(ROOT/'states.npz')
    rows=list(csv.DictReader((ROOT/'results.csv').open()))
    assert len(rows)==804
    for r in rows:
        n,k,i=map(int,[r['n'],r['k'],r['index']])
        p=points(s[f'end{n}_{k}'][i])
        assert np.isclose(np.max(p@p.T-2*np.eye(len(p))),np.cos(np.deg2rad(float(r['separation']))))
        if n==5:
            err,prod,iso=classify(p)
            assert (iso is not None)==(r['match']=='True')==(k>0)
            if i<32:assert classify(points(s['start5'][i]))[2] is None
    out=[]
    def check(name,batch,ends):
        for i,modules in enumerate(batch):
            assert np.max(abs(modules@modules.transpose(0,2,1)-H@H.T))<1e-9
            err,prod,iso=classify(modules.reshape(120,4))
            out.append(dict(batch=name,index=i,last=int(ends[i]),shell=err,product=prod,isometry=iso))
    free=np.load(ROOT/'free.npz')
    f=list(csv.DictReader((ROOT/'free.csv').open()))
    for key in ['end8_1','end8_0','end16_1']:
        check(key,free[key],[r['last'] for r in f if key=='end'+r['k']+'_'+r['disp']])
    for seed in (3011,3012,3013,3014,2081):
        b=np.load(ROOT/f'batch{seed}.npz')
        if seed==2081:assert np.array_equal(b['start'],free['start'])
        assert all(classify(p.reshape(120,4))[2] is None for p in b['start'])
        check(str(seed),b['end'],b['last'])
    with (ROOT/'certificates.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
    for name in sorted(set(x['batch'] for x in out)):
        hits=[x['index'] for x in out if x['batch']==name and x['isometry'] is not None]
        print(name,hits)
    print('PASS. Max fit error',max(r['isometry'] or 0 for r in out))
if __name__=='__main__':verify()
