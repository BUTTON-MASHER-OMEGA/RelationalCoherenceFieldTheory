"""Run from this repository with Python and Phase 4E dependencies."""
import sys, csv, hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[2]/'ops-antigravity/research/lco_phase4e_information'))
import model_dynamics as m
np=m.np
batch=D.parent/'lco-phase4b-composite/batch2081.npz'
X=np.load(batch)['end']
def kind(x):
    return '600' if m.shell_error_600(x)<1e-4 else '32' if m.count_3plus2_signature(x) else '-'
groups={k:[i for i,x in enumerate(X) if kind(x)==k] for k in ('600','32')}
assert list(map(len,groups.values()))==[2,14],groups

def z(p,i,j):
    return np.exp(8*(p[i]@p[j].transpose(0,2,1)-1))

def gradient(p,nb):
    return m.score(p[:5],p[nb[:5]].reshape(5,-1,4),grad=True)[1]

def test(e,start,k,L,held):
    p=start.copy()
    base=e['stack'][0]
    nb=e['stack'][L]
    js=[[j for j in row if (i<5)!=(j<5)] for i,row in enumerate(nb)]
    assert all(len(j)==L for j in js[:5])
    def load():
        return np.mean([z(p,i,js[i]).mean() for i in range(5)])
    a=np.full(24,.1)
    ang=m.sorted_pair_min_angles_deg(p[:5])
    def drift():
        return np.mean((m.sorted_pair_min_angles_deg(p[:5])-ang)**2)**.5
    r={}
    hist=[]
    motion=np.zeros(24)
    flux=np.zeros((2,3))
    if L:
        r['initial']=load()
        assert abs(r['initial']-m.measure_boundary_step(p,e['cross_edges_by_level'][L])[1])<1e-13
    for order in e['order'][:32]:
        for i in order:
            if (held and i<5) or (not L and i>=5): continue
            if js[i]: old=z(p,i,js[i])
            moved,step=m.update_single_module(p,a,i,nb[i],e['basis'][i],6)
            motion[i]+=step
            if moved and js[i]:
                d=z(p,i,js[i])-old
                flux[int(i>=5)]+=np.array([np.maximum(d,0).sum(),np.maximum(-d,0).sum(),
                    np.maximum(d.mean((1,2)),0).sum()*576])/(5*L*576)
        if L:
            g=gradient(p,nb)-gradient(p,base)
            hist.append([load(),np.linalg.norm(g-g.mean(0))/np.sqrt(5)])
    if L:
        r['late'],r['stress']=np.mean(hist[-8:],axis=0)
        r['final']=load()
        for prefix,f in zip(('core','ext'),flux):
            r[prefix+'Up'],r[prefix+'Down'],r[prefix+'LinkUp']=f
            r[prefix+'Net']=f[0]-f[1]
        assert abs(r['final']-r['initial']-r['coreNet']-r['extNet'])<1e-12
    r.update(path=motion[:5].mean(),outside=motion[5:].mean(),same=int(kind(p[:5])==k),drift=drift())
    if held:
        assert np.array_equal(p[:5],start[:5])
    else:
        a.fill(.1)
        for order in e['order'][32:112]:
            for i in order:
                if i<5: m.update_single_module(p,a,i,base[i],e['basis'][i],6)
        r.update(recovered=int(kind(p[:5])==k),end=kind(p[:5]),residual=drift())
    return r

def run():
    rows=[]
    for seed in range(900,916):
        e=m.setup_environment(seed)
        p=m.make_initial_state(e,0)
        a=np.full(24,.1)
        for order in e['order'][112:144]:
            for i in order:
                if i>=5: m.update_single_module(p,a,i,e['stack'][0][i],e['basis'][i],6)
        for k,ids in groups.items():
            idx=ids[(seed-900)%len(ids)]
            x=X[idx][e['core_perm']]
            sign=(-1)**seed
            if sign*m.subset_chirality(x)[2]<0: x=m.qconj(x)
            p[:5]=m.unit(m.mul(m.mul(e['u_core'],x),e['v_core']))
            assert kind(p[:5])==k and sign*m.subset_chirality(p[:5])[2]>0
            iso=test(e,p,k,0,False)
            for L in (1,4):
                for held in (True,False):
                    r=test(e,p,k,L,held)
                    rows.append(dict(seed=seed,core=k,index=idx,links=L,held=int(held),
                        isolated=iso['path'],isoSame=iso['same'],isoRecovered=iso['recovered'],
                        excess=r['path']-iso['path'] if not held else '',**r))
        print(seed,flush=True)
    with (D/'pairs.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,dict.fromkeys(key for row in rows for key in row))
        w.writeheader()
        w.writerows(rows)
    (D/'inputs.sha256').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name+'\n' for f in (batch,Path(m.__file__),Path(__file__))))
if __name__=='__main__':run()
