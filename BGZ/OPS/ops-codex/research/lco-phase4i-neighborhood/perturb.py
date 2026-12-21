from scan import *
import time,json
def same(x,hand):
    # Require every pair of modules to match all 24 multipliers within tolerance.
    a=m.stabilizers(x)[hand]
    d,indices=cKDTree(a[0]).query(a)
    if d.max()>1e-4:return False
    # sort corresponding elements by match to module zero
    a=np.take_along_axis(a,np.argsort(indices,axis=1)[:,:,None],axis=1)
    assert np.all(np.sort(indices,axis=1)==np.arange(24))
    from scipy.spatial.distance import pdist
    return all(pdist(v).max()<1e-4 for v in a.transpose(1,0,2))
def check(f):
    s,g,arm=f.stem.split('_')
    final=json.loads(f.read_text())[-1]
    if max(final)!=24:return None
    h=final.index(24)
    with np.load(f.with_suffix('.npz')) as z:
        p=m.H@z['frames'][:129]
        nb=adj(z['edges'].tolist())
    first=129
    for t in range(128,-1,-1):
        if not same(p[t],h):break
        first=t
    assert 0<first<129
    row=[s,g,arm,'LR'[h],first,129-first]
    if 'T' in arm and 'R' in arm:
        rng=np.random.default_rng(int(s)+5000)
        i=rng.integers(25)
        kick=m.unit(rng.normal(size=(1,6)))*.08
        orders=[rng.permutation(25) for _ in range(32)]
        row.append(i)
        for perturb in [False,True]:
            x=p[-1].copy()
            steps=np.full(25,.1)
            if perturb:
                x[i]=m.rotate(x[i:i+1],kick)[0]
                assert not same(x,h)
            last_miss=0
            for t,order in enumerate(orders,1):
                for j in order:m.update_single_module(x,steps,j,nb[j],None,6)
                if not same(x,h):last_miss=t
            row.append(last_miss+1 if last_miss<32 else 0)
    else:row+=['','','']
    return row
if __name__=='__main__':
    rows=[]
    done=set()
    stop=time.time()+650
    while time.time()<stop and len(done)<80:
        for f in sorted(D.glob('*.log')):
            if f in done or time.time()-f.stat().st_mtime<.5:continue
            result=check(f)
            if result:
                rows.append(result)
                print(result,flush=True)
            done.add(f)
        write('alignment.csv',sorted(rows),'seed graph arm hand first duration kicked_slot control_return kick_return')
        if len(done)<80:time.sleep(3)

