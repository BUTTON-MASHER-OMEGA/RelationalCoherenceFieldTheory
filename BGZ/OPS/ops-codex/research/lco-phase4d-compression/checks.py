from measure import *
from control import neighborhood
def read(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f))
def verify():
    out=read('results.csv')
    assert len(out)==952 and all(x['matches']==x['alt']=='0' for x in out)
    assert {len(set(x['t'] for x in out if x['arm']==a)) for a in ARMS}=={34}
    assert shell(points(ref).reshape(5,24,4))<1e-10
    certify(points(ref))
    assert np.max(abs(signature(points(ref).reshape(5,24,4))[i,j]-36))<1e-8
    for seed in range(610,614):
        start=np.load(ROOT/f'{seed}_flat.npz')['p'][0]
        for a in ARMS:
            f=np.load(ROOT/f'{seed}_{a}.npz')
            assert np.array_equal(start,f['p'][0])
            assert np.array_equal(f['log'][:,:2],list(counts(a)))
            for deg in range(4,24):
                g=f['nb'][:,:deg]
                assert all(i in g[j] for i in range(N) for j in g[i])
            assert np.all(f['log'][112:,:2]==[4,6])
            if a.startswith('pulse'):
                assert np.array_equal(np.sum(list(counts(a)),0),np.sum(list(counts(a.replace('pulse','ramp'))),0))
            p=f['p'][-1]
            for hand in [1,-1]:
                v=p*[1,hand,hand,hand]
                h=mul(v[0],v[0,0]*[1,-1,-1,-1])
                diff=mul(h[:,None,None],v[None])@v.transpose(0,2,1)[None]
                num=int(np.sum(diff.max(3).min((1,2))>1-5e-9))
                assert num==shared(p)[int(hand<0)]
    for a in ARMS:
        r=[x for x in out if x['arm']==a]
        print(a,[(t,sum('24' in [x['left'],x['right']] for x in r if int(x['t'])==t)) for t in (0,56,112,192)])
    for source in ['control','random']:
        r=read(source+'.csv')
        assert len(r)==2304
        for arm in ['flat','ramp_both','pulse_both']:
            for seed in range(610,614):
                f=np.load(ROOT/f'{source}_{seed}_{arm}.npz')
                rows=[x for x in r if x['arm']==arm and int(x['seed'])==seed]
                for t in [56,112,192]:
                    p=f[str(t)][:5]
                    assert abs(shell(p)-float(rows[t-1]['shell']))<1e-10
                    if shell(p)<1e-4:certify(p.reshape(120,4))
                    assert alt(signature(p))==int(rows[t-1]['alt'])
                print(source,arm,seed,'first match',next((x['t'] for x in rows if x['match']=='1'),'-'),'last miss',next((x['t'] for x in rows[::-1] if x['match']=='0'),'-'),'end',rows[-1]['match'],rows[-1]['alt'])
    print('PASS')
if __name__=='__main__':verify()
