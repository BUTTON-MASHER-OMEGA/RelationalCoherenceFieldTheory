from run import D,m,np,csv
def check():
    e=m.setup_environment(930)
    p=m.make_initial_state(e,0)
    x=p[:1]
    nb=p[e['stack'][4][0]].reshape(1,-1,4)
    s,g=m.score(x,nb,grad=True)
    eps=1e-5
    fd=np.array([((m.score(m.rotate(x,h),nb)-m.score(m.rotate(x,-h),nb))/(2*eps))[0] for h in eps*np.eye(6)])
    assert np.allclose(fd,g[0],atol=1e-10,rtol=1e-6),(fd,g)
    print('gradient max absolute error',abs(fd-g[0]).max())
def summarize():
    rows=list(csv.DictReader((D/'pairs.csv').open()))
    assert len(rows)==128
    rng=np.random.default_rng(407)
    draws=rng.integers(0,16,(20000,16))
    out=[]
    for L in ('1','4'):
        for held in ('1','0'):
            sel=[r for r in rows if r['links']==L and r['held']==held]
            a,b=[[r for r in sel if r['core']==k] for k in ('600','32')]
            for group in (a,b):
                assert [int(r['seed']) for r in group]==list(range(900,916))
                assert all(int(r['isoSame'])*int(r['isoRecovered']) for r in group)
                for r in group:
                    assert abs(float(r['coreNet'])+float(r['extNet'])+float(r['initial'])-float(r['final']))<1e-12
                    if held=='1':assert float(r['path'])==float(r['coreUp'])==0
            print(L,held)
            for key in ('initial late stress outside extUp extNet' if held=='1' else 'late coreUp coreDown coreNet coreLinkUp extNet isolated excess drift same recovered residual').split():
                x,y=[np.array([float(r[key]) for r in group]) for group in (a,b)]
                d=y-x
                lo,hi=np.quantile(d[draws].mean(1),[.025,.975])
                out.append([L,held,key,x.mean(),y.mean(),d.mean(),lo,hi,sum(d>0)])
                print(key,' '.join('%.5g'%v for v in out[-1][3:]))
            if held=='0':
                for group in (a,b): print([r['end'] for r in group])
    with (D/'summary.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('links held metric mean600 mean32 delta32minus600 lo hi greater32'.split())
        w.writerows(out)
if __name__=='__main__':
    check()
    summarize()
