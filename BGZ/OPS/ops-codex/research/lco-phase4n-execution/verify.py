from tables import *
from checks import check
import hashlib
def verify():
    check()
    meta=np.load('match909.npz')
    R=meta['R']
    assert np.max(abs(R@R.T-np.eye(4)))<1e-11
    ix=meta['permutation']
    assert sorted(ix)==list(range(120))
    assert all(len(set(row//24))==1 for row in ix.reshape(5,24))
    print('max 909 error',np.linalg.norm(meta['source'].reshape(-1,4)@R-meta['target'].reshape(-1,4)[ix],axis=1).max())
    assert np.linalg.norm(meta['source'].reshape(-1,4)@R-meta['target'].reshape(-1,4)[ix],axis=1).max()<2e-6
    print('det map',np.linalg.det(R))
    df=pd.read_csv('stability.csv')
    assert len(df)==9 and df.largest_singular.max()<1 and df.radius_change.max()<1e-7
    a=pd.read_csv('before.csv')
    assert len(a)==80 and a.before_relative.max()<1e-9 and a.relative.max()<1e-9
    assert (a[a.full==24].midpoint=='R').sum()==40
    direct=pd.read_csv('direct.csv')
    assert len(direct)==72 and direct.relative.max()<1e-9
    for n in ('network','five','dominance'):
        t=pd.read_csv(n+'.csv')
        assert len(t)==dict(network=40,five=216,dominance=120)[n]
    z=pd.read_csv('inertia.csv')
    assert len(z)==192
    w=pd.read_csv('stiffness.csv')
    assert len(w)==40
    records=[]
    for stage in ['shapes','neighborhood','contact']:
        for name,h,n in cases():
            z=np.load(stage+'_'+name+'.npz')
            y=z['p']
            assert np.isfinite(y).all() and abs(m.H@y[:,:,:4]-y).max()<1e-10
            assert abs(np.linalg.norm(y,axis=-1)-1).max()<1e-11
            log=z['log']
            records.append((stage,name,h,int(log[-1,0]),int(z['backtracks']),np.max(log[-1,1:]),np.sum(log[-1,1:]<1e-7)))
    pd.DataFrame(records,columns=['stage','method','h','steps','backtracks','raw_max','raw_pass']).to_csv('solver.csv',index=False)
    print(pd.read_csv('solver.csv').to_string(index=False))
    for stage in ['shapes','neighborhood','contact']:
        a=load(stage,'mid');b=load(stage,'half')
        e=np.array([abs(x.reshape(-1,4)@x.reshape(-1,4).T-y.reshape(-1,4)@y.reshape(-1,4).T).max() for x,y in zip(a,b)])
        print('midpoint refinement, max labeled Gram error',stage,'median',np.median(e),'max',max(e),'>1e-4',sum(e>1e-4))
    full=np.load('direct_common.npz')['x']
    fld=Kernel([clique(5)]*len(full),full).field(full)
    print('supplied common right residual at START',np.abs(fld[:,:,3:]).max())
    assert np.abs(fld[:,:,3:]).max()<1e-12
    print('verified')
if __name__=='__main__':verify()
