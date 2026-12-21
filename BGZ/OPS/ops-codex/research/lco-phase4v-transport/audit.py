from sim import *
import pandas as pd
def stats(f):
    t=f['t']; z=f['rates']
    a=np.median(z[(t>960000)&(t<=1440000)],0)
    b=np.median(z[t>1440000],0)
    return b,b/a
def audit():
    f=np.load('replay0.npz');q=np.load('replay1.npz')
    assert np.array_equal(f['ix'],q['ix']) and f['t'][-1]==q['t'][-1]==1920000
    a,b=stats(f);c,d=stats(q)
    mask=(a>1e-7)&(b>=.8)&(c>1e-7)&(d>=.8)
    z=pd.DataFrame(dict(index=f['ix'],coarse=a,ratio=b,fine=c,fine_ratio=d,passing=mask))
    x=f['snap'][-468:];y=q['snap'][-468:]
    z['refine_max_abs']=abs(x-y).max((0,2))
    z['spread_rms']=np.sqrt(y.var(0).mean(-1))
    # Search for whole-state repeats. Select lag on first half, test on second half.
    for i in range(9):
        s=q['snap'][-900:,i,:]
        def curve(v):
            return np.array([np.sqrt(((v[h:]-v[:-h])**2).mean()/v.var(0).mean()) for h in range(5,151)])
        train=curve(s[:450]);test=curve(s[450:])
        k=train.argmin()
        z.loc[i,'lag']=(5+k)*1024;z.loc[i,'train']=train[k];z.loc[i,'test']=test[k]
    z['score_range']=q['scores'][-468:].ptp(axis=0) if hasattr(q['scores'],'ptp') else np.ptp(q['scores'][-468:],axis=0)
    if Path('restore96000.npz').exists():
        r=np.load('restore96000.npz')
        assert np.array_equal(r['ix'],f['ix'])
        z['restore1'],z['restore2']=r['rates'].reshape(2,-1)
    print(z.to_string(index=False));z.to_csv('continuation.csv',index=False)
if __name__=='__main__':audit()
