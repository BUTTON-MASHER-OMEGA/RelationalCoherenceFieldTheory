from measure import *
from rigid import tr
def check():
    rows=[]
    for i in range(8):
        a,c,p,q=make(i)
        assert len(set(p))==25 and len(set(q))==24 and np.all(np.bincount(p//24)==5)
        for j,n in enumerate(kinds):
            z=np.load(f'short{i}{n}live.npz')['x']
            iso=a[j].copy()
            op=law(1-np.eye(120))
            for t in range(32):iso=op(iso,1)
            g=gram(z[4:5,:120])[0];ini=a[j]@a[j].T;twin=iso@iso.T
            assert abs(ini-gram(z[:1,:120])[0]).max()<1e-10
            ri=np.load(f'rigid{i}_4{n}.npz')['x'][:,:120]
            assert abs((gram(ri)-ini)[:,same]).max()<1e-10
            br=np.mean([np.exp(8*((y[p]*y[120+q]).sum(1)-1)).mean() for y in z[:5]])
            rows.append(dict(arm=n,i=i,start=loss(ini),at32=loss(g),within32=rms((g-ini)[same]),between32=rms((g-ini)[cross]),iso32=rms((twin-ini)[cross]),induced32=rms((g-twin)[cross]),within_induced=rms((g-twin)[same]),bridge5=br))
    d=pd.DataFrame(rows);d.to_csv('early.csv',index=False);print(d.groupby('arm').median().round(6).to_string())
    print('best',d.pivot(index='i',columns='arm',values='induced32').idxmin(axis=1))
    t=pd.read_csv('metrics.csv')
    assert len(t)==270
    print(t[(t.time==26208)&(t.h==4)][['activity','regular','pr','return_err']].agg(['min','max']))
    print('late h2',t[(t.time==26208)&(t.h==2)][['arm','pr','score','regular']])
if __name__=='__main__':check()
