from trial import *
from analyze import dist
import pandas as pd
from itertools import combinations
def pattern(x):
    q=x.reshape(-1,4)
    z=(q@q.T).reshape(8,24,8,24).max((1,3))
    return np.degrees(np.arccos(z[np.triu_indices(8,1)].clip(-1,1)))
def measures(x,y):
    g=m.stabilizers(x)[1]
    h=m.stabilizers(y)[1]
    drift=np.mean([dist(u,v) for u,v in zip(g,h)])
    warp=np.sqrt(np.mean([dist(g[i],g[j])**2 for i,j in combinations(range(8),2)]))
    err=np.sqrt(np.mean((pattern(x)-pattern(y))**2))
    return [drift,warp,err]
def read(f):
    seed,arm=f.stem.split('_')
    with np.load(f) as z:
        x=m.H@z['live']
        y=m.H@z['isolated']
        assert np.array_equal(x[0],y[0])
        assert abs(np.linalg.norm(x,axis=-1)-1).max()<1e-10
        rows=[]
        for j in range(2):
            s=slice(8*j,8*j+8)
            response=np.array([measures(x[t,s],y[t,s]) for t in [1,8,32]])
            motion=(z['live_steps']-z['isolated_steps'])[:8,s].sum()/8
            assert m.discrete_shared_counts(y[0,s])[1]==24
            assert m.discrete_shared_counts(y[-1,s])[1]==24
            rows.append([int(seed),arm,j,z['degrees'][j],z['K'][j],z['C'][j],motion,*response.flatten(),m.discrete_shared_counts(x[-1,s])[1]])
        return rows
def tally(d):
    records=[]
    for arm,g in d.groupby('arm'):
        dif=g[g.side==0].set_index('seed').select_dtypes('number')-g[g.side==1].set_index('seed').select_dtypes('number')
        for pred in ['K','C','degree']:
            for y in ['drift8','drift32','warp8','geom8','geom32','motion','drift1']:
                mask=(dif[pred].abs()>1e-8)&(dif[y].abs()>1e-8)
                hits=(dif[pred][mask]*dif[y][mask]<0).sum()
                if not mask.any():continue
                from scipy.stats import binomtest
                ci=binomtest(hits,mask.sum()).proportion_ci()
                records.append([arm,pred,y,hits,mask.sum(),ci.low,ci.high])
    t=pd.DataFrame(records,columns='arm predictor outcome hits total low high'.split())
    t.to_csv(D/'predictions.csv',index=False)
    print(t.pivot(index=['arm','predictor'],columns='outcome',values='hits').to_string())
if __name__=='__main__':
    files=sorted(D.glob('16*.npz'))
    rows=[row for f in files for row in read(f)]
    d=pd.DataFrame(rows,columns=('seed arm side degree K C motion '+' '.join(s+str(t) for t in (1,8,32) for s in ['drift','warp','geom'])+' final_R').split())
    assert len(d)==144
    d.to_csv(D/'measurements.csv',index=False)
    tally(d)
    print(d.groupby(['arm','degree']).median(numeric_only=True).round(5).to_string())
    print(pd.crosstab(d.arm,d.final_R))
    for key in ['K','C','drift8','drift32','warp8','geom8','geom32','motion']:
        a=d.pivot(index=['seed','side'],columns='arm',values=key)
        b=a.prepared-a.fresh
        print(key,'prepared higher',sum(b>0),b.groupby('seed').mean().gt(0).sum(),b.median())
