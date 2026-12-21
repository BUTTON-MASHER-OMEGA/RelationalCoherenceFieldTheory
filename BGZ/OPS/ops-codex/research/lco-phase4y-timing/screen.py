import numpy as np
from pathlib import Path
import pandas as pd
def metrics(p):
    a,i,arm,m,l,h=p.stem.split('_')
    f=np.load(p);v=f['v'];b=len(v)//4;dt=int(f['dt'])
    r=np.median(v[-b:]);prev=np.median(v[-2*b:-b])
    q=dict(track=a,seed=int(i),arm=int(arm),mode=int(m),lag=int(l),h=float(h),t=len(v)*dt,rate=r,ratio=r/max(prev,1e-20),passing=int(r>1e-7 and r>=.8*prev),pr=576/np.sum((f['x']@f['x'].T)**2))
    if p.with_suffix('.counts').exists():
        c=np.loadtxt(p.with_suffix('.counts'));q.update(min_count=c.min(),max_count=c.max(),untouched=sum(c==0))
    return q
if __name__=='__main__':
    df=pd.DataFrame([metrics(p) for p in Path('.').glob('*_*.npz')]).sort_values(['track','seed','arm','mode','lag'])
    df.to_csv('screen.csv',index=False)
    print(df.groupby(['track','arm','mode']).agg({'rate':['min','max'],'passing':['size','sum']}).to_string())
    print(df[df.passing==1].iloc[:20,:10].to_string(index=False))
