from pulse import *
import pandas as pd
d=pd.read_csv('trials.csv',dtype={'links':str})
assert len(d)==6400
for i in range(8):
    f=np.load(f'main{i}.npz')
    assert f['s'][20,:120,120:].sum()==25
    g=f['y'][2,20:25]
    for j,n in enumerate(kinds):
        q=np.load(W/f'short{i}{n}live.npz')['x'][4]
        assert abs(q-g[j]).max()<1e-10
print('40 CPU matches at time 32')
for name in ['half','strict','trim']:
    z=pd.read_csv(name+'.csv',dtype={'links':str})
    print(name,len(z[(z.post==512)&(z.links!='0')&(z.rms<.01)]))
v=d[d.arm=='R']
print('rms32',v[(v.pulse==32)].groupby(['links','post']).rms.median().unstack())
print('pr32',v[(v.pulse==32)&(v.post==512)].groupby('links').pr.agg(['min','max']))
print('initial threshold',v[(v.links!='0')&(v.post==0)].groupby(['links','pulse']).rms.apply(lambda x:sum(x<.01)).unstack())
for t in [0,8,32,128,512]:
    a=d[(d.post==t)&(d.links!='0')]
    print('closest',t,a.pivot(index=['links','pulse','phase'],columns='arm',values='rms').idxmin(axis=1).value_counts().to_dict())
print('fixed time',v[v.elapsed==129].groupby(['links','pulse']).rms.median().unstack())
print('baseline errors',v[v.links=='0'].groupby('pulse').baseline_error.max())
