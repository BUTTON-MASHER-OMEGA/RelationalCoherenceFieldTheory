from pathlib import Path
import sys
D=Path(__file__).resolve().parent
L=D.parent/'lco-phase4l-inertia'
sys.path.insert(0,str(L))
from measure import *
def contact(p,nb,orders,reset):
    p=p.copy()
    steps=np.full(16,.1)
    for row in orders:
        if reset:steps.fill(.1)
        for i in row:m.update_single_module(p,steps,i,nb[i],None,6)
    return p
rows=[]
for seed in range(1700,1716):
    x,perm,o,_=build(seed)
    nb=graph(perm,[4,4])
    order=o[44:52]
    f=roll(x,nb,o[:32])[2]
    starts={t:m.H@f[t] for t in (0,4,32)}
    for reset in (False,True):
        iso={t:contact(p,nb,order,reset) for t,p in starts.items()}
        for t in (0,4):
            for j in [0,1]:
                p=starts[t].copy()
                s=slice(j*8,j*8+8)
                p[s]=starts[32][s]
                mid=contact(p,connect(nb),order,reset)
                for i in [0,1]:
                    s=slice(i*8,i*8+8)
                    rows.append([seed,t,j,i,i==j,reset,*measures(mid[s],iso[32 if i==j else t][s])])
d=pd.DataFrame(rows,columns='seed short side32 side treated reset drift8 warp8 geom8'.split())
d.to_csv(D/'step_check.csv',index=False)
v=pd.read_csv(L/'validation.csv')
print('max reproduction error',np.max(abs(v.drift8.values-d[~d.reset].drift8.values)))
for (t,r),z in d.groupby(['short','reset']):
    for key in ['drift8','warp8']:
        a=z.groupby(['seed','treated'])[key].mean().unstack()
        print(t,r,key,(a[True]<a[False]).sum(),a[False].median(),a[True].median())
