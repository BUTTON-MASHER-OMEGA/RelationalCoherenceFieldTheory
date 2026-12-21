"""Check actual displacement in the earlier 0 vs 32 test with two gradient-flow grids."""
from engine import *
sys.path.insert(0,str(D.parent/'lco-phase4l-inertia'))
from trial import build,graph,connect
from measure import measures
import pandas as pd
def run():
    rows=[]
    for seed in range(1700,1716):
        x,perm,o,_=build(seed)
        nb=graph(perm,[4,4])
        z=np.load(D.parent/f'lco-phase4l-inertia/validation_{seed}.npz')
        starts=np.stack([m.H@z[f't0_side{j}'][0] for j in [0,1]])
        graphs=[connect(nb),connect(nb),nb,nb]
        p0=np.concatenate([starts,starts])
        K=Kernel(graphs,p0)
        for method,h in [('euler',2.),('mid',2.),('mid',1.)]:
            p=p0.copy()
            for _ in range(int(64/h)):
                g=K.field(p)
                if method=='mid':g=K.field(rotate(p,-h*.5*g))
                p=rotate(p,-h*g)
            for role in (0,1):
                for side in (0,1):
                    s=slice(8*side,8*side+8)
                    rows.append([seed,method,h,role,side,role==side,*measures(p[role,s],p[role+2,s])])
    d=pd.DataFrame(rows,columns='seed method step prepared side treated drift warp angles'.split())
    d.to_csv('inertia.csv',index=False)
    for key,data in d.groupby(['method','step']):
        w=data.groupby(['seed','treated']).drift.mean().unstack()
        print(key,int((w[True]<w[False]).sum()),w.median().to_dict())
if __name__=='__main__':run()
