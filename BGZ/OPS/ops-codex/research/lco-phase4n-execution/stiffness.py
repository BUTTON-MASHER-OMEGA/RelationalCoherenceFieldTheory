from checks import *
from scipy.stats import describe
def stiffness():
    fresh=[];prep=[];graphs=[]
    for s in range(1600,1608):
        for arm,store in [('fresh',fresh),('prepared',prep)]:
            with np.load(D.parent/f'lco-phase4l-inertia/{s}_{arm}.npz') as z:
                store.append(m.H@z['live'][0,:8])
                row=z['perm'][0]
        graphs.append([sorted(list(np.roll(row,-j)[[1,2,6,7]])) for j in np.argsort(row)])
    sets={'fresh':np.array(fresh),'legacy32':np.array(prep)}
    for n,h,lim in [('euler',2.,1024),('mid',2.,1024),('seq',4.,512)]:
        sets[n]=solve(sets['fresh'],graphs,n,h,lim,'stiffness_'+n)
    with open('stiffness.csv','w',newline='') as f:
        rows=csv.writer(f)
        rows.writerow(['method','seed','zero_residual','relative_hessian_min','local_symmetric_min'])
        for name,p in sets.items():
            out=np.array([hessian(x,g) for x,g in zip(p,graphs)])
            for i,v in enumerate(out):rows.writerow([name,1600+i,*v])
            print(name,'median',np.median(out,axis=0),'pos',(out>0).sum(0),flush=True)
if __name__=='__main__':stiffness()
