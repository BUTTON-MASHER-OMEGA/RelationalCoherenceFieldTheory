from analyze import *
f=[np.load('fresh'+str(i)+'.npz') for i in range(3)]
idx=[43,62,45]
x=np.array([a['x'][j] for a,j in zip(f,idx)])
targets=[pairs(a['y'][j]@a['y'][j].T) for a,j in zip(f,idx)]
out=[]
for t in range(16001):
    if t%8==0:
        finished=True
        for i,g in enumerate(gram(x)):
            ok=check(g,24)<1e-4
            finished=finished and ok
            out.append(dict(trial=i,time=t,mutual=len(pairs(g,3)&targets[i]),strict=len(pairs(g)&targets[i]),regular=int(ok)))
        if finished:break
    x=step(x,1.)
write('paths',out)
for i in range(3):
    rows=[r for r in out if r['trial']==i]
    print(i,rows[0],[(k,max([r['time'] for r in rows if r[k]!=n],default=-8)+8) for k,n in [('mutual',12),('strict',12),('regular',1)]])
