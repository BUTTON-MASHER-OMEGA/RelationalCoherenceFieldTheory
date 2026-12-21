"""Post hoc intervention on right symmetry. No precontact, matched left quaternions."""
from archive import *
rng=np.random.default_rng(41170)
left=m.unit(rng.normal(size=(24,5,1,4)))
right=m.unit(rng.normal(size=(24,5,1,4)))
axis=m.unit(rng.normal(size=(24,5,3)))
def apply(r):
    return m.mul(m.mul(left,m.H),r)
shared=apply(right[:,:1])
starts=[shared,rotate(shared,np.concatenate([np.zeros_like(axis),axis*.08],axis=2)),apply(right)]
out=[]
for name,x in zip(['common','perturbed','independent'],starts):
    print(name,flush=True)
    y=np.concatenate([follow(block) for block in np.array_split(x,2)])
    np.savez('direct_'+name+'.npz',x=x,y=y)
    a,b=diag(y,[clique(5)]*len(y))
    for j in range(len(y)):
        out.append([name,j,group(x[j]),kind(x[j]),group(y[j]),label(y[j]),a[j],b[j],m.shell_error_600(y[j])])
table=pd.DataFrame(out,columns='arm index initial_shared initial final_shared final raw relative shell'.split())
table.to_csv('direct.csv',index=False)
print(pd.crosstab(table.arm,table.final),table.relative.max())
print(pd.crosstab(table.arm,table.initial_shared))
