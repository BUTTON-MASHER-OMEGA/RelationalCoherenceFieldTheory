from assembly import *
for i in range(4):
    r=np.random.default_rng(43100+i)
    x=unit(r.normal(size=(32,24,4)))
    p=np.concatenate([orient(r,5) for _ in range(4)]+[x[:,20:]],1)
    q=np.concatenate([p,x])
    y,res=relax(q,1.)
    err=np.array([check(g,24) for g in gram(y)])
    np.savez('fresh'+str(i)+'.npz',x=q,y=y,res=res,err=err)
    print(i,np.where(err<1e-4)[0],np.where(res>1e-9)[0],flush=True)
