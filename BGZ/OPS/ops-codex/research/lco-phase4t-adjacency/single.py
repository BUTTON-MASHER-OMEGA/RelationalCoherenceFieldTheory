from late import *
from contact import step as factorstep
g,m=late()
target=np.where(np.abs(ref(24)@ref(24).T)==.5,-.5,1.)
m=np.tile(m,(2,1,1))
for i,b in enumerate(m):
    a=np.argwhere(np.triu((target==(1 if i<8 else -.5))&(~b)&(b@b),1))
    u,v=a[np.random.default_rng(46000+i%8).integers(len(a))]
    assert (b[u]&b[v]).any()
    b[u,v]=b[v,u]=True
qm=np.broadcast_to(target,m.shape)
print('exact within-group rank-two speed',speed(qm,m)[:8])
w,v=np.linalg.eigh(g)
for h in [1,.5]:
    x=np.tile(unit(v*np.sqrt(np.maximum(w,0))[:,None,:]),(2,1,1))
    for it in range(int(24000/h)):x=factorstep(x,h,m)
    y=gram(x)
    print(h,'one-link PR',np.round(576/(y*y).sum((1,2)),4),'near',np.triu(y>.99,1).sum((1,2)),flush=True)
    np.savez('one'+str(h)+'.npz',g=y,m=m)

