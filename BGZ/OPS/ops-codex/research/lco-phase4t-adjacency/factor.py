from late import *
from contact import step as factorstep
def replay(h):
    g,m=late()
    w,v=np.linalg.eigh(g)
    x=unit(v*np.sqrt(np.maximum(0,w))[:,None,:])
    count=np.zeros_like(m,dtype=int);dead=np.zeros_like(m)
    rng=[np.random.default_rng(45000+i) for i in range(8)]
    for it in range(int(24000/h)):
        if it%int(256/h)==0:
            for i,q in enumerate(gram(x)):
                events(q,m[i],count[i],dead[i],'birth',rng[i].random((16,4)))
        x=factorstep(x,h,m)
    y=gram(x)
    f=np.load('birth_late.npz')
    print(h,'factor PR',576/(y*y).sum((1,2)),'same graph',np.all(m==f['m'],axis=(1,2)),'maxerr',np.abs(y-f['g']).max(),'near',np.triu(y>.99,1).sum((1,2)),flush=True)
    np.savez('factor'+str(h)+'.npz',g=y,m=m)
for h in [.5,1]:replay(h)
