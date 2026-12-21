from experiment import *
from contact import field
def leak():
    x=ref(24)
    a=x@x.T
    g=np.concatenate([np.eye(24)[None],initial(24)[:4]])
    return np.concatenate([(1-e)*a+e*g for e in (1e-3,1e-6,1e-9)])
def factors():
    r=np.random.default_rng(44200)
    for rank in [3,4,5,8,12,16,23]:
        x=unit(r.normal(size=(6,24,rank)))
        start=x.copy()
        for t in range(12000):
            d=field(x)
            if t%64==0 and np.linalg.norm(d,axis=2).max()<1e-9:break
            x=unit(x-2*field(unit(x-d)))
        w=np.linalg.eigvalsh(gram(x))
        np.savez('rank'+str(rank)+'.npz',x=x,start=start,speed=np.linalg.norm(field(x),axis=2).max(1))
        print(rank,np.round(576/(w*w).sum(1),3),np.linalg.norm(field(x),axis=2).max(),flush=True)
if __name__=='__main__':
    for h in [4,2]:
        g=leak()
        run(g,mask(24,len(g)),h,'leak')
    factors()
