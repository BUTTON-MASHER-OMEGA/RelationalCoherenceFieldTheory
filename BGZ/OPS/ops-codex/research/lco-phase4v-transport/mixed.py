import sim
from sim import *
original=initial
def mixed(i):
    x,b=original(i)
    r=np.random.default_rng(49040+i)
    pairs=r.permutation(np.argwhere(np.triu(b[0],1)))
    a=b[2].copy()
    for n in (24,48,72):
        d=a.copy()
        for j,k in pairs[:n]:d[j,k]*=-1
        b.append(d)
    return x,b
if __name__=='__main__':
    sim.initial=mixed
    run([5,6,7],list(range(8)),'mixed',2,4)
