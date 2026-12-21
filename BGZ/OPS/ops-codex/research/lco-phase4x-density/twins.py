from pulse import *
# Baseline computed entirely in the original 4-dimensional factor throughout.
def baseline(i,h=1):
    a=make(i)[0]
    t=sorted({p+u for p in [1,8,32,128] for u in [0,8,32,128,512]})
    return dict(zip(t,evolve(a,(1-np.eye(120))[None],t,h)))
if __name__=='__main__':
    for i in range(8):
        b=baseline(i);np.savez('base'+str(i)+'.npz',**{str(t):v for t,v in b.items()})
    b=baseline(0,.5);np.savez('basehalf.npz',**{str(t):v for t,v in b.items()})
    for tol,tag in [(1e-8,'strict'),(1e-5,'trim')]:run(0,tol=tol,tag=tag)
