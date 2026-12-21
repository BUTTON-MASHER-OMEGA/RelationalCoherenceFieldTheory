from experiment import *
def graphs():
    x=ref(24);g=x@x.T
    native=(np.abs(g-.5)<1e-8).astype(float)
    assert np.all(native.sum(1)==8)
    # a connected bipartite 8-regular graph
    b=np.zeros((24,24))
    for i in range(12):b[i,12+(i+np.arange(8))%12]=1
    return np.concatenate([mask(24,8,True),np.tile(native,(8,1,1)),np.tile(b+b.T,(8,1,1))])
if __name__=='__main__':
    g=np.tile(initial(24)[:8],(3,1,1))
    m=graphs()
    for h in [2,1]:
        y=run(g,m,h,'wire')
        run(y,m,16*h,'long',384000)
