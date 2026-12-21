from summarize import *
def check():
    f=np.load('fixed.npz')
    assert np.array_equal(f['g'],np.load(S/'wire_1.npz')['end'])
    r=np.random.default_rng(49001)
    for g,m in zip(*initial24()):
        adj=[set(np.flatnonzero(a)) for a in m]
        w=np.exp(8*(g-1))
        for i in range(24):
            j=r.choice(list(adj[i]));k=r.choice(list(set(range(24))-adj[i]-{i}))
            a=m.copy();a[i,j]=a[j,i]=False;a[i,k]=a[k,i]=True
            assert better(w,i,j,k,adj)==(score(g,a)[i]-score(g,m)[i]<-1e-14)
    for name in arms:
        f=np.load(name+'.npz')
        assert np.all(96+np.cumsum(f['hist'][:,:,0]-f['hist'][:,:,1],axis=0)==f['hist'][:,:,2])
        if name=='exchange':assert np.all(f['m'].sum(2)==8)
        u=np.load(name+'_half.npz')
        assert np.array_equal(f['m'][u['idx']],u['m'])
    for name in ['birth','weight']:
        f=np.load(name+'_late.npz')
        between=abs(ref(24)@ref(24).T)==.5
        assert np.all(between[None].repeat(8,axis=0)[f['m']&~f['m0']]==(name=='weight'))
    for h in [1,.5]:
        y=np.load('factor'+str(h)+'.npz')['g']
        assert not np.triu(y>.99,1).any()
        z=np.load('one'+str(h)+'.npz')['g']
        print(h,'one link medians',[np.median(576/(a*a).sum((1,2))) for a in np.split(z,2)])
    print('verified')
if __name__=='__main__':check()
