from latency import *
def audit():
    x,b=inputs()
    root=Path('../lco-phase4v-transport')
    m=np.load(root/'mixed.npz');r=np.load(root/'restore48000.npz')
    assert np.allclose(x,m['x0'][23]) and np.array_equal(b[2],m['s0'][23])
    for i in range(2):
        assert np.array_equal(b[i],r['s'][8+9*i])
        nb,sg=graph(b[i]);d=np.empty_like(x)
        grad(x,nb,sg,x[None],0,0,0,sg,d)
        assert np.allclose(d-x*(x*d).sum(1,keepdims=True),field(x[None],b[i][None])[0],atol=1e-15,rtol=0)
    f=np.load(root/'replay0.npz');s=f['s'][-1];nb,sg=graph(s)
    y=delay(f['x'][-1].copy(),nb,sg,1.,160000,0,0,sg,16)
    save('checkA_7_2_0_0_1',y,s,16)
    for arm in [0,1]:
        s=b[arm];nb,sg=graph(s)
        w=delay(x.copy(),nb,sg,1.,50000,0,0,sg,64)[-1]
        for L in [1024,4096]:
            y=delay(w.copy(),nb,sg,1.,100000,L,1,sg,64)
            save(f'warmA_7_{arm}_1_{L}_1',y,s,64)
if __name__=='__main__':audit()
