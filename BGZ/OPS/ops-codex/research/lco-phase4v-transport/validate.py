from sim import *
def verify():
    r=np.random.default_rng(48428)
    x=np.array([initial(0)[0]]*5)
    s=np.array(initial(0)[1]);g=gram(x)
    # Validate each point gradient on that point's own local loss.
    err=0.
    for j in range(24):
        u=np.zeros_like(x);u[:,j]=unit(r.normal(size=(5,24)))
        deriv=(score(gram(unit(x+1e-6*u)),s)[:,j]-score(gram(unit(x-1e-6*u)),s)[:,j])/2e-6
        err=max(err,abs(deriv-(field(x,s)*u).sum((1,2))).max())
    assert err<1e-9
    def coeff(g):
        w=abs(s)*np.exp(8*(s*g-1));a=8*s*w*(1+2*w-2*w.sum(2,keepdims=True)/9)/9
        return a-np.eye(24)*(a*g).sum(2,keepdims=True)
    def norm(a):return a/np.sqrt(((a@g)*a).sum(2,keepdims=True))
    def gs(g):
        b=norm(np.eye(24)-coeff(g))
        c=norm(np.eye(24)-2*coeff(b@g@tr(b))@b)
        return c@g@tr(c)
    gauge=r.choice([-1,1],size=(5,24,1));sg=s*gram(gauge)
    y=x*gauge
    for t in range(64):
        g=gs(g);x=step(x,s,2);y=step(y,sg,2)
    print('derivative, Gram, gauge errors',err,abs(g-gram(x)).max(),abs(gram(y)*sg-s*gram(x)).max())
    assert np.max(abs(g-gram(x)))<1e-10 and np.max(abs(y-x*gauge))<1e-12
    # Independent recomputation of bilateral score deltas, including order.
    for i in range(8):
        q,b=initial(i);q=q[None];a=b[2][None].copy()
        for _ in range(16):q=step(q,a,2)
        v=gram(q)[0];base=a[0].copy();got=base.copy()
        n=edit(v,got,np.random.default_rng(48000+i));j=0
        for p,k in np.random.default_rng(48000+i).permutation(np.argwhere(np.triu(base!=0,1))):
            new=base.copy();new[p,k]*=-1;new[k,p]*=-1
            if ((score(v,new)-score(v,base))[[p,k]]<-1e-14).all():base=new;j+=1
        assert n==j and np.array_equal(got,base)
    print('editable score check passed')
if __name__=='__main__':verify()
