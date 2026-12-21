from analyze import *
def coeff(g,m):
    w=np.exp(8*(g-1))*m
    den=m.sum(2,keepdims=True)+1
    a=8*w*(1+2*(w-w.sum(2,keepdims=True)/den))/den
    return a-np.eye(g.shape[-1])*(a*g).sum(2,keepdims=True)
def normalize(u,g):
    return u/np.sqrt(((u@g)*u).sum(2,keepdims=True))
def gramstep(g,m,h):
    eye=np.eye(g.shape[-1])
    b=normalize(eye-h*.5*coeff(g,m),g)
    c=normalize(eye-h*coeff(b@g@b.transpose(0,2,1),m)@b,g)
    return c@g@c.transpose(0,2,1)
def confirm():
    x,m=init()
    g=gram(x)
    for i in range(32):
        x=step(x,1.,m)
        g=gramstep(g,m,1.)
        if i in [0,7,31]:
            print(i+1,'max gram error',abs(g-gram(x)).max())
            assert np.max(abs(g-gram(x)))<1e-10
    for h in (1.,.5):
        for name in ['mixed','random']:
            f=np.load(name+str(h)+'.npz')
            ids=np.where(f['res']>1e-9)[0]
            y,res=relax(f['y'][ids],h)
            np.savez('extra'+name+str(h)+'.npz',ids=ids,y=y,res=res)
            print(h,name,ids,res,[check(z,24) for z in gram(y)])
        f=np.load('contact'+str(h)+'.npz')
        z=gram(f['b'][64:96])
        print('full recovery distribution',np.bincount([len(pairs(v)&{(i,i+4) for i in range(4)}) for v in z]))
        for name,x in arms():
            a,b=[np.load(name+str(t)+'.npz') for t in [1.,.5]]
            assert ((a['err']<1e-4)==(b['err']<1e-4)).all()
            for q in a['y'][a['err']<1e-4]:
                assert abs(np.sort(q@q.T)-np.sort(ref(24)@ref(24).T)).max()<1e-4
if __name__=='__main__':confirm()
