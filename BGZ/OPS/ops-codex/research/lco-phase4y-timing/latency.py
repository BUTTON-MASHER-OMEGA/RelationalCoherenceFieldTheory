from common import *
def inputs(i=7):
    x,b=initial(i)
    r=np.random.default_rng(49040+i)
    pairs=r.permutation(np.argwhere(np.triu(b[0],1)))[:72]
    s=b[2].copy();z=s.copy();z[pairs[:,0],pairs[:,1]]*=-1
    return x,[s,np.where(z==z.T,s,-s),z]
def graph(s):
    nb=np.array([np.flatnonzero(row) for row in s])
    return nb,np.take_along_axis(s,nb,1)
@njit(fastmath=True)
def dot(a,b):
    t=0.
    for j in range(24):t+=a[j]*b[j]
    return t
@njit(fastmath=True)
def move(a,d,h,out):
    w=dot(a,d)
    for j in range(24):out[j]=(1+h*w)*a[j]-h*d[j]
    scale=1/np.sqrt(dot(out,out))
    for j in range(24):out[j]*=scale
@njit(fastmath=True)
def score1(x,i,nb,s):
    u=0.;v=0.
    for k in range(8):
        w=np.exp(8*(s[i,k]*dot(x[i],x[nb[i,k]])-1))
        u+=w;v+=w*w
    return (u+v)/9-(u/9)**2
@njit(fastmath=True)
def grad(x,nb,s,buf,t,lag,mode,frac,d):
    n=len(buf)
    delays=np.zeros(24);w=np.empty(8)
    if 3<=mode<=5:
        for i in range(24):
            u=score1(x,i,nb,s)
            delays[i]=lag*u/(u+np.exp(-8.))
    means=np.zeros(24)
    if mode==6:
        past=buf[(t-lag)%n] if lag else x
        for i in range(24):
            for k in range(8):
                means[i]+=np.exp(8*(s[i,k]*dot(past[i],past[nb[i,k]])-1))/9
    for i in range(24):
        mu=0.
        for k in range(8):
            j=nb[i,k]
            if mode==0 or (mode==6 and lag==0):q=dot(x[i],x[j])
            elif mode==1 or mode==6:q=dot(buf[(t-lag)%n,i],buf[(t-lag)%n,j])
            elif mode==2:q=dot(x[i],buf[(t-lag)%n,j])
            else:
                a=lag*frac[i,k] if mode==3 else ((delays[i]+delays[j])*.5 if mode==4 else delays[i])
                b=int(a);f=a-b
                p=dot(x[i],x[j]) if b==0 else dot(buf[(t-b)%n,i],buf[(t-b)%n,j])
                q=(1-f)*p+f*dot(buf[(t-b-1)%n,i],buf[(t-b-1)%n,j])
            w[k]=np.exp(8*(s[i,k]*q-1));mu+=w[k]
        for l in range(24):d[i,l]=0.
        for k in range(8):
            j=nb[i,k];a=8/9*s[i,k]*w[k]*(1+2*(w[k]-mu/9))
            if mode==6:a=8/9*s[i,k]*w[k]*(1+2*w[k]-means[i]-means[j])
            b=buf[(t-lag)%n,j] if mode==2 else x[j]
            for l in range(24):d[i,l]+=a*b[l]
@njit(fastmath=True)
def delay(x,nb,s,h,steps,lag,mode,frac,stride,prior=None):
    buf=np.empty((lag+3,24,24))
    for i in range(len(buf)):buf[i]=x
    if prior is not None:
        for k in range(lag+1):buf[-k]=prior[-1-k]
    d=np.empty_like(x);e=np.empty_like(x);y=np.empty_like(x)
    hist=np.empty((steps//stride+1,24,24));hist[0]=x
    for t in range(steps):
        grad(x,nb,s,buf,t,lag,mode,frac,d)
        for i in range(24):move(x[i],d[i],h,y[i])
        # Heun with tangent forces at current and predicted actual times.
        grad(y,nb,s,buf,t+1,lag,mode,frac,e)
        for i in range(24):
            u=dot(x[i],d[i]);v=dot(y[i],e[i])
            for j in range(24):x[i,j]-=h*.5*(d[i,j]-u*x[i,j]+e[i,j]-v*y[i,j])
            r=1/np.sqrt(dot(x[i],x[i]))
            for j in range(24):x[i,j]*=r
        buf[(t+1)%len(buf)]=x
        if (t+1)%stride==0:hist[(t+1)//stride]=x
    return hist
def save(name,y,s,dt):
    g=gram(y);p=np.triu_indices(24,1);a=g[:,p[0],p[1]];live=s[p]!=0
    v=np.sqrt(np.mean(np.diff(a[:,live],axis=0)**2,1))/dt
    b=len(v)//4
    last=np.median(v[-b:]);rat=last/max(1e-18,np.median(v[-2*b:-b]))
    np.savez(name+'.npz',a=a,live=live,s=s,v=v,dt=dt,x=y[-1])
    print(name,'%.3g %.3g'%(last,rat),flush=True)
def case(i,arm,mode,L,h,T=100000,dt=64,tag=''):
    x,b=inputs(i);s=b[arm];nb,signs=graph(s)
    r=np.random.default_rng(54100+i).uniform(.5,1,(24,24));r=np.triu(r,1);r+=r.T
    f=np.take_along_axis(r,nb,1)
    assert h<=L or not L
    y=delay(x.copy(),nb,signs,float(h),int(T/h),int(L/h),mode,f,int(dt/h))
    save(f'{tag}A_{i}_{arm}_{mode}_{L}_{h}',y,s,dt)
if __name__=='__main__':
    for arm in map(int,sys.argv[1:]):
        for L in range(21):case(7,arm,int(L>0),L,1)
        for L in [64,256,1024,4096]:case(7,arm,1,L,2)
