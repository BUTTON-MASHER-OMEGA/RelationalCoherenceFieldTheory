from latency import *
@njit(fastmath=True)
def force(x,a,i,nb,s,d,w):
    u=0.
    for k in range(8):
        w[k]=np.exp(8*(s[i,k]*dot(a,x[nb[i,k]])-1))
        u+=w[k]
    for j in range(24):d[j]=0.
    for k in range(8):
        c=8/9*w[k]*s[i,k]*(1+2*(w[k]-u/9))
        v=x[nb[i,k]]
        for j in range(24):d[j]+=c*v[j]
@njit(fastmath=True)
def sequential(x,nb,s,h,steps,mode,stride,seed):
    np.random.seed(seed)
    hist=np.empty((steps//stride+1,24,24));hist[0]=x
    counts=np.zeros(24,np.int64);order=np.arange(24)
    if mode==1:order=order[::-1].copy()
    d=np.empty(24);w=np.empty(8);y=np.empty(24)
    priority=np.empty(24);alive=np.empty(24,np.bool_)
    for i in range(24):priority[i]=score1(x,i,nb,s)
    for t in range(steps):
        if mode==2:np.random.shuffle(order)
        if mode==4:
            alive[:]=True;n=0
            while n<24:
                old=n
                for i in range(24):
                    if not alive[i]:continue
                    win=True
                    for j in nb[i]:
                        if alive[j] and (priority[j]>priority[i] or (priority[j]==priority[i] and j<i)):win=False;break
                    if win:order[n]=i;n+=1
                for j in range(old,n):alive[order[j]]=False
        for p in range(24):
            i=np.argmax(priority) if mode==3 else order[p]
            counts[i]+=1
            force(x,x[i],i,nb,s,d,w)
            move(x[i],d,h/2,y)
            force(x,y,i,nb,s,d,w)
            u=dot(y,d)
            for j in range(24):x[i,j]-=h*(d[j]-u*y[j])
            a=1/np.sqrt(dot(x[i],x[i]))
            for j in range(24):x[i,j]*=a
            if mode==3:
                priority[i]=score1(x,i,nb,s)
                for j in nb[i]:priority[j]=score1(x,j,nb,s)
        if mode==4:
            for i in range(24):priority[i]=score1(x,i,nb,s)
        if (t+1)%stride==0:hist[(t+1)//stride]=x
    return hist,counts
def bcase(i,arm,mode,h,T=100000,dt=64,tag=''):
    x,b=inputs(i);s=b[arm];nb,signs=graph(s)
    y,c=sequential(x,nb,signs,float(h),int(T/h),mode,int(dt/h),55100+i)
    name=f'{tag}B_{i}_{arm}_{mode}_0_{h}'
    np.savetxt(name+'.counts',c,fmt='%d')
    save(name,y,s,dt)
if __name__=='__main__':
    for arm in [0,1]:
        for mode in range(5):bcase(7,arm,mode,1)
