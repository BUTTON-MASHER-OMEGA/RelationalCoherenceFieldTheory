from experiment import *
from contact import step
def pr(x):return x.shape[1]**2/(x*x).sum((1,2))
def summarize():
    out=[]
    for path in sorted(Path('.').glob('*_*.npz')):
        f=np.load(path)
        if 'end' not in f:continue
        assert f['lo']>-1e-10 and f['dev']<1e-11
        x=f['end'];n=x.shape[1];w=np.linalg.eigvalsh(x)
        for i,g in enumerate(x):
            out.append([path.stem,i,f['stop'][i],f['speed'][i],pr(x)[i],sum(w[i]>1e-6*w[i,-1]),abs(g-(n*np.eye(n)-1)/(n-1)).max()])
    with open('summary.csv','w',newline='') as f:
        z=csv.writer(f);z.writerow(['run','index','time_in_stage','gram_speed','participation','numerical_rank','simplex_error']);z.writerows(out)
    for n in (5,8,13,24):
        f=np.load(f'n{n}_2.npz')
        assert np.max(f['speed'])<1e-11 and abs(f['end']-(n*np.eye(n)-1)/(n-1)).max()<1e-5
        q=ref(n) if n!=13 else None
        if q is None:continue
        g=gram(q[None]);c=coeff(g,mask(n,1))[0]
        assert np.max(abs(c@q))<1e-12 and np.max(abs(c-c.T))<1e-12
        w,v=np.linalg.eigh(c)
        basis=v[:,abs(w)>1e-10]
        assert np.max(abs(q.T@basis))<1e-10
        x=unit(np.concatenate([np.repeat(q[None],basis.shape[1],0),basis.T[:,:,None]*1e-5],axis=2))
        y=step(x,1.)
        gain=np.linalg.norm(y[:,:,-1],axis=1)/np.linalg.norm(x[:,:,-1],axis=1)
        a=w[abs(w)>1e-10]
        assert np.max(abs(gain-(1-a+a*a/2)))<1e-9
        print('transverse',n,'grow',sum(gain>1),'shrink',sum(gain<1),'max gain',gain.max())
    for a,b in [('wire_1','wire_2'),('long_16','long_32'),('native_32','native_64')]:
        x,y=[np.load(k+'.npz')['end'] for k in [a,b]]
        print(a,abs(pr(x)-pr(y)).max(),[round(float(np.median(pr(u))),6) for u in np.split(x,len(x)//8)])
    for rank in [3,4,5,8,12,16,23]:
        f=np.load('rank'+str(rank)+'.npz')
        x=gram(f['x']);w=np.linalg.eigvalsh(x)
        print(rank,np.unique((w>w[:,-1:]*1e-6).sum(1)),np.median(pr(x)),sum(f['speed']<1e-9))
if __name__=='__main__':summarize()
