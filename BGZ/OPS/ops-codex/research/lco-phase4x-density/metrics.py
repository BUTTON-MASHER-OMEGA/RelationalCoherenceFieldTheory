from pulse import *
import pandas as pd
idx=np.arange(120)//24
same=(idx[:,None]==idx[None,:])&~np.eye(120,dtype=bool)
cross=idx[:,None]!=idx[None,:]
def rms(a):return np.sqrt((a*a).mean(1))
def metrics(i,tag='main'):
    f=np.load(tag+str(i)+'.npz')
    base=np.load('base'+('half' if tag=='half' else str(i))+'.npz')
    x=gram(f['x'][:,:120]);b=f['b']
    assert np.isfinite(b).all() and np.abs(np.linalg.norm(b,axis=4)-1).max()<1e-10
    err=0.
    for l,p in enumerate(f['t']):
        for k,t in enumerate(f['post']):
            a=b[k,l]
            g=gram(a)
            ref0=gram(base[str(t+p)])
            if k==0:
                err=max(err,abs(gram(f['y'][l,:,:120])-g).max())
            all0=abs(g[:5]-ref0).max((1,2))
            g[:5]=ref0
            e=g-x
            alt=g-np.tile(ref0,(len(modes),1,1))
            vals=g.reshape(-1,5,24,5,24)
            v=np.stack([vals[:,j,:,j,:] for j in range(5)],axis=1)
            cells=np.max(abs(np.sort(v,axis=-1)-np.sort(x[0,:24,:24],axis=1)),axis=(2,3))
            sorted_err=np.abs(np.sort(g,axis=2)-np.sort(x,axis=2)).max((1,2))
            eig=np.linalg.eigvalsh(g)
            pr=14400/(g*g).sum((1,2))
            for j in range(len(x)):
                yield dict(phase=i,arm=kinds[j%5],links=modes[j//5],pulse=p,post=t,elapsed=p+t,pr=pr[j],outside=1-eig[j,-4:].sum()/120,rank=(eig[j]>eig[j,-1]*1e-6).sum(),retained_rank=f['r'][l,j] if j>=5 else 4,maxerr=abs(e[j]).max(),rms=np.sqrt(np.mean(e[j]**2)),within=np.sqrt(np.mean(e[j][same]**2)),between=np.sqrt(np.mean(e[j][cross]**2)),added=np.sqrt(np.mean(alt[j]**2)),regular=sum(cells[j]<1e-4),signature=sorted_err[j],baseline_error=all0[j] if j<5 else None)
    print(tag,i,'reduction max',err)
def report():
    t=pd.DataFrame([r for i in range(8) for r in metrics(i)])
    t.to_csv('trials.csv',index=False)
    q=t[(t.arm=='R') & (t.links!='0')]
    print(q.groupby(['pulse','links']).median(numeric_only=True).shape)
    for k in ['pr','rms','retained_rank']:
        print(q.pivot_table(index=['pulse','post'],columns='links',values=k,aggfunc='median').round(4).to_string() if k!='retained_rank' else q.pivot_table(index='pulse',columns='links',values=k,aggfunc='median'))
    print('Final',t[(t.post==512)&(t.links!='0')].groupby('arm')[['pr','rms','regular','signature']].min())
    print('zero',t[(t.post==512)&(t.links=='0')].groupby('arm')[['pr','rms','regular','signature','baseline_error']].median())
    print('recovery')
    for k,thr in [('maxerr',1e-4),('rms',.01)]:
        m=t[t.links!='0'].pivot_table(index=['arm','phase','links','pulse'],columns='post',values=k)
        print(k,(m[0]>thr).sum(),((m[0]>thr)&(m[512]<thr)).sum(),((m[0]>thr)&(m.iloc[:,1:].min(axis=1)<thr)).sum())
    for tag in ['half','strict','trim']:
        if Path(tag+'0.npz').exists():
            u=pd.DataFrame(list(metrics(0,tag)))
            u.to_csv(tag+'.csv',index=False)
            print(tag,u[(u.arm=='R')&(u.post==512)].pivot(index='pulse',columns='links',values='pr').round(3))
if __name__=='__main__':report()
