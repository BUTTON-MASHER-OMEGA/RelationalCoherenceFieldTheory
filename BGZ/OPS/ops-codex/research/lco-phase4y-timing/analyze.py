from screen import *
def diagnostics(p):
    q=metrics(p);f=np.load(p);a=f['a'];dt=int(f['dt'])
    assert np.isfinite(a).all() and np.max(abs(a))<1+1e-11 and np.max(abs(np.diag(f['x']@f['x'].T)-1))<1e-12
    z=a[len(a)//5:];u=z[:len(z)//2];v=z[len(u):]
    live=v[:,f['live']];w=(live-live.mean(0))*np.hanning(len(v))[:,None]
    power=(abs(np.fft.rfft(w,axis=0))**2).sum(1);power[0]=0
    j=power.argmax()
    q.update(file=p.stem,peak_bins=j,peak_share=power[j]/max(power.sum(),1e-30),amp=np.sqrt(v.var(0).mean()),disp=np.sqrt(np.mean((a[-1]-a[0])**2)),tail_pr=np.median(576/(24+2*(v*v).sum(1))))
    if q['amp']<1e-10:return q
    n=len(u);u=u-u.mean(0)
    corr=np.fft.irfft((abs(np.fft.rfft(u,n=2*n,axis=0))**2).sum(1))[:n]
    cs=np.r_[0,np.cumsum((u*u).sum(1))]
    t=np.arange(1,n//3+1)
    d=(cs[-1]-cs[t]+cs[n-t]-2*corr[t])/(n-t)
    idx=np.flatnonzero((d[1:-1]<d[:-2])&(d[1:-1]<=d[2:]))+1
    if len(idx):
        k=t[idx[d[idx].argmin()]]
        q.update(period=k*dt,err=np.sqrt(np.mean((v[k:]-v[:-k])**2))/q['amp'])
    return q
if __name__=='__main__':
    df=pd.DataFrame([diagnostics(p) for p in sorted(Path('.').glob('*_*.npz'))])
    df.to_csv('results.csv',index=False)
    print(df.groupby('track').passing.agg(['sum','size']))
    print(df[df.track.isin(['longA','checkA','midA','settleA','fineA'])][['file','rate','ratio','tail_pr','peak_bins','peak_share','amp','period','err']].round(5).to_string(index=False))
    print(df[df.passing==1].nsmallest(6,'err')[['file','err']])
