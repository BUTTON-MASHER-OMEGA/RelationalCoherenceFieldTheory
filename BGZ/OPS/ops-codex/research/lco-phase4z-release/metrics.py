from release import *
import pandas as pd
def rms(x):return np.sqrt(np.mean(x*x))
def pr(g):return 576/(g*g).sum()
def speed(g,m):return np.sqrt(np.mean(np.diff(g[:,m],axis=0)**2,1))/64
def corr(x,k):
    x=x-x.mean(0)
    return np.sum(x[k:]*x[:-k])/np.sqrt(np.sum(x[k:]**2)*np.sum(x[:-k]**2))
def local(g,s,L):
    u,v=np.array_split(g,2)
    k=L//32
    out=[]
    for i in range(24):
        a=u[:,i,s[i]!=0];b=v[:,i,s[i]!=0]
        lag=max(range(3*k//4,5*k//4+1),key=lambda j:corr(a,j))
        out.append([i,lag*64,corr(b,lag),corr(b,k),corr(b,k//2),rms(b-b.mean(0))])
    return out
rows=[];loc=[];long=[]
for a in range(2):
    base=np.load(f'base{a}.npz')['g']
    for l in (1024,4096):
        f=np.load(root/f'longA_7_{a}_1_{l}_1.npz')
        s=f['s'];m=np.triu(s!=0,1);p=np.triu_indices(24,1)
        z=np.tile(np.eye(24),(len(f['a']),1,1));z[:,p[0],p[1]]=z[:,p[1],p[0]]=f['a']
        loc.extend([[a,l]+r for r in local(z[3125:],s,l)])
        for t in (200000,400000):
            g=np.load(f'off{a}_{l}_{t}.npz')['g'];v=speed(g,m)
            assert np.max(abs(g[0]-z[t//64]))<1e-12
            b=base[(t+400000)//64]
            rows.append([a,l,t,np.median(speed(z[t//64-312:t//64+1],m)),np.median(v[:16]),np.median(v[156:312]),np.median(v[1562:3125]),np.median(v[-1562:]),np.median(speed(z[-1563:],m)),pr(g[0]),pr(g[-1]),pr(b),rms((g[-1]-b)[m]),rms((g[-1]-b)[p]),rms((g[3125]-base[t//64+3125])[p])])
        if Path(f'control{a}.npz').exists() and Path(f'follow{a}_{l}.npz').exists():
            h=np.load(f'follow{a}_{l}.npz');b=np.load(f'control{a}.npz')['g']
            for j in (0,3125,6250):
                c=b[3125+j];d=h['g'][j];e=h['pert'][j]
                long.append([a,l,400000+256*j,rms((c-d)[p]),rms((c-e)[p]),rms((d-e)[p]),pr(d),pr(c),float(h['err']),rms((base[-1]-b[3125])[p])])
for name,values,cols in [('release',rows,'arm lag switch pre first1k at10to20k at100to200k late keptLate pr0 prEnd prBase liveGap gap gap200'),('local',loc,'arm lag node period corr fixed half amp'),('extended',long,'arm lag age gap pertGap split pr basePr stepErr baseErr')]:
    df=pd.DataFrame(values,columns=cols.split());df.to_csv(name+'.csv',index=False)
    if name=='local':print(df.groupby(['arm','lag']).agg({'corr':['min','median','max'],'fixed':'median','half':'median','amp':'min','period':'median'}).to_string())
    else:print(df.to_string(index=False,float_format=lambda x:'%.3g'%x))
