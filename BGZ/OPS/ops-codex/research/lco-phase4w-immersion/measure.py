from immerse import *
import pandas as pd
inside=np.arange(120)//24
same=(inside[:,None]==inside[None,:])&~np.eye(120,dtype=bool)
cross=inside[:,None]!=inside[None,:]
def rms(v):return np.sqrt((v*v).mean())
def loss(g):
    a=np.exp(8*(g-1))*(1-np.eye(120));return (a.mean(1)+a.var(1)).mean()
def rows(i,h,name,suffix=''):
    pre=str(i)+'_'+str(h)
    base=np.load(pre+'host.npz')
    f=np.load(pre+name+suffix+'.npz')
    x=f['x'];u=f['u'];p=x[:,:120];b=x[:,120:]
    g=gram(p);j=gram(u);hostg=gram(b);hostref=gram(base['x'])
    assert abs(g[0]-j[0]).max()<1e-10
    assert abs(np.linalg.norm(x,axis=2)-1).max()<1e-10
    act=np.diff(f['hist'],axis=0)[:,sign!=0]
    null=np.diff(base['hist'],axis=0)[:,sign!=0]
    for k,t in enumerate(times):
        e=g[k]-g[0];w=g[k]-j[k]
        eig=np.linalg.eigvalsh(p[k].T@p[k])
        values=np.array([g[k][z*24:(z+1)*24,z*24:(z+1)*24] for z in range(5)])
        ref=np.sort(g[0][:24,:24],axis=1)
        shape=np.abs(np.sort(values,axis=2)-ref).max((1,2))
        yield dict(arm=name,trial=i,time=t,h=h,within=rms(e[same]),between=rms(e[cross]),external=rms(w[same]),ext_cross=rms(w[cross]),isolated=rms((j[k]-j[0])[same]),isol_cross=rms((j[k]-j[0])[cross]),shape_rms=rms(np.sort(values,axis=2)-ref),regular=sum(shape<1e-4),score=loss(g[k]),bridge=f['w'][:1+t//16].mean(),outside=1-eig[-4:].sum()/120,pr=120**2/(g[k]**2).sum(),host=rms(hostg[k]-hostref[k]),return_err=rms(hostg[k]-hostg[k-1]) if k>=4 else np.nan,baseline_return=rms(hostref[k]-hostref[k-1]) if k>=4 else np.nan,activity=rms(act[205:])/rms(null[205:]) if k==5 else np.nan)
def main():
    data=pd.DataFrame([r for h in (4,2) for i in range(8) for n in kinds if Path(f'{i}_{h}{n}.npz').exists() for r in rows(i,h,n)])
    data.to_csv('metrics.csv',index=False)
    d=data[data.h==4]
    print(d.groupby(['time','arm'])[['within','between','external','isolated','regular','score','bridge','pr','host','return_err','activity']].median().loc[[128,1024,26208]].round(6).to_string())
    print(d[d.time==26208].groupby('arm').size())
if __name__=='__main__':main()
