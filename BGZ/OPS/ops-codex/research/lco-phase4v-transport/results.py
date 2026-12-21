from sim import *
import pandas as pd
labels=names+['25pct','50pct','75pct']
def parity(s):
    a=nx.from_numpy_array(abs(s))
    cycles=nx.cycle_basis(a)
    hol=np.array([np.prod([s[u,v] for u,v in zip(q,q[1:]+q[:1])]) for q in cycles])
    pref=hol*np.array([(-1)**len(q) for q in cycles])
    return int((hol==-1).sum()),int((pref==-1).sum())
def report(tag):
    f=np.load(tag+'.npz')
    t,z=f['t'],f['z']; assert np.isfinite(z).all()
    out=[]
    for i,(s,x,s0) in enumerate(zip(f['s384000'],f['x384000'],f['s0'])):
        j=f['arms'][i//len(f['ids'])]
        run=f['ids'][i%len(f['ids'])]
        a,b=parity(s) if j<4 else (-1,-1)
        assert np.max(abs(np.diag(x@x.T)-1))<1e-12
        row=dict(arm=labels[j],id=run,negative_cycles=a,frustrated_cycles=b,changed_edges=(s!=s0).sum()//2)
        for T in [48000,384000]:
            u=z[t==T,i][0]
            for k,v in zip(['live','max','global','score','pr','dot'],u):row[k+str(T)]=v
            prev,last=[np.median(z[(t>a*T)&(t<=b*T),i,0]) for a,b in [(.5,.75),(.75,1)]]
            row['ratio'+str(T)]=last/prev
            row['candidate'+str(T)]=int(last>1e-7 and last/prev>=.8)
        row['point_rms']=np.sqrt((field(x[None],s[None])**2).sum()/24)
        row['late_delta']=np.max(abs(x@x.T-gram(f['x288000'][i])))
        out.append(row)
    return out
if __name__=='__main__':
    t=pd.DataFrame(sum([report(k) for k in ['main','directed','mixed'] if Path(k+'.npz').exists()],[]))
    t.to_csv('runs.csv',index=False)
    print(t.groupby('arm')[['negative_cycles','frustrated_cycles','live48000','live384000','ratio384000','late_delta','point_rms','pr384000']].median().to_string())
    print(t.groupby('arm')[['candidate48000','candidate384000']].sum())
    for a,b in [('main','refine'),('directed','refdir')]:
        x,y=np.load(a+'.npz'),np.load(b+'.npz')
        ix=[8*i+j for i in range(len(x['arms'])) for j in (0,1)]
        print(a,'refinement',np.max(abs(gram(x['x384000'][ix])-gram(y['x384000']))),np.all(x['s384000'][ix]==y['s384000']))
