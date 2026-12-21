from run import *
from itertools import combinations
def weights(x):
    return np.exp(8*((x.reshape(120,4)@x.reshape(120,4).T).reshape(5,24,5,24).transpose(0,2,1,3)-1))
def features(w):
    z=w[~np.eye(5,dtype=bool)].reshape(5,4,24,24)
    v=np.sort(z,axis=-1).var(axis=2)
    # Exploratory binary graph, each vertex points to its best match in each neighbor
    loss=np.array([[24-len(set(a.argmax(1))) for a in row] for row in z])
    return dict(spread=np.sqrt(v.mean()),mean=z.mean(),missing=loss.mean(),**{'local'+str(i):t for i,t in enumerate(np.sqrt(v.mean((1,2))))})
def historical():
    a,p=archive()
    t=pd.read_csv(D/'before.csv')
    assert list(a.modules)==list(t.modules) and list(a.seed)==list(t.seed)
    seen=set()
    for i,r in enumerate(t.itertuples()):
        s=int(str(r.seed)[-4:])
        with np.load(I/f'{r.seed}_{r.graph}_{r.arm}.npz') as f:
            x=m.H@f['frames'][0,list(map(int,r.modules.split('-')))]
        if x.tobytes() not in seen:
            yield 'before',s,i,x,r.before_relaxed
            seen.add(x.tobytes())
        yield 'after',s,i,p[i],r.midpoint
    assert len(seen)==40
def auc(z,key):
    y=z[z.end=='R'][key].values
    n=z[z.end.isin(['T','X'])][key].values
    if not len(y)*len(n):return np.nan
    d=n[:,None]-y
    return ((d>0)+.5*(d==0)).mean()
def stats(name,z):
    return dict(arm=name,n=len(z),**{c:sum(z.end==c) for c in 'RTX?U'},zero=sum(z.spread<1e-10),spread=auc(z,'spread'),local=np.mean([auc(z,'local'+str(j)) for j in range(5)]),mean=auc(z,'mean'),missing=auc(z,'missing'))
def summarize(new):
    a=[dict(arm=k,family=s,index=i,end=y,**features(weights(x))) for k,s,i,x,y in historical()]
    names=[]
    if new:
        for name,p in batches():
            names.append(name)
            f=np.load(name+'.npz')
            assert np.array_equal(f['x'],p)
            for i,(x,y) in enumerate(zip(p,f['labels'])):
                a.append(dict(arm=name,family=i,index=i,end=y,**features(weights(x))))
    t=pd.DataFrame(a)
    t.to_csv('predictions.csv',index=False)
    b=[]
    for k,z in t.groupby('arm',sort=False):
        b.append(stats(k,z))
        if k=='after':b.append(stats('after_nonzero',z[z.spread>=1e-10]))
    if new:b.append(stats('pooled_new',t[t.arm.isin(names)]))
    z=pd.DataFrame(b)
    print(z.round(4).to_string(index=False))
    z.to_csv('metrics.csv',index=False)
    r=pd.DataFrame([stats(k+str(s),u) for (k,s),u in t[t.arm.isin(['before','after'])].groupby(['arm','family'])])
    r.to_csv('families.csv',index=False)
    print(r[['arm','R','spread']].to_string(index=False))
if __name__=='__main__':summarize(True)
