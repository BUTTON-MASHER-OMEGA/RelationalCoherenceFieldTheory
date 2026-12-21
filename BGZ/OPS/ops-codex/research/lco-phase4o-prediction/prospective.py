from measure import *
import networkx as nx
seeds=range(41600,41632)
def make(s):
    a,b=m.unit(np.random.default_rng(s).normal(size=(2,25,1,4)))
    return m.mul(m.mul(a,m.H),b),[sorted(v) for _,v in sorted(nx.random_regular_graph(8,25,seed=s).adj.items())]
if __name__=='__main__':
    p,g=zip(*(make(s) for s in seeds))
    p=np.array(p)
    k=Kernel(g,p)
    starts={}
    for t in range(513):
        if t in [0,128,512]:
            starts[t]=p[:,:5].copy()
            print(t,flush=True)
        if t<512:p=rotate(p,-2*k.field(rotate(p,-k.field(p))))
    a=[]
    for t,x in starts.items():
        for i,q in enumerate(x):a.append(dict(arm=t,seed=i+41600,**features(weights(q))))
    z=pd.DataFrame(a)
    z.to_csv('prospective.csv',index=False)
    out=[]
    for t,x in starts.items():
        y=np.concatenate([follow(b,4096) for b in np.array_split(x,3)])
        raw,rel=diag(y,[clique(5)]*len(y))
        ll=[label(q) if r<1e-9 else 'U' for q,r in zip(y,rel)]
        out.extend(ll)
        np.savez('test'+str(t)+'.npz',x=x,y=y,raw=raw,relative=rel,labels=ll)
        print(t,''.join(ll),flush=True)
    z['end']=out
    z.to_csv('test.csv',index=False)
    print(pd.DataFrame([stats(t,b) for t,b in z.groupby('arm')]).to_string(index=False))
