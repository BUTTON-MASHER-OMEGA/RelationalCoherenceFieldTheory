from analyze import *
rows=[]
for s in SEEDS:
    g=np.random.default_rng(s+21000)
    orders=np.stack([g.permutation(18) for _ in range(64)])
    for arm in ('memA','memB','mutual','size'):
        with np.load(D/f'{s}_{arm}_12.npz') as z:
            p=m.H@z['frames'][-1]
            A,B=z['refs']
            nb,_=graph(12,4,np.arange(6),np.arange(12),0)
            for i,j in z['edges']:
                nb[i].append(j);nb[j].append(i)
            frames,_=evolve(p,[sorted(x) for x in nb],orders)
        y=m.H@frames[-1]
        r=m.stabilizers(y)[1]
        aa,ab=np.mean([[dist(x,A),dist(x,B)] for x in r[:6]],0)/dist(A,B)
        ba,bb=np.mean([[dist(x,A),dist(x,B)] for x in r[6:]],0)/dist(A,B)
        rows.append([s,arm,aa,ab,ba,bb,m.discrete_shared_counts(y)[1]])
d=pd.DataFrame(rows,columns='seed arm AA AB BA BB R'.split())
d.to_csv(D/'release.csv',index=False)
print(pd.crosstab(d.arm,d.R))
print(pd.crosstab(d.arm,np.where(d[['AA','BA']].max(axis=1)<.2,'A',np.where(d[['AB','BB']].max(axis=1)<.2,'B','-'))))
print(d[d.arm=='mutual'].round(3))
