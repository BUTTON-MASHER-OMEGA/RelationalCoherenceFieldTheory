"""Held-out follow-up. Compare 32 to 0 and 32 to 4, with both role assignments."""
from measure import *
def follow(seed):
    x,perm,o,axis=build(seed)
    nb=graph(perm,[4,4])
    _,_,f=roll(x,nb,o[:32])
    starts={t:m.H@f[t] for t in [0,4,32]}
    refs={}
    for t,p in starts.items():
        mid=roll(p,nb,o[44:52])[0]
        refs[t]=[mid,roll(mid,nb,o[52:])[0]]
    data={};rows=[]
    for t in [0,4]:
        for side in [0,1]:
            p=starts[t].copy()
            s=slice(8*side,8*side+8)
            p[s]=starts[32][s]
            mid,_,f=roll(p,connect(nb),o[44:52])
            end,_,h=roll(mid,nb,o[52:])
            data[f't{t}_side{side}']=np.concatenate([f,h[1:]])
            for j in [0,1]:
                idx=slice(8*j,8*j+8)
                twin=refs[32 if side==j else t]
                rows.append([seed,t,side,j,j==side,*measures(mid[idx],twin[0][idx]),*measures(end[idx],twin[1][idx])])
    np.savez(D/f'validation_{seed}.npz',**data)
    return rows
if __name__=='__main__':
    rows=[row for seed in range(1700,1716) for row in follow(seed)]
    d=pd.DataFrame(rows,columns='seed short side32 side treated drift8 warp8 geom8 drift32 warp32 geom32'.split())
    d.to_csv(D/'validation.csv',index=False)
    for t,z in d.groupby('short'):
        for key in ['drift8','warp8','drift32']:
            a=z.groupby(['seed','treated'])[key].mean().unstack()
            b=z.groupby(['seed','side32','treated'])[key].mean().unstack()
            print(t,key,(a[True]<a[False]).sum(),(b[True]<b[False]).sum(),a[False].median(),a[True].median())
