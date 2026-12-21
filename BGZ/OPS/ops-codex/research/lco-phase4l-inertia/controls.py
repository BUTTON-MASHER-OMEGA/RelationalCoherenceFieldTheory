"""Post hoc crossed preparation and relative link-weight checks."""
from measure import *
def run(seed,arm):
    x,perm,orders,axis=build(seed)
    mixed=arm!='ratio'
    if mixed:
        nb=graph(perm,[4,4])
        p=m.H@np.load(D/f'{seed}_prepared.npz')['live'][0]
        ready=0 if arm=='prepA' else 1
        p[(1-ready)*8:(2-ready)*8]=x[(1-ready)*8:(2-ready)*8]
        links=connect(nb)
    else:
        z=np.load(D/f'{seed}_degree.npz')
        ready=int(np.argmax(z['degrees']))
        nb=graph(perm,z['degrees'])
        p=m.H@z['live'][0]
        links=connect(nb)
        for i in [ready*8,ready*8+4]:
            links[i]=sorted(links[i]+[(i+8)%16]*2)
    mid,steps,f=roll(p,links,orders[44:52])
    end,b,h=roll(mid,nb,orders[52:76])
    live=np.concatenate([f,h[1:]])
    with np.load(D/f'{seed}_degree.npz') as z:
        iso=z['isolated'].copy()
    if mixed:
        for side in [0,1]:
            s=slice(8*side,8*side+8)
            key='prepared' if ready==side else 'fresh'
            iso[:,s]=np.load(D/f'{seed}_{key}.npz')['isolated'][:,s]
    assert np.max(abs(live[0]-iso[0]))<1e-11
    np.savez(D/f'control_{seed}_{arm}.npz',live=live,isolated=iso,steps=steps,recovery=b)
    rows=[]
    for side in [0,1]:
        s=slice(8*side,8*side+8)
        r=[seed,arm,side,side==ready]
        for t in [8,32]:r+=measures(m.H@live[t,s],m.H@iso[t,s])
        rows.append(r)
    return rows
if __name__=='__main__':
    rows=[]
    for seed in SEEDS:
        for arm in ['prepA','prepB','ratio']:rows.extend(run(seed,arm))
    d=pd.DataFrame(rows,columns='seed arm side treated drift8 warp8 geom8 drift32 warp32 geom32'.split())
    d.to_csv(D/'controls.csv',index=False)
    print(d.groupby(['arm','treated']).median().round(5))
    print('per-seed treated less')
    for label,df in [('mixed',d[d.arm!='ratio']),('ratio',d[d.arm=='ratio'])]:
        a=df[df.treated].groupby('seed').mean(numeric_only=True)
        b=df[~df.treated].groupby('seed').mean(numeric_only=True)
        print(label,(a<b).sum().to_dict(),(a-b).median().to_dict())
