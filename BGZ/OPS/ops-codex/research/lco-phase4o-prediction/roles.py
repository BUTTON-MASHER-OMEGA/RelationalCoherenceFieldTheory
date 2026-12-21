from measure import *
def roles(q,kind):
    w=weights(q).max((2,3))
    np.fill_diagonal(w,0)
    if kind=='X':
        center=int(w.sum(1).argmax())
        w[center]=w[:,center]=0
        pairs=[(i,int(j)) for i,j in enumerate(w.argmax(1)) if i<j and i!=center]
        assert len(pairs)==2
        return center,pairs
    if kind=='T':
        # six strongest intermodule contacts form K3,2
        g=w>np.sort(w.ravel())[-13:-11].mean()
        assert sorted(g.sum(1))==[2,2,2,3,3]
        return tuple(map(int,np.where(g.sum(1)==3)[0]))
def check():
    x=np.load(D/'match909.npz')['source'].reshape(5,24,4)
    center,pairs=roles(x,'X')
    print(center,pairs)
    rows=[]
    for name,p in probes():
        f=np.load(name+'.npz')
        assert np.array_equal(p,f['x'])
        for i,(y,k) in enumerate(zip(f['y'],f['labels'])):
            r=roles(y,k)
            if k=='X':assert match(x,y) is not None
            rows.append(dict(kick=name,index=i,end=k,roles=str(r),same_X=(center,pairs)==r if k=='X' else None,center_in_two=center in r if k=='T' else None,old_pair=r in pairs if k=='T' else None))
    t=pd.DataFrame(rows)
    print(t.groupby(['kick','end']).agg({'index':'count','same_X':'sum','center_in_two':'sum','old_pair':'sum'}))
    t.to_csv('roles.csv',index=False)
    rng=np.random.default_rng(4)
    for q in next(batches())[1]:
        u=weights(q)
        assert np.allclose(features(u)['spread'],features(weights(q@np.linalg.qr(rng.normal(size=(4,4)))[0]))['spread'])
        a=rng.permutation(5)
        v=q[a].copy()
        for b in v:rng.shuffle(b)
        f,g=features(u),features(weights(v))
        assert all(abs(f[k]-g[k])<1e-12 for k in ['spread','mean','missing'])
        assert np.allclose([f['local'+str(i)] for i in a],[g['local'+str(i)] for i in range(5)])
    print('checks pass')
if __name__=='__main__':check()
