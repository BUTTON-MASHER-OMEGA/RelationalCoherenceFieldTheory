from predict import *
def historical():
    x=np.stack([np.load(B/'batch2081.npz')['start'][1],np.load(O/'test512.npz')['x'][2]])
    k=Kernel([clique(5)]*2,x)
    data=[]
    for i in range(129):
        if i in [0,8,32,128]:
            for j,q in enumerate(x):
                data.append([j,i,predict(q,-1,None)['single'],label(q)])
        if i!=128:x=rotate(x,-2*k.field(rotate(x,-k.field(x))))
    y=follow(x,4096)
    assert all(label(q)=='X' for q in y)
    z=pd.DataFrame(data,columns=['example','t','pred','shape'])
    z['actual']=[roles(y[i],'X')[0] for i in z.example]
    print(z)
    z.to_csv('known.csv',index=False)
def checks():
    pars=fit()
    rng=np.random.default_rng(45123)
    for name in ['small','large','free0','free1']:
        f=np.load(name+'_early.npz')
        y=np.load(name+'.npz')
        assert np.all(y['rel']<1e-9)
        pred=pd.read_csv(name+'_pred.csv',dtype={'two':str})
        for i,(q,c) in enumerate(zip(f['p0'],f['c'])):
            orig=predict(q,c,pars)
            a=rng.permutation(5)
            v=q[a].copy()@np.linalg.qr(rng.normal(size=(4,4)))[0]
            for b in v:rng.shuffle(b)
            perm=predict(v,int(np.where(a==c)[0][0]) if c>=0 else -1,pars)
            for k in orig:
                assert orig[k]==pred.iloc[i][k]
                if k=='two':assert sorted(a[int(j)] for j in perm[k])==list(map(int,orig[k]))
                else:assert a[perm[k]]==orig[k]
        for t in [0,8,32,128]:
            u=[kind(q) for q,j in zip(f['p'+str(t)],y['ll']) if j=='T']
            print(name,t,u.count('T'),'already T of',len(u))
if __name__=='__main__':
    historical()
    checks()
