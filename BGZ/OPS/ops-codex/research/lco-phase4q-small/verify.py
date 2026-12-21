from pilot import *
for folder,n in [('.',5),('.',8),('.',24),('controls',24),('staged',8),('staged',24)]:
    a,b=[np.load(f'{folder}/{n}_{h}.npz') for h in [1.,.5]]
    for f in [a,b]:
        assert np.isfinite(f['x']).all() and max(f['res'])<=1e-9
        assert abs(np.linalg.norm(f['x'],axis=2)-1).max()<1e-12
        for q in f['x'][f['err']<1e-4]:
            assert abs(np.sort(q@q.T)-np.sort(ref(n)@ref(n).T)).max()<1e-4
    print(folder,n,'changed',sum((a['err']<1e-4)!=(b['err']<1e-4)))
    if n==24 and folder!='controls':
        g=gram(a['x'][64:] if folder=='.' else a['x'][:32])
        count=sum(np.max(abs(g[:,i:i+8,i:i+8]-gg),axis=(1,2))<1e-4 for i,gg in zip([0,8,16],[ref(8)@ref(8).T]*3 if folder=='.' else [gram(np.load('staged/8_1.0.npz')['x'][j::3]) for j in range(3)]))
        print('intact original groups',np.bincount(count,minlength=4))
for n in [5,8,24]:
    q=start(n)[0];v=unit(np.ones((1,4)))[0];v-=q[0]*(q[0]@v)
    def cost(t):
        z=np.exp(8*(q[1:]@unit(q[0]+t*v)-1))
        return z.sum()/n+(z*z).sum()/n-(z.sum()/n)**2
    assert abs((cost(1e-6)-cost(-1e-6))/2e-6-field(q[None])[0,0]@v)<1e-8
print('verified')
