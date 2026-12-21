from sim import *
# Matched continuation from exactly the same states at time 384000.
f=np.load('mixed.npz');ix=np.load('replay0.npz')['ix']
x=f['x384000'][ix];s=f['s0'][ix]
orig=np.array([initial(int(i%8))[1][2] for i in ix])
assert np.allclose((s==tr(s))|(s==-tr(s)),True)
other=np.where(s==tr(s),orig,-orig)
a=np.concatenate([orig,other])
assert np.all(a==tr(a))
x=np.tile(x,(2,1,1))
for i in range(96000):
    x=step(x,a,8)
    if i+1 in [48000,96000]:
        d=field(x,a)@tr(x);r=np.sqrt((((d+tr(d))*a)**2).sum((1,2))/192)
        print(i+1,r.reshape(2,-1),flush=True)
        np.savez('restore'+str(i+1)+'.npz',rates=r,x=x,s=a,ix=ix)

