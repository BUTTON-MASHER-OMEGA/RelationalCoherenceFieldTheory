from release import *
a,l=map(int,sys.argv[1:])
nb,s=graph(inputs()[1][a])
v=np.load(f'off{a}_{l}_400000.npz')['initial']
u=unit(np.random.default_rng(390+a).normal(size=v.shape))
p=np.linalg.svd(v,full_matrices=False)[2][:3]
w=unit(v+1e-8*u)
t=lambda z:z-(z*v).sum(1,keepdims=True)*v
inner=unit(t((u@p.T)@p))*np.linalg.norm(t(u),axis=1,keepdims=True)
z=unit(v+1e-8*inner)
assert np.max(abs(np.linalg.norm(w-v,axis=1)-np.linalg.norm(z-v,axis=1)))<1e-14
def advance(x,h,T):return delay(x.copy(),nb,s,float(h),T//h,0,0,s,256//h)
y=advance(z,1,400000)
q=advance(y[-1],4,1600000)
np.savez(f'inner{a}_{l}',g=gram(q))
