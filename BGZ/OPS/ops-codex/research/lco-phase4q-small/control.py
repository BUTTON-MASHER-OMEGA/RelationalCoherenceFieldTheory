import pilot as p
import numpy as np
r=np.random.default_rng(42645)
x=p.start(24)[64:]
a=p.unit(r.normal(size=(32,12,4)))
b=np.concatenate([a,-a],axis=1)
u=r.normal(size=x.shape)
z=x*np.cos(.04)+p.unit(u-(u*x).sum(-1,keepdims=True)*x)*np.sin(.04)
v=p.unit(r.normal(size=(32,24,4)))
p.start=lambda n:np.concatenate([b,z,v])
for h in [1.,.5]:
    import pathlib
    path=pathlib.Path('controls')
    path.mkdir(exist_ok=True)
    import os
    os.chdir(path)
    p.run(24,h,[(name,i,i+32) for name,i in zip(['paired','jitter','free'],[0,32,64])])
    os.chdir('..')
    f=np.load(path/f'24_{h}.npz')
    for i in [0,32,64]:
        m=f['err'][i:i+32]<1e-4
        print(i,m.sum(),flush=True)
