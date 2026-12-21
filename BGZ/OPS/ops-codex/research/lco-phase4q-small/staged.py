from pilot import *
import pilot
from pathlib import Path
r=np.random.default_rng(42784)
Path('staged').mkdir(exist_ok=True)
os.chdir('staged')
first=unit(r.normal(size=(96,8,4)))
pilot.start=lambda n:first.copy()
a=unit(r.normal(size=(32,12,4)))
b=np.concatenate([a,-a],axis=1)
u=r.normal(size=b.shape)
v=b*np.cos(.04)+unit(u-(u*b).sum(-1,keepdims=True)*b)*np.sin(.04)
for h in [1.,.5]:
    pilot.start=lambda n:first.copy()
    run(8,h,[('initial',0,96)])
    x=np.load(f'8_{h}.npz')['x'].reshape(32,24,4)
    pilot.start=lambda n:np.concatenate([x,v])
    run(24,h,[('staged',0,32),('noisy pairs',32,64)])
