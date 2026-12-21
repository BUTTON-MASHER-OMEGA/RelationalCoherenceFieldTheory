import sys
from pathlib import Path
D=Path(__file__).resolve().parent
J=D.parent/'lco-phase4j-dominance'
sys.path.insert(0,str(J))
from experiment import m,np,graph,memory_update,SEEDS
ramp=[1,2,3,5,7,8,10,12]
schedules={'full':[12]*96,'ramp':ramp+ramp[::-1],'half':[6]*16,'sham':[0]*16}
assert sum(schedules['ramp'])==sum(schedules['half'])==96
def setup(seed):
    g=np.random.default_rng(seed)
    g.normal(size=(18,1,4));g.normal(size=(2,1,4));g.normal(size=(12,6))
    order=np.stack([g.permutation(18) for _ in range(128)])[32:]
    pa=g.permutation(6);pb=g.permutation(12)
    links=[graph(12,4,pa,pb,b) for b in range(13)]
    rng=np.random.default_rng(seed+70000)
    recovery=np.stack([rng.permutation(18) for _ in range(64)])
    return links,order,recovery
def run(x,H,links,orders,schedule,memory):
    x=x.copy()
    step=np.full(18,.1)
    frames=[x[:,:4].copy()]
    motion=np.zeros((len(schedule),18))
    flux=[]
    for t,b in enumerate(schedule):
        nb,e=links[b]
        up=down=0.
        if b:
            i,j=np.array(e).T
            def load():
                return np.exp(8*(x[i]@x[j].transpose(0,2,1)-1)).mean()
            start=load()
        for u in orders[t]:
            cross=[v for v in nb[u] if (u<6)!=(v<6)]
            if cross:
                def local():return np.exp(8*(x[u]@x[cross].transpose(0,2,1)-1))
                z=local()
            if memory:motion[t,u]=memory_update(x,step,u,nb[u],H[u:u+1],.05)
            else:motion[t,u]=m.update_single_module(x,step,u,nb[u],None,6)[1]
            if cross and motion[t,u]:
                delta=local()-z
                up+=np.maximum(delta,0).sum()/576
                down+=np.maximum(-delta,0).sum()/576
        if b:
            end=load()
            assert abs((end-start)*b-up+down)<1e-11
            flux.append([b,start,end,up,down])
        frames.append(x[:,:4].copy())
    return np.array(frames),motion,np.array(flux)
def go(seed):
    links,orders,recovery=setup(seed)
    for arm in ('size','mutual'):
        with np.load(J/f'{seed}_{arm}_12.npz') as z:
            assert np.array_equal(z['edges'],links[12][1])
            x=m.H@z['frames'][0]
            refs=z['refs']
            expected=z['frames']
        for name,s in schedules.items():
            f,paths,flux=run(x,x,links,orders,s,arm=='mutual')
            if name=='full':
                # Reconstructing vertices from frames can change roundoff and late steps.
                assert np.max(abs(f[1]-expected[1]))<1e-9
                print(seed,arm,np.max(abs(f[-1]-expected[-1])),flush=True)
            for n in ([1,8,16,32,96] if name=='full' else [16]):
                data=dict(contact=f[:n+1],motion=paths[:n],flux=flux[:n],refs=refs)
                for mode in (['kept','off'] if arm=='mutual' else ['bare']):
                    y,steps,_=run(m.H@f[n],x,links,recovery,[0]*len(recovery),mode=='kept')
                    data[mode]=y
                    data[mode+'_motion']=steps
                np.savez(D/f'{seed}_{arm}_{name}_{n}.npz',**data)
if __name__=='__main__':
    for seed in SEEDS:go(seed)
