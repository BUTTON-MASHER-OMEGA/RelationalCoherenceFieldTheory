from experiment import *
import inspect
# Use the same start, order and links as the 12-bridge size condition.
def extra(seed):
    g=np.random.default_rng(seed)
    g.normal(size=(18,1,4));g.normal(size=(2,1,4));g.normal(size=(12,6))
    orders=np.stack([g.permutation(18) for _ in range(128)])[32:]
    pa=g.permutation(6);pb=g.permutation(12)
    nb,cross=graph(12,4,pa,pb,12)
    with np.load(D/f'{seed}_size_12.npz') as z:
        x=m.H@z['frames'][0]
        refs=z['refs']
        assert np.array_equal(cross,z['edges'])
    for name,ga,gb in [('mutual',.05,.05),('weakA',.01,0),('weakB',0,.01)]:
        p=x.copy()
        steps=np.full(18,.1)
        frames=[p[:,:4].copy()]
        path=np.zeros((96,18))
        for t,row in enumerate(orders):
            for i in row:
                w=ga if i<6 else gb
                if w:path[t,i]=memory_update(p,steps,i,nb[i],x[i:i+1],w)
                else:path[t,i]=m.update_single_module(p,steps,i,nb[i],None,6)[1]
            frames.append(p[:,:4].copy())
        np.savez(D/f'{seed}_{name}_12.npz',frames=frames,path=path,refs=refs,edges=cross)
if __name__=='__main__':
    import time
    for seed in SEEDS:
        for _ in range(150):
            if (D/f'{seed}_memB_12.npz').exists():break
            time.sleep(2)
        extra(seed)
        print(seed,flush=True)
