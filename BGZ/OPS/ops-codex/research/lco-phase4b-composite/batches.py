"""Separate starts and schedules. Long run restarts from the same initial states."""
from free import *
from concurrent.futures import ProcessPoolExecutor
def batch(seed):
    rng=np.random.default_rng(seed)
    q=unit(rng.normal(size=(16,5,2,4)))
    start=mul(mul(q[:,:,0,None],H),q[:,:,1,None])
    order=[rng.permutation(5) for _ in range(1000 if seed==2081 else 160)]
    p,last=optimize(start,order,8,1)
    np.savez_compressed(ROOT/f'batch{seed}.npz',start=start,end=p,last=last)
    v=p.reshape(-1,120,4)
    d=v@v.transpose(0,2,1)
    err=np.max(abs(np.sort(d,axis=2)-target),axis=(1,2))
    return seed,sum(err<1e-4),last.tolist()
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=5) as pool:
        for result in pool.map(batch,[3011,3012,3013,3014,2081]):print(result,flush=True)
