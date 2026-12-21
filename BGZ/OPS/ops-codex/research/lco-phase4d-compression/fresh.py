"""Fresh random starts. Skip disconnected exterior after release and in flat controls."""
from control import *
def follow(seed,arm):
    p,_,basis,order=setup(seed)
    steps=np.full(24,.1)
    stack=neighborhood(seed)
    assert shell(p[:5])>.1
    trail=[]
    for t,((degree,d),perm) in enumerate(zip(counts(arm),order[40:]),1):
        if t in (1,19,37,77,95,113):steps[:]=.1
        nb=stack[degree-4]
        if arm=='flat' or t>112:perm=perm[perm<5]
        for i in perm:
            dim=d if i<5 else 6-round(5*(len(nb[i])-4)/19)
            sweep(p,steps,[i],nb,basis,dim)
        trail.append(shell(p[:5]))
    ok=trail[-1]<1e-4
    if ok:certify(p[:5].reshape(120,4))
    last=max([i+1 for i,x in enumerate(trail) if x>=1e-4] or [0])
    return dict(seed=seed,arm=arm,match=int(ok),alt=alt(signature(p[:5])),last_miss=last,
                error=trail[-1],peak=trail[55]),p[:5].copy()
if __name__=='__main__':
    rows=[];states={}
    for seed in range(620,632):
        for a in ['flat','ramp_both','pulse_both']:
            r,p=follow(seed,a);rows.append(r);states[f'{seed}_{a}']=p
        print(seed,[(x['match'],x['alt']) for x in rows[-3:]],flush=True)
    save(rows,'fresh.csv')
    np.savez_compressed(ROOT/'fresh.npz',**states)
