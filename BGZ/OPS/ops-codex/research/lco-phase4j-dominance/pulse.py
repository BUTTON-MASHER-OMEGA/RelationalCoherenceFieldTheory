"""Post hoc resistance probe. Each side independently meets the same 12 fixed outsiders."""
from analyze import *
def probe(seed,arm):
    with np.load(D/f'{seed}_{arm}_12.npz') as f:
        initial=m.H@f['frames'][0]
        n=len(initial)-6
        bridges=f['edges']
        A,B=f['refs']
    k=2 if arm in ['thin','both'] else 4
    nb,_=graph(n,k,np.arange(6),np.arange(n),0)
    rng=np.random.default_rng(seed+20000)
    q=m.unit(rng.normal(size=(12,2,4)))
    frozen=m.mul(m.mul(q[:,0,None],m.H),q[:,1,None])
    order=np.stack([rng.permutation(n+6) for _ in range(16)])
    scale=dist(A,B)
    p0=np.concatenate([initial,frozen])
    outs=[]
    for challenge in [False,True]:
        p=p0.copy()
        steps=np.full(n+6,.1)
        if challenge:
            for j,(a,b) in enumerate(bridges,n+6):
                nb[a].append(j);nb[b].append(j)
        for row in order:
            for i in row:
                side='A' if i<6 else 'B'
                gamma=.05 if arm in ['mem'+side,'mutual'] else .01 if arm=='weak'+side else 0
                if gamma:memory_update(p,steps,i,nb[i],p0[i:i+1],gamma)
                else:m.update_single_module(p,steps,i,nb[i],None,6)
        outs.append(m.stabilizers(p[:n+6])[1])
    drifts=np.array([dist(a,b) for a,b in zip(*outs)])/scale
    return [seed,arm,drifts[:6].mean(),drifts[6:].mean()]
if __name__=='__main__':
    import time
    rows=[]
    for seed in SEEDS:
        for name in list(conditions)+['mutual','weakA','weakB']:
            for _ in range(120):
                if (D/f'{seed}_{name}_12.npz').exists():break
                time.sleep(2)
            rows.append(probe(seed,name))
        print(seed,flush=True)
    pd.DataFrame(rows,columns=['seed','arm','A_pulse','B_pulse']).to_csv(D/'pulses.csv',index=False)
