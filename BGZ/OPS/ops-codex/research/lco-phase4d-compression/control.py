"""A separate survival test. Designate a five-module clique and a 19-module ring."""
from measure import *
def neighborhood(seed):
    # Every core vertex gains one contact per level. Every external vertex
    # gains at most five. Both sides update against the same undirected graph.
    rng=np.random.default_rng(seed+411)
    outside=rng.permutation(np.arange(5,24))
    stack=[]
    for level in range(20):
        graph=nx.complete_graph(5)
        for i,x in enumerate(outside):
            for j in (1,2):graph.add_edge(x,outside[(i+j)%19])
        for i in range(5):
            for j in range(level):graph.add_edge(i,outside[(i*4+j)%19])
        stack.append([sorted(graph[i]) for i in range(24)])
    return stack
def experiment(seed,arm):
    p,_,basis,order=setup(seed)
    p[:5]=points(ref).reshape(5,24,4)
    stack=neighborhood(seed)
    steps=np.full(24,.1)
    traces=[];snaps={}
    for sw,((degree,d),perm) in enumerate(zip(counts(arm),order[40:]),1):
        if sw in (1,19,37,77,95,113):steps[:]=.1
        nb=stack[degree-4]
        changes=0
        for i in perm:
            dim=d if i<5 else 6-round(5*(len(nb[i])-4)/19)
            changes+=sweep(p,steps,[i],nb,basis,dim)[0]
        error=shell(p[:5])
        if sw in (56,112,192):
            snaps[str(sw)]=p.copy()
            if error<1e-4:certify(p[:5].reshape(120,4))
        traces.append(dict(seed=seed,arm=arm,t=sw,degree=degree,dim=d,moves=changes,
            shell=error,match=int(error<1e-4),alt=alt(signature(p[:5]))))
    np.savez_compressed(ROOT/f'control_{seed}_{arm}.npz',**snaps)
    return traces
if __name__=='__main__':
    out=[]
    for seed in range(610,614):
        for a in ['flat','ramp_both','pulse_both']:
            rows=experiment(seed,a);out.extend(rows)
            print(seed,a,[(x['t'],round(x['shell'],7),x['alt']) for x in rows if x['t'] in (56,112,192)],flush=True)
    save(out,'control.csv')
