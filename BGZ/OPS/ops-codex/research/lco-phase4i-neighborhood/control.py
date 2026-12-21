from watch import *
# Post hoc random rigid modules on the same graphs. No release labels interpreted.
if __name__=='__main__':
    for seed in range(1200,1208):
        internal,graphs,order,_=initialize(seed)
        q=m.unit(np.random.default_rng(88000+seed).normal(size=(25,2,4)))
        p=m.mul(m.mul(q[:,0,None],m.H),q[:,1,None])
        for graph,edges in graphs.items():
            path=D/f'null{seed}_{graph}_NNNNN.npz'
            r=run(p,order[:128],edges,internal)
            np.savez(path,**r)
            cache(path)
