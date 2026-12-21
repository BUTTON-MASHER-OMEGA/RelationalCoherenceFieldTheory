from release import *
def extend(a,l):
    x,b=inputs();nb,s=graph(b[a])
    def evolve(v,T,h=4):
        return delay(v.copy(),nb,s,float(h),T//h,0,0,s,256//h)
    if not l:
        np.savez(f'control{a}',g=gram(evolve(x,2400000)))
        return
    f=np.load(f'off{a}_{l}_400000.npz');v=f['initial']
    rng=np.random.default_rng(390+a)
    w=unit(v+1e-8*unit(rng.normal(size=v.shape)))
    p=evolve(w,400000,1)
    q=evolve(f['x'],1600000)
    r=evolve(p[-1],1600000)
    test=evolve(f['x'],64000,1)
    err=np.max(abs(gram(test)-gram(q[:len(test)])))
    np.savez(f'follow{a}_{l}',g=gram(q),pert=gram(r),ep=gram(p[-1]),err=err)
    print(a,l,err,flush=True)
if __name__=='__main__':
    for l in map(int,sys.argv[2:]):extend(int(sys.argv[1]),l)
