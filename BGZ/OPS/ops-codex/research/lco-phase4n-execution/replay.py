from engine import *
def cases():
    return [('euler',2.,4096),('mid',2.,4096),('seq',4.,2048),('half',1.,8192)]
def initial():
    z=np.load(B/'batch2081.npz')
    p=z['start'];end=z['end']
    g=np.random.default_rng(4047)
    kick=rotate(end,.04*m.unit(g.normal(size=(16,5,6))))
    return np.concatenate([p,kick]),end
def run():
    p0,old,graphs,slots,df=inputs()
    select=lambda p:p[np.arange(8)[:,None],slots]
    p,end=initial()
    for name,h,n in cases():
        method='mid' if name=='half' else name
        v=solve(p0,graphs,method,h,n,'neighborhood_'+name)
        print([group(x) for x in v],flush=True)
        starts=np.concatenate([p,select(old),select(v)])
        a=solve(starts,[clique(5)]*len(starts),method,h,n,'shapes_'+name,tol=1e-9)
        print(name,''.join(map(kind,a)),flush=True)
if __name__=='__main__':run()
