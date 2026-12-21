from contact import *
def arms():
    r=np.random.default_rng(43001)
    a,b,c=[orient(r,8) for _ in range(3)]
    d,e,f,g=[orient(r,5) for _ in range(4)]
    x=unit(r.normal(size=(32,24,4)))
    for name,parts in [('three8',[a,b,c]),('two8',[a,b,x[:,16:]]),('one8',[a,x[:,8:]]),('mixed',[a,d,e,f,x[:,23:]]),('four5',[g,d,e,f,x[:,20:]]),('random',[x])]:
        yield name,np.concatenate(parts,1)
if __name__=='__main__':
    for h in [1.,.5]:
        for name,x in arms():
            y,res=relax(x,h)
            err=np.array([check(g,24) for g in gram(y)])
            np.savez(name+str(h)+'.npz',x=x,y=y,res=res,err=err)
            print(h,name,sum(err<1e-4),max(res),flush=True)
