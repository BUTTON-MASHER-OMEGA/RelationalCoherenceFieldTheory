import sys
from pathlib import Path
root=Path(__file__).resolve().parent.parent/'lco-phase4y-timing'
sys.path.insert(0,str(root))
from latency import *
def run(a,L):
    x,b=inputs();s=b[a];nb,sg=graph(s)
    def sim(x,T,l=0,h=1):
        return delay(x.copy(),nb,sg,float(h),int(T/h),int(l/h),int(l>0),sg,int(64/h))
    if not L:
        np.savez(f'base{a}',g=gram(sim(x,800000)))
        return
    f=np.load(root/f'longA_7_{a}_1_{L}_1.npz')
    u=sim(x,200000,L)
    i,j=np.triu_indices(24,1)
    err=np.max(abs(gram(u)[:,i,j]-f['a'][:len(u)]))
    print(a,L,'replay',err,flush=True)
    assert err<1e-10
    for t,v in [(200000,u[-1]),(400000,f['x'])]:
        y=sim(v,400000)
        np.savez(f'off{a}_{L}_{t}',g=gram(y),x=y[-1],initial=v)
        print(t,np.linalg.svd(v,compute_uv=False)[:6],np.linalg.svd(y[-1],compute_uv=False)[:6],flush=True)
if __name__=='__main__':
    for l in map(int,sys.argv[2:]):run(int(sys.argv[1]),l)
