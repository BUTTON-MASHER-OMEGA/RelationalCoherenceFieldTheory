"""Secondary gradient-free discrete policy, for the matched five-cell assembly inputs."""
from replay import *
from congruence import match
def finite(p,seed,per_scale=16):
    rng=np.random.default_rng(seed)
    p=p.copy()
    n=len(p)
    acceptance=[]
    for scale in [.12*2.**(-k) for k in range(18)]:
        wins=np.zeros(n,dtype=int)
        for _ in range(per_scale):
            for i in rng.permutation(5):
                # Random orthonormal tangent basis. Both signs plus staying put.
                base=np.linalg.qr(rng.normal(size=(6,6)))[0]
                t=scale*np.concatenate([np.zeros((1,6)),base,-base])
                x=np.broadcast_to(p[:,i,None],(n,len(t),24,4))
                y=rotate(x,np.tile(t,(n,1,1)))
                y[:,0]=p[:,i]
                v=p[:,[j for j in range(5) if i!=j]].reshape(n,96,4)
                z=np.exp(8*(y@v.transpose(0,2,1)[:,None]-1))
                avg=z.sum((2,3))/(24*97)
                s=avg+(z*z).sum((2,3))/(24*97)-avg**2
                if not acceptance:
                    assert np.allclose(s[:,0],m.score(p[:,i],v),atol=1e-14,rtol=0)
                best=s.argmin(1)
                do=s[np.arange(n),0]-s[np.arange(n),best]>2e-15
                p[do,i]=y[do,best[do]]
                wins+=do
        acceptance.append(wins)
    return p,np.array(acceptance)
if __name__=='__main__':
    p,end=initial()
    for seed in [4901,4902]:
        y,accept=finite(p[:16],seed)
        np.savez('finite_%s.npz'%seed,p=y,accept=accept)
        z=np.load('match909.npz')['target']
        print(seed,''.join(kind(x) if kind(x)!='?' else 'X' if match(x,z) else '?' for x in y),flush=True)
        g=Kernel([clique(5)]*len(y),y).field(y)
        print(np.linalg.norm(g-g.mean(1,keepdims=True),axis=-1).max(1),flush=True)
