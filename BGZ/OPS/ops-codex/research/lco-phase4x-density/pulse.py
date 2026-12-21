from pathlib import Path
import sys
W=Path(__file__).resolve().parent.parent/'lco-phase4w-immersion'
sys.path.insert(0,str(W))
from immerse import *
import torch
torch.set_num_threads(1)
torch.set_default_dtype(torch.float64)
modes=['0','1','5','10','25','60','120','cluster']
def inputs(i):
    a,c,p,q=make(i)
    r=np.random.default_rng(51000+i)
    order=np.arange(25).reshape(5,5).T.ravel()
    tail=np.array([r.permutation(np.setdiff1d(np.arange(24*j,24*j+24),p)) for j in range(5)]).T.ravel()
    pp=np.r_[p[order],tail]
    qq=np.r_[q[order],r.permutation(np.setdiff1d(np.arange(24),[q[-1]])),r.permutation(24),r.permutation(24),r.permutation(24)]
    assert len(set(pp))==120 and len(qq)==120
    y=np.load(W/f'{i}_4host.npz')['x'][0]
    out=[];signs=[]
    for arm in modes:
        n=5 if arm=='cluster' else int(arm)
        ids=p[:5] if arm=='cluster' else pp[:n]
        s=np.zeros((144,144));s[:120,:120]=1-np.eye(120);s[120:,120:]=sign
        s[ids,120+qq[:n]]=s[120+qq[:n],ids]=1
        for v in a:
            out.append(np.vstack([v@c,y]));signs.append(s)
    return np.array(out),np.array(signs)
def gpu(x):return torch.as_tensor(x,dtype=torch.float64,device='cuda')
def updater(s,h):
    mask=s.abs();k=1/(mask.sum(2,keepdim=True)+1)
    def grad(x):
        z=((s*torch.bmm(x,x.transpose(1,2))-1)*8).exp()*mask
        v=torch.bmm((8*k)*s*z*(1+2*z-2*k*z.sum(2,keepdim=True)),x)
        return v-x*(v*x).sum(2,keepdim=True)
    def norm(x):return x/torch.linalg.vector_norm(x,dim=2,keepdim=True)
    def update(x):
        return norm(x-h*grad(norm(x-h*.5*grad(x))))
    return update
def evolve(x,s,at,h):
    op=updater(gpu(s),h);v=gpu(x);out=[]
    for j in range(round(max(at)/h)+1):
        if j*h in at:out.append(v.cpu().numpy())
        if j*h<max(at):v=op(v)
    return np.array(out)
def reduce(x,tol):
    u,d,v=np.linalg.svd(x,full_matrices=False)
    z=np.where(d>tol*d[:,:1],d,0)
    return unit(u*z[:,None,:]),(z>0).sum(1)
def run(i,h=1,tol=1e-12,tag='main'):
    start=time.time()
    x,s=inputs(i)
    t=[1,8,32,128];post=[0,8,32,128,512]
    y=evolve(x,s,t,h)
    z,r=reduce(y[:,:,:120].reshape(-1,120,24),tol)
    b=evolve(z,s[:1,:120,:120],post,h)
    np.savez(tag+str(i)+'.npz',x=x[:,:,:],s=s,t=t,post=post,y=y,r=r.reshape(4,40),b=b.reshape(5,4,40,120,24))
    print(i,tag,round(time.time()-start,2),'sec',r.min(),r.max(),flush=True)
if __name__=='__main__':
    print(torch.cuda.get_device_name(),flush=True)
    for i in range(8):run(i)
    run(0,.5,tag='half')
