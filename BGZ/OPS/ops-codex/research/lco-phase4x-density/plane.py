from pulse import *
def compare():
    items=[inputs(i) for i in range(8)]
    # R only. Coordinates chosen so guest is exactly zero outside first 4.
    p=[];m=[];ori=[]
    for i,(x,s) in enumerate(items):
        a,c,_,_=make(i)
        Q=np.linalg.qr(c.T,mode='complete')[0]; Q[:,:4]=c.T
        assert np.max(abs(Q.T@Q-np.eye(24)))<1e-12
        v=x[::5]@Q
        v[:,:120,:4]=a[0];v[:,:120,4:]=0
        p.extend(v);m.extend(s[::5]);ori.append(a[0])
    z=gpu(np.array(p));s=gpu(np.array(m))
    mask=s.abs();k=1/(mask.sum(2,keepdim=True)+1)
    def grad(x):
        w=((s*torch.bmm(x,x.transpose(1,2))-1)*8).exp()*mask
        v=torch.bmm((8*k)*s*w*(1+2*w-2*k*w.sum(2,keepdim=True)),x)
        v[:,:120,4:]=0
        return v-x*(v*x).sum(2,keepdim=True)
    def norm(x):return x/torch.linalg.vector_norm(x,dim=2,keepdim=True)
    starts=[]
    for t in range(1,129):
        z=norm(z-grad(norm(z-.5*grad(z))))
        if t in (1,8,32,128):starts.append(z[:,:120,:4].cpu().numpy())
    b=evolve(np.concatenate(starts),(1-np.eye(120))[None],[0,8,32,128,512],1).reshape(5,4,8,8,120,4)
    np.savez('plane.npz',b=b,ori=ori)
    for j in [0,4]:
        err=np.abs(gram(b[j])-gram(np.array(ori))[:,None])
        print(j,np.median(err.max((-1,-2)),axis=1),np.sum(err.max((-1,-2))<1e-4,axis=1))
if __name__=='__main__':compare()
