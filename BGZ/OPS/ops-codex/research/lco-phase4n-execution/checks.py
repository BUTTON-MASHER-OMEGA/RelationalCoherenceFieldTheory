from contact import *
from scipy.linalg import null_space
from itertools import combinations
def check():
    p,nb,w,_,_=data()
    K=Kernel(nb,p,w)
    rng=np.random.default_rng(147)
    q=rotate(p,rng.normal(size=(24,18,6))*.02)
    g=K.field(q)
    errors=[]
    for a,i in [(0,3),(0,10),(8,4),(8,13),(16,5),(16,12)]:
        x=q[a,i:i+1]
        v=q[a,nb[a][i]].reshape(1,-1,4)
        def loss(x):return m.score(x,v)[0]+w[a,i]*(1-(x*p[a,i]).sum()/24)
        h=1.e-5
        fd=np.array([(loss(rotate(x,b))-loss(rotate(x,-b)))/(2*h) for b in h*np.eye(6)])
        errors.append(abs(fd-g[a,i]).max())
    assert max(errors)<1e-9
    print('Max finite difference error',max(errors))
    # Check independent reference score and reconstruction on irregular degree and memory cases.
    q1=q.copy()
    seq(q1,K,np.tile(np.arange(18),(24,1)),.05)
    for a in range(24):
        for i in range(18):
            v=q[a,nb[a][i]].reshape(1,-1,4)
            x=q[a,i:i+1]
            y=m.score(x,v,grad=True)[1] - (w[a,i]/24*(x[0].T@p[a,i]).flatten()@G)
            assert abs(y-g[a,i]).max()<1e-11
            x2=q1[a,i:i+1]
            v2=q1[a,nb[a][i]].copy()
            later=np.array(nb[a][i])>i
            v2[later]=q[a,np.array(nb[a][i])[later]]
            v2=v2.reshape(1,-1,4)
            assert m.score(x2,v2)[0]-m.score(x,v2)[0]-w[a,i]*((x2-x)*p[a,i]).sum()/24<1e-13
    print('Reference and local acceptance checks passed')
def hessian(x,nb):
    # Right tangent Hessian of summed internal score by central differences in exponential coordinates.
    # Separately differentiate the local gradient field each moving module actually uses.
    n=len(x); dim=3*n; z=np.zeros((dim,n,6));z[:,:,3:]=np.eye(dim).reshape(dim,n,3)
    Q=null_space(np.tile(np.eye(3),(1,n)))
    def tangent(t):
        y=rotate(np.broadcast_to(x,t.shape[:2]+(24,4)),t)
        return Kernel([nb]*len(t),y).field(y)[:,:,3:].reshape(len(t),-1)
    def loss(t):
        y=rotate(np.broadcast_to(x,t.shape[:2]+(24,4)),t)
        return m.score(y.reshape(-1,24,4),y[:,nb].reshape(len(t)*n,-1,4)).reshape(len(t),n).sum(1)
    h=.0001
    H=np.empty((dim,dim))
    for i in range(dim):
        a=h*(z[i]+z);b=h*(z[i]-z)
        H[i]=(loss(a)+loss(-a)-loss(b)-loss(-b))/(4*h*h)
    J=(tangent(z*h)-tangent(-z*h)).T/(2*h)
    return [np.linalg.norm(H@np.tile(np.eye(3),(n,1))),np.linalg.eigvalsh(Q.T@H@Q)[0],np.linalg.eigvalsh(Q.T@((J+J.T)/2)@Q)[0]]
if __name__=='__main__':check()
