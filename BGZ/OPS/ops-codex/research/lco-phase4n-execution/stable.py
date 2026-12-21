"""Linearize a complete update in a co-rotating frame for representative endpoints."""
from checks import *
def linearize(x,method,h,eps):
    n=5
    # All modules agree on a motion generator for this relative equilibrium.
    g=Kernel([clique(n)],x[None]).field(x[None])[0]
    assert np.linalg.norm(g-g.mean(0),axis=-1).max()<1e-11
    basis=np.eye(30).reshape(30,n,6)
    perturb=eps*np.concatenate((basis,-basis,np.zeros((1,n,6))))
    q=rotate(np.broadcast_to(x,(61,n,24,4)),perturb)
    K=Kernel([clique(n)]*len(q),q)
    v=K.field(q)
    if method=='mid':v=K.field(rotate(q,-.5*h*v))
    y=rotate(q,-h*v)
    z=rotate(y,np.broadcast_to(h*g.mean(0),(61,n,6)))
    assert abs(z[-1]-x).max()<1e-11
    # Six generators at x are orthogonal with squared norm 24.
    delta=(z[:30]-z[30:60])/(2*eps)
    T=((x.transpose(0,2,1)@delta).reshape(-1,16)@G/24).reshape(30,30).T
    common=np.tile(np.eye(6),(n,1))/np.sqrt(n)
    N=null_space(common.T)
    assert abs(N.T@T@common).max()<1e-7
    block=N.T@T@N
    return np.max(np.abs(np.linalg.eigvals(block))),np.linalg.norm(block,ord=2)
if __name__=='__main__':
    p=np.load('shapes_euler.npz')['p']
    with open('stability.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['kind','method','h','radius','largest_singular','radius_change'])
        for i,name in [(5,'R'),(0,'T'),(1,'X')]:
            for method,h in [('euler',2.),('mid',2.),('mid',1.)]:
                a,b=linearize(p[i],method,h,1e-5)
                a2,_=linearize(p[i],method,h,5e-6)
                print(name,method,h,a,b,abs(a2-a))
                out.writerow([name,method,h,a,b,abs(a2-a)])
