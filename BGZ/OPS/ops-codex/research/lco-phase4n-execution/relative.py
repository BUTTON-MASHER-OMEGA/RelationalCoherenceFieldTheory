"""Post hoc checks for relative equilibria. Never feed a projected gradient back."""
from engine import *
def local_grad(p,disp=1.):
    n=len(p)
    return m.score(p,p[clique(n)].reshape(n,-1,4),disp=disp,grad=True)[1]
def sums(p):
    # On a complete unweighted graph only the negative squared means contribute
    # to the sum of the individual tangent gradients.
    v=p[clique(len(p))].reshape(len(p),-1,4)
    z=np.exp(8*(p@v.transpose(0,2,1)-1))
    mu=z.sum((1,2))/(24*(v.shape[1]+1))
    return (-2*mu[:,None]*local_grad(p,0)).mean(0)
def check(x):
    g=local_grad(x)
    avg=g.mean(0)
    assert np.max(abs(avg-sums(x)))<1e-14
    assert np.linalg.norm(local_grad(x,0).mean(0))<1e-14
    shape=np.linalg.norm(g-avg,axis=1).max()
    y=x.copy()
    for _ in range(64):y=rotate(y,-2*local_grad(y))
    v=x.reshape(-1,4);w=y.reshape(-1,4)
    return [np.linalg.norm(avg),shape,np.max(abs(v@v.T-w@w.T)),np.max(abs(v-w)),np.linalg.norm(local_grad(x,0).mean(0))]
def compare():
    p=np.load('shapes_euler.npz')['p']
    out=np.array([check(x) for x in p])
    np.savetxt('rotation.csv',out,delimiter=',',header='common,relative,Gram_change,coordinate_change,no_dispersion_common',comments='')
    for k in 'RT?':
        y=out[[kind(x)==k for x in p]]
        print(k,len(y),y.min(0),y.max(0))
if __name__=='__main__':compare()
