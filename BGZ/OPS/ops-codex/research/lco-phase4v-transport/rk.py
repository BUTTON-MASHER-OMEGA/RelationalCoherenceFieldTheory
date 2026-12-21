from sim import *
f=np.load('replay0.npz')
x=f['x'][-1:]
s=f['s'][-1:]
def rhs(g):
    w=abs(s)*np.exp(8*(s*g-1))
    b=(8/9)*s*w*(1+2*w-2*w.sum(2,keepdims=True)/9)
    d=(np.eye(24)*(b*g).sum(2,keepdims=True)-b)@g
    return d+tr(d)
g=gram(x);pair=np.triu_indices(24,1)
v=[];lo=1.
for t in range(0,160000,4):
    if t%16==0:v.append(g[0][pair])
    if t%1024==0:lo=min(lo,np.linalg.eigvalsh(g).min())
    a=rhs(g);b=rhs(g+2*a);c=rhs(g+2*b);d=rhs(g+4*c)
    g+=4/6*(a+2*b+2*c+d)
v=np.array(v)
f=np.load('witness2.npz');k=int(f['k']);q=v[5000:];m=s[0][pair]!=0
j=np.argmax(v[:5000].std(0)*m)
print('diag',abs(np.diag(g[0])-1).max(),'min eigen',lo,'max vs midpoint',abs(v-f['a']).max())
for p in [q,q[:,m]]:
 print('normalized return',np.sqrt(((p[k:]-p[:-k])**2).mean()/p.var(0).mean()))
print('pair',pair[0][j],pair[1][j],v[:,j].min(),v[:,j].max(),s[0][pair][j],tr(s)[0][pair][j])
np.savez('rk.npz',a=v,j=j)
