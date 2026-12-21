from immerse import *
def constrained(a,c,y,s,p,q,h,T,mode):
    d=abs(s).sum(1,keepdims=True)+1
    mask=abs(s)
    A=a.reshape(5,24,4)
    f=np.tile(c,(5,1,1));b=y.copy()
    x0=np.vstack([a@c,y])
    def retract(v):
        l,u=np.linalg.eigh(gram(v));return (u/np.sqrt(l)[:,None,:])@tr(u)@v
    def tangent(f,b):
        x=np.vstack([(A@f).reshape(120,24),b])
        w=np.exp(8*(s*(x@x.T)-1))*mask
        z=(8/d*w*s*(1+2*w-2*w.sum(1,keepdims=True)/d))@x
        grad=tr(A)@z[:120].reshape(5,24,24)/6
        skew=grad@tr(f)
        grad-=.5*(skew+tr(skew))@f
        return grad,z[120:]-(z[120:]*b).sum(1,keepdims=True)*b
    out=[];cost=[]
    for t in range(0,T+1,h):
        if t in [0,32,128,512,1024,2048,4096,T]:
            out.append(np.vstack([(A@f).reshape(120,24),b]))
        if t==T:break
        u,v=tangent(f,b)
        u,v=tangent(retract(f-h*u/2),unit(b-h*v/2))
        f=retract(f-h*u);b=unit(b-h*v)
    return np.array(out)
def runrigid(i,h=4,T=4096):
    a,c,p,q=make(i);y=phase(i)
    s=np.zeros((144,144));s[:120,:120]=1-np.eye(120);s[120:,120:]=sign
    for name,m in zip(kinds,a):
        z=s.copy();z[p,120+q]=z[120+q,p]=1
        x=constrained(m,c,y,z,p,q,h,T,'live')
        np.savez('rigid'+str(i)+'_'+str(h)+name+'.npz',x=x)
    print('rigid',i,h,flush=True)
if __name__=='__main__':
    for i in sys.argv[1:]:runrigid(int(i))
