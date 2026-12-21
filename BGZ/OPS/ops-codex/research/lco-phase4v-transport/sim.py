import os
os.environ['MKL_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']=os.environ['OMP_NUM_THREADS']='1'
import numpy as np,networkx as nx,sys,csv
from pathlib import Path
names=['identity','negative','signed','editable','directed']
def tr(x):return x.swapaxes(-1,-2)
def gram(x):return x@tr(x)
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def initial(i):
    seed=47040+i
    r=np.random.default_rng(seed)
    m=nx.to_numpy_array(nx.random_regular_graph(8,24,seed=seed),nodelist=list(range(24)))
    a=r.normal(size=(24,24));a=(a+a.T)*(1-np.eye(24))
    g=np.eye(24)+.8*a/max(abs(np.linalg.eigvalsh(a)))
    b=np.triu(m*r.choice([-1,1],(24,24)),1)
    return np.linalg.cholesky(g),[m,-m,b+b.T,b+b.T,b-b.T]
def field(x,s):
    g=gram(x)
    z=np.exp(8*(s*g-1))*abs(s)
    d=((8/9)*s*z*(1+2*(z-z.sum(2,keepdims=True)/9)))@x
    return d-(d*x).sum(2,keepdims=True)*x
def step(x,s,h):
    return unit(x-h*field(unit(x-h*.5*field(x,s)),s))
def score(g,s):
    w=np.exp(8*(s*g-1))*abs(s)
    u=w.sum(-1)/9
    return u+(w*w).sum(-1)/9-u*u
def edit(g,s,r):
    w=np.exp(8*(s*g-1))*abs(s)
    total=w.sum(1)
    alt=np.exp(8*(-s*g-1))*abs(s)
    delta=(alt-w)/9
    inc=delta*(1+alt+w-(2/9)*total[:,None]-delta)
    if not np.any((inc<-1e-14)&(inc.T<-1e-14)):return 0
    n=0
    for i,j in r.permutation(np.argwhere(np.triu(s!=0,1))):
        a=delta[i,j];b=1+alt[i,j]+w[i,j]-a
        if a*(b-2*total[i]/9)<-1e-14 and a*(b-2*total[j]/9)<-1e-14:
            s[i,j]*=-1;s[j,i]*=-1;total[i]+=a*9;total[j]+=a*9;n+=1
    return n
def run(arms,ids,tag,h1=2,h2=8,T=384000):
    inputs=[initial(i) for i in ids]
    x=np.array([a for j in arms for a,b in inputs]);s=np.array([b[j] for j in arms for a,b in inputs])
    rng=[np.random.default_rng(48000+i) for i in ids]
    ix=arms.index(3)*len(ids) if 3 in arms else -1
    data=dict(x0=x.copy(),s0=s.copy(),ids=ids,arms=arms)
    rows=[];ed=[];t=0
    while True:
        if t%256==0 or t in [48000,T]:
            g=gram(x);d=field(x,s)@tr(x);v=d+tr(d)
            z=np.column_stack([np.sqrt((v*v*abs(s)).sum((1,2))/192),abs(v).max((1,2)),np.sqrt((v*v).mean((1,2))),score(g,s).mean(1),576/(g*g).sum((1,2)),(s@g*0).sum((1,2))])
            z[:,-1]=(s*g).sum((1,2))/192
            rows.append((t,z))
            if t in [24064,48000,96000,192000,288000,384000,T]:
                data['x'+str(t)]=x.copy();data['s'+str(t)]=s.copy()
            if t in [48000,192000,384000,T]:
                print(tag,t,np.median(z[:,0].reshape(len(arms),-1),1),len(ed),flush=True)
        if t==T:break
        if ix>=0 and t and t%32==0:
            for j,g in enumerate(gram(x[ix:ix+len(ids)])):
                k=edit(g,s[ix+j],rng[j])
                if k:ed.append([t,ids[j],k])
        h=h1 if t<48000 else h2
        x=step(x,s,h);t+=h
    np.savez(tag+'.npz',t=[a for a,b in rows],z=np.array([b for a,b in rows]),ed=np.array(ed).reshape(-1,3),**data)
if __name__=='__main__':
    if sys.argv[1]=='main':run([0,1,2,3],list(range(8)),'main')
    if sys.argv[1]=='directed':run([4],list(range(8)),'directed',2,2)
    if sys.argv[1]=='half':run([0,1,2,3,4],[0,1],'half',1,4)
