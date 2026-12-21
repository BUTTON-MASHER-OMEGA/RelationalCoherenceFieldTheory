from simulate import *
from scipy.optimize import minimize
from scipy.special import logsumexp
def edges(w):
    a=w.max(3)
    return np.stack([a.max(2),w.mean((2,3)),np.sqrt((w*w).mean((2,3))),np.sqrt(np.sort(w,axis=3).var(2).mean(2)),a.std(2),a.mean(2)],axis=2)
def choices(w,c):
    e=edges(w)
    j=np.delete(np.arange(5),c)
    a=e[c,j]
    b=np.array([e[i,j[j!=i]].mean(0) for i in j])
    z=np.column_stack([a,b])
    return j,(z-z.mean(0))/np.maximum(z.std(0),1e-12)
def training():
    data=[]
    for name in ['X0.16','replicate_source','replicate_target']:
        f=np.load(O/(name+'.npz'))
        ref=np.load(D/'match909.npz')['target' if name.endswith('target') else 'source'].reshape(5,24,4)
        c=roles(ref,'X')[0]
        for x,y in zip(f['x'],f['y']):
            if kind(y)!='T':continue
            pair=roles(y,'T')
            if c not in pair:continue
            j,z=choices(weights(x),c)
            data.append((z,np.where(j==sum(pair)-c)[0][0]))
    assert len(data)==36
    return map(np.array,zip(*data))
def fit():
    X,Y=training()
    pars=[]
    for d in [6,12]:
        def loss(a):
            z=X[:,:,:d]@a
            return (logsumexp(z,axis=1)-z[np.arange(len(Y)),Y]).sum()+.5*a@a
        sol=minimize(loss,np.zeros(d),method='BFGS')
        assert np.linalg.norm(sol.jac)<1e-4
        pars.append(sol.x)
    return pars
def predict(q,c,pars):
    w=weights(q)
    peak=w.max((2,3))
    np.fill_diagonal(peak,0)
    order=np.argsort(-peak.sum(1))
    r=dict(single=order[0],two=''.join(map(str,sorted(order[:2]))))
    if c>=0:
        j,z=choices(w,c)
        r.update(weak=j[z[:,0].argmin()],local=j[(z[:,:6]@pars[0]).argmax()],wide=j[(z@pars[1]).argmax()])
    return r
if __name__=='__main__':
    pars=fit()
    print(pars)
    np.savez('fit.npz',local=pars[0],wide=pars[1])
    for name in ['small','large','free0','free1']:
        if not Path(name+'_early.npz').exists():continue
        f=np.load(name+'_early.npz')
        records=[]
        for t in [0,8,32,128]:
            for i,(q,c) in enumerate(zip(f['p'+str(t)],f['c'])):
                records.append(dict(arm=name,i=i,t=t,c=c,**predict(q,c,pars)))
        pd.DataFrame(records).to_csv(name+'_pred.csv',index=False)
