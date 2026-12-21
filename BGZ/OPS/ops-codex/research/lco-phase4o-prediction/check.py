from prospective import *
from roles import roles
if __name__=='__main__':
    x,g=make(41602)
    v=x[None]
    k=Kernel([g],v)
    original=np.load('test512.npz')
    prev=original['y'][2]
    ref=np.load(D/'match909.npz')['target'].reshape(5,24,4)
    for i in range(1024):
        v=rotate(v,-k.field(rotate(v,-.5*k.field(v))))
    p=v[:,:5].copy()
    print('entry spread',features(weights(p[0]))['spread'],'stage labels',[str(np.load('test'+str(t)+'.npz')['labels'][2]) for t in [0,128,512]])
    k=Kernel([clique(5)],p)
    for i in range(8192):
        h=k.field(p)
        if i%32==0 and np.linalg.norm(h-h.mean(1,keepdims=True),axis=2).max()<1e-9:break
        p=rotate(p,-k.field(rotate(p,-.5*h)))
    np.savez('half41602.npz',x=v[:,:5],y=p,steps=i)
    for q in (prev,p[0]):
        r=match(q,ref)
        print('match',label(q),r[0] if r else None,roles(q,label(q)),diag(q[None],[clique(5)]))
    print('steps',i)
    for a in ['test0','test128','test512','free','0.16','0.32','replicate_source','replicate_target','X0.08','X0.16','X0.32','X0.64']:
        f=np.load(a+'.npz')
        assert np.max(f['relative'])<1e-9 and np.isfinite(f['y']).all()
    z=pd.read_csv('test.csv')
    assert z.drop(columns='end').equals(pd.read_csv('prospective.csv'))
    print(pd.DataFrame([stats(t,b) for t,b in z[z.spread>=1e-10].groupby('arm')]).to_string(index=False))
