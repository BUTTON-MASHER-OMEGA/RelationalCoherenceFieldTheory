from analyze import *
def check(p):
    a=axes(p)[1]
    d=np.linalg.norm(a[:,None,:,:]-a[0,:,None,:],axis=-1).min(2).max(0)
    g=a[0,d<1e-4]
    v=p.reshape(-1,4)
    assert np.all((v@v.T-np.eye(len(v))).max(1)<1-1e-8)
    err=np.linalg.norm(mul(g[:,None],g[None,:])[:,:,None]-g,axis=-1).min(2).max()
    assert err<1e-8
    angles=sorted(np.rint(np.degrees(np.arccos(g[:,0].clip(-1,1)))).astype(int))
    assert angles=={2:[0,180],4:[0,90,90,180],6:[0,60,60,120,120,180],
        24:[0]+8*[60]+6*[90]+8*[120]+[180]}[len(g)]
    return g,d[d<1e-4].max(),d[d>=1e-4].min() if len(g)<24 else None
rows=[]
for path in sorted(ROOT.glob('*_480.npz')):
    a=np.load(path)
    b,_,_=check(a['p120'])
    g,res,gap=check(a['p480'])
    assert len(g)==len(b)
    drift=np.linalg.norm(g[:,None]-b,axis=-1).min(1).max()
    rows.append(dict(run=path.stem,order=len(g),residual=res,next_error=gap,max_drift_deg=np.rad2deg(2*np.arcsin(drift/2))))
    if len(g)>2:print(rows[-1])
assert len(rows)==16
with (ROOT/'groups.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
