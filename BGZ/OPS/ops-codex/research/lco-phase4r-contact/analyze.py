from assembly import *
def pairs(g,eps=.001):
    a=g.argmin(1)
    return {(i,int(j)) for i,j in enumerate(a) if i<j and a[j]==i and 2+2*g[i,j]<eps**2}
def drift(g,g0):
    e=(g-g0)[np.triu_indices(len(g),1)]
    return np.max(abs(e)),np.sqrt(np.mean(e*e))
def write(name,data):
    with open(name+'.csv','w',newline='') as f:
        z=csv.DictWriter(f,fieldnames=list(data[0]))
        z.writeheader();z.writerows(data)
def contact_stats(h):
    f=np.load('contact'+str(h)+'.npz')
    assert max(f['ares'].max(),f['bres'].max())<=1e-9
    a,b=[ref(n)@ref(n).T for n in [5,8]]
    old={(i,i+4) for i in range(4)}
    records=[]
    for t in ['start','t8','t32','t128','t512','release']:
        x=np.concatenate([f['a'],f['b']],1) if t=='release' else f[t]
        for i,g in enumerate(gram(x)):
            u,v=g[:5,:5],g[5:,5:]
            au,ar=drift(u,a);bu,br=drift(v,b)
            p=pairs(v)
            full=pairs(g)
            near=pairs(v,3)
            r=dict(arm=names[i//32],seed=i%32,t=t,a_error=au,a_rms=ar,b_error=bu,b_rms=br,a_ok=int(au<1e-4),b_ok=int(check(v,8)<1e-4),retained=len(old&p),same=int(p==old),mutual=len(old&near),strict=len(p),cross=sum(j<5<=k for j,k in full) if t!='release' else None,mean_orig_dot=np.mean([v[j,k] for j,k in old]))
            records.append(r)
    for t in ['t512','release']:
        for arm in names:
            z=[r for r in records if r['t']==t and r['arm']==arm]
            print(h,t,arm,'median rms',*[round(np.median([r[k] for r in z]),5) for k in ['a_rms','b_rms']],'a b same original mutual strict cross',*[sum(r[k] or 0 for r in z) for k in ['a_ok','b_ok','same','retained','mutual','strict','cross']])
    return records
def assemble_stats(h):
    records=[]
    for name,x in arms():
        f=np.load(name+str(h)+'.npz')
        assert np.allclose(x,f['x'])
        z=[]
        for i,(a,b) in enumerate(zip(gram(x),gram(f['y']))):
            prev,p=pairs(a),pairs(b)
            z.append(dict(arm=name,seed=i,initial=len(prev),final=len(p),preserved=len(prev&p),full=int(len(p)==12),regular=int(f['err'][i]<1e-4),res=f['res'][i]))
        records.extend(z)
        print(h,name,*[sum(r[k] for r in z) for k in ['initial','final','preserved','full','regular']],max(f['res']))
    return records
if __name__=='__main__':
    for h in [1.,.5]:
        write('contact'+str(h),contact_stats(h))
        if Path('random'+str(h)+'.npz').exists():write('assembly'+str(h),assemble_stats(h))
