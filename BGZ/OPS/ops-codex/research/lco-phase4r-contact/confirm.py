from verify import *
rows=[]
for i in range(4):
    f=np.load('fresh'+str(i)+'.npz')
    for j,(x,y,e,r) in enumerate(zip(f['x'],f['y'],f['err'],f['res'])):
        row=dict(batch=i,index=j,arm='four5' if j<32 else 'random',initial=len(pairs(x@x.T)),regular=int(e<1e-4),res=r)
        if e<1e-4 or r>1e-9:
            v,a=relax(x[None],.5)
            row.update(half=check(v[0]@v[0].T,24),half_res=a[0])
            if r>1e-9:
                q,b=relax(y[None],1.)
                row.update(extra=check(q[0]@q[0].T,24),extra_res=b[0])
            print(row)
        rows.append(row)
write('fresh',[{k:r.get(k,'') for k in ['batch','index','arm','initial','regular','res','half','half_res','extra','extra_res']} for r in rows])
for h in [1.,.5]:
    z=np.load('contact'+str(h)+'.npz')
    print([i for i,g in enumerate(gram(z['b'][64:96])) if len(pairs(g)&{(k,k+4) for k in range(4)})!=4])

