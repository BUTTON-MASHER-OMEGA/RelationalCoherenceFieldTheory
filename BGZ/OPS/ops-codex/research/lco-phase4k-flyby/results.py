from flyby import *
from analyze import dist
import pandas as pd
def snapshot(f,refs,detail):
    x=m.H@f
    g=m.stabilizers(x)[1]
    scale=dist(*refs)
    a=np.mean([dist(q,refs[0]) for q in g[:6]])/scale
    b=np.mean([dist(q,refs[1]) for q in g[6:]])/scale
    # Each side has equal weight in the summary, irrespective of population.
    if not detail:return [a,b,(a+b)/2]
    def full(v):
        if max(dist(q,v[0]) for q in v)>1.01e-4:return False
        return m.discrete_shared_counts(x[:6] if len(v)==6 else x[6:] if len(v)==12 else x)[1]==24
    cross=np.mean([dist(q,r) for q in g[:6] for r in g[6:]])/scale
    return [a,b,(a+b)/2,cross,int(full(g[:6])),int(full(g[6:])),int(full(g))]
def summarize(paths):
    contacts=[];rows=[]
    for path in paths:
        seed,arm,name,n=path.stem.split('_')
        n=int(n)
        label=str(n) if name=='full' else name
        with np.load(path) as z:
            f=z['contact']
            refs=z['refs']
            assert abs(dist(*refs))>.01
            flux=z['flux']
            if len(flux):
                b,pre,post,up,down=flux.T
                impact=[int(sum(b)),np.average(post,weights=b),sum(up)/12,sum(down)/12,(sum(up)-sum(down))/12]
            else:impact=[0,np.nan,0,0,0]
            contact=snapshot(f[-1],refs,True)
            contacts.append([int(seed),arm,label,*impact,z['motion'][:,:6].sum()/6,z['motion'][:,6:].sum()/12,*contact])
            for mode in (['kept','off'] if arm=='mutual' else ['bare']):
                y=z[mode]
                assert np.allclose(f[-1],y[0])
                end=snapshot(y[-1],refs,True)
                series=[snapshot(y[t],refs,False)[2] for t in (1,4,16,32,56)]
                rows.append([int(seed),mode,label,*end,contact[2],*series,z[mode+'_motion'].sum()/18])
    fields='A B drift separation alignedA alignedB shared '
    c=pd.DataFrame(contacts,columns=('seed arm encounter doses load up down net travelA travelB '+fields).split())
    r=pd.DataFrame(rows,columns=('seed mode encounter '+fields+'at_split t1 t4 t16 t32 t56 recovery_motion').split())
    assert len(c)==144 and len(r)==216
    c.to_csv(D/'encounters.csv',index=False)
    r.to_csv(D/'recovery.csv',index=False)
    r['both']=r.alignedA*r.alignedB
    r['tail']=abs(r.drift-r.t56)
    print(r.groupby(['mode','encounter']).agg(split=('at_split','median'),A=('A','median'),B=('B','median'),drift=('drift','median'),sep=('separation','median'),both=('both','sum'),shared=('shared','sum'),tail=('tail','max')).round(4).to_string())
    print(c.groupby(['arm','encounter'])[['up','down','net','load','travelA','travelB']].median().round(5).to_string())
    for mode,g in r.groupby('mode'):
        w=g.pivot(index='seed',columns='encounter',values='drift')
        print(mode,'96 vs 1, ramp vs 8, ramp vs half')
        for i,j in [('96','1'),('ramp','8'),('ramp','half'),('ramp','repeat')]:
            v=w[i]-w[j]
            print(i,j,int((v>1e-5).sum()),round(v.median(),5))
if __name__=='__main__':summarize(sorted(D.glob('14*.npz')))


