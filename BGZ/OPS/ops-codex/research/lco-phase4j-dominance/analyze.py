from experiment import *
from scipy.optimize import linear_sum_assignment
import pandas as pd
def dist(x,y):
    c=np.maximum(0,2-2*x@y.T)
    return np.sqrt(c[linear_sum_assignment(c)].mean())
def spread(x):
    return max(dist(u,x[0]) for u in x)
def read(f):
    seed,arm,b=f.stem.split('_')
    with np.load(f) as z:
        p=m.H@z['frames']
        A,B=z['refs']
        e=z['edges']
        motion=z['path']
    assert np.allclose(np.linalg.norm(p,axis=-1),1)
    scale=dist(A,B)
    assert scale>.01
    ident=[int(seed),arm,int(b)]
    times=[]
    for t in [0,1,4,8,16,32,48,64]+list(range(81,97)):
        r=m.stabilizers(p[t])[1]
        da,db=np.array([[dist(y,A),dist(y,B)] for y in r]).T/scale
        left=[da[:6].mean(),db[:6].mean()]
        right=[da[6:].mean(),db[6:].mean()]
        if len(e):
            i,j=e.T
            load=np.exp(8*(p[t,i]@p[t,j].transpose(0,2,1)-1)).mean()
        else:load=np.nan
        times.append(ident+[t,*left,*right,load,np.mean(da[:6]<db[:6]),np.mean(da[6:]<db[6:])])
    late=np.mean([row[4:] for row in times[-16:]],axis=0)
    aa,ab,ba,bb=late[:4]
    close='A' if max(aa,ba)<=.2 else 'B' if max(ab,bb)<=.2 else '-'
    nearer='A' if aa<ab and ba<bb else 'B' if aa>ab and ba>bb else '-'
    L,R=m.discrete_shared_counts(p[-1])
    cross=np.mean([dist(u,v) for u in r[:6] for v in r[6:]])/scale
    return ident+[scale,*late,close,nearer,L,R,cross,spread(r[:6])/scale,spread(r[6:])/scale,motion[:,:6].sum()/6,motion[:,6:].sum()/(len(r)-6)],times
def analyze():
    rows=[];times=[]
    for f in sorted(D.glob('14*.npz')):
        row,series=read(f)
        rows.append(row);times.extend(series)
    common='seed arm links '
    fields='AA AB BA BB load A_nearer_A B_nearer_A '
    df=pd.DataFrame(rows,columns=(common+'separation '+fields+'close nearer L R cross spreadA spreadB motionA motionB').split())
    ts=pd.DataFrame(times,columns=(common+'t '+fields).split())
    df.to_csv(D/'outcomes.csv',index=False)
    ts.to_csv(D/'series.csv',index=False)
    df['full']=df.R==24
    df['nearA']=df.nearer=='A'
    df['nearB']=df.nearer=='B'
    df['captureA']=df.close=='A'
    df['captureB']=df.close=='B'
    print(df.groupby(['links','arm']).agg(n=('seed','size'),full=('full','sum'),a=('nearA','sum'),b=('nearB','sum'),A=('captureA','sum'),B=('captureB','sum'),AA=('AA','median'),BB=('BB','median'),cross=('cross','median'),load=('load','mean')).round(4).to_string())
if __name__=='__main__':analyze()
