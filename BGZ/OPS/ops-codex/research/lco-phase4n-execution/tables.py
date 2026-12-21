from contact import *
from analyze import dist
from congruence import match
import pandas as pd
def diag(p,graphs,start=None,w=None):
    K=Kernel(graphs,p if start is None else start,w)
    g=K.field(p)
    return np.linalg.norm(g,axis=-1).max(1),np.linalg.norm(g-g.mean(1,keepdims=True),axis=-1).max(1)
def label(x):
    k=kind(x)
    if k=='?' and match(x,np.load(D/'match909.npz')['target']) is not None:k='X'
    return k
def load(stage,name):return np.load(D/f'{stage}_{name}.npz')['p']
def run():
    p0,old,graphs,slots,df=inputs()
    p,end=initial()
    xx,cg,w,refs,prev=data()
    five=[];net=[];dom=[]
    for name in ['legacy']+[a[0] for a in cases()]:
        legacy=name=='legacy'
        if legacy or (D/f'neighborhood_{name}.npz').exists():
            v=old if legacy else load('neighborhood',name)
            a,b=diag(v,graphs)
            for j,x in enumerate(v):
                net.append([name,1200+j,*m.discrete_shared_counts(p0[j]),*m.discrete_shared_counts(x),a[j],b[j]])
        if legacy or (D/f'shapes_{name}.npz').exists():
            y=end if legacy else load('shapes',name)
            a,b=diag(y,[clique(5)]*len(y))
            for i,x in enumerate(y):
                task='formation' if i<16 else 'kick' if i<32 else 'saved' if i<40 else 'native'
                j=i%16 if i<32 else (i-32)%8
                before='-' if task=='formation' else kind(end[j]) if task=='kick' else str(group(old[j] if task=='saved' else v[j]))
                five.append([name,task,j,before,label(x),a[i],b[i],m.shell_error_600(x)])
            if legacy:
                for j,r in enumerate(df.itertuples()):
                    five.append([name,'saved',j,str(r.full),r.after,np.nan,np.nan,r.shell_error])
                    assert group(old[j])==r.full
        if legacy or (D/f'contact_{name}.npz').exists():
            y=prev if legacy else load('contact',name)
            a,b=diag(y,cg,xx,w)
            for j,x in enumerate(y):
                A,B0=refs[j];scale=dist(A,B0)
                r=m.stabilizers(x)[1]
                da=np.array([dist(q,A) for q in r])/scale
                db=np.array([dist(q,B0) for q in r])/scale
                aa,ab,ba,bb=da[:6].mean(),db[:6].mean(),da[6:].mean(),db[6:].mean()
                close='A' if max(aa,ba)<.2 else 'B' if max(ab,bb)<.2 else '-'
                near='A' if aa<ab and ba<bb else 'B' if aa>ab and ba>bb else '-'
                dom.append([name,['none','A','B'][j//8],1400+j%8,aa,ab,ba,bb,near,close,m.discrete_shared_counts(x)[1],a[j],b[j]])
    f=pd.DataFrame(five,columns='method test index initial end raw relative shell_error'.split())
    n=pd.DataFrame(net,columns='method seed initial_L initial_R L R raw relative'.split())
    d=pd.DataFrame(dom,columns='method anchor seed AA AB BA BB near close R raw relative'.split())
    for title,frame in [('five',f),('network',n),('dominance',d)]:
        frame.to_csv(D/(title+'.csv'),index=False)
        print(title)
        by=['method']+(['test'] if title=='five' else ['anchor'] if title=='dominance' else [])
        for k,z in frame.groupby(by,sort=False):
            result=''.join(z.end) if title=='five' else list(z[['L','R']].max(axis=1)) if title=='network' else (''.join(z.near),''.join(z.close),sum(z.R==24))
            print(k,result,'raw %d rel %d, max %.2g'%(sum(z.raw<1e-7),sum(z.relative<1e-7),z.relative.max()))
if __name__=='__main__':run()
