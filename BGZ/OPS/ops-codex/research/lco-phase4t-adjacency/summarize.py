from refine import *
import pandas as pd
def rows(name):
    f=np.load(name+'.npz')
    g,m,m0,h=[f[k] for k in ['g','m','m0','hist']]
    assert f['lo']>-1e-10 and f['dev']<1e-10 and np.linalg.eigvalsh(g).min()>-1e-10
    w=np.linalg.eigvalsh(g)
    for i,(q,b) in enumerate(zip(g,m)):
        j=f['idx'][i]
        group='late' if name.endswith('_late') else ['random','native','bipartite'][j//8]
        add,drop=h[:,i,:2].sum(0)
        assert b.sum()//2==96+add-drop
        yield dict(policy=name.split('_')[0],graph=group,index=j,added=int(add),removed=int(drop),edges=b.sum()//2,original=(b&m0[i]).sum()//2,isolated=(b.sum(1)==0).sum(),components=nx.number_connected_components(nx.from_numpy_array(b)),late_edits=h[-20:,i,:2].sum(),pr=576/(q*q).sum(),rank=sum(w[i]>1e-6*w[i,-1]),near=np.triu(q>.99,1).sum(),active=score(q,b).mean(),registered=score(q,m0[i]).mean(),speed=speed(g[i:i+1],m[i:i+1])[0])
def report():
    df=pd.DataFrame([r for a in arms for n in [a,a+'_late'] if Path(n+'.npz').exists() for r in rows(n)])
    df.to_csv('outcomes.csv',index=False)
    print(df.groupby(['graph','policy']).agg({'added':'sum','removed':'sum','pr':'median','rank':'median','near':'median','late_edits':'sum','components':'max','speed':'max'}).round(6).to_string())
    for a in arms:
        f=np.load(a+'.npz');u=np.load(a+'_half.npz')
        print(a,'edited runs',sum(f['hist'][:,:,0].sum(0)>0),'half same graph',np.array_equal(f['m'][u['idx']],u['m']),'max diff',abs(f['g'][u['idx']]-u['g']).max(),'last edits',np.where(f['hist'][:,:,:2].sum((1,2))>0)[0][-4:])
if __name__=='__main__':report()
