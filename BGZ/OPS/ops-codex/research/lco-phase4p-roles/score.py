from predict import *
from scipy.stats import binomtest
def score(name):
    f=np.load(name+'.npz')
    a=np.load(name+'_early.npz')
    y=f['y'];ll=f['ll']
    t=pd.read_csv(name+'_pred.csv',dtype={'two':str})
    print(name,dict(pd.Series(ll).value_counts()),float(f['rel'].max()))
    t['end']=ll[t.i]
    t['truth']=[roles(y[i],ll[i]) for i in t.i]
    t['hit']=[(r.single==r.truth[0] if r.end=='X' else r.two==''.join(map(str,r.truth)) if r.end=='T' else None) for r in t.itertuples()]
    if name.startswith('free'):
        for i in np.where(ll=='X')[0]:
            print('X seed',42000+128*int(name[-1])+i,'role',roles(y[i],'X'),'match',match(y[i],np.load(D/'match909.npz')['source'].reshape(5,24,4))[0])
            print(t[t.i==i][['t','single','hit']].to_string(index=False),[label(a['p'+str(j)][i]) for j in [0,8,32,128]])
    else:
        t['keep']=[r.c in r.truth if r.end=='T' else False for r in t.itertuples()]
        for k in ['weak','local','wide']:
            t[k+'_ok']=[r.keep and getattr(r,k) in r.truth for r in t.itertuples()]
        u=t[t.end=='T']
        print(u.groupby('t')[['keep','weak_ok','local_ok','wide_ok']].sum())
        z=u[(u.t==0)&u.keep]
        for k in ['weak','local','wide']:
            if len(z):
                r=binomtest(int(z[k+'_ok'].sum()),len(z),.25)
                print(k,r.statistic,r.proportion_ci(),r.pvalue)
    return t
if __name__=='__main__':
    t=pd.concat([score(name) for name in ['small','large','free0','free1'] if Path(name+'.npz').exists()],ignore_index=True)
    t.to_csv('results.csv',index=False)
    print(t[t.arm.str.startswith('free')].groupby(['end','t']).hit.agg(['count','sum']))
