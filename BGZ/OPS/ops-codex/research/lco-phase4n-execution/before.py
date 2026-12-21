"""Match every archive selection at t=0 to its 4I t=128 twin."""
from archive import *
def run():
    data=pd.read_csv('regroup_all.csv')
    cases=[]
    for r in data.itertuples():
        with np.load(I/f'{r.seed}_{r.graph}_{r.arm}.npz') as z:
            ids=list(map(int,r.modules.split('-')))
            cases.append(m.H@z['frames'][0,ids])
    x=np.array(cases)
    # Duplicates between graph assignments share the same starting frame.
    distinct,inv=np.unique(x.reshape(len(x),-1),axis=0,return_inverse=True)
    y=distinct.reshape(-1,5,24,4)
    result=np.concatenate([follow(b) for b in np.array_split(y,4)])
    ends=result[inv]
    np.savez('before.npz',p=ends)
    data['before_initial']=[kind(q) for q in x]
    data['before_relaxed']=[label(q) for q in ends]
    data['before_relative']=diag(ends,[clique(5)]*len(ends))[1]
    data.to_csv('before.csv',index=False)
    print('distinct',len(y),'max',data.before_relative.max())
    print(pd.crosstab(data.before_relaxed,data.midpoint))
    print(pd.crosstab([data.graph,data.full==24],data.before_relaxed))
    print(pd.crosstab([data.graph,data.full==24],data.midpoint))
    print('R counts by seed')
    for key,block in data.groupby(data.seed.str.replace('null','')):
        print(key,sum(block.before_relaxed=='R'),sum(block.midpoint=='R'))
if __name__=='__main__':run()
