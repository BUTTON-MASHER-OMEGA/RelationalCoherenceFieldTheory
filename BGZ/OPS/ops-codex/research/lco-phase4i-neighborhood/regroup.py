from summarize import *
rows=[]
for r in pd.read_csv(D/'neighborhoods.csv').itertuples():
    rng=np.random.default_rng(int(r.seed.replace('null',''))+17000)
    slots=np.arange(5)*5+rng.integers(0,5,size=5)
    with np.load(D/f'{r.seed}_{r.graph}_{r.arm}.npz') as f:
        p=m.H@f['frames'][128,slots]
    before=kind(p)
    shared=max(m.discrete_shared_counts(p))
    steps=np.full(5,.1)
    neighbors=[sorted(set(range(5))-{i}) for i in range(5)]
    for t in range(96):
        for i in rng.permutation(5):
            m.update_single_module(p,steps,i,neighbors[i],None,6)
    rows.append([r.seed,r.graph,r.arm,r.category,r.shared,shared,'-'.join(map(str,slots)),before,kind(p),m.shell_error_600(p)])
write('regroup.csv',rows,'seed graph arm category full selected modules before after shell_error')
z=pd.read_csv(D/'regroup.csv')
print(pd.crosstab([z.category,z.full],z.after))
print(pd.crosstab(z.selected,z.after))
