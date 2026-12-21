from summarize import *
def extend(row):
    name=f'{row.seed}_{row.graph}_{row.arm}'
    with np.load(D/(name+'.npz')) as z:
        p=m.H@z['frames'][128]
        edges=z['edges'].tolist()
    nb=adj(edges)
    step=np.full(25,.1)
    rng=np.random.default_rng(int(row.seed)+90100)
    selected=[row.i,row.j]
    out=[]
    for t in range(129,385):
        up=down=0.
        def contact():
            return np.exp(8*(p[row.i]@p[row.j].T-1))
        for i in rng.permutation(25):
            if i in selected:old=contact()
            m.update_single_module(p,step,i,nb[i],None,6)
            if i in selected:
                d=contact()-old
                up+=np.maximum(d,0).mean()
                down+=np.maximum(-d,0).mean()
        out.append([name,row.i,row.j,t,contact().mean(),up,down])
    print(name,row.i,row.j,row.up,np.mean([v[-2] for v in out[-16:]]),m.discrete_shared_counts(p))
    return out
if __name__=='__main__':
    l=pd.read_csv(D/'contacts.csv')
    out=[]
    for graph in ['free','linked']:
        sub=l[(l.category!='random')&(l.window=='late')&(l.graph==graph)]
        out.extend(extend(sub.loc[sub.up.idxmax()]))
    write('extended.csv',out,'run i j sweep load up down')
