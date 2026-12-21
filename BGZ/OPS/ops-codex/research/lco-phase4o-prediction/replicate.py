from roles import *
# Follow-up after 8/8 X to T transitions at .16 placed the singleton on the two side.
# Test two source states independently using fresh directions with identical radius.
if __name__=='__main__':
    rows=[]
    for j,key in enumerate(['source','target']):
        x=np.load(D/'match909.npz')[key].reshape(5,24,4)
        center,pairs=roles(x,'X')
        a=m.unit(np.random.default_rng(41900+j).normal(size=(32,5,6)))
        p=rotate(np.repeat(x[None],32,0),a*.16)
        y=np.concatenate([follow(b,4096) for b in np.array_split(p,4)])
        raw,rel=diag(y,[clique(5)]*len(y))
        np.savez('replicate_'+key+'.npz',x=p,y=y,raw=raw,relative=rel)
        for i,q in enumerate(y):
            k=label(q) if rel[i]<1e-9 else 'U'
            r=roles(q,k)
            rows.append(dict(source=key,trial=i,center=center,end=k,roles=str(r),same_X=(center,pairs)==r if k=='X' else None,center_in_two=center in r if k=='T' else None))
        t=pd.DataFrame(rows)
        print(t.groupby(['source','end']).agg({'trial':'count','same_X':'sum','center_in_two':'sum'}),flush=True)
        t.to_csv('replicate.csv',index=False)
