from analyze import *
def check():
    z=np.load(D/'1400_size_12.npz')
    p=m.H@z['frames'][0]
    H=p[:1]
    x=m.rotate(H,np.array([[.03,.05,-.01,.02,-.07,.04]]))
    o=p[1:6].reshape(1,-1,4)
    def loss(y):
        return m.score(y,o)[0]+.05*(1-(y*H).sum()/24)
    g=m.score(x,o,grad=True)[1]-.05/24*((x.transpose(0,2,1)@H).reshape(1,16)@m.GEN6.reshape(6,16).T)
    fd=np.array([(loss(m.rotate(x,h))-loss(m.rotate(x,-h)))/2e-5 for h in np.eye(6)*1e-5])
    print('gradient error',abs(g-fd).max())
    assert abs(g-fd).max()<1e-9
    for seed in SEEDS:
        ref=np.load(D/f'{seed}_size_12.npz')
        for arm in ['memA','memB','mutual','weakA','weakB']:
            with np.load(D/f'{seed}_{arm}_12.npz') as z:
                assert np.array_equal(z['edges'],ref['edges'])
                assert np.max(abs(z['frames'][0]-ref['frames'][0]))<1e-11
    df=pd.read_csv(D/'outcomes.csv')
    assert len(df)==160
    c=df[(df.links==0)&df.arm.isin(['equal','size','thin'])]
    print('unforced maximum drift',c[['AA','BB']].max().max())
    assert c[['AA','BB']].max().max()<1e-4
    x=df[df.links==12].merge(pd.read_csv(D/'pulses.csv'),on=['seed','arm'])
    x['prediction']=np.where(x.A_pulse<x.B_pulse,'A','B')
    x['match']=x.prediction==x.nearer
    x['resolved']=x.nearer!='-'
    x['fits']=((x.A_pulse-x.B_pulse)*(x.AA-x.BB)>0)
    x.to_csv(D/'comparison.csv',index=False)
    print(x.groupby('arm').agg(pa=('A_pulse','median'),pb=('B_pulse','median'),closer=('resolved','sum'),hits=('match','sum'),less_drift=('fits','sum')).round(3))
    print('A-B swap',sum((x[x.arm=='memA'].nearer.values=='A')&(x[x.arm=='memB'].nearer.values=='B')))
    print('left',df.L.value_counts())
    print('full without anchors',pd.crosstab(df[df.arm.isin(conditions.keys()-{'memA','memB'})].R,df[df.arm.isin(conditions.keys()-{'memA','memB'})].close))
if __name__=='__main__':check()
