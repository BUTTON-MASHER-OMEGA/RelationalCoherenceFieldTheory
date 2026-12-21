from summarize import *
b=pd.read_csv(D/'groups.csv')
target=np.repeat([23.83525,30.25508,30.54166],[4,2,4])
rows=[]
for z in b.itertuples():
    with np.load(D/f'{z.seed}_{z.graph}_{z.arm}.npz') as f:
        x=m.H@f['frames'][-1,5*z.slot:5*z.slot+5]
    assert kind(x)==z.released
    if z.released!='-':continue
    a=np.full(5,.1)
    rng=np.random.default_rng(z.seed+31000+z.slot)
    for _ in range(256):
        for i in rng.permutation(5):
            m.update_single_module(x,a,i,sorted(set(range(5))-{i}),None,6)
    angles=m.sorted_pair_min_angles_deg(x)
    print(z.seed,z.graph,z.arm,z.slot,kind(x),angles)
    rows.append([z.seed,z.graph,z.arm,z.slot,kind(x),max(abs(angles-target)),*angles])
write('exceptions.csv',rows,'seed graph arm slot after352 distance909 '+' '.join('angle'+str(i) for i in range(10)))
