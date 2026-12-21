"""Additional post hoc check of internal module geometry relative to sham."""
from results import *
def signature(y):
    # Pairwise closest-angle signature, label-preserving within one side.
    v=y.reshape(-1,4)
    mx=(v@v.T).reshape(len(y),24,len(y),24).max((1,3))
    return np.rad2deg(np.arccos(mx[np.triu_indices(len(y),1)].clip(-1,1)))
rows=[]
for seed in SEEDS:
    for arm in ['size','mutual']:
        base=np.load(D/f'{seed}_{arm}_sham_16.npz')
        for f in sorted(D.glob(f'{seed}_{arm}_*.npz')):
            z=np.load(f)
            name=f.stem.split('_')[2]
            if name=='full':name=f.stem.split('_')[-1]
            for mode in ['kept','off'] if arm=='mutual' else ['bare']:
                for side,s in [('A',slice(0,6)),('B',slice(6,None))]:
                    actual=m.H@z[mode][-1,s]
                    sham=m.H@base[mode][-1,s]
                    original=m.H@z['contact'][0,s]
                    err=lambda y:np.sqrt(np.mean((signature(actual)-signature(y))**2))
                    rows.append((seed,name,mode,side,err(sham),err(original)))
d=pd.DataFrame(rows,columns='seed encounter mode side rms_vs_sham rms_vs_start'.split())
d.to_csv(D/'internal.csv',index=False)
print(d.groupby(['mode','encounter']).rms_vs_sham.agg(['median','max']).round(4))
