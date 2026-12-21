"""Post hoc pair separation test for the 3 + 2 alternative."""
from search import ROOT,np,csv
from itertools import combinations
def analyze(p):
    v=p.reshape(120,4)
    d=(v@v.T).reshape(5,24,5,24).max((1,3))
    angle=np.degrees(np.arccos(d.clip(-1,1)))
    def err(pair):
        target=np.array([[0 if i==j else 25.45 if i in pair and j in pair else 32.5 if i not in pair and j not in pair else 23.924 for i in range(5)] for j in range(5)])
        return abs(target-angle).max()
    pair=min(combinations(range(5),2),key=err)
    return dict(pair=str(pair),max_pattern_error=err(pair),angles=str(angle[np.triu_indices(5,1)].round(6).tolist()))
if __name__=='__main__':
    rows=[]
    for seed in [0,3011,3012,3013,3014,2081]:
        data=np.load(ROOT/f'batch{seed}.npz')['end'] if seed else np.load(ROOT/'free.npz')['end8_1']
        subset=[dict(seed=seed,index=i,**analyze(p)) for i,p in enumerate(data)]
        print(seed,sum(r['max_pattern_error']<.05 for r in subset),np.round(sorted(r['max_pattern_error'] for r in subset),3))
        rows.extend(subset)
    with (ROOT/'pattern.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
