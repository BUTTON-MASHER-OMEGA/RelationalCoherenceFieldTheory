"""Recheck fixed sign decoders under joint label swaps for each independent seed."""
from pathlib import Path
import csv,itertools
root=Path(__file__).resolve().parent
src=root.parents[2]/'ops-antigravity/research/lco_phase4e_information'
out=[]
for file,cluster in [('trials.csv','seed'),('alternative_trials.csv','pair_id')]:
    with (src/file).open() as f: rows=list(csv.DictReader(f))
    for arm in sorted(set(r['arm'] for r in rows)):
        for key in ['core_chi_56','core_chi_192','ext_chi_192','ext_ring_chi_192','bnd_chi_late']:
            g={}
            for r in rows:
                if r['arm']!=arm:continue
                x=float(r[key])*(-1)**int(r['bit'])
                j=r[cluster]
                g[j]=g.get(j,0)+(1 if x>0 else -1 if x<0 else 0)
            s=sum(g.values())
            counts=sum(abs(sum(a*b for a,b in zip(g.values(),z)))>=abs(s) for z in itertools.product([-1,1],repeat=len(g)))
            out.append([file,arm,key,len(g),12+s/2,counts/2**len(g)])
with (root/'fixed_witness.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['data','arm','measure','clusters','correct_of_24_ties_half','two_sided_cluster_flip_p'])
    w.writerows(out)
