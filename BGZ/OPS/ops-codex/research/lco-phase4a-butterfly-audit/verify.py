"""Check row coverage, Carbon checkpoints, alternate-bank witness, and reported counts."""
import audit as a
import csv,json,hashlib
from pathlib import Path
from collections import Counter
from escape import path
import numpy as np
R=a.ROOT
def rows(name):
    with (R/name).open() as f: return list(csv.DictReader(f))
main=rows('runs.csv')
follow=rows('followup.csv')
def key(x):
    return (x['kind'],x['g'],int(x['seed']),int(x['sched']),int(x['peak']),float(x['kick']),int(x['pre']))
assert Counter(map(key,main))==Counter(a.jobs())
assert len(follow)==360==len(set((x['axis'],key(x)) for x in follow))
allrows=main+follow
for x in allrows:
    assert len(json.loads(x['events']))==int(x['edits'])
    assert np.isfinite(json.loads(x['end'])).all()
    for sw,step,label,d in json.loads(x['events']):
        assert max(d.values())<=1e-10 and min(d.values())< -1e-10
for x in main[-4:]:
    if x['kind']=='random_replay':
        tag='driven' if int(x['peak']) else 'undriven'
        src=a.SRC/'checkpoints'/('ctrl_prerelax_Butterfly_5V_G5_binary_icosahedral_2I_s101_'+tag+'.json')
        ref=json.loads(src.read_text())['result']
        assert int(x['modes'])==ref['opportunity_and_decision_counts']['mode_accepted']
        e=json.loads(x['events'])
        assert len(e)==len(ref['transport_change_log'])
        for ev,orig in zip(e,ref['transport_change_log']):
            assert ev[:3]==[orig['sweep'],orig['step'],orig['label']]
            assert all(abs(val-orig['endpoint_score_deltas'][v])<1e-9 for v,val in ev[3].items())
    else:
        assert int(x['premodes'])==0
        if int(x['peak'])==0:
            assert (int(x['modes']),int(x['edits']),int(x['wedges_offered']))==(0,0,72)
        else:
            assert json.loads(x['events'])[0][:3]==[5,55,'wedge_sync_e_CD_via_E']
def select(**criteria):
    return [x for x in allrows if all(x.get(k,'j')==str(v) for k,v in criteria.items())]
def counts(n,**criteria):
    data=select(**criteria)
    assert len(data)==n
    stay=[x for x in data if int(x['edits'])==0]
    return [len(stay),sum(float(x['end_error'])<=.1 for x in stay)]
assert all(int(x['modes'])==int(x['edits'])==0 for x in select(kind='drive',peak=0))
d={}
d['pre']={p:counts(48,kind='random',pre=p) for p in [0,1,2,4,8,12,24,48]}
d['axis']={axis:[counts(12,kind='drive',peak=80,g=g,axis=axis)[0] for g in a.trio] for axis in 'ijk'}
d['kick']={k:counts(12,kind='kick',kick=k,g='I') for k in [.1,1,3,6,12,18]}
d['peak']={p:[counts(12,kind='drive',peak=p,g=g,axis='j')[0] for g in a.trio] for p in range(0,81,10)}
assert list(d['pre'].values())==[[0,0],[1,0],[3,0],[6,0],[15,0],[29,3],[39,32],[41,41]]
assert list(d['axis'].values())==[[0,0,0],[0,12,10],[12,12,1]]
assert list(d['kick'].values())==[[12,12],[12,9],[12,2],[8,0],[1,0],[0,0]]
assert list(d['peak'].values())==[[12,12,12],[12,12,12],[12,12,12],[9,12,12],[2,12,12],[2,12,12],[2,12,11],[0,12,10],[0,12,10]]
w=json.loads((R/'escape.json').read_text())
assert w==path([(0,1,2)]*2)
half=json.loads((R/'half_bank.json').read_text())
assert len(half)==12 and all(max(x['final_loop_deg'])<1e-10 for x in half)
assert all(x['events'][0][1].startswith('half_') for x in half)
d['source_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((a.SRC/'lco_p4a_core').glob('*.py'))}
d['numpy']=np.__version__
d['python']=a.sys.version
(R/'summary.json').write_text(json.dumps(d,indent=2))
print('PASS: 1144 original-bank rows, 2 Carbon checkpoint matches, balanced twins, escape and 12 half-bank runs')
