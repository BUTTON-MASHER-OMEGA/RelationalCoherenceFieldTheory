"""Competing opportunities, bounded trees, and externally fixed memory sweeps."""
import gzip,itertools,math
from collections import Counter
import numpy as np
from core import *
from fixtures import domino,minimal

def bank(s,kind,alphas,active=None):
    active=list(range(len(s.names))) if active is None else active;ops=[]
    for v in active:
        if kind=='resultant':
            for a in alphas:ops.append({'id':f'res_{v}_{a:g}','kind':'resultant','v':v,'alpha':a})
        else:
            for e in np.flatnonzero(s.inc[v]):
                for a in alphas:ops.append({'id':f'{kind}_{v}_{e}_{a:g}','kind':kind,'v':v,'e':int(e),'alpha':a})
    return ops

def competing():
    s,p,original=domino(4);spines=[s.vi[f's_{i}'] for i in range(5)]
    banks={'restricted':[], 'neighbor_spines':bank(s,'neighbor',(.1,.25,.5,1.),spines),
           'neighbor_all':bank(s,'neighbor',(.1,.25,.5,1.)), 'resultant_spines':bank(s,'resultant',(.01,.05,.25,1.),spines),
           'resultant_all':bank(s,'resultant',(.01,.05,.25,1.)),
           'fine_neighbor_all':bank(s,'neighbor',(.001,.01,.05,.1)),
           'transport_joint_all':bank(s,'joint',(.25,1.))}
    rows=[];trace=gzip.open(OUT/'D_competing_traces.jsonl.gz','wt',encoding='utf-8')
    for name,extras in banks.items():
        seedr=evaluate(s,p);c=seedr['post'];frozen=[]
        for op in original+extras:
            pc=proposal(c,op);ps=proposal(s,op)
            if pc is None:continue
            rc=evaluate(c,pc);rs=evaluate(s,ps) if ps is not None else None
            if rc['accept'][0] and not (rs is not None and rs['accept'][0]) and any(rc['de'][e]>TOL for e in rc['affected_edges'] if e not in seedr['affected_edges']):
                frozen.append({'op_id':op['id'],'target_vertex':op.get('v'),'score':rc['scores'][0],'affected_edges':rc['affected_edges']})
        dump('D_frozen_enabled_'+name+'.json',{'alternatives':frozen,'distinct_target_vertices':sorted(set(x['target_vertex'] for x in frozen if x['target_vertex'] is not None)),
             'interpretation':'Each option is enabled separately at the same post-seed snapshot. Overlapping alternatives are not asserted jointly realizable.'})
        for schedule in ('original_first','accommodation_first','shuffle'):
            for seed in range(6 if schedule=='shuffle' else 1):
                rng=np.random.default_rng(2026120200+seed);sequence=[]
                while len(sequence)<512:
                    block=original+extras if schedule=='original_first' else extras+original
                    if schedule=='shuffle':block=[block[i] for i in rng.permutation(len(block))]
                    sequence.extend(block)
                sequence=sequence[:512];tag=f'D/{name}/{schedule}/{seed}'
                r=run_pair(s,p,sequence,trace=trace,tag=tag)
                # Count generated mismatch on newly touched edges separately from causal classification.
                resolved_prepared=sum(1 for x in r['records'] if x['committed_C'] and x['op'].get('v') is not None and '_neg' in s.names[x['op']['v']])
                rows.append({'bank':name,'schedule':schedule,'random_seed':2026120200+seed,'opportunity_budget':512,'base_bank_size':len(original)+len(extras),
                             'negative_pad_mode_commits':resolved_prepared,**strip_run(r)})
    trace.close();dump('D_competing_summary.json',rows)
    # Three-opportunity full C/S continuation domain on one 14-vertex threshold cell.
    a,seed,op=domino(1);extra=[{'id':'relax_frustrated','kind':'neighbor','v':a.vi['s1_neg'],'e':a.ei['e_s1_neg'],'alpha':1.},
                           {'id':'receiver_resultant','kind':'resultant','v':a.vi['s_1'],'alpha':1.},
                           {'id':'receiver_guide_small','kind':'neighbor','v':a.vi['s_1'],'e':a.ei['e_s1_guide'],'alpha':.1}]
    choices=op+extra;trees=[]
    for seq in itertools.product(range(len(choices)),repeat=3):
        r=run_pair(a,seed,[choices[i] for i in seq]);trees.append({'sequence':[choices[i]['id'] for i in seq],**strip_run(r)})
    dump('D_bounded_continuation_tree.json',{'root_fixture':'independently constructed BW3 one-stage','opportunities':3,'choices':choices,'leaf_count':len(trees),'leaves':trees,
           'note':'All 4^3 instruction sequences, including rejected/no-op branches. This finite tree is diagnostic, never used to choose a runtime event.'})
    print('Competing-bank matched runs:',len(rows),'tree leaves:',len(trees),flush=True)

def memory():
    rows=[];trace=gzip.open(OUT/'H_memory_traces.jsonl.gz','wt',encoding='utf-8')
    for fixture in ('BW3','BW1_chain'):
        base,p,ops=domino(4) if fixture=='BW3' else minimal('C1')
        if fixture=='BW1_chain':ops=ops[:-1]
        for gamma in np.linspace(0,1,21):
            for regime,eta in [('fixed_initial',0.),('EMA025_initial',.25),('pre_tension135',0.)]:
                s=base.clone();s.H=s.m.copy();s.gamma[:]=gamma
                if regime=='pre_tension135':
                    targets=[s.vi[f's_{i}'] for i in range(5)] if fixture=='BW3' else [s.vi[n] for n in ('hub','u1','out1','out2','out3')]
                    for v in targets:s.H[v]=angle(3*math.pi/4)
                for profile in range(6):
                    tag=f'H/{fixture}/{gamma:g}/{regime}/{profile}';r=run_pair(s,p,ops,profile=profile,periods=2,eta=eta,trace=trace,tag=tag)
                    rows.append({'fixture':fixture,'gamma':float(gamma),'memory_regime':regime,'eta':eta,'profile':PROFILES[profile],**strip_run(r),
                                 'memory_total_final_C':float(r['final_C'].fields()[1].sum())})
    trace.close();dump('H_memory_summary.json',rows)
    # Exact P1 initial-anchor formulas for the restricted right-angle BW3 stream.
    dump('H_memory_formulas.json',{'seed_P1_delta':'(-27 - 4 gamma + 7 gamma^2)/64','enabled_stage_P1_delta':'(-9 - 2 gamma + 7 gamma^2)/64',
         'seed_upper_bound_on_0_1':-.375,'stage_upper_bound_on_0_1':-.0625,
         'initial_fixed_or_EMA_conclusion':'Every restricted-stage P1 event remains strictly admissible for all gamma in [0,1]. Each focal anchor is still its initial anchor before its first accepted write.',
         'P5_pre_tension135_seed_and_enabled_stage':'(1 - sqrt(2) gamma)/8','P5_pre_tension135_skipped_stage':'(3 - sqrt(2) gamma)/8',
         'P5_memory_only_threshold':1/math.sqrt(2),'scope':'Prepared BW3 right-angle fixture and restricted one-write-per-spine stream; no added LCO terms or derived gamma.'})
    print('Memory/profile matched runs:',len(rows),flush=True)

if __name__=='__main__':competing();memory()
