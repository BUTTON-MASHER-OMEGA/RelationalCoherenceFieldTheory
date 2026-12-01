"""Check reproducibility boundaries and consistency of produced evidence."""
import gzip,hashlib,json,math
from collections import defaultdict
from pathlib import Path
import numpy as np
from audit_subject import SUBJECT,OUT,inventory,write
from refinement_experiments import PROFILES,BANK,TOL,GRAPHS

def load(name):return json.loads((OUT/name).read_text(encoding='utf-8'))

def main():
    manifest=load('subject_manifest_before.json')
    assert manifest==inventory()==load('subject_manifest_after.json')
    assert all(x['difference_count']==0 for x in load('replay_summary.json'))
    numeric=load('numeric_check_summary.json');assert numeric['evaluations']==16658 and not numeric['errors']
    assert all(x['deterministic'] and x['nonmutation'] and x['frame_error']<1e-10 and x['relabel_error']<1e-10 for x in load('invariance_controls.json'))
    graphmap={g.name:g for g in GRAPHS};checks=0
    for ledname,sumname,finite in [('proposal_event_ledger.jsonl.gz','continuation_summary.json',True),('continuous_proposals.jsonl.gz','continuous_summary.json',False)]:
        summaries={x['run']:x for x in load(sumname)};cum=defaultdict(lambda:[0.,0.,0,0])
        for line in gzip.open(OUT/ledname,'rt',encoding='utf-8'):
            x=json.loads(line);s=summaries[x['run']];g=graphmap[s['graph']]
            if finite:
                sc=x['score_differences'];pidx=PROFILES.index(s['profile']);expected=sc[s['profile']]<-TOL and (pidx!=3 or x['B']>TOL)
                assert x['accepted']==expected
                c=x['proposed_codes'] if x['accepted'] else x['before_codes'];b=x['proposed_bits'] if x['accepted'] else x['before_bits']
                assert abs(float(g.ell(c,b).sum())-x['after_total'])<1e-9
            else:
                m=np.array(x['modes']);b=x['bits'];L=sum(1-(-1)**b[i]*float(m[u]@m[v]) for i,(u,v) in enumerate(g.edges))
                assert abs(L-x['committed_total'])<1e-9
                if x['accepted']:assert x['scores'][s['profile']]<-TOL
            assert abs(x['R']-x['B']-x['delta_L'])<1e-9
            if x['accepted']:
                cum[x['run']][0]+=x['B'];cum[x['run']][1]+=x['R'];cum[x['run']][2]+=1
                if s['profile']=='P3_total_relational':assert x['delta_L']<-TOL
            cum[x['run']][3]+=1;checks+=1
        for run,s in summaries.items():
            B,R,n,ops=cum[run]
            assert abs(B-s['cumulative_B'])<1e-8 and abs(R-s['cumulative_R'])<1e-8 and n==s['accepted_count']
            assert abs(R-B-(s['final_total']-s['initial_total']))<1e-8
            assert ops==s.get('steps_recorded',s.get('opportunities_recorded'))
    regional=0
    for name in ('regional_histories.jsonl.gz','continuous_regions.jsonl.gz'):
        for line in gzip.open(OUT/name,'rt',encoding='utf-8'):
            x=json.loads(line)
            for r in x['regions'].values():
                assert abs(r['total']-r['internal']-r['boundary'])<1e-8
                if r['constraint_count']:
                    assert abs(r['total']/r['constraint_count']-r['mean'])<1e-10
                    assert abs(1-r['mean']-r['coherence'])<1e-10
                regional+=1
    for profile in PROFILES:
        tree=load(profile+'_tree_summary.json');assert tree['path_count_by_depth']==[19**i for i in range(4)]
    cycle=load('exact_cycle_replay.json');assert len(cycle['steps'])==12 and cycle['period']==4
    memory=load('memory_useful_path.json');assert len(memory)==12
    for x in memory:
        if x['profile'] in ('P1_initiating_B1','P2_complete_B1','P5_initiating_mean'):
            assert all(y['accepted'] for y in x['history']) and x['endpoint_memory_total']<1-1e-9
        elif x['profile']=='P4_P1_and_B_positive':assert not any(y['accepted'] for y in x['history'])
    gauge=load('gauge_equivalence_false_positive.json');assert gauge['subject_verdict']['equivalent'] and abs(np.diff(gauge['joint_holonomy_product_traces'])[0])>1
    report={'passed':True,'subject_files_unchanged':len(manifest),'fixture_evaluations_independently_checked':numeric['evaluations'],
            'matched_proposal_records_checked':checks,'regional_statistic_records_checked':regional,'fixture_replays_without_differences':8,
            'finite_transition_states':sum(x['states'] for x in load('finite_transition_summary.json') if x['profile']==PROFILES[0]),
            'source_pytest':'59 passed; previously executed in this audit','notes':'Checks audit artifact consistency, not correctness of all theoretical interpretations.'}
    write('verification.json',report);print(json.dumps(report,indent=2))

if __name__=='__main__':main()
