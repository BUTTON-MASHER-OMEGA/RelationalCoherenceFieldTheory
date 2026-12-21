"""Check input preservation, ledger identities, scope and delivered artifact completeness."""
import gzip,json,re
import numpy as np
from core import *
from source_replay import manifest

def load(name):return json.loads((OUT/name).read_text(encoding='utf-8'))
def main():
    before=load('input_manifest_before.json');after=manifest();changes={k:[p for p in set(before[k])|set(after[k]) if before[k].get(p)!=after[k].get(p)] for k in before}
    dump('input_manifest_final.json',after);assert not any(changes.values()),changes
    assert all(not x for x in load('source_replay_comparison.json').values())
    numerical=load('source_numeric_summary.json');assert numerical['evaluations']==37500 and not numerical['scope_errors'] and not numerical['numeric_errors']
    assert '12 passed' in (OUT/'carbon_pytest.log').read_text(encoding='utf-8')
    assert '12 passed' in (OUT/'independent_pytest.log').read_text(encoding='utf-8')
    ledger_count=0;max_shell_error=0.;largest_sum_error=0.
    for p in OUT.glob('*traces.jsonl.gz'):
        for line in gzip.open(p,'rt',encoding='utf-8'):
            x=json.loads(line)
            if 'L_C' not in x:continue
            ledger_count+=1;err=abs(sum(x['shell_L_C'].values())-x['L_C']);max_shell_error=max(max_shell_error,err)
            assert err<1e-9 and x['topology_unchanged']
            for branch in ('C','S'):
                r=x[branch]
                if r is None:continue
                assert abs(r['R']-r['B']-r['delta_L'])<1e-9
                assert set(r['written_edges']).issubset(r['affected_edges'])
                assert set(r['written_vertices']).issubset(r['affected_vertices'])
    for file in ('B_trials.json','D_competing_summary.json','H_memory_summary.json','E_source_fixture_reproduction.json','E_structural_controls.json','G_compliant_and_anchored.json','G_same_fixture_generator_control.json'):
        for r in load(file):
            err=abs(r['R']-r['B']-r['net_delta']);largest_sum_error=max(largest_sum_error,err);assert err<1e-8,(file,err)
    F=load('F1_additive_accounting.json');assert F['net_delta']<0 and F['outer_after']>F['outer_before']
    assert abs(sum(F['shell_partition_final'].values())-F['final_L_C'])<1e-12
    required=['README','FINAL_REPORT','INDEPENDENT_REPRODUCTION','MATHEMATICAL_AUDIT','PROPAGATION_ROBUSTNESS','GENERALIZED_THRESHOLD_CELLS','COLLECTIVE_ACCOMMODATION',
              'STRUCTURAL_RESISTANCE_AND_MEMORY','ADMISSIBILITY_SCOPE_AUDIT','NEGATIVE_RESULTS','ASSUMPTIONS_AND_OPEN_QUESTIONS','UPSTREAM_CONTRACT_INVENTORY']
    assert all((HERE/(name+'.md')).is_file() for name in required)
    broken=[]
    for f in HERE.glob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)',f.read_text(encoding='utf-8')):
            if not link.startswith(('http','#')) and not (f.parent/link).exists():broken.append((f.name,link))
    assert not broken,broken
    report={'passed':True,'input_changed_files':changes,'preserved_file_counts':{k:len(v) for k,v in before.items()},'source_tests_passed':12,'independent_tests_passed':12,
            'source_evaluations_independently_checked':37500,'matched_trace_records_verified':ledger_count,'maximum_shell_sum_error':max_shell_error,
            'maximum_run_turnover_balance_error':largest_sum_error,'required_reports_present':len(required),'broken_local_links':broken,
            'interpretation':'Consistency/preservation checks pass; documented subject defects and conditional research limits remain.'}
    dump('verification.json',report);print(json.dumps(report,indent=2))

if __name__=='__main__':main()
