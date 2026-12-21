"""Redirect Carbon's bounded replay and independently check its evaluator calls."""
import gzip,hashlib,importlib,json,math,subprocess,sys,time
from pathlib import Path
import numpy as np
from core import HERE,ROOT,SUBJECT,OUT,State,event_from_source,evaluate,dump,encode
sys.dont_write_bytecode=True;sys.path.insert(0,str(SUBJECT))

def manifest():
    groups={'phase2':SUBJECT,'phase1':ROOT/'projects/ops-antigravity/research/lco_phase1_foundations','phase1_codex':ROOT/'projects/ops-codex/research/lco-phase1-independent-audit','rcf':ROOT/'rcf','rcmt':ROOT/'rcmt'}
    out={}
    for name,path in groups.items():
        out[name]={}
        for p in path.rglob('*'):
            if not p.is_file() or any(x in ('.git','__pycache__','.pytest_cache') for x in p.parts):continue
            if name in ('rcf','rcmt') and (p.suffix not in ('.md','.py','.toml') or 'compressed' in p.name):continue
            out[name][str(p.relative_to(path))]=hashlib.sha256(p.read_bytes()).hexdigest()
    return out

def differences(a,b,path=''):
    if isinstance(a,dict) and isinstance(b,dict):
        r=[]
        if set(a)!=set(b):r.append((path,'different keys'))
        for k in set(a)&set(b):r.extend(differences(a[k],b[k],path+'/'+str(k)))
        return r
    if isinstance(a,list) and isinstance(b,list):
        r=[] if len(a)==len(b) else [(path,'different length')]
        for i,(x,y) in enumerate(zip(a,b)):r.extend(differences(x,y,path+'/'+str(i)))
        return r
    if isinstance(a,(int,float)) and isinstance(b,(int,float)):
        return [] if math.isclose(a,b,abs_tol=1e-8,rel_tol=1e-8) else [(path,[a,b])]
    return [] if a==b else [(path,[a,b])]

def main():
    before=manifest();dump('input_manifest_before.json',before)
    from lco_p2_core.evaluator import ProposedEventEvaluator
    orig=ProposedEventEvaluator.evaluate
    stats={'evaluations':0,'max_error':0.,'scope_errors':[],'numeric_errors':[]}
    ledger=gzip.open(OUT/'source_independent_evaluations.jsonl.gz','wt',encoding='utf-8')
    def wrapped(self,st,p,ignore_state_memory=False):
        got=orig(self,st,p,ignore_state_memory)
        if not got.admissible:return got
        s=State.from_source(st);r=evaluate(s,event_from_source(s,p),ignore_state_memory)
        ae=r['affected_edges'];av=r['affected_vertices'];iv=r['init'];b=r['before'];a=r['after'];dm=a[1]-b[1]
        ref={'resolved_benefit_B':r['B'],'resolved_generated_R':r['R'],'net_resolved_mismatch_delta_L':r['delta_L'],
             'resolved_relational_before_total':float(b[0][ae].sum()),'resolved_relational_after_total':float(a[0][ae].sum()),
             'affected_memory_before_total':float(b[1][av].sum()),'affected_memory_after_total':float(a[1][av].sum()),
             'memory_benefit_B_mem':float(np.maximum(-dm[av],0).sum()),'memory_generated_R_mem':float(np.maximum(dm[av],0).sum()),
             'net_memory_delta_L_mem':r['memory_delta'],'net_total_with_memory_delta':r['delta_L']+r['memory_delta'],
             'affected_total_with_memory_before':float(b[0][ae].sum()+b[1][av].sum()),'affected_total_with_memory_after':float(a[0][ae].sum()+a[1][av].sum())}
        for scope,vs in [('initiating',iv),('affected',av)]:
            ref[scope+'_vertex_rel_sum_delta']=float((a[2]-b[2])[vs].sum())
            for label,idx in [('phase_b1_score',3),('pure_rel_score',5)]:
                for word,arr in [('before',b),('after',a)]:ref[scope+'_'+label+'_'+word]=float(arr[idx][vs].sum())
                ref[scope+'_'+label+'_delta']=float((a[idx]-b[idx])[vs].sum())
        for word,arr in [('before',b),('after',a)]:ref['initiating_combined_mean_'+word]=float(arr[4][iv].sum())
        ref['initiating_combined_mean_delta']=float((a[4]-b[4])[iv].sum())
        err=max(abs(getattr(got,k)-v) for k,v in ref.items());stats['evaluations']+=1;stats['max_error']=max(stats['max_error'],err)
        if err>1e-8 and len(stats['numeric_errors'])<20:stats['numeric_errors'].append({'label':p.label,'error':err})
        scopes={'affected_constraints':[s.cids[i] for i in ae],'affected_neighborhood_vertices':[s.names[i] for i in av],
                'score_read_vertices':[s.names[i] for i in r['score_read_vertices']],'score_read_constraints':[s.cids[i] for i in r['score_read_edges']]}
        for k,vs in scopes.items():
            if set(getattr(got,k))!=set(vs) and len(stats['scope_errors'])<20:stats['scope_errors'].append({'label':p.label,'field':k})
        ledger.write(json.dumps({'label':p.label,'error':err,**ref})+'\n')
        return got
    ProposedEventEvaluator.evaluate=wrapped
    driver=importlib.import_module('run_phase2_experiments');driver.ROOT_DIR=OUT/'carbon_replay'
    status=driver.main();ProposedEventEvaluator.evaluate=orig;ledger.close();dump('source_numeric_summary.json',stats)
    diffs={}
    for p in (driver.ROOT_DIR/'results').glob('*.json'):
        old=SUBJECT/'results'/p.name
        if old.exists():diffs[p.name]=differences(json.loads(p.read_text()),json.loads(old.read_text()))
    dump('source_replay_comparison.json',diffs);dump('source_replay_status.json',status)
    after=manifest();dump('input_manifest_after_replay.json',after)
    assert before==after,'Source inputs changed';assert not stats['numeric_errors'] and not stats['scope_errors'],stats
    print(json.dumps(stats),flush=True)

if __name__=='__main__':main()
