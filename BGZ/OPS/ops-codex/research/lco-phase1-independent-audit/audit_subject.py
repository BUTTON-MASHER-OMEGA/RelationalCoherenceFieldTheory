"""Read-only audit of Carbon's LCO Phase 1; writes only beside this script.
Run with the glyphnet Python interpreter, -B. No geometry-specific experiments.
"""
from __future__ import annotations
import gzip, hashlib, importlib, json, math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
SUBJECT = ROOT / 'projects/ops-antigravity/research/lco_phase1_foundations'
sys.dont_write_bytecode = True
sys.path.insert(0, str(SUBJECT))
OUT = HERE / 'results'
OUT.mkdir(exist_ok=True)

def write(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, default=lambda x: x.tolist() if isinstance(x,np.ndarray) else x.item()), encoding='utf-8')

def inventory():
    return {str(p.relative_to(SUBJECT)):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in SUBJECT.rglob('*') if p.is_file() and '__pycache__' not in str(p)}

def independent(state, prop, ignore=False):
    """Compute directly from modes/matrices; no subject mismatch, scoring, update or policy calls."""
    changed = set(prop.mode_updates)
    aff = {e for e in state.constraint_ids if e in prop.transport_updates or
           state.constraint(e).u in changed or state.constraint(e).v in changed}
    av = changed | set(prop.memory_updates)
    for e in aff:
        c=state.constraint(e); av.update((c.u,c.v))
    iv=set(prop.initiating_vertices)
    for e in prop.initiating_constraints:
        c=state.constraint(e); iv.update((c.u,c.v))
    if not iv and not prop.initiating_constraints:
        iv=changed | set(prop.memory_updates)
        for e in prop.transport_updates:
            c=state.constraint(e); iv.update((c.u,c.v))
    m0={v:state.mode(v) for v in state.vertices}
    m1=dict(m0)
    for v,x in prop.mode_updates.items():
        x=np.asarray(x,float); m1[v]=x/np.linalg.norm(x)
    def matrix(e,after):
        c=state.constraint(e)
        x=prop.transport_updates.get(e,c.u_to_v) if after else c.u_to_v
        if hasattr(x,'u_to_v'): x=x.u_to_v
        return (-1)**int(x)*np.eye(state.mode_dim) if isinstance(x,(int,np.integer)) else np.asarray(x)
    es=set(aff)
    for v in av|iv: es.update(state.incident_constraint_ids(v))
    ls=[]; ns=[]
    for after,mm in enumerate((m0,m1)):
        ell={e:float(np.clip(1-mm[state.constraint(e).v]@matrix(e,after)@mm[state.constraint(e).u],0,2)) for e in es}
        nv={}
        for v in av|iv:
            vals=[ell[e] for e in state.incident_constraint_ids(v)]
            rec=state.memory_record(v)
            if after and v in prop.memory_updates: rec=prop.memory_updates[v]
            mem=0. if ignore or rec is None else float(rec.gamma*(1-rec.anchor@mm[v]))
            combined=np.array(vals+[mem]); pure=np.array(vals)
            nv[v]=(sum(vals),float(combined.mean()+combined.var()),float(pure.mean()+pure.var()) if len(vals) else 0.,mem)
        ls.append(ell); ns.append(nv)
    delta={e:ls[1][e]-ls[0][e] for e in aff}
    B=sum(max(0.,-x) for x in delta.values()); R=sum(max(0.,x) for x in delta.values())
    r={'resolved_benefit_B':B,'resolved_resistance_R':R,'net_resolved_mismatch_delta_L':R-B,
       'resolved_before_total':sum(ls[0][e] for e in aff),'resolved_after_total':sum(ls[1][e] for e in aff)}
    dm=[ns[1][v][3]-ns[0][v][3] for v in av]
    r.update(memory_benefit_B_mem=sum(max(0,-x) for x in dm),memory_resistance_R_mem=sum(max(0,x) for x in dm),
             net_memory_delta_L_mem=sum(dm),net_total_with_memory_delta=R-B+sum(dm))
    for label,vs in [('initiating',iv),('affected',av)]:
        r[label+'_vertex_rel_sum_delta']=sum(ns[1][v][0]-ns[0][v][0] for v in vs)
        for score,idx in [('phase_b1',1),('pure_rel',2)]:
            b=sum(ns[0][v][idx] for v in vs); a=sum(ns[1][v][idx] for v in vs)
            r.update({label+'_'+score+'_score_before':b,label+'_'+score+'_score_after':a,label+'_'+score+'_score_delta':a-b})
    return r,aff,av,delta

def main():
    from lco_foundations.proposal_evaluator import ProposedEventEvaluator, ProposedEvent, evaluate_refinement_sequence
    from lco_foundations.state import RelationalState,RelationalConstraint,MemoryRecord
    from lco_foundations.policies import AtomicProposalExecutor,PhaseB1InitiatingRegionPolicy
    before=inventory(); write('subject_manifest_before.json',before)
    orig=ProposedEventEvaluator.evaluate
    stats={'evaluations':0,'max_absolute_error':0.,'errors':[], 'by_fixture':{}}
    current=['controls']; witness_states={}
    ledger=gzip.open(OUT/'subject_numeric_checks.jsonl.gz','wt',encoding='utf-8')
    def wrapped(self,st,p,ignore_state_memory=False):
        result=orig(self,st,p,ignore_state_memory)
        if not result.admissible:return result
        ref,aff,av,delta=independent(st,p,ignore_state_memory)
        err=max(abs(getattr(result,k)-v) for k,v in ref.items())
        sets_ok=set(result.affected_constraints)==aff and set(result.affected_neighborhood_vertices)==av
        stats['evaluations']+=1; stats['max_absolute_error']=max(stats['max_absolute_error'],err)
        if err>1e-8 or not sets_ok:
            if len(stats['errors'])<20: stats['errors'].append({'fixture':current[0],'label':p.label,'error':err,'sets_ok':sets_ok})
        ledger.write(json.dumps({'fixture':current[0],'label':p.label,'error':err,'sets_ok':sets_ok,**ref})+'\n')
        if p.label.startswith('W'): witness_states[p.label]=(st.clone(),p,ignore_state_memory)
        return result
    ProposedEventEvaluator.evaluate=wrapped
    specs=[('fixture_a_constraint_count','fixtures_ab','run_fixture_a_constraint_count'),
           ('fixture_b_coherence_fixed_degree','fixtures_ab','run_fixture_b_coherence_fixed_degree'),
           ('fixture_c_connected_dependencies','fixtures_cd','run_fixture_c_connected_dependencies'),
           ('fixture_d_memory_experiments','fixtures_cd','run_fixture_d_memory_types'),
           ('fixture_e_asymmetric_alignment','fixtures_ef','run_fixture_e_asymmetric_alignment'),
           ('fixture_f_effective_gamma','fixtures_ef','run_fixture_f_effective_gamma'),
           ('section14_phase_b1_comparisons','policy_experiments','run_section14_phase_b1_frozen_comparisons'),
           ('section15_policy_experiments','policy_experiments','run_section15_acceptance_policy_experiments')]
    replay=[]
    def compare(a,b,path=''):
        errors=[]
        if isinstance(a,dict) and isinstance(b,dict):
            if a.keys()!=b.keys():errors.append((path,'keys'))
            for k in a.keys()&b.keys():errors+=compare(a[k],b[k],path+'/'+str(k))
        elif isinstance(a,list) and isinstance(b,list):
            if len(a)!=len(b):errors.append((path,'length'))
            for i,(x,y) in enumerate(zip(a,b)):errors+=compare(x,y,path+'/'+str(i))
        elif isinstance(a,(float,int)) and isinstance(b,(float,int)):
            if not math.isclose(a,b,abs_tol=1e-8,rel_tol=1e-8):errors.append((path,[a,b]))
        elif a!=b:errors.append((path,[a,b]))
        return errors
    for name,module,fn in specs:
        current[0]=name; count=stats['evaluations']; t=time.perf_counter()
        result=getattr(importlib.import_module('lco_foundations.'+module),fn)()
        write(name+'.json',result)
        recorded=json.loads((SUBJECT/'results'/ (name+'.json')).read_text(encoding='utf-8'))
        differences=compare(result,recorded)
        replay.append({'name':name,'seconds':time.perf_counter()-t,'differences':differences[:30], 'difference_count':len(differences)})
        stats['by_fixture'][name]=stats['evaluations']-count
        print(name, 'done', round(replay[-1]['seconds'],2), 's', 'differences',len(differences),flush=True)
    ProposedEventEvaluator.evaluate=orig; ledger.close()
    write('numeric_check_summary.json',stats);write('replay_summary.json',replay)
    rng=np.random.default_rng(20261129); controls=[]
    for label,(st,p,ignore) in witness_states.items():
        base=orig(ProposedEventEvaluator(),st,p,ignore)
        frames={v:np.linalg.qr(rng.normal(size=(st.mode_dim,st.mode_dim)))[0] for v in st.vertices}
        transformed=st.apply_local_frame_transformation(frames)
        mu={v:frames[v]@x for v,x in p.mode_updates.items()}
        tu={}
        for e,x in p.transport_updates.items():
            c=st.constraint(e); U=(-1)**x*np.eye(st.mode_dim) if isinstance(x,int) else x
            tu[e]=frames[c.v]@U@frames[c.u].T
        pp=ProposedEvent(p.event_family,initiating_vertices=p.initiating_vertices,initiating_constraints=p.initiating_constraints,mode_updates=mu,transport_updates=tu)
        got=orig(ProposedEventEvaluator(),transformed,pp,ignore)
        fields=('resolved_benefit_B','resolved_resistance_R','net_resolved_mismatch_delta_L','initiating_phase_b1_score_delta','affected_phase_b1_score_delta')
        gauge_err=max(abs(getattr(base,k)-getattr(got,k)) for k in fields)
        vm={v:'renamed_'+str(i) for i,v in enumerate(st.vertices)}; cm={e:'rel_'+str(i) for i,e in enumerate(st.constraint_ids)}
        rel=st.relabel(vm,cm,vertex_order=[vm[v] for v in reversed(st.vertices)],constraint_order=[cm[e] for e in reversed(st.constraint_ids)])
        rp=ProposedEvent(p.event_family,initiating_vertices=tuple(vm[v] for v in p.initiating_vertices),initiating_constraints=tuple(cm[e] for e in p.initiating_constraints),mode_updates={vm[v]:x for v,x in p.mode_updates.items()},transport_updates={cm[e]:x for e,x in p.transport_updates.items()})
        re=orig(ProposedEventEvaluator(),rel,rp,ignore)
        label_err=max(abs(getattr(base,k)-getattr(re,k)) for k in fields)
        h=st.canonical_sha256(); r1=orig(ProposedEventEvaluator(),st,p,ignore).to_dict();r2=orig(ProposedEventEvaluator(),st,p,ignore).to_dict()
        controls.append({'label':label,'frame_error':gauge_err,'relabel_error':label_err,'deterministic':r1==r2,'nonmutation':h==st.canonical_sha256()})
    write('invariance_controls.json',controls)
    # Adversarial validation and commit boundary probes, never applied to source artifacts.
    e=np.array([1.,0.]); st=RelationalState(2,{'a':e,'b':e},[RelationalConstraint('ab','a','b',2)])
    probes=[]
    for label,prop in [
        ('memory_gamma_out_of_bounds',ProposedEvent('MEMORY',memory_updates={'a':MemoryRecord(e,2,strict_upstream_bounds=False)})),
        ('memory_wrong_dimension',ProposedEvent('MEMORY',memory_updates={'a':MemoryRecord(np.array([1.,0.,0.]),.5)})),
        ('unknown_initiator',ProposedEvent('SINGLE_MODE',initiating_vertices=('missing',),mode_updates={'a':-e})),
        ('invalid_mode',ProposedEvent('SINGLE_MODE',mode_updates={'a':np.zeros(2)})),
        ('partial_invalid_commit',ProposedEvent('COORDINATED_MODES',mode_updates={'a':-e,'b':np.zeros(2)}))]:
        h=st.canonical_sha256(); rec={'label':label}
        try:
            ev=orig(ProposedEventEvaluator(),st,prop);rec['evaluator_admissible']=ev.admissible
        except Exception as ex:rec['evaluator_exception']=type(ex).__name__+': '+str(ex)
        try:
            st.apply_in_place_atomic(mode_updates=prop.mode_updates,memory_updates=prop.memory_updates)
            rec['commit']='success'
        except Exception as ex:rec['commit']=type(ex).__name__+': '+str(ex)
        rec['unchanged']=h==st.canonical_sha256();probes.append(rec)
    # Endpoint/path bookkeeping for explicit memory-only edits.
    stm=RelationalState(2,{'a':e},memory={'a':MemoryRecord(e,.5)})
    path=evaluate_refinement_sequence(stm,[ProposedEvent('MEMORY',memory_updates={'a':MemoryRecord(-e,.5)})])
    probes.append({'label':'memory_only_path','path_result':path.__dict__,'independent_total_with_memory_delta':1.})
    write('adversarial_validation.json',probes)
    after=inventory();write('subject_manifest_after.json',after)
    assert before==after,'Original package changed'
    assert not stats['errors'],stats['errors']
    write('audit_summary.json',{'source_preserved':before==after,'source_file_count':len(before),'numeric_checks':stats,'fixtures_replayed':len(replay)})

if __name__=='__main__': main()
