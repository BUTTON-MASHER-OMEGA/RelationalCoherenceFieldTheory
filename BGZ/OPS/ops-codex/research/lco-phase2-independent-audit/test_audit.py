"""Regression checks on independent mathematics, counterexamples and source repairs."""
import json,math,sys
import numpy as np
from core import *
from fixtures import domino
sys.path.insert(0,str(SUBJECT))

def load(name):return json.loads((OUT/name).read_text(encoding='utf-8'))
def to_source(s):
    sys.path.insert(0,str(SUBJECT))
    from lco_p2_core.state import RelationalState,RelationalConstraint,MemoryRecord
    return RelationalState(s.m.shape[1],{v:s.m[i] for i,v in enumerate(s.names)},
        [RelationalConstraint(e,s.names[u],s.names[v],s.m.shape[1],u_to_v=s.U[i]) for i,(e,(u,v)) in enumerate(zip(s.cids,s.ends))],
        memory={v:MemoryRecord(s.H[i],s.gamma[i]) for i,v in enumerate(s.names) if s.gamma[i]})
def source_event(s,p):
    from lco_p2_core.evaluator import ProposedEvent
    return ProposedEvent('AUDIT',initiating_vertices=tuple(s.names[v] for v in p.get('init',[])),
                         mode_updates={s.names[v]:m for v,m in p.get('mu',{}).items()},transport_updates={s.cids[e]:U for e,U in p.get('tu',{}).items()})

def test_source_numeric_reproduction():
    r=load('source_numeric_summary.json');assert r['evaluations']==37500 and r['max_error']<1e-10
    assert not r['scope_errors'] and not r['numeric_errors']
    assert all(not d for d in load('source_replay_comparison.json').values())

def test_domino_actual_margin_and_carrier():
    s,p,ops=domino(4);assert len(s.names)==32 and len(s.cids)==31
    sr=evaluate(s,p);rr=evaluate(sr['post'],proposal(sr['post'],ops[0]));skip=evaluate(s,proposal(s,ops[0]))
    assert abs(rr['scores'][0]+.140625)<1e-12 and abs(skip['scores'][0]-.078125)<1e-12
    assert abs(rr['B']-3)<1e-12 and abs(rr['R']-4)<1e-12
    run=run_pair(s,p,ops,periods=2);assert abs(run['final_L_C']-22)<1e-12 and run['amplifying_domino_prefix']==4
    assert [round(x['L_C'],10) for x in run['records'][:4]]==[19,20,21,22]

def test_two_edge_inequalities():
    for x in np.linspace(0,2,17):
        for y in np.linspace(x,2,17):
            for z in (0,.5,1,1.5,2):
                d=y-x;leaf=d*(.5+(x+y)/4);both=d*(5/6+17*(x+y)/36-2*z/9)
                pure=d*(1.5+(x+y)/4-z/2)
                assert leaf>=.5*d-1e-14 and both>=7*d/18-1e-14 and pure>=.5*d-1e-14
    r=load('minimum_theorem_footprint_counterexample.json');assert r['restricted_initiator']['accept'][0] and not r['natural_endpoints']['accept'][0]

def test_exact_finite_enumeration_domain():
    r=load('exact_cardinal_enumeration.json');assert r['total_full_states']==25344
    assert sum(x['secondary_pairs'] for x in r['states'])==0
    assert sum(x['accepted_generating_seeds'] for x in r['states'])==480

def test_perturbation_open_region():
    s=load('B_summary.json');assert all(x['complete_unconditional']==1 for x in s if x['amplitude_deg']<=.1)
    # Uniform bound: |delta(C)| <= 20*chord perturbation; all required margins survive.
    eps=math.radians(.1);assert 20*2*math.sin(eps/2)<.078125-TOL

def test_balanced_embedding_and_signed_neighbors_against_subject():
    from lco_p2_core.evaluator import ProposedEventEvaluator
    from lco_p2_core.profiles import AcceptanceProfile
    profile=AcceptanceProfile(PROFILES[0])
    for x in load('C_embedded_zero_and_signed_witnesses.json'):
        assert x['seed_accepted'] and x['seed_R']-x['seed_B']>0
        assert x['event']['accepted_C'] and not x['event']['accepted_S']
        f=x['fixture'];s=State(f['names'],f['cids'],np.array(f['ends']),np.array(f['modes']),np.array(f['transports']),np.array(f['anchors']),np.array(f['gamma']))
        p={'mu':{int(k):np.array(v) for k,v in x['seed']['mu'].items()}}
        a=to_source(s);sp=source_event(s,p);got=ProposedEventEvaluator().evaluate(a,sp)
        assert abs(got.net_resolved_mismatch_delta_L-(x['seed_R']-x['seed_B']))<1e-12
        assert profile.decide(got).accepted
        a.commit_proposal_atomic(sp);v=s.vi['f'];p2={'mu':{v:np.array(x['event']['concrete_writes_C']['mu'][str(v)])}}
        got=ProposedEventEvaluator().evaluate(a,source_event(s,p2));assert abs(got.net_resolved_mismatch_delta_L-x['event']['C']['delta_L'])<1e-12
        assert profile.decide(got).accepted
        assert not profile.decide(ProposedEventEvaluator().evaluate(to_source(s),source_event(s,p2))).accepted
    z=load('C_embedded_zero_and_signed_witnesses.json');assert z[0]['event']['C']['delta_L']>0 and abs(z[1]['event']['C']['delta_L'])<1e-12 and z[2]['event']['C']['delta_L']<0

def test_site_frame_covariance_of_independent_generator():
    from experiments_efg import gauges
    s,p,ops=domino(4);rng=np.random.default_rng(20261205);Qs=[np.linalg.qr(rng.normal(size=(2,2)))[0] for _ in s.names];g=gauges(s,Qs)
    pg={'mu':{v:Qs[v]@m for v,m in p['mu'].items()}};r=evaluate(s,p);rg=evaluate(g,pg)
    assert np.max(np.abs(r['scores']-rg['scores']))<1e-12
    a=evaluate(r['post'],proposal(r['post'],ops[0]));b=evaluate(rg['post'],proposal(rg['post'],ops[0]))
    assert np.max(np.abs(a['scores']-b['scores']))<1e-12

def test_orientation_frame_and_path_controls():
    f=load('F_orientation_counterexamples.json');m=f['minimal_frame_counterexample']
    assert abs(m['original_naive']['rigid_fraction']-1)<1e-12 and abs(m['gauged_naive']['rigid_fraction'])<1e-12
    assert abs(m['transport_aware']['rigid_fraction']-1)<1e-12
    r=f['independent_final_root_frame'];assert r['relational_invariance_error']<1e-12
    assert abs(r['original']['residual_rms']-r['independently_gauged_final']['residual_rms'])<1e-12
    assert abs(r['original']['rigid_fraction']-r['independently_gauged_final']['rigid_fraction'])>.1
    assert abs(f['nonflat_path_controls'][0]['fit']['mean_angle_deg']-f['nonflat_path_controls'][1]['fit']['mean_angle_deg'])>1

def test_memory_claim_and_new_p5_family_against_subject():
    from lco_p2_core.evaluator import ProposedEventEvaluator
    from lco_p2_core.profiles import AcceptanceProfile
    rows=load('H_memory_summary.json')
    selected=[r for r in rows if r['fixture']=='BW3' and r['profile']==PROFILES[0] and r['memory_regime'] in ('fixed_initial','EMA025_initial')]
    assert len(selected)==42 and all(r['seed_accepted'] and r['maximum_enabled_edge_shell']==4 for r in selected)
    s,p,ops=domino(4);s.H=s.m.copy();s.gamma[:]=.75
    for k in range(5):s.H[s.vi[f's_{k}']]=angle(3*math.pi/4)
    src=to_source(s);ev=ProposedEventEvaluator();prof=AcceptanceProfile(PROFILES[4]);sp=source_event(s,p)
    assert prof.decide(ev.evaluate(src,sp)).accepted;src.commit_proposal_atomic(sp)
    for op in ops:
        state=State.from_source(src);q=proposal(state,op);sq=source_event(state,q);got=ev.evaluate(src,sq)
        assert prof.decide(got).accepted and abs(got.net_resolved_mismatch_delta_L-1)<1e-12;src.commit_proposal_atomic(sq)

def test_propagation_not_inevitable_in_enumerated_tree():
    leaves=load('D_bounded_continuation_tree.json')['leaves'];assert len(leaves)==64
    assert any(x['enabled_event_count'] for x in leaves) and any(not x['enabled_event_count'] for x in leaves)
    for x in leaves:assert abs(x['R']-x['B']-x['net_delta'])<1e-10

def test_repair_limits_explicitly_reproduced():
    r=load('repair_audit.json');assert all(x['verdict']['equivalent'] and x['independent_reconstruction_error']<1e-9 for x in r['known_equivalence_controls'])
    assert r['triple_word_control']['length_two_max_difference']==0 and r['triple_word_control']['triple_traces']==[5.,-3.]
    assert sum(not x['verdict']['equivalent'] and x['verdict']['certified'] for x in r['near_rank_deficient_controls'])==24
    assert not r['injected_uncertified_control']['certified']
    assert max(r['polar_check'].values())<1e-12
    bad=next(x for x in r['validation_probes'] if x['name']=='constraint_ID_mismatch');assert bad['admissible'] and 'post_commit_access_exception' in bad
    assert not r['rejection_control']['committed'] and r['rejection_control']['unchanged']

def test_resolution_and_turnover_labels():
    for x in load('G_stiffness.json'):
        assert x['B1_derivative_at_zero']<0 and x['B1_curvature_at_zero']>0
    large=load('G_stiffness.json')[-1];assert 2.9<large['K_times_B1_angle']<3.1
    r=load('G_same_fixture_generator_control.json');assert r[0]['accepted_post_seed']==0 and r[1]['accepted_post_seed']>0
