"""Independent witness replay, receiver perturbations and generalized threshold cells."""
import gzip,itertools,json,math,sys
from collections import Counter,defaultdict
import numpy as np
from core import *
from fixtures import make,domino,minimal,threshold
sys.dont_write_bytecode=True;sys.path.insert(0,str(SUBJECT))

def replay():
    from lco_p2_core.preflight_reproduction import build_w1_to_w5_witnesses
    from lco_p2_core.experiments_ab import build_minimal_net_amplifying_domino_witness
    from lco_p2_core.counterfactual_harness import OpportunityInstruction
    rows={};fixtures={};trace=gzip.open(OUT/'A_independent_traces.jsonl.gz','wt',encoding='utf-8')
    for name in ('BW0_K3','BW0_P4','BW1','C1','MW','BW3','C2'):
        s,p,ops=domino(1 if name=='BW3' else 4) if name in ('BW3','C2') else minimal(name)
        fixtures[name]={'state':s.snapshot(),'seed':p,'ops':ops}
        r=run_pair(s,p,ops,profile=4 if name=='MW' else 0,periods=180 if name=='C1' else 2,trace=trace,tag=name)
        rows[name]=strip_run(r)
        if name=='BW0_K3':
            conc=[{**ops[0],'kind':'concrete','vector':angle(.6*math.pi/2)}]
            rr=run_pair(s,p,conc,trace=trace,tag='BW0_K3_concrete54');rows['BW0_K3_concrete54']=strip_run(rr)
            rows['BW0_K3_proposal_difference']={'concrete_angle_deg':54.,'normalized_linear_mix_angle_deg':math.degrees(math.atan2(.6,.4))}
        if name in ('C1','C2'):
            forks=[]
            short=ops[:-1] if name=='C1' else ops
            for op in short:
                rr=run_pair(s,p,short,periods=1 if name=='C1' else 2,block_ids=[op['id']],trace=trace,tag=name+'_skip_'+op['id'])
                forks.append(strip_run(rr))
            rows[name+'_intermediate_skips']=forks
    # Compare independently rebuilt domino state with supplied fixture, including identity transports.
    sa,_,_=domino(4);sb=State.from_source(build_minimal_net_amplifying_domino_witness(4)[0])
    rows['domino_fixture_agreement']={'same_names':sa.names==sb.names,'same_cids':sa.cids==sb.cids,'same_ends':bool(np.array_equal(sa.ends,sb.ends)),
                                      'max_mode_difference':float(np.max(np.abs(sa.m-sb.m))),'max_transport_difference':float(np.max(np.abs(sa.U-sb.U)))}
    w={}
    for name,(st,prop,ignore) in build_w1_to_w5_witnesses().items():
        s=State.from_source(st);r=evaluate(s,event_from_source(s,prop),ignore);w[name]=compact(r)
    rows['W1_W5']=w
    st,prop,_=build_w1_to_w5_witnesses()['W3'];s=State.from_source(st);p=event_from_source(s,prop)
    copyop={'id':'copy_bad_neighbor','kind':'neighbor','v':s.vi['u'],'e':s.ei['eu_0'],'alpha':1.}
    rows['W3_two_op_continuation']=[strip_run(run_pair(s,p,[copyop],profile=i,trace=trace,tag='W3_two_op_'+str(i))) for i in range(6)]
    ops=[]
    for v,cid,alphas in [('u','e_uv',(.1,.25,.5,1.)),('v','e_uv',(.1,.25,.5,1.)),('u','eu_0',(.5,1.)),('v','ev_0',(.5,1.))]:
        ops +=[{'id':f'nmix_{v}_{cid}_a{a:g}','kind':'neighbor','v':s.vi[v],'e':s.ei[cid],'alpha':a} for a in alphas]
    r=run_pair(s,p,ops,periods=2,trace=trace,tag='W3_multistep')
    rows['W3_multistep']=strip_run(r);rows['W3_enabled_records']=[x for x in r['records'] if x['enabled_outside_generation']]
    # Profile dependence is an actual seed + continuation comparison, not a forced accepted seed.
    s,p,ops=domino(4);rows['BW3_profiles']=[strip_run(run_pair(s,p,ops,profile=i,trace=trace,tag='BW3_profile_'+str(i))) for i in range(6)]
    trace.close();dump('A_witness_replay.json',rows);dump('independent_fixtures.json',fixtures)

def perturbations():
    base,seed,ops=domino(4);categories={
        'aligned': [i for i,n in enumerate(base.names) if '_pos_' in n and not n.startswith('s0_')],
        'frustrated':[i for i,n in enumerate(base.names) if n.endswith('_neg')],
        'guides':[i for i,n in enumerate(base.names) if n.endswith('_guide') and n!='s0_guide'],
        'spine':[base.vi[f's_{i}'] for i in range(1,5)]}
    categories['combined']=sorted(set(sum(categories.values(),[])))
    rng=np.random.default_rng(2026120101);results=[];ledger=gzip.open(OUT/'B_perturbation_traces.jsonl.gz','wt',encoding='utf-8')
    # One coherent reference target e1 for each downstream event. Seed remains the supplied e1 write.
    fixed={op['id']:np.array([0.,1.]) for op in ops}
    configs=[]
    for cat in categories:
        for deg in (0.,1e-12,1e-9,1e-6,.1,1.,5.,15.,45.,90.,180.):
            for sign in (-1,1):configs.append((cat,'systematic',deg,sign,np.full(len(categories[cat]),math.radians(deg)*sign)))
        for deg in (1e-9,.001,.1,1.,5.,15.,45.,180.):
            for trial in range(32):configs.append((cat,'random_uniform',deg,trial,rng.uniform(-math.radians(deg),math.radians(deg),len(categories[cat]))))
    for index,(cat,kind,deg,trial,offsets) in enumerate(configs):
        for family in ('fixed_concrete','regenerated'):
            s=base.clone()
            for v,t in zip(categories[cat],offsets):
                Q=np.array([[math.cos(t),-math.sin(t)],[math.sin(t),math.cos(t)]]);s.m[v]=Q@s.m[v]
            tag=f'B/{index}/{family}'
            r=run_pair(s,seed,ops,fixed_vectors=family=='fixed_concrete',reference_vectors=fixed,trace=ledger,tag=tag)
            # Immediate-predecessor skip interventions from the actual C history.
            c=evaluate(s,seed)['post'] if r['seed_accepted'] else s.clone();depth=0;margins=[];skipmargins=[];stageflags=[];seen=set(evaluate(s,seed)['affected_edges'])
            for k,op in enumerate(ops,1):
                pp={'mu':{op['v']:fixed[op['id']]}} if family=='fixed_concrete' else proposal(c,op)
                rr=evaluate(c,pp);before=c.clone();prev=s.vi[f's_{k-1}'];before.m[prev]=s.m[prev]
                sp=evaluate(before,pp);margins.append(-float(rr['scores'][0])-TOL);skipmargins.append(float(sp['scores'][0])+TOL)
                fresh=[i for i in rr['affected_edges'] if i not in seen]
                causal=bool(r['seed_accepted'] and rr['accept'][0] and not sp['accept'][0] and np.any(rr['de'][fresh]>TOL))
                stageflags.append(causal)
                if causal and depth==k-1:depth=k
                if rr['accept'][0]:c=rr['post'];seen.update(rr['affected_edges'])
            complete=r['seed_accepted'] and depth==4
            results.append({'id':index,'family':family,'category':cat,'regime':kind,'amplitude_deg':deg,'trial':trial,'offsets_rad':offsets,
                            **strip_run(r),'causal_depth_with_predecessor_interventions':depth,'stage_causal_flags':stageflags,
                            'acceptance_margins':margins,'predecessor_skip_rejection_margins':skipmargins,
                            'outcome':'complete' if complete else 'partial' if r['seed_accepted'] and depth else 'failed',
                            'termination_mechanism':'seed_rejected' if not r['seed_accepted'] else 'tested_finite_four_stage_stream_exhausted' if complete else 'stage_rejected_or_not_predecessor_dependent'})
    ledger.close();dump('B_trials.json',results)
    grouped=defaultdict(list)
    for r in results:grouped[(r['family'],r['category'],r['regime'],r['amplitude_deg'])].append(r)
    summary=[]
    for key,rs in grouped.items():
        accepted=[r for r in rs if r['seed_accepted']];n=len(rs);margins=[x for r in rs for x in r['acceptance_margins']]
        summary.append({'family':key[0],'category':key[1],'regime':key[2],'amplitude_deg':key[3],'n':n,'seed_accepted':len(accepted),
            'seed_acceptance_rate':len(accepted)/n,'secondary_unconditional':sum(r['causal_depth_with_predecessor_interventions']>0 for r in rs)/n,
            'secondary_given_seed':sum(r['causal_depth_with_predecessor_interventions']>0 for r in accepted)/len(accepted) if accepted else None,
            'complete_unconditional':sum(r['outcome']=='complete' for r in rs)/n,
            'complete_given_seed':sum(r['outcome']=='complete' for r in accepted)/len(accepted) if accepted else None,
            'outcomes':dict(Counter(r['outcome'] for r in rs)),'causal_depth_counts':dict(Counter(r['causal_depth_with_predecessor_interventions'] for r in rs)),
            'mean_new_outside_edges':float(np.mean([r['new_outside_edges'] for r in rs])),'mean_B':float(np.mean([r['B'] for r in rs])),
            'mean_newly_affected_edges':float(np.mean([r['newly_affected_edge_count'] for r in rs])),
            'mean_R':float(np.mean([r['R'] for r in rs])),'mean_net_delta':float(np.mean([r['net_delta'] for r in rs])),
            'margin_quantiles_0_10_50_90_100':np.quantile(margins,[0,.1,.5,.9,1]).tolist()})
    dump('B_summary.json',summary);dump('B_configuration.json',{'seed':2026120101,'categories':{k:[base.names[i] for i in v] for k,v in categories.items()},'random_trials_per_cell':32,
          'families':'Original concrete writes fixed, versus same neighbor-copy instructions regenerated from perturbed local guides. Only initial receiver modes change; all adjacency/transports/seed/instructions/order fixed.',
          'causal_depth':'Consecutive stages accepted with outward generation, rejected when immediately preceding spine mode is restored to its pre-event value; natural seed-skip stream also recorded.'})
    print('Receiver perturbation trials:',len(results),flush=True)

def threshold_cells():
    rows=[]
    def C(s,t,n):return (s+t)/n-s*s/(n*n)
    for p,q,g in itertools.product(range(0,9),range(0,5),range(1,5)):
        n=p+q+g+2
        skip=C(p+q+1,p+q+1,n)-C(2*q+g,4*q+g,n)
        yes=C(p+q,p+q,n)-C(2*q+g+1,4*q+g+1,n)
        s,ev=threshold(p,q,g);r=evaluate(s,ev);a=s.clone();a.m[s.vi['up']]=angle(0);rr=evaluate(a,ev)
        assert abs(yes-r['scores'][0])<1e-12 and abs(skip-rr['scores'][0])<1e-12
        enabled=skip>=-TOL and yes<-TOL;delta=p-q-g-1
        rows.append({'p':p,'q':q,'g':g,'slots':n,'skip_delta_C':skip,'commit_delta_C':yes,'B':q+g+1,'R':p,'delta_L':delta,
                     'region':'not_enabled' if not enabled else 'net_resolution' if delta<0 else 'balanced' if delta==0 else 'net_generation'})
    angular=[]
    # Bounded independent one-factor tests around (4,1,1), not an unbounded Cartesian search.
    for axis,angles in [('guide',[-90,-30,0,30,60,90,120,150,180]),('upstream',[0,.001,.1,1,5,15,30,45,60,90,120,180]),
                        ('frustrated',[90,120,150,170,179,180]),('downstream',[0,1,5,15,30,60,90])]:
        for deg in angles:
            kw={axis:math.radians(deg)};s,ev=threshold(4,1,1,**kw);r=evaluate(s,ev);a=s.clone();a.m[s.vi['up']]=angle(0);rr=evaluate(a,ev)
            angular.append({'axis':axis,'angle_deg':deg,'skip_score':rr['scores'][0],'commit_score':r['scores'][0],'B':r['B'],'R':r['R'],'delta_L':r['delta_L'],'enabled':bool(r['accept'][0] and not rr['accept'][0])})
    dump('C_threshold_counts.json',rows);dump('C_threshold_angles.json',angular)
    balanced=[];tested=0
    # Solve the net-zero condition analytically for the upstream angle, then test both score margins.
    # This is a finite fixture search, not a new propagation term or runtime selector.
    for p,q,g,beta_deg,psi_deg in itertools.product(range(9),range(5),range(1,5),(15,30,45,60,90,120,150),(60,90,120,135,150,180)):
        beta=math.radians(beta_deg);psi=math.radians(psi_deg);a=1-math.cos(beta)
        A=(p-g)*a+q*(math.cos(psi)-math.cos(beta-psi));scale=2*math.sin(beta/2)
        if abs(A)>scale+1e-12:continue
        z=math.asin(float(np.clip(-A/scale,-1,1)))
        for alpha in (beta/2-z,beta/2-math.pi+z):
            tested+=1;s,ev=threshold(p,q,g,upstream=alpha,guide=beta,frustrated=psi);r=evaluate(s,ev);ss=s.clone();ss.m[s.vi['up']]=angle(0);skip=evaluate(ss,ev)
            if r['accept'][0] and not skip['accept'][0] and abs(r['delta_L'])<1e-9:
                balanced.append({'p':p,'q':q,'g':g,'guide_deg':beta_deg,'frustrated_deg':psi_deg,'upstream_rad':alpha,'skip_delta_C':skip['scores'][0],
                                 'commit_delta_C':r['scores'][0],'B':r['B'],'R':r['R'],'delta_L':r['delta_L']})
                if len(balanced)>=4:break
        if len(balanced)>=4:break
    dump('C_balanced_boundary_search.json',{'candidates_tested':tested,'witnesses':balanced,
          'domain':'p=0..8,q=0..4,g=1..4, guide angles 15,30,45,60,90,120,150 degrees; frustrated angles 60,90,120,135,150,180; both analytic upstream-angle roots. Stop at four witnesses.'})
    # Embed the balanced cell in a complete admissible primary-generation fixture.
    # Upstream has six aligned neighbors (including the receiver), two antipodal pads,
    # and one north guide. This avoids treating a forced upstream angle as a realized seed.
    full=[]
    for shift in (-.001,0.,.001):
        m={'up':angle(0),'f':angle(0),'receiver_q':angle(math.pi/3),'receiver_guide':angle(5*math.pi/6),'up_guide':angle(math.pi/2)}
        es=[('up_f','up','f',0),('f_q','f','receiver_q',0),('f_guide','f','receiver_guide',0),('up_g','up','up_guide',0)]
        for j in range(5):m[f'up_pos{j}']=angle(0);es.append((f'up_p{j}','up',f'up_pos{j}',0))
        for j in range(2):m[f'up_neg{j}']=angle(math.pi);es.append((f'up_n{j}','up',f'up_neg{j}',0))
        ss=make(m,es);t=math.pi/6+shift;seed={'mu':{ss.vi['up']:angle(t)},'label':'generalized_seed'}
        op={'id':'generalized_receiver','kind':'neighbor','v':ss.vi['f'],'e':ss.ei['f_guide'],'alpha':1.}
        run=run_pair(ss,seed,[op]);full.append({'upstream_angle_shift_rad':shift,'covariant_seed_neighbor_mix_alpha':math.tan(t)/(1+math.tan(t)),
                                            'fixture':ss.snapshot(),'seed':seed,**strip_run(run),'event':run['records'][0]})
    dump('C_embedded_zero_and_signed_witnesses.json',full)
    print('Generalized count cells:',len(rows),'angular probes:',len(angular),flush=True)

if __name__=='__main__':replay();perturbations();threshold_cells()
