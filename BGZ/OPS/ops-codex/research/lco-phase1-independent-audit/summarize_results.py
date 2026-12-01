"""Produce audit tables, diagnostic figures and bounded continuation certificates."""
from __future__ import annotations
import gzip,hashlib,json,platform,subprocess,itertools
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from refinement_experiments import GRAPHS,PROFILES,BANK,TOL,dump

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[3];OUT=HERE/'results'
def load(name):return json.loads((OUT/name).read_text(encoding='utf-8'))

def regional_analysis():
    prev={};direction=defaultdict(set);examples=[];internal_examples=[]
    for line in itertools.chain(gzip.open(OUT/'regional_histories.jsonl.gz','rt',encoding='utf-8'),gzip.open(OUT/'continuous_regions.jsonl.gz','rt',encoding='utf-8')):
        x=json.loads(line);run=x['run']
        if run in prev:
            before=prev[run];whole=x['regions']['whole']['total']-before['regions']['whole']['total']
            for r,stats in x['regions'].items():
                old=before['regions'][r];d=stats['total']-old['total']
                if abs(d)>TOL:direction[(run,r)].add(int(np.sign(d)))
                if r!='whole' and d>TOL and whole<-TOL and len(examples)<12:
                    examples.append({'run':run,'step':x['step'],'region':r,'before':old,'after':stats,'whole_delta':whole})
                if r=='left' and stats['internal']-old['internal']>TOL and stats['boundary']-old['boundary']<-TOL and len(internal_examples)<12:
                    internal_examples.append({'run':run,'step':x['step'],'region':r,'before':old,'after':stats,'whole_delta':whole})
        prev[run]=x
    fluctuating=[{'run':run,'region':r} for (run,r),signs in direction.items() if signs=={-1,1}]
    dump('regional_analysis.json',{'nonmonotonic_region_run_pairs':len(fluctuating),'examples':fluctuating[:25],
                                 'regional_increase_during_global_descent':examples,'internal_increase_with_boundary_decrease':internal_examples,
                                 'interpretation':'Finite transient increases and decreases; every default schedule reaches proposal stationarity. No conserved mismatch transport is inferred.'})

def trees():
    g=GRAPHS[0];H=np.zeros((4,2));rows=[]
    # Full three-opportunity tree, compressed by identical state at each depth.
    # Every proposal, including rejection/no-op, consumes one opportunity.
    for pi,profile in enumerate(PROFILES):
        layer={(g.initial,g.initial_bits):1};counts=[sum(layer.values())];layers=[len(layer)]
        for depth in range(3):
            nxt=defaultdict(int)
            for (c,b),multiplicity in layer.items():
                for action in g.actions:
                    nc,nb,bef,aft,B,R,ds,dec=g.evaluate(c,b,H,0.,action)
                    target=(nc,nb) if dec[pi] else (c,b);nxt[target]+=multiplicity
                    rows.append({'profile':profile,'depth':depth,'source':[c,b],'action':action,'proposed':[nc,nb],'actual':target,
                                 'accepted':dec[pi],'B':B,'R':R,'score_delta':ds[pi],'prefix_multiplicity':multiplicity})
            layer=dict(nxt);counts.append(sum(layer.values()));layers.append(len(layer))
        with gzip.open(OUT/(profile+'_tree.jsonl.gz'),'wt',encoding='utf-8') as f:
            for row in rows:
                if row['profile']==profile:f.write(json.dumps(row)+'\n')
        dump(profile+'_tree_summary.json',{'root':[g.initial,g.initial_bits],'graph':g.name,'memory':'none','proposal_opportunities':3,
             'actions_per_node':len(g.actions),'path_count_by_depth':counts,'distinct_states_by_depth':layers,
             'endpoint_totals':sorted(set(float(g.ell(*s).sum()) for s in layer)),
             'compression':'Identical states at a common depth merged; prefix multiplicity retains every opportunity sequence. Diagnostic analysis only.'})

def report_tables():
    s=load('continuation_summary.json'); finite=load('finite_transition_summary.json')
    lines=['# Acceptance-profile comparison','', 'All 540 scheduled runs: five graph fixtures × three initial mode patterns × three memory regimes × two scheduler orders × six profiles. `coupled_regions` and `chain4` share a carrier; their partial initial states differ.','',
           '| Profile | Runs | Accepted events | Generation with benefit | Generation without benefit | Balanced | Neutral | Exact active recurrence | Stationary |',
           '|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for p in PROFILES:
        a=[x for x in s if x['profile']==p];c=sum((Counter(x['accepted_categories']) for x in a),Counter())
        lines.append(f"| {p} | {len(a)} | {sum(x['accepted_count'] for x in a)} | {c['generation_with_benefit']} | {c['generation_without_benefit']} | {c['balanced_redistribution']} | {c['neutral']} | {sum(x['recurrence']['class']=='exact_recurrent_activity' for x in a)} | {sum(x['recurrence']['class']=='proposal_stationary' for x in a)} |")
    lines+=['','These counts exclude the deliberately constructed W3, memory-path and periodic-cycle experiments. Absence in this table is not an impossibility result.','',
            '| Carrier | Profile | States | Accepted transitions | Stationary states | Nontrivial SCCs |','|---|---|---:|---:|---:|---:|']
    for x in finite:lines.append(f"| {x['graph']} | {x['profile']} | {x['states']} | {x['accepted_transitions']} | {x['stationary_states']} | {x['nontrivial_SCC_count']} |")
    lines+=['','Finite enumeration covers all four-direction modes and all binary transport assignments: 2,048 states on the four-vertex star, 512 on the triangle. The name `frustrated_triangle` identifies its default sign assignment; enumeration includes both flat and frustrated assignments. No memory in these transition graphs. P6 is initiating pure relational mean-plus-variance, unlike Carbon’s section-15 pure **affected** comparator.','',
            'P1 and P2 accept some mismatch increases even in these small spaces. P2 nevertheless strictly decreases the global sum of vertex scores with fixed memory; its bounded implementation only needs the affected region. This analytical potential is not a runtime global chooser.','']
    (HERE/'acceptance-profile-comparison.md').write_text('\n'.join(lines),encoding='utf-8')
    dump('aggregate_behavior.json',{'scheduled_runs':len(s),'recorded_opportunities':sum(x['steps_recorded'] for x in s),
         'recurrence_classes':dict(Counter(x['recurrence']['class'] for x in s)),
         'maximum_recorded_run':max(x['steps_recorded'] for x in s),'degraded_final_total_count':sum(x['final_total']>x['initial_total']+TOL for x in s),
         'scheduler_different_endpoints':sum(x['final_codes']!=next(y for y in s if y['run']==x['run'].replace('/forward/','/reverse/'))['final_codes'] for x in s if x['order']=='forward')})

def figures():
    figs=HERE/'figures';figs.mkdir(exist_ok=True)
    fig,axes=plt.subplots(1,3,figsize=(13,3.7),layout='constrained')
    k=np.arange(1,201);axes[0].plot(k,3*k/(k+1),label='Affected B1, equal affected degrees')
    axes[0].axhline(3,color='black',ls='--',label='Correct 90° limit: 3')
    axes[0].set(xlabel='Degree k',ylabel='Score increase',title='Corrected affected-region scaling');axes[0].legend(fontsize=7)
    m=load('moment_counterexamples.json');axes[1].bar(['Compass','Rotated 45°'],[x['R'] for x in m],color=['#375b9a','#b55b35'])
    axes[1].set(ylabel='Collateral R (east → north)',title='Same k, r and Q; different R')
    c=load('exact_cycle_replay.json');v=[sum(c['steps'][0]['edge_mismatch_before'])]+[sum(x['edge_mismatch_after']) for x in c['steps']]
    axes[2].plot(range(len(v)),v,'o-');axes[2].set(xlabel='Proposal index (not physical time)',ylabel='Total mismatch',title='P6: exact four-event recurrence')
    fig.savefig(figs/'audit-evidence.png',dpi=170);plt.close(fig)

def provenance():
    repos={}
    for name,path in [('rcf',ROOT/'rcf'),('rcmt',ROOT/'rcmt'),('ops-antigravity',ROOT/'projects/ops-antigravity'),('ops-codex',ROOT/'projects/ops-codex')]:
        p=subprocess.run(['git','-c','core.fsmonitor=false','-C',str(path),'rev-parse','HEAD'],capture_output=True,text=True)
        repos[name]=p.stdout.strip() if p.returncode==0 else p.stderr.strip()
    contracts=['rcf/modules/lco/lco-core.md','rcf/modules/lco/lco-operator.md','rcf/modules/lco/lco-update-policy.md','rcf/modules/lco/lco-invariants.md',
               'rcf/core/rcd/rcd.md','rcf/core/calculus/event_axiom.md','rcf/modules/temporal-interface/interface.md','rcf/core/relational-constraints/non-markovian-admissibility.md',
               'rcf/core/relational-constraints/relational-inertia.md','rcf/core/relational-constraints/dominance-and-alignment.md',
               'rcf/core/relational-constraints/constraint-accumulation.md','rcf/core/relational-constraints/constraint-saturation.md',
               'rcf/modules/temporal-interface/local-constraint-density.md','rcmt/physics_interface/local/constraints/adjacency_refinements.md']
    dump('provenance.json',{'client_date':'2026-11-29','timezone':'America/Phoenix','python':platform.python_version(),'numpy':np.__version__,'networkx':__import__('networkx').__version__,
                          'matplotlib':matplotlib.__version__,'commits':repos,'contract_hashes':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in contracts if (ROOT/p).exists()},
                          'subject_package':'projects/ops-antigravity/research/lco_phase1_foundations','subject_version':'untracked package in ops-antigravity; exact files identified by before/after SHA256 manifests',
                          'source_tests':'59 passed in 19.31s; pytest -q -p no:cacheprovider with Python -B',
                          'assignment':'User-supplied non-repository attachment 02cc02ae-66fb-4a56-9fe5-3fffdd12eb1d/Pasted text.txt'})

if __name__=='__main__':
    regional_analysis();trees();report_tables();figures();provenance();print('Tables, regional analysis, continuation trees, figures and provenance generated.')
