"""Build descriptive tables, audit figures and reproduction provenance."""
import json,math,platform,subprocess
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from core import *

def load(name):return json.loads((OUT/name).read_text(encoding='utf-8'))
def main():
    B=load('B_summary.json');D=load('D_competing_summary.json');H=load('H_memory_summary.json');E=load('E_source_fixture_reproduction.json')
    lines=['# Descriptive result tables','','Generated from machine-readable results; counts refer only to the declared experimental domains.','',
           '## Paired random receiver perturbations, all categories together','','| Maximum offset (degrees) | Family | n | Seed accepted | Complete | Secondary frequency |','|---:|---|---:|---:|---:|---:|']
    for r in B:
        if r['category']=='combined' and r['regime']=='random_uniform':
            lines.append(f"| {r['amplitude_deg']:g} | {r['family']} | {r['n']} | {r['seed_accepted']} | {r['outcomes'].get('complete',0)} | {r['secondary_unconditional']:.5f} |")
    lines+=['','## Competing opportunity banks','','| Bank | Schedule | Complete original amplifying path | n | Mean final L |','|---|---|---:|---:|---:|']
    groups=defaultdict(list)
    for r in D:groups[(r['bank'],r['schedule'])].append(r)
    for key,rs in groups.items():
        lines.append(f"| {key[0]} | {key[1]} | {sum(x['amplifying_domino_prefix']==4 for x in rs)} | {len(rs)} | {np.mean([x['final_L_C'] for x in rs]):.6f} |")
    lines+=['','## Receiving structure after three proposal periods','','| Graph | Spread | Contacts | Published case | Mean turn (degrees) | Rigid fraction | Internal mean before → after | Boundary total before → after |','|---|---|---:|---|---:|---:|---|---|']
    for r in E:
        f=r['orientation_C'];lines.append(f"| {r['topology']} | {r['spread']} | {r['contacts']} | {r['published_case']} | {f['mean_angle_deg']:.6f} | {f['rigid_fraction']:.6f} | {f['internal_mean_before']:.6f} → {f['internal_mean_after']:.6f} | {f['boundary_total_before']:.6f} → {f['boundary_total_after']:.6f} |")
    lines+=['','Fractions and turn angles use the declared common across-snapshot frame convention; they are not absolute orientation observables. See COLLECTIVE_ACCOMMODATION.md.','']
    (HERE/'RESULT_TABLES.md').write_text('\n'.join(lines),encoding='utf-8')
    figs=HERE/'figures';figs.mkdir(exist_ok=True)
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    ax[0,0].plot(range(6),range(17,23),'o-',color='#325d99');ax[0,0].set(xlabel='Accepted-event count (not physical time)',ylabel='Single-counted total mismatch',title='Prepared BW3: finite net-generating path')
    for family,label in [('fixed_concrete','Fixed original writes'),('regenerated','Regenerated local guide copies')]:
        rows=[x for x in B if x['family']==family and x['category']=='combined' and x['regime']=='random_uniform' and x['amplitude_deg']>=.001]
        ax[0,1].semilogx([x['amplitude_deg'] for x in rows],[x['complete_unconditional'] for x in rows],'o-',label=label)
    ax[0,1].set(xlabel='Maximum initial angular perturbation (degrees)',ylabel='Observed complete-cascade fraction',ylim=(-.05,1.05),title='32 paired random trials per amplitude');ax[0,1].legend(fontsize=8)
    banks=list(dict.fromkeys(r['bank'] for r in D));x=np.arange(len(banks));width=.24
    for offset,order,label in [(-1,'original_first','Original first'),(0,'accommodation_first','Accommodation first'),(1,'shuffle','Shuffled (6 seeds)')]:
        vals=[np.mean([r['amplifying_domino_prefix']==4 for r in groups[(b,order)]]) for b in banks]
        ax[1,0].bar(x+offset*width,vals,width,label=label)
    ax[1,0].set_xticks(x,['Restricted','Neighbor\nspines','Neighbor\nall','Resultant\nspines','Resultant\nall','Fine\nneighbor','Joint\nall']);ax[1,0].tick_params(axis='x',labelsize=7)
    ax[1,0].set(ylabel='Complete original amplifying path fraction',ylim=(0,1.25),title='Expanded banks change available continuations');ax[1,0].legend(fontsize=7)
    for profile,regime,label in [(PROFILES[0],'fixed_initial','P1, initial anchors'),(PROFILES[4],'fixed_initial','P5, initial anchors'),(PROFILES[4],'pre_tension135','P5, 135° anchor tension')]:
        rows=[r for r in H if r['fixture']=='BW3' and r['profile']==profile and r['memory_regime']==regime]
        ax[1,1].plot([r['gamma'] for r in rows],[r['amplifying_domino_prefix'] for r in rows],'o-',markersize=3,label=label)
    ax[1,1].axvline(1/math.sqrt(2),ls='--',color='gray',lw=1);ax[1,1].set(xlabel='Externally supplied memory gamma',ylabel='Causal amplifying prefix',title='Anchor orientation matters; gamma is not stiffness');ax[1,1].legend(fontsize=8)
    fig.savefig(figs/'propagation-audit.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    f=load('F_orientation_counterexamples.json')['minimal_frame_counterexample'];ax[0].bar(['Shared original\ncoordinates','Site frames,\nnaive fit','Site frames,\ntransport-aware'],[f[k]['rigid_fraction'] for k in ('original_naive','gauged_naive','transport_aware')],color=['#426a9d','#b3633b','#4b895e'])
    ax[0].set(ylabel='Reported rigid fraction',ylim=(0,1.1),title='Same relational snapshots, different coordinate treatment')
    g=load('G_stiffness.json');ax[1].semilogx([r['K'] for r in g],[r['K_times_B1_angle'] for r in g],'o-',label='B1 score stationary point')
    ax[1].semilogx([r['K'] for r in g],[r['K']*r['raw_equilibrium_angle'] for r in g],'s-',label='Raw total mismatch stationary point')
    ax[1].axhline(3,color='gray',ls='--',lw=1);ax[1].axhline(1,color='gray',ls=':',lw=1)
    ax[1].set(xlabel='Number K of fixed aligned neighbors',ylabel='K × stationary angle (radians)',title='Conditional 1/K susceptibility, different score coefficients');ax[1].legend(fontsize=8)
    fig.savefig(figs/'frames-and-resolution.png',dpi=160);plt.close(fig)
    revisions={}
    for name,path in [('rcf',ROOT/'rcf'),('rcmt',ROOT/'rcmt'),('ops-antigravity',ROOT/'projects/ops-antigravity'),('ops-codex',ROOT/'projects/ops-codex')]:
        z=subprocess.run(['git','-c','core.fsmonitor=false','-C',str(path),'rev-parse','HEAD'],capture_output=True,text=True);revisions[name]=z.stdout.strip()
    dump('provenance.json',{'client_date':'2026-12-01','timezone':'America/Phoenix','python':platform.python_version(),'numpy':np.__version__,'matplotlib':matplotlib.__version__,
          'revisions':revisions,'assignment_attachment':'6252dc03-c00d-45a1-ace6-491c3b1dfdae/Pasted text.txt','scope':'Fixed finite graphs; no installation, source edits, recruitment or production policy selection.',
          'source_replay':'Five JSON summaries agree; 37500 independent numerical checks','source_test_log':'carbon_pytest.log','independent_test_log':'independent_pytest.log',
          'input_versions':'Exact content hashes in input_manifest_before.json and final verification manifest; unrelated worktree modifications not assumed absent.'})
    print('Tables, scientific figures and provenance generated.')

if __name__=='__main__':main()
