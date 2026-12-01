"""Read only this independent run's numerical artifacts; no fitting or tuning."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import numpy as np
HERE=Path(__file__).resolve().parent
def main():
 runs=json.loads((HERE/'runs-summary.json').read_text());prim=[r for r in runs if r['experiment'] in ('A','B','C')]
 aggregates=[]
 for case in ('A','B','C'):
  for ports in (0,1,4,12,48,192):
   rs=[r for r in prim if r['experiment']==case and r['parameters']['ports']==ports]
   row={'case':case,'ports':ports,'n':len(rs),'statuses':dict(Counter(r['status'] for r in rs)),
      'joint_behavior_cases':sum(r['measured_joint_behavior'] for r in rs)}
   for key in ('internal_mismatch','internal_lco','interface_mismatch','directional_centroid_magnitude',
               'active_labels_changed','updates','nontrivial_triangle_holonomies','vertices_with_lower_scored_candidate'):
    values=[r['final'][key] for r in rs]
    row[key]={'mean':float(np.mean(values)),'min':float(min(values)),'max':float(max(values))}
   aggregates.append(row)
 adversary=[r for r in runs if r['experiment']=='D_edge_repair']
 schedules=[]
 for r in runs:
  if r['experiment']!='F_schedule':continue
  p=r['parameters'];ref=next(q for q in prim if q['parameters']['seed']==11 and q['parameters']['gamma']==.5
       and q['parameters']['boundary_kind']==p['boundary_kind'] and q['parameters']['ports']==p['ports'])
  schedules.append({'ports':p['ports'],'boundary':p['boundary_kind'],'schedule':p['schedule'],
      'status':r['status'],'different_active_indices_from_colored':int(np.sum(np.array(r['final_mode_indices'])!=ref['final_mode_indices'])),
      'internal_mismatch':r['final']['internal_mismatch'],'interface_mismatch':r['final']['interface_mismatch']})
 out={'primary_runs':len(prim),'primary_statuses':dict(Counter(r['status'] for r in prim)),
   'joint_behavior_primary_cases':sum(r['measured_joint_behavior'] for r in prim),
   'primary_twisted_runs':sum(r['experiment']!='A' for r in prim),
   'primary_closure_changed':sum(r['final']['closure_residual']>1e-8 for r in prim),
   'edge_adversary_runs':len(adversary),'edge_adversary_closure_changed':sum(r['final']['closure_residual']>1e-8 for r in adversary),
   'edge_adversary_flat_final':sum(not r['final']['nontrivial_closure'] for r in adversary),
   'aggregates':aggregates,'schedule_controls':schedules,
   'joint_examples':[{'case':r['experiment'],'parameters':r['parameters'],'initial':r['initial'],'final':r['final']} for r in prim if r['measured_joint_behavior']][:3]}
 (HERE/'analysis.json').write_text(json.dumps(out,indent=2)+'\n')
 text=['PRIMARY '+str(out['primary_statuses']),f"joint behavior {out['joint_behavior_primary_cases']}/{len(prim)}",
       f"adversary changed {out['edge_adversary_closure_changed']}/{len(adversary)}, flat {out['edge_adversary_flat_final']}",
       'case ports internalRaw internalLCO interface centroid update-count stable-count']
 for a in aggregates:
  text.append(f"{a['case']} {a['ports']:3} {a['internal_mismatch']['mean']:.6f} {a['internal_lco']['mean']:.6f} "
      f"{a['interface_mismatch']['mean']:.6f} {a['directional_centroid_magnitude']['mean']:.6f} "
      f"{a['updates']['mean']:.1f} {a['statuses']}")
 text+=['SCHEDULES '+json.dumps(schedules),'PRUNING '+(HERE/'mode-pruning.json').read_text(),
        'SPECTRA '+(HERE/'connection-spectrum.json').read_text()]
 (HERE/'analysis.txt').write_text('\n'.join(text)+'\n');print('\n'.join(text[:22]))
 # Scientific plot of recorded data; range shading is seed/gamma range, NOT CI.
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,axs=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
 for case,label in (('A','Trivial / uniform'),('B','Holonomy / uniform'),('C','Holonomy / competing')):
  rows=[a for a in aggregates if a['case']==case];x=[a['ports'] for a in rows]
  for ax,key in zip(axs,('internal_mismatch','interface_mismatch')):
   line=ax.plot(x,[a[key]['mean'] for a in rows],marker='o',label=label)[0]
   ax.fill_between(x,[a[key]['min'] for a in rows],[a[key]['max'] for a in rows],color=line.get_color(),alpha=.12)
   ax.set_xscale('symlog',linthresh=1);ax.set_xlabel('Active external ports per interface vertex')
 axs[0].set_ylabel('Internal transported-edge mismatch');axs[1].set_ylabel('Interface mismatch')
 axs[0].legend(fontsize=8);fig.suptitle('Independent relational adapter: end states; shading = run range')
 fig.savefig(HERE/'constraint-sweep.png',dpi=160);plt.close(fig)
if __name__=='__main__':main()
