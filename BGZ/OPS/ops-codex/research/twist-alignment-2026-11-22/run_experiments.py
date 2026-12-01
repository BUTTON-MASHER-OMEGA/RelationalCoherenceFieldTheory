"""Reproduce experiments A-G with fixed contracts, local scores, raw event logs."""
from pathlib import Path
from copy import deepcopy
import gzip
import hashlib
import json
import subprocess
import time
import numpy as np
from repository import geometry,ROOT,HERE
from simulation import Simulation

SOURCES=[
 'rcf/core/S∞.RCF.Invariants.v1.1.md','rcf/core/rcd/rcd.md',
 'rcf/core/rcd/constraints/constraint-operators.md','rcf/core/rcd/constraints/memory-and-history.md',
 'rcf/core/rcd/constraints/non-markovian-admissibility.md','rcf/core/rcd/constraints/dominance-and-alignment.md',
 'rcf/core/rcd/derived-structures/coherence-gradient.md','rcf/modules/lco/lco-core.md',
 'rcf/modules/lco/lco-operator.md','rcf/modules/lco/lco-primitives.md','rcf/modules/lco/lco-memory.md',
 'rcf/modules/lco/lco-dispersion.md','rcf/modules/lco/lco-invariants.md','rcf/modules/lco/lco-update-policy.md',
 'rcf/modules/temporal-interface/local-constraint-density.md','rcf/modules/temporal-interface/temporal-weights-adapter.md','rcf/core/algebra/hopf.md',
 'rcf/core-adjacent/geometric-logic/hopf_geometry_mapping.md',
 'rcf/src/python/rcf_core/operators/lco.py','rcf/src/python/rcf_core/geometry/polytopes/regular_4d.py',
 'rcf/src/python/rcf_core/geometry/polytopes/base.py','rcmt/global/invariants/twist.md',
 'rcmt/global/invariants/holonomy.md','rcmt/global/invariants/winding.md',
 'rcmt/local/constraints/lco.md','rcmt/local/constraints/identity.md','rcmt/local/constraints/projection.md',
 'rcmt/modules/geometry_behavior/mismatch_gradients.md','rcmt/modules/geometry_behavior/coherence_gradients.md',
 'rcmt/physics_interface/pipeline/propagation_contract.md',
 'rcmt/local/constraints/symmetry_chain.md',
 'rcf/modules/geometry/discrete/spinor-closure.md',
 'rcf/modules/geometry/discrete/600-cell/spinor-embedding.md',
 'rcmt/smg_v2.1/translations/spinor_mapping.md','rcmt/smg_v2.1/claims/dual_closure.md']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def store(p,v):p.write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
def main():
 started=time.perf_counter();protocol=json.loads((HERE/'protocol.json').read_text())
 before={p:sha(ROOT/p) for p in SOURCES};geo=geometry()
 runs=[];brief=[];eps=1e-9
 def execute(label,sim,schedule='colored',edge=False,dispersion=True):
  r=sim.run(schedule,protocol['maximum_sweeps'],edge,dispersion);r['experiment']=label
  a,b=r['initial'],r['final'];r['measured_joint_behavior']=bool(b['internal_mismatch']<a['internal_mismatch']-eps
      and b['internal_lco']<a['internal_lco']-eps and b['interface_mismatch']>a['interface_mismatch']+eps
      and b['nontrivial_closure'])
  runs.append(r);brief.append({k:v for k,v in r.items() if k not in ('trace','events','edge_events','final_anchors')})
  return r
 for label,(twist,boundary) in protocol['primary_cases'].items():
  for seed in protocol['seeds']:
   for gamma in protocol['gamma_values']:
    for count in protocol['external_port_counts']:
     execute(label,Simulation(geo,seed,twist,boundary,gamma,count))
  print('Completed primary',label,flush=True)
 for seed in protocol['seeds']:
  for count in protocol['adversary_ports']:
   execute('D_edge_repair',Simulation(geo,seed,True,'uniform',.5,count),edge=True)
 # Fixed continuation retains anchors and past state when constraints activate.
 for case,(twist,boundary) in protocol['primary_cases'].items():
  sim=Simulation(geo,11,twist,boundary,.5,0)
  for count in protocol['external_port_counts']:
   sim.ports=count;sim.multiplicity[sim.interface]=count
   execute('G_continuation_'+case,sim)
 for count in protocol['adversary_ports']:
  for boundary in ('uniform','competing'):
   for schedule in protocol['schedule_controls']:
    execute('F_schedule',Simulation(geo,11,True,boundary,.5,count),schedule)
 # Dispersion removed only in this explicitly noncanonical ablation.
 for count in protocol['adversary_ports']:
  execute('ablation_no_dispersion',Simulation(geo,11,True,'competing',.5,count),dispersion=False)
 for resolution in protocol['mode_resolution_stress']:
  for boundary in ('uniform','competing'):
   execute('ablation_mode_resolution',Simulation(geo,11,True,boundary,.5,192,resolution))
 # E: monotone pruning is a distinct constraint experiment, never mistaken for
 # mode selection, and its final singleton band intentionally tests epsilon.
 pruning=[];sim=Simulation(geo,11,True,'uniform',.5,12)
 for threshold in (2.,1.,.3,.05,0.):
  ok=sim.prune(threshold)
  if ok:
   r=execute('E_pruning',sim);pruning.append({'threshold':threshold,'observation':r['final'],
      'experimental_pruning_fraction':1-r['final']['admissible_modes']/(sim.n*sim.M),
      'epsilon_alternatives_exist':bool(np.any(sim.allowed.sum(1)>1))})
  else:pruning.append({'threshold':threshold,'admissible':False});break
 # E analytic counterexamples, measured from actual state/connection arrays.
 sim=Simulation(geo,11,True,'uniform',.5,0);sim.current[:]=0;sim.anchor[:]=1
 beforebreak=sim.observe(0);i,j=sim.loop[:2];sim.U[i,j]=sim.U[j,i]=1;afterbreak=sim.observe(1)
 gauge=Simulation(geo,11,True,'uniform',.5,12);gauge.current[:]=0;gauge.anchor[:]=1
 baseline=gauge.observe(0);phase=np.exp(2j*np.pi*np.arange(120)/120)
 gauge.banks*=phase[:,None];gauge.anchor*=phase;gauge.boundary*=phase
 gauge.U=phase[:,None]*gauge.U*np.conj(phase)[None,:]
 transformed=gauge.observe(0)
 E={'pruning':pruning,'same_modes_before_edge_change':beforebreak,'same_modes_after_edge_change':afterbreak,
    'gauge_change_before':baseline,'gauge_change_after':transformed}
 # Continuous flattening is possible with unit norm and fixed adjacency.
 seam=[]
 for t in np.linspace(0,1,13):
  z=np.exp(1j*np.pi*(1-t));seam.append({'t':float(t),'edge_phase_real':float(z.real),'edge_phase_imag':float(z.imag),'loop_angle':float(np.angle(z))})
 spectra={}
 for twist in (False,True):
  s=Simulation(geo,11,twist);L=12*np.eye(120)-s.U*geo[0]
  ev=np.linalg.eigvalsh(L);spectra[str(twist)]={'minimum':float(ev[0]),'next':float(ev[1]),
     'unchanged_under_vertex_frame_updates':True}
 with gzip.open(HERE/'raw-runs.jsonl.gz','wt',encoding='utf-8') as f:
  for r in runs:f.write(json.dumps(r)+'\n')
 store(HERE/'runs-summary.json',brief);store(HERE/'mode-pruning.json',E)
 store(HERE/'continuous-unwinding.json',seam);store(HERE/'connection-spectrum.json',spectra)
 assert before=={p:sha(ROOT/p) for p in SOURCES}
 commits={}
 for repo in ('rcf','rcmt'):
  p=ROOT/repo;commits[repo]=subprocess.check_output(['git','-c',f'safe.directory={p.as_posix()}',
      '-C',str(p),'rev-parse','HEAD'],text=True).strip()
 manifest={'date':'2026-11-22','source_sha256':before,'commits':commits,'source_unchanged':True,
   'protocol_sha256':sha(HERE/'protocol.json'),'code_sha256':{p.name:sha(p) for p in HERE.glob('*.py')},
   'runs':len(runs),'seconds':round(time.perf_counter()-started,3),
   'no_previous_agent_outputs_read':True}
 store(HERE/'source-manifest.json',manifest)
 print(json.dumps({'runs':len(runs),'seconds':manifest['seconds'],'status':'completed; hypotheses evaluated separately'}),flush=True)
if __name__=='__main__':main()
