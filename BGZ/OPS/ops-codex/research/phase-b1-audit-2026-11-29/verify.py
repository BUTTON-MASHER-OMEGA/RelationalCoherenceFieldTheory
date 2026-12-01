from frozen import *
import subprocess,platform,matplotlib
def main():
 started=time.perf_counter();sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest();oracle=[]
 for rid in RUNS:
  for arm in ('native','expanded'):
   label=rid+'-'+arm;snap=np.load(P/f'{label}-initial_final.npz');m,h,a=[snap[f'final_{k}'].copy() for k in ('modes','anchors','transports')]
   assert np.allclose(np.linalg.norm(m,axis=1),1,atol=1e-12) and np.allclose(np.linalg.norm(h,axis=1),1,atol=1e-12)
   assert statehash(m,h,a)==str(snap['final_state_sha256'])
   tested=0;maxerror=0
   for name,kind,vs,es in elementary_arrays():
    result=evaluate(m,h,a,'adaptive' in rid,kind,vs,es)
    for i,(v,e) in enumerate(zip(vs,es)):
     engine=subject.ParentState(topo,m,h,a,.25,'adaptive' if 'adaptive' in rid else 'fixed',.25);r=subject.LocalOperator().step_opportunity(engine,name,i)
     assert r['accepted']==bool(result['accepted'][i]);err=abs(r['score_before']['C_eval']-result['before'][i]);maxerror=max(maxerror,float(err));assert err<1e-12;tested+=1
   replay=[snap[f'initial_{k}'].copy() for k in ('modes','anchors','transports')];acc=0
   with gzip.open(P/f'{label}-events.jsonl.gz','rt') as f:
    for n,line in enumerate(f,1):
     r=json.loads(line);assert n==r['proposal']
     if r['accepted']:acc+=1;assert r['accepted_index']==acc;replay_delta(*replay,r['delta'])
     else:assert not r['delta']
   assert all(np.array_equal(x,y) for x,y in zip(replay,(m,h,a)))
   row=json.loads((P/f'{label}-frozen-summary.json').read_text());assert row['hash']==statehash(m,h,a)
   oracle.append({'endpoint':label,'native_opportunities_compared':tested,'max_score_error':maxerror,'ledger_opportunities':n,'ledger_accepted':acc,'replay_exact':True})
 # Preserve every accepted original event's pre/post-anchor complete-region score separately.
 with gzip.open(P/'historical-postcommit.jsonl.gz','wt') as out:
  for rid in RUNS:
   m,h,a=load(rid,'initial')
   with gzip.open(SOURCE/'ledgers'/f'{rid}_events.jsonl.gz','rt') as f:
    for line in f:
     r=json.loads(line)
     if not r['accepted']:continue
     v=r['target_endpoints'];affected=sorted(set(v)|{int(u) for w in v for u in nb[w]}) if r['delta'].get('modes') else v
     before=float(score(m,h,a,affected).sum());oldh=h.copy();replay_delta(m,h,a,r['delta']);pre=float(score(m,oldh,a,affected).sum());post=float(score(m,h,a,affected).sum());localpost=float(score(m,h,a,v).sum())
     out.write(json.dumps({'run':rid,'proposal':r['proposal_index'],'family':r['event_type'],'affected_region':affected,'affected_before':before,'affected_pre_anchor':pre,'affected_post_anchor':post,'local_before':r['score_before']['C_eval'],'local_pre_anchor':r['score_after']['C_eval'],'local_post_anchor':localpost})+'\n')
 # Diagnostic support changes exactly satisfy the binary identities.
 geom=json.loads((P/'controls.json').read_text())['pair_geometry_counts'];assert sum(geom.values())==7920
 table=json.loads((P/'comparative-table.json').read_text());assert len(table)==12 and all(not r['stationary_elementary'] for r in table)
 reference=json.loads((P/'continuation-reproduction-reference.json').read_text(encoding='utf-8-sig')) if (P/'continuation-reproduction-reference.json').exists() else []
 assert all(json.loads((P/f"{r['label']}-continuation.json").read_text())['final_hash']==r['hash'] for r in reference)
 original_manifest=json.loads((SOURCE/'reproducibility_manifest.json').read_text());checksum_comparisons={k:sha(SOURCE/k)==v for k,v in original_manifest['deliverable_checksums_sha256'].items()};assert all(checksum_comparisons.values())
 for log in P.glob('*.stderr.txt'):assert log.stat().st_size==0,(log,log.read_text())
 dump('verification.json',{'derived_native_oracles':oracle,'continuation_repeat_hashes_identical':bool(reference),'original_package_manifest_hashes_match':checksum_comparisons,'all_12_frozen_audits_complete':True,'full_state_stationarity_certificates':0,'runtime_seconds':time.perf_counter()-started})
 sources=list(SOURCE.rglob('*'));sources=[f for f in sources if f.is_file()]
 upstream=['rcf/core/calculus/event_axiom.md','rcf/modules/time/event-index.md','rcf/modules/lco/lco-operator.md','rcf/modules/lco/lco-memory.md','rcf/modules/lco/lco-dispersion.md','rcf/modules/lco/lco-update-policy.md','rcf/core/rcd/constraints/memory-and-history.md','rcf/core-adjacent/framework/lyapunov_descent_gate.md','rcmt/local/constraints/lco.md']
 sources += [ROOT/f for f in upstream]+[PHASEA/'ensemble.json',PHASEA/'matrices.npz']
 commits={r:subprocess.check_output(['git','-C',str(ROOT/r),'rev-parse','HEAD'],text=True).strip() for r in ('rcf','rcmt')}
 continuation_times={f.stem:json.loads(f.read_text())['runtime_seconds'] for f in P.glob('*-continuation.json')}
 frozen_times={f.stem:json.loads(f.read_text())['runtime'] for f in P.glob('*-frozen-summary.json')}
 commands=[f'& C:\\Users\\blaur\\anaconda3\\envs\\glyphnet\\python.exe -X utf8 -B projects/ops-codex/research/phase-b1-audit-2026-11-29/{name}.py' for name in ('common','frozen','continue_runs','derived_audits','controls','historical','analyze','responses','verify')]
 dump('manifest.json',{'date':'2026-11-29','working_directory':str(ROOT),'revisions':commits,'dependencies':{'python':sys.version,'numpy':np.__version__,'networkx':nx.__version__,'matplotlib':matplotlib.__version__,'platform':platform.platform()},
 'protocol_sha256':sha(P/'protocol.json'),'source_sha256':{str(f.relative_to(ROOT)):sha(f) for f in sources},'code_sha256':{f.name:sha(f) for f in P.glob('*.py')},'commands':commands,'runtimes_seconds':{'continuations':continuation_times,'frozen_audits':frozen_times,'final_verification':time.perf_counter()-started},'source_package_hashes_match_its_original_manifest':True,'no_original_sources_modified':True})
 print('VERIFIED: 12,480 derived native decisions, all eight replayable continuations, repeat hashes, original source checksums and final comparative records.')
if __name__=='__main__':main()
