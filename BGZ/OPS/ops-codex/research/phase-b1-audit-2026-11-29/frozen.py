from common import *
def evaluate(m,h,a,adaptive,family,vertices,edits):
 return op.propose(m,h,a,np.asarray(vertices),np.asarray(edits),family,adaptive)
def elementary_arrays():return [('MODE_VERTEX','mode',np.arange(120)[:,None],np.empty((120,0),dtype=int)),('TRANSPORT_EDGE','transport',edges,np.arange(720)[:,None]),('JOINT_EDGE','joint',edges,np.arange(720)[:,None])]
def count_elementary(m,h,a,adaptive):
 return {label:int(evaluate(m,h,a,adaptive,kind,vs,es)['accepted'].sum()) for label,kind,vs,es in elementary_arrays()}
def summarize_response(old_a,new_a):
 before=diag(old_a);after=diag(new_a);old=set(before['curvature']);new=set(after['curvature'])
 return {**after,'removed':sorted(old-new),'retained':sorted(old&new),'new':sorted(new-old),'belt_changes':sorted(set(before['belt_readings'])^set(after['belt_readings'])),
 'fivefold_changes':{k:sorted(set(before['fivefold_readings'][k])^set(after['fivefold_readings'][k])) for k in FIVE},'merge_split_identity':'overlap diagnostic only; no persistent component identity assigned'}
def sequential(m,h,a,adaptive,edit,kind):
 out=[]
 for e in edit:
  vs=edges[e].tolist();r=evaluate(m,h,a,adaptive,kind,[vs],[[e]])
  old=statehash(m,h,a);ok=op.commit(m,h,a,vs,[e],r)
  if not ok:assert old==statehash(m,h,a)
  d=diag(a);out.append({'edge':int(e),'accepted':ok,'local_delta':float(r['after'][0]-r['before'][0]),'post_memory_delta':float(r['post'][0]-r['after'][0]),'curvature':d['curvature'],'weight':d['weight'],'components':d['components'],'degree4':d['degree4']})
 return out
def audit_snapshot(label,m,h,a,adaptive,pairs=True,oracle=False):
 started=time.perf_counter();summaries={};single={};before_all=score(m,h,a,list(range(120)));basecurv=apply(D1,pack(a));assert apply(D2,basecurv)==0
 families=elementary_arrays()
 if pairs:families += [('PAIR_E1','transport',pair_vertices,pair_edges),('PAIR_E2_E3','joint',pair_vertices,pair_edges)]
 with gzip.open(P/f'{label}-frozen.jsonl.gz','wt',encoding='utf-8') as ledger:
  for name,kind,allvs,alles in families:
   counts=Counter();ds=[];best=None
   for start in range(0,len(allvs),64):
    vs=allvs[start:start+64];es=alles[start:start+64];r=evaluate(m,h,a,adaptive,kind,vs,es)
    if name in ('TRANSPORT_EDGE','JOINT_EDGE'):single[name]=single.get(name,[])+r['accepted'].tolist()
    for j,(v,e) in enumerate(zip(vs,es)):
     e=list(map(int,e));v=list(map(int,v));accepted=bool(r['accepted'][j]);counts['opportunities']+=1;counts['accepted']+=accepted
     fm=r['flip_trial_modes'][j];km=r['keep_trial_modes'][j];unique_flip=len({x.tobytes() for x in fm});unique_keep=len({x.tobytes() for x in km}) if kind=='joint' else 0
     counts['unique_flip_trial_candidates']+=unique_flip;counts['unique_keep_trial_candidates']+=unique_keep
     newa=a.copy();newa[e]^=1;newm=m.copy();newm[v]=r['modes'][j];newh=h.copy();newh[v]=r['anchors'][j]
     affected=sorted(set(v)|{int(u) for w in v for u in nb[w]}) if kind!='transport' else v
     before=float(before_all[affected].sum());pre=float(score(newm,h,newa,affected).sum());post=float(score(newm,newh,newa,affected).sum());delta=float(r['after'][j]-r['before'][j]);ds.append(delta)
     df=0
     for edge in e:df^=COL[edge]
     fnew=basecurv^df;assert apply(D1,pack(newa))==fnew and apply(D2,fnew)==0
     record={'family':name,'site':start+j,'write_vertices':v if kind!='transport' else [],'write_edges':e,'candidate_modes':r['modes'][j].tolist() if kind!='transport' else [],'candidate_anchors':r['anchors'][j].tolist() if kind!='transport' else [],
      'score_region':v,'affected_region':affected,'local_before':float(r['before'][j]),'local_after_pre_memory':float(r['after'][j]),'local_post_memory':float(r['post'][j]),'best_keep':float(r['keep'][j]),'selected_alpha':float(r['alpha'][j]),'flip_alpha_scores':r['flip_trials'][j].tolist(),'keep_alpha_scores':r['keep_trials'][j].tolist(),
      'affected_before':before,'affected_after_pre_memory':pre,'affected_after_post_memory':post,'accepted':accepted,'reason':'accepted' if accepted else 'inadmissible' if not np.isfinite(r['after'][j]) else 'dominated_by_keep' if r['after'][j]>=r['keep'][j]-1e-9 and kind=='joint' else 'insufficient_descent',
      'curvature_before_weight':basecurv.bit_count(),'curvature_after_weight':fnew.bit_count(),'curvature_delta_ids':list(bits(df))}
     if name=='PAIR_E2_E3':record['E2_E3_same_acceptance']=True;record['E2_anchor_commit']='fixed';record['E3_anchor_commit']='adaptive' if adaptive else 'fixed'
     record['unique_flip_candidates']=unique_flip;record['unique_keep_candidates']=unique_keep;record['flip_alpha_mode_vectors']=fm.tolist();record['keep_alpha_mode_vectors']=km.tolist() if kind=='joint' else []
     if accepted:
      classification='reducing' if fnew.bit_count()<basecurv.bit_count() else 'increasing' if fnew.bit_count()>basecurv.bit_count() else 'same_weight'
      counts[classification]+=1;counts['curvature_changing']+=bool(df);counts['exact_support_preserving']+=not bool(df);counts['zero_curvature']+=not bool(fnew);counts['affected_not_descending']+=pre>=before-1e-9
      if e:record['diagnostics']=summarize_response(a,newa)
      if name.startswith('PAIR'):
       singles=single['TRANSPORT_EDGE' if name=='PAIR_E1' else 'JOINT_EDGE'];n=sum(singles[x] for x in e);counts[f'constituent_admissible_{n}']+=1;record['constituent_single_admissible']=n
       record['sequential_transport']=[sequential(m.copy(),h.copy(),a.copy(),adaptive,order,'transport') for order in (e,e[::-1])]
       if name!='PAIR_E1':record['sequential_joint']=[sequential(m.copy(),h.copy(),a.copy(),adaptive,order,'joint') for order in (e,e[::-1])]
      if best is None or delta<best['delta']:best={'site':start+j,'vertices':v,'edges':e,'delta':delta,'curvature_after_weight':fnew.bit_count()}
     if oracle and not name.startswith('PAIR'):
      engine=subject.ParentState(topo,m,h,a,.25,'adaptive' if adaptive else 'fixed',.25 if adaptive else 0);hashbefore=engine.state_hash();result=subject.LocalOperator().step_opportunity(engine,name,start+j)
      assert accepted==result['accepted'],(label,name,start+j)
      if result['score_after'] is not None:assert abs(r['after'][j]-result['score_after']['C_eval'])<1e-12
      if accepted:assert np.allclose(engine.modes,newm,atol=1e-13,rtol=0) and np.allclose(engine.anchors,newh,atol=1e-13,rtol=0) and np.array_equal(engine.transports,newa)
      else:assert engine.state_hash()==hashbefore
     ledger.write(json.dumps(record)+'\n')
   summaries[name]={'counts':dict(counts),'delta_quantiles':np.quantile(ds,[0,.1,.5,.9,1]).tolist(),'best_witness':best}
 result={'label':label,'hash':statehash(m,h,a),'diagnostics':diag(a),'families':summaries,'runtime':time.perf_counter()-started};dump(f'{label}-frozen-summary.json',result);return result
def main():
 for rid in RUNS:
  r=audit_snapshot(rid,*load(rid),'adaptive' in rid,oracle=True);print(rid,{k:v['counts'].get('accepted',0) for k,v in r['families'].items()},flush=True)
if __name__=='__main__':main()
