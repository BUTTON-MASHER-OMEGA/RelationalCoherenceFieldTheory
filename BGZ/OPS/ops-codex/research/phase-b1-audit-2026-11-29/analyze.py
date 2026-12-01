from frozen import *
def main():
 table=[];witnesses=[]
 for f in sorted(P.glob('*-frozen-summary.json')):
  r=json.loads(f.read_text());families=r['families'];row={'endpoint':r['label'],'curvature':r['diagnostics']['weight'],'components':r['diagnostics']['components'],'junctions':r['diagnostics']['degree4']}
  for k in ('MODE_VERTEX','TRANSPORT_EDGE','JOINT_EDGE','PAIR_E1','PAIR_E2_E3'):row[k]=families[k]['counts']['accepted']
  pc=families['PAIR_E2_E3']['counts'];row.update(pair_neither_single_admissible=pc.get('constituent_admissible_0',0),pair_reduce=pc.get('reducing',0),pair_increase=pc.get('increasing',0),pair_same_weight=pc.get('same_weight',0),pair_zero=pc.get('zero_curvature',0),pair_affected_not_descending=pc.get('affected_not_descending',0))
  row['stationary_elementary']=not any(row[k] for k in ('MODE_VERTEX','TRANSPORT_EDGE','JOINT_EDGE'));row['stationary_expanded']=row['stationary_elementary'] and not(row['PAIR_E1'] or row['PAIR_E2_E3']);table.append(row)
  for family in families:
   if families[family]['best_witness']:witnesses.append({'endpoint':r['label'],'family':family,**families[family]['best_witness']})
 dump('comparative-table.json',table);dump('best-score-witnesses.json',witnesses)
 transitions=[];trajectory_pairs=[]
 for rid in RUNS:
  for arm in ('native','expanded'):
   label=rid+'-'+arm;m,h,a=load(rid);f=apply(D1,pack(a));f0=f;events=[];firstzero=None;updates=Counter();n=0
   with gzip.open(P/f'{label}-events.jsonl.gz','rt') as stream:
    for line in stream:
     r=json.loads(line);n+=1
     if not r['accepted']:continue
     before=f;ed=list(map(int,r['delta'].get('transports',{})));updates[r['family']]+=1
     if r['family'].startswith('PAIR'):
      vs=pair_vertices[r['site']].tolist();kind='joint' if r['family']=='PAIR_JOINT' else 'transport';singlekind='joint' if kind=='joint' else 'transport'
      singles=[bool(evaluate(m,h,a,'adaptive' in rid,singlekind,[edges[e]],[[e]])['accepted'][0]) for e in ed]
      affected=sorted(set(vs)|{int(u) for v in vs for u in nb[v]}) if kind=='joint' else vs
      nm,nh,na=m.copy(),h.copy(),a.copy();replay_delta(nm,nh,na,r['delta'])
      entry={'label':label,'proposal':r['proposal'],'family':r['family'],'edges':ed,'single_constituent_acceptance':singles,'affected_before':float(score(m,h,a,affected).sum()),'affected_pre_memory':float(score(nm,h,na,affected).sum()),'affected_post_memory':float(score(nm,nh,na,affected).sum()),'diagnostics':summarize_response(a,na),
      'sequential_transport':[sequential(m.copy(),h.copy(),a.copy(),'adaptive' in rid,order,'transport') for order in (ed,ed[::-1])]}
      if kind=='joint':entry['sequential_joint']=[sequential(m.copy(),h.copy(),a.copy(),'adaptive' in rid,order,'joint') for order in (ed,ed[::-1])]
      trajectory_pairs.append(entry)
     if ed:
      for edge in ed:f^=COL[edge]
      if not f and before and firstzero is None:
       singles={}
       for kind in ('transport','joint'):
        singles[kind]=[bool(evaluate(m,h,a,'adaptive' in rid,kind,[edges[e]],[[e]])['accepted'][0]) for e in ed]
       firstzero={'record':r,'edges':[edges[e].tolist() for e in ed],'before_curvature':list(bits(before)),'single_constituent_acceptance':singles}
      events.append({'proposal':r['proposal'],'sweep':r['sweep'],'family':r['family'],'before_weight':before.bit_count(),'after_weight':f.bit_count(),'local_delta':r['local_delta']})
     replay_delta(m,h,a,r['delta'])
   assert f==apply(D1,pack(a));transitions.append({'label':label,'transport_events':events,'first_zero_event':firstzero,'accepted_by_family':dict(updates),'final_weight':f.bit_count(),'exact_original_support_retained':f==f0})
 dump('transition-analysis.json',transitions)
 dump('continuation-pair-audit.json',trajectory_pairs)
 # Pick lexicographically first accepted event in each operational/response class.
 minimal={}
 for rid in RUNS:
  with gzip.open(P/f'{rid}-frozen.jsonl.gz','rt') as stream:
   for line in stream:
    r=json.loads(line)
    if not r['accepted'] or not r['family'].startswith('PAIR'):continue
    direction='reducing' if r['curvature_after_weight']<r['curvature_before_weight'] else 'increasing' if r['curvature_after_weight']>r['curvature_before_weight'] else 'same_weight'
    key=f"{rid}:{r['family']}:{direction}:singles{r['constituent_single_admissible']}"
    if key not in minimal:minimal[key]=r
 dump('minimal-transition-witnesses.json',minimal)
 # Simple scientific plots of recorded outputs, without turning diagnostics into a controller.
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 fig,axs=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
 for rid in RUNS:
  for arm,style in (('native','--'),('expanded','-')):
   r=json.loads((P/f'{rid}-{arm}-continuation.json').read_text());x=[z['sweep'] for z in r['trace']];axs[0].plot(x,[z['diagnostics']['weight'] for z in r['trace']],style,marker='.',label=rid+' '+arm);axs[1].plot(x,[z['score'] for z in r['trace']],style)
 axs[0].set(xlabel='Exogenous continuation sweep',ylabel='Curved triangles');axs[1].set(xlabel='Exogenous continuation sweep',ylabel='Read-only parent score sum');axs[0].legend(fontsize=6);fig.savefig(P/'continuation.png',dpi=170);plt.close(fig)
 print(json.dumps(table,indent=2));print('ANALYSIS COMPLETE')
if __name__=='__main__':main()
