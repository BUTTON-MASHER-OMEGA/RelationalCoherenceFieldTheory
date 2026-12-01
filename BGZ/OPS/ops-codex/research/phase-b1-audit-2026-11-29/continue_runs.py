from frozen import *
def continuation(rid,expanded):
 started=time.perf_counter()
 protocol=json.loads((P/'protocol.json').read_text());m,h,a=load(rid);adaptive='adaptive' in rid;label=rid+('-expanded' if expanded else '-native');initial=[x.copy() for x in (m,h,a)]
 rn=np.random.default_rng(protocol['native_scheduler_seed']);rp=np.random.default_rng(protocol['pair_scheduler_seed']);rm=np.random.default_rng(protocol['merge_scheduler_seed']);native=[(name,kind,i,v.tolist(),e.tolist()) for name,kind,vs,es in elementary_arrays() for i,(v,e) in enumerate(zip(vs,es))];trace=[];accepted=0;proposals=0;reason='budget';counts=Counter()
 initialdiag=diag(a);trace.append({'sweep':0,'hash':statehash(m,h,a),'diagnostics':initialdiag,'elementary':count_elementary(m,h,a,adaptive),'score':float(score(m,h,a,list(range(120))).sum())})
 with gzip.open(P/f'{label}-events.jsonl.gz','wt',encoding='utf-8') as ledger:
  for sweep in range(1,protocol['continuation_sweeps']+1):
   order=[native[i] for i in rn.permutation(1560)]
   if expanded:
    pairorder=rp.permutation(7920);site_positions=set(rm.choice(9480,size=1560,replace=False).tolist());combined=[];ni=0;pi=0
    for slot in range(9480):
     if slot in site_positions:combined.append(order[ni]);ni+=1
     else:
      site=int(pairorder[pi]);pi+=1;kind='joint' if (site+sweep)%2 else 'transport';combined.append(('PAIR_JOINT' if kind=='joint' else 'PAIR_TRANSPORT',kind,site,pair_vertices[site].tolist(),pair_edges[site].tolist()))
    order=combined
   for name,kind,site,vertices,edits in order:
    proposals+=1;r=evaluate(m,h,a,adaptive,kind,[vertices],[edits]);ok=bool(r['accepted'][0]);record={'proposal':proposals,'sweep':sweep,'family':name,'site':site,'accepted':ok,'local_delta':float(r['after'][0]-r['before'][0]),'best_keep':float(r['keep'][0]),'delta':{}}
    if ok:
     accepted+=1;counts[name]+=1
     record['delta']={'modes':{str(v):{'prev':m[v].tolist(),'next':r['modes'][0,j].tolist()} for j,v in enumerate(vertices)} if kind!='transport' else {},
       'anchors':{str(v):{'prev':h[v].tolist(),'next':r['anchors'][0,j].tolist()} for j,v in enumerate(vertices)} if kind!='transport' and adaptive else {},
       'transports':{str(e):{'prev':int(a[e]),'next':int(1-a[e])} for e in edits}}
     record['accepted_index']=accepted;record['precommit_delta']=record['local_delta'];record['anchor_delta']=float(r['post'][0]-r['after'][0]);op.commit(m,h,a,vertices,edits,r)
    ledger.write(json.dumps(record)+'\n')
   d=diag(a);row={'sweep':sweep,'hash':statehash(m,h,a),'diagnostics':d,'score':float(score(m,h,a,list(range(120))).sum()),'accepted_total':accepted,'accepted_by_family':dict(counts),'support_overlap_with_original':len(set(initialdiag['curvature'])&set(d['curvature']))}
   if sweep in protocol['periodic_native_audits']:
    row['elementary']=count_elementary(m,h,a,adaptive)
    if not any(row['elementary'].values()):
     # Pair counts are computed only as an exhaustive numerical gate, with no diagnostic input.
     row['pair_counts']={kind:int(evaluate(m,h,a,adaptive,kind,pair_vertices,pair_edges)['accepted'].sum()) for kind in ('transport','joint')}
     if not expanded or not any(row['pair_counts'].values()):reason='stationary';trace.append(row);break
   trace.append(row);print(label,'sweep',sweep,'curvature',d['weight'],'accepted',accepted,flush=True)
 # Independent lossless replay of our newly written trajectory.
 replay=[x.copy() for x in initial];replayed=0
 with gzip.open(P/f'{label}-events.jsonl.gz','rt') as f:
  for line in f:
   r=json.loads(line)
   if r['accepted']:replay_delta(*replay,r['delta']);replayed+=1
   else:assert r['delta']=={}
 assert all(np.array_equal(x,y) for x,y in zip(replay,(m,h,a))) and replayed==accepted
 np.savez_compressed(P/f'{label}-initial_final.npz',initial_modes=initial[0],initial_anchors=initial[1],initial_transports=initial[2],final_modes=m,final_anchors=h,final_transports=a,final_state_sha256=statehash(m,h,a))
 result={'label':label,'stop':reason,'trace':trace,'proposals':proposals,'accepted':accepted,'replay_exact':True,'final_hash':statehash(m,h,a),'runtime_seconds':time.perf_counter()-started};dump(f'{label}-continuation.json',result)
 return result
def main():
 for rid in RUNS:
  for arm in (False,True):continuation(rid,arm)
if __name__=='__main__':main()
